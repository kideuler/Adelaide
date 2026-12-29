// The outer surface of the largest solid in a STEP file, as two surface meshes:
//
//     cad PART.step FOLDER NAME
//
// FOLDER/NAME.off has edges about as long as h, made by Adelaide from the faces.
// FOLDER/NAME.coarse.off has the triangles that a CAD program would write into an STL file: only as
// many as the shape needs, and most of them long and thin. This prints the lines for run.py.
#include <adelaide/occt.hpp>

#include <BRepBndLib.hxx>
#include <BRepClass3d.hxx>
#include <BRepGProp.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <Poly_PolygonOnTriangulation.hxx>
#include <Poly_Triangulation.hxx>
#include <STEPControl_Reader.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>

#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Surface {
    std::vector<gp_Pnt> points;
    std::vector<std::array<int, 3>> triangles;
};

/// The area of all triangles compared to h², which makes 3,000 if they are all regular.
constexpr double AREA = 0.433 * 3000;

/// The solid with the most faces.
TopoDS_Solid largest(const TopoDS_Shape& all)
{
    TopoDS_Solid best;
    int most = 0;
    for (TopExp_Explorer s(all, TopAbs_SOLID); s.More(); s.Next()) {
        TopTools_IndexedMapOfShape faces;
        TopExp::MapShapes(s.Current(), TopAbs_FACE, faces);
        if (faces.Extent() <= most) continue;
        most = faces.Extent();
        best = TopoDS::Solid(s.Current());
    }
    if (most == 0) throw std::runtime_error("no solid");
    return best;
}

/// The triangles of Open CASCADE. The points of two faces along their common edge become one.
Surface coarse(const TopoDS_Shape& shape, double deflection)
{
    BRepMesh_IncrementalMesh(shape, deflection, false, 0.5, true);
    TopTools_IndexedMapOfShape edges, vertices;
    TopExp::MapShapes(shape, TopAbs_EDGE, edges);
    TopExp::MapShapes(shape, TopAbs_VERTEX, vertices);
    std::map<std::array<int, 2>, int> onEdge; // edge and place on it -> point
    std::map<int, int> onVertex;
    Surface result;
    for (TopExp_Explorer f(shape, TopAbs_FACE); f.More(); f.Next()) {
        const TopoDS_Face face = TopoDS::Face(f.Current());
        TopLoc_Location place;
        const Handle(Poly_Triangulation) mesh = BRep_Tool::Triangulation(face, place);
        if (mesh.IsNull()) throw std::runtime_error("a face without triangles");
        std::vector<int> number(mesh->NbNodes() + 1, -1);
        for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next()) {
            const TopoDS_Edge edge = TopoDS::Edge(e.Current()); // a seam has one line each way
            const Handle(Poly_PolygonOnTriangulation) line =
                BRep_Tool::PolygonOnTriangulation(edge, mesh, place);
            if (line.IsNull()) continue;
            const TopoDS_Edge along = TopoDS::Edge(edge.Oriented(TopAbs_FORWARD));
            const int id = edges.FindIndex(edge), last = line->NbNodes();
            for (int i = 1; i <= last; ++i) {
                const int next = int(result.points.size());
                int& point = number[line->Node(i)];
                const TopoDS_Vertex end = i == 1      ? TopExp::FirstVertex(along)
                                          : i == last ? TopExp::LastVertex(along)
                                                      : TopoDS_Vertex();
                const int known =
                    end.IsNull()
                        ? onEdge.try_emplace({id, i}, point < 0 ? next : point).first->second
                        : onVertex.try_emplace(vertices.FindIndex(end), point < 0 ? next : point)
                              .first->second;
                if (known == next)
                    result.points.push_back(
                        mesh->Node(line->Node(i)).Transformed(place.Transformation()));
                point = known;
            }
        }
        for (int i = 1; i <= mesh->NbNodes(); ++i) {
            if (number[i] >= 0) continue;
            number[i] = int(result.points.size());
            result.points.push_back(mesh->Node(i).Transformed(place.Transformation()));
        }
        for (int i = 1; i <= mesh->NbTriangles(); ++i) {
            int a, b, c;
            mesh->Triangle(i).Get(a, b, c);
            if (face.Orientation() == TopAbs_REVERSED) std::swap(b, c);
            const std::array<int, 3> t{number[a], number[b], number[c]};
            if (t[0] != t[1] && t[1] != t[2] && t[2] != t[0]) result.triangles.push_back(t);
        }
    }
    return result;
}

Surface fine(const TopoDS_Shape& shape, double h)
{
    const adelaide::TriMesh mesh = adelaide::triangulate(shape, h);
    Surface result;
    for (const auto& p : mesh.points) result.points.emplace_back(p.x, p.y, p.z);
    for (const auto& t : mesh.triangles) result.triangles.push_back({t[0], t[1], t[2]});
    return result;
}

void write(const std::string& path, const Surface& s)
{
    std::FILE* file = std::fopen(path.c_str(), "w");
    if (!file) throw std::runtime_error("cannot write " + path);
    std::fprintf(file, "OFF\n%zu %zu 0\n", s.points.size(), s.triangles.size());
    for (const gp_Pnt& p : s.points) std::fprintf(file, "%.17g %.17g %.17g\n", p.X(), p.Y(), p.Z());
    for (const auto& [a, b, c] : s.triangles) std::fprintf(file, "3 %d %d %d\n", a, b, c);
    std::fclose(file);
}

} // namespace

int main(int argc, char** argv)
{
    if (argc != 4) return std::fprintf(stderr, "cad PART.step FOLDER NAME\n"), 2;
    const std::string path = std::string(argv[2]) + "/" + argv[3];
    STEPControl_Reader reader;
    if (reader.ReadFile(argv[1]) != IFSelect_RetDone) return 1;
    reader.TransferRoots();
    const TopoDS_Shape shape = BRepClass3d::OuterShell(largest(reader.OneShape()));
    GProp_GProps area;
    BRepGProp::SurfaceProperties(shape, area);
    Bnd_Box box;
    BRepBndLib::Add(shape, box);
    const double h = std::sqrt(area.Mass() / AREA);
    write(path + ".coarse.off", coarse(shape, 1e-3 * std::sqrt(box.SquareExtent())));
    std::printf("tessellated %s %s.coarse.off %.17g\n", argv[3], path.c_str(), h);
    BRepTools::Clean(shape);
    write(path + ".off", fine(shape, h));
    std::printf("cad %s %s.off %.17g\n", argv[3], path.c_str(), h);
}
