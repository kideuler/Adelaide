// Several materials from CAD: solder joints between a board and a chip.
//   solder [h]
#include "conformity.hpp"
#include "vtk.hpp"

#include <adelaide/occt.hpp>

#include <BRepAlgoAPI_BuilderAlgo.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_List.hxx>
#include <TopExp.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>

#include <algorithm>
#include <iostream>

namespace {

enum Material { NOTHING, BOARD, COPPER, SOLDER, UNDERFILL, CHIP };

struct Layer {
    TopoDS_Face face;
    int matID;
};

TopoDS_Face rectangle(double x0, double y0, double x1, double y1)
{
    return BRepBuilderAPI_MakeFace(gp_Pln(), x0, x1, y0, y1);
}

TopoDS_Face disk(double x, double y, double r)
{
    const gp_Circ circle(gp_Ax2(gp_Pnt(x, y, 0), gp_Dir(0, 0, 1)), r);
    return BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(circle)));
}

/// Cuts the layers where they overlap, so that they share their edges. Where several cover the
/// same place, the last one hides the others.
std::vector<adelaide::MaterialFace> flatten(const std::vector<Layer>& layers)
{
    NCollection_List<TopoDS_Shape> shapes;
    for (const Layer& layer : layers) shapes.Append(layer.face);
    BRepAlgoAPI_BuilderAlgo fuse;
    fuse.SetArguments(shapes);
    fuse.Build();
    if (fuse.HasErrors()) throw std::runtime_error("Open CASCADE cannot fuse the layers");

    std::vector<adelaide::MaterialFace> faces;
    for (const Layer& layer : layers) {
        NCollection_List<TopoDS_Shape> pieces = fuse.Modified(layer.face);
        if (pieces.IsEmpty()) pieces.Append(layer.face); // nothing else touches it
        for (const TopoDS_Shape& piece : pieces) {
            const auto known = std::find_if(faces.begin(), faces.end(),
                                            [&](const auto& f) { return f.face.IsSame(piece); });
            if (known == faces.end())
                faces.push_back({TopoDS::Face(piece), layer.matID});
            else
                known->matID = layer.matID;
        }
    }
    faces.erase(std::remove_if(faces.begin(), faces.end(),
                               [](const auto& f) { return f.matID == NOTHING; }),
                faces.end());
    return faces;
}

/// How far the points on interfaces and on the boundary are from the edges that they belong to.
double distanceFromEdges(const adelaide::TriMesh& mesh,
                         const std::vector<adelaide::MaterialFace>& faces)
{
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> edges; // see Segment::edge
    for (const auto& f : faces) TopExp::MapShapes(f.face, TopAbs_EDGE, edges);
    double largest = 0;
    for (const adelaide::Segment& s : mesh.segments)
        for (const int k : {s.a, s.b}) {
            const auto& p = mesh.points[k];
            const TopoDS_Vertex vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(p.x, p.y, p.z));
            const BRepExtrema_DistShapeShape distance(vertex, edges(s.edge));
            largest = std::max(largest, distance.Value());
        }
    return largest;
}

} // namespace

int main(int argc, char** argv)
try {
    const double h = argc > 1 ? std::stod(argv[1]) : 0.05;

    std::vector<Layer> layers{{rectangle(0, 1, 6, 1.9), UNDERFILL}};
    for (const double x : {1, 3, 5}) layers.push_back({disk(x, 1.45, 0.54), SOLDER});
    layers.push_back({rectangle(0, 0.2, 6, 1), BOARD});
    layers.push_back({rectangle(0, 1.9, 6, 2.6), CHIP});
    for (const double x : {1, 3, 5})
        for (const double y : {0.88, 1.9})
            layers.push_back({rectangle(x - 0.45, y, x + 0.45, y + 0.12), COPPER});
    layers.push_back({disk(3.15, 1.55, 0.12), NOTHING}); // a bubble in the solder

    const std::vector<adelaide::MaterialFace> faces = flatten(layers);
    const adelaide::TriMesh mesh = adelaide::triangulate(faces, h);
    writeVtk("solder.vtk", mesh);
    std::cout << mesh.triangles.size() << " triangles written to solder.vtk\n";

    // The segments are the pieces of the CAD edges.
    const bool isConforming = checkConformity(mesh, {mesh.points, mesh.segments});
    std::cout << "largest distance from a CAD edge: " << distanceFromEdges(mesh, faces) << '\n';
    return isConforming ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
