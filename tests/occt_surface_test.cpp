// Curved CAD faces, shells and solids.
#include "occt_support.hpp"
#include "surface_support.hpp"

#include <BRepAlgoAPI_BuilderAlgo.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_GTransform.hxx>
#include <BRepBuilderAPI_NurbsConvert.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepLib.hxx>
#include <BRepOffsetAPI_MakePipe.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepTools.hxx>
#include <ElSLib.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Line.hxx>
#include <GeomAPI_PointsToBSpline.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <NCollection_Array2.hxx>
#include <NCollection_List.hxx>
#include <ShapeUpgrade_ShapeDivideContinuity.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Iterator.hxx>
#include <gp_Cylinder.hxx>
#include <gp_GTrsf.hxx>
#include <gp_Mat.hxx>
#include <gp_Trsf.hxx>

#include <sstream>

using namespace adelaide;

namespace {

// ---- Shapes ----

gp_Ax2 at(double x, double y, double z, const gp_Dir& up = {0, 0, 1})
{
    return gp_Ax2(gp_Pnt(x, y, z), up);
}

TopoDS_Shape box(double x, double y, double z, double a, double b, double c)
{
    return BRepPrimAPI_MakeBox(gp_Pnt(x, y, z), a, b, c).Shape();
}

TopoDS_Shape ball(double x, double y, double z, double r)
{
    return BRepPrimAPI_MakeSphere(gp_Pnt(x, y, z), r).Shape();
}

TopoDS_Shape rod(const gp_Ax2& axes, double r, double height)
{
    return BRepPrimAPI_MakeCylinder(axes, r, height).Shape();
}

/// All edges get fillets with this radius.
TopoDS_Shape rounded(const TopoDS_Shape& solid, double r)
{
    BRepFilletAPI_MakeFillet fillet(solid);
    for (TopExp_Explorer it(solid, TopAbs_EDGE); it.More(); it.Next())
        fillet.Add(r, TopoDS::Edge(it.Current()));
    return fillet.Shape();
}

TopoDS_Shape without(const TopoDS_Shape& solid, const TopoDS_Shape& tool)
{
    return BRepAlgoAPI_Cut(solid, tool).Shape();
}

/// The shapes side by side. They share nothing.
TopoDS_Shape together(const std::vector<TopoDS_Shape>& shapes)
{
    TopoDS_Compound all;
    BRep_Builder builder;
    builder.MakeCompound(all);
    for (const TopoDS_Shape& s : shapes) builder.Add(all, s);
    return all;
}

/// The shapes divide each other and share all faces and edges in which they touch.
TopoDS_Shape fused(const std::vector<TopoDS_Shape>& shapes)
{
    NCollection_List<TopoDS_Shape> all;
    for (const TopoDS_Shape& s : shapes) all.Append(s);
    BRepAlgoAPI_BuilderAlgo fuse;
    fuse.SetArguments(all);
    fuse.Build();
    return fuse.Shape();
}

/// The first face of a shape that is not plane.
TopoDS_Face curvedFace(const TopoDS_Shape& shape)
{
    for (const MaterialFace& f : facesOf(shape))
        if (BRepAdaptor_Surface(f.face).GetType() != GeomAbs_Plane) return f.face;
    return {};
}

/// A B-spline surface over a square, with this many poles in each direction. If it is `uneven`, the
/// first ones are much closer to each other than the last ones, but not their parameters.
Handle(Geom_BSplineSurface) wavySurface(int n, double size, double height, double uneven = 1)
{
    NCollection_Array2<gp_Pnt> poles(1, n, 1, n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            const double x = size * std::pow(i / (n - 1.0), uneven),
                         y = size * std::pow(j / (n - 1.0), uneven);
            poles(i + 1, j + 1) = gp_Pnt(x, y, height * std::sin(3 * x) * std::cos(2 * y));
        }
    NCollection_Array1<double> knots(1, n - 2);
    NCollection_Array1<int> multiplicities(1, n - 2);
    multiplicities.Init(1);
    multiplicities(1) = multiplicities(n - 2) = 4;
    for (int i = 1; i <= n - 2; ++i) knots(i) = i;
    return new Geom_BSplineSurface(poles, knots, knots, multiplicities, multiplicities, 3, 3);
}

/// A smooth curve through these points as an edge.
TopoDS_Edge smoothEdge(const std::vector<gp_Pnt>& points)
{
    NCollection_Array1<gp_Pnt> all(1, int(points.size()));
    for (std::size_t k = 0; k < points.size(); ++k) all(int(k) + 1) = points[k];
    return BRepBuilderAPI_MakeEdge(GeomAPI_PointsToBSpline(all).Curve());
}

/// A pipe of radius r around a smooth curve.
TopoDS_Shape pipeAlong(const std::vector<gp_Pnt>& points, double r)
{
    const TopoDS_Edge path = smoothEdge(points);
    double first, last;
    gp_Pnt start;
    gp_Vec way;
    BRep_Tool::Curve(path, first, last)->D1(first, start, way);
    const TopoDS_Edge ring = BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(start, way), r));
    const TopoDS_Face section = BRepBuilderAPI_MakeFace(wireOf({ring}));
    return BRepOffsetAPI_MakePipe(wireOf({path}), section).Shape();
}

/// From a square to a circle.
TopoDS_Shape loft()
{
    BRepOffsetAPI_ThruSections sections(true);
    sections.AddWire(polygon({{1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}}));
    for (const double z : {1, 2}) {
        const TopoDS_Edge ring = BRepBuilderAPI_MakeEdge(gp_Circ(at(0, 0, z), 0.5 + 0.1 * z));
        sections.AddWire(wireOf({ring}));
    }
    return sections.Shape();
}

TopoDS_Shape stretched(const TopoDS_Shape& shape, double x, double y, double z)
{
    gp_GTrsf scale;
    scale.SetVectorialPart(gp_Mat(x, 0, 0, 0, y, 0, 0, 0, z));
    return BRepBuilderAPI_GTransform(shape, scale).Shape();
}

/// A disk that touches an axis and was turned around it, but not all the way.
TopoDS_Shape hornTorus()
{
    const gp_Ax2 axes(gp_Pnt(1, 0, 0), gp_Dir(0, 1, 0), gp_Dir(-1, 0, 0));
    const TopoDS_Edge ring = BRepBuilderAPI_MakeEdge(gp_Circ(axes, 1));
    const TopoDS_Face section = BRepBuilderAPI_MakeFace(wireOf({ring}));
    return BRepPrimAPI_MakeRevol(section, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), PI).Shape();
}

/// A band around the z axis, whose ends meet after so many half turns. They do not share an edge.
TopoDS_Face band(int halfTurns)
{
    const int n = 40;
    NCollection_Array2<gp_Pnt> poles(1, n + 1, 1, 2);
    for (int i = 0; i <= n; ++i)
        for (int j = 0; j < 2; ++j) {
            const double angle = 2 * PI * i / n, turn = halfTurns * angle / 2,
                         away = 0.6 * (j - 0.5), r = 1 + away * std::sin(turn);
            poles(i + 1, j + 1) =
                gp_Pnt(r * std::cos(angle), r * std::sin(angle), away * std::cos(turn));
        }
    NCollection_Array1<double> along(1, n - 1), across(1, 2);
    NCollection_Array1<int> alongCount(1, n - 1), acrossCount(1, 2);
    alongCount.Init(1);
    alongCount(1) = alongCount(n - 1) = 4;
    acrossCount.Init(2);
    for (int i = 1; i < n; ++i) along(i) = i;
    across(1) = 0;
    across(2) = 1;
    const Handle(Geom_Surface) surface =
        new Geom_BSplineSurface(poles, along, across, alongCount, acrossCount, 3, 1);
    return BRepBuilderAPI_MakeFace(surface, 1e-7);
}

/// The faces with one common edge where theirs meet.
TopoDS_Shape sewn(const std::vector<TopoDS_Face>& faces)
{
    BRepBuilderAPI_Sewing sewing(1e-6);
    for (const TopoDS_Face& f : faces) sewing.Add(f);
    sewing.Perform();
    return sewing.SewedShape();
}

/// Copies of all faces of a shape, which share nothing.
std::vector<TopoDS_Face> piecesOf(const TopoDS_Shape& shape)
{
    std::vector<TopoDS_Face> pieces;
    for (const MaterialFace& f : facesOf(shape))
        pieces.push_back(TopoDS::Face(BRepBuilderAPI_Copy(f.face).Shape()));
    return pieces;
}

/// A face of any surface between polygons in its (u, v) plane, which are not checked.
TopoDS_Face faceOn(const Handle(Geom_Surface) & surface,
                   const std::vector<std::vector<gp_Pnt2d>>& loops, bool hasCurves = true)
{
    TopoDS_Face face;
    BRep_Builder builder;
    builder.MakeFace(face, surface, 1e-7);
    for (const std::vector<gp_Pnt2d>& loop : loops) {
        const int n = int(loop.size());
        std::vector<TopoDS_Vertex> vertices(n);
        for (int k = 0; k < n; ++k)
            builder.MakeVertex(vertices[k], surface->Value(loop[k].X(), loop[k].Y()), 1e-6);
        TopoDS_Wire wire;
        builder.MakeWire(wire);
        for (int k = 0; k < n; ++k) {
            const gp_Vec2d way(loop[k], loop[(k + 1) % n]);
            TopoDS_Edge edge;
            builder.MakeEdge(edge);
            builder.UpdateEdge(edge, new Geom2d_Line(loop[k], gp_Dir2d(way)), face, 1e-6);
            builder.Range(edge, face, 0, way.Magnitude());
            builder.Add(edge, vertices[k].Oriented(TopAbs_FORWARD));
            builder.Add(edge, vertices[(k + 1) % n].Oriented(TopAbs_REVERSED));
            builder.Add(wire, edge);
        }
        builder.Add(face, wire);
    }
    if (hasCurves) BRepLib::BuildCurves3d(face);
    return face;
}

/// A parabola from a to b in the (u, v) plane. It is not evenly fast if `middle` is not between
/// them.
Handle(Geom2d_Curve) bentLine(const gp_Pnt2d& a, const gp_Pnt2d& middle, const gp_Pnt2d& b,
                              double first, double last)
{
    NCollection_Array1<gp_Pnt2d> poles(1, 3);
    NCollection_Array1<double> knots(1, 2);
    NCollection_Array1<int> multiplicities(1, 2);
    poles(1) = a;
    poles(2) = middle;
    poles(3) = b;
    knots(1) = first;
    knots(2) = last;
    multiplicities.Init(3);
    return new Geom2d_BSplineCurve(poles, knots, multiplicities, 2);
}

const Handle(Geom_Surface) PIPE = new Geom_CylindricalSurface(gp_Ax3(gp_Ax2()), 1);
const std::vector<gp_Pnt2d> PIECE{{0, 0}, {2, 0}, {2, 1}, {0, 1}};

// ---- Checks ----

/// How far p is from the surface of a face, if that has a simple shape. Else 0.
double distanceTo(const TopoDS_Face& face, Point3 point)
{
    const BRepAdaptor_Surface surface(face, false);
    const gp_Pnt p(point.x, point.y, point.z);
    double u = 0, v = 0;
    switch (surface.GetType()) {
    case GeomAbs_Plane: ElSLib::Parameters(surface.Plane(), p, u, v); break;
    case GeomAbs_Cylinder: ElSLib::Parameters(surface.Cylinder(), p, u, v); break;
    case GeomAbs_Cone: ElSLib::Parameters(surface.Cone(), p, u, v); break;
    case GeomAbs_Sphere: ElSLib::Parameters(surface.Sphere(), p, u, v); break;
    case GeomAbs_Torus: ElSLib::Parameters(surface.Torus(), p, u, v); break;
    default: return 0;
    }
    return surface.Value(u, v).Distance(p);
}

/// Meshes all faces and checks everything that must hold for any shape. The areas, the volume and
/// the lengths may be wrong by this share, because the triangles are plane.
TriMesh checkShape(const TopoDS_Shape& shape, const SizeField& h, int euler, bool isClosed,
                   double error)
{
    SCOPED_TRACE("checkShape");
    const std::vector<MaterialFace> faces = facesOf(shape);
    const TriMesh mesh = triangulate(shape, h);
    checkSurface(mesh, euler, isClosed);

    const std::map<int, double> found = areas(mesh);
    EXPECT_EQ(found.size(), faces.size());
    for (const MaterialFace& f : faces) {
        const auto area = found.find(f.matID);
        if (area != found.end()) {
            EXPECT_NEAR(area->second / areaOf(f.face), 1, error) << "face " << f.matID;
        }
    }
    if (isClosed) {
        EXPECT_NEAR(volumeOf(mesh) / volumeOf(shape), 1, 2 * error);
    }

    double farthest = 0;
    for (std::size_t k = 0; k < mesh.triangles.size(); ++k)
        for (const int v : mesh.triangles[k])
            farthest =
                std::max(farthest, distanceTo(faces.at(mesh.matID[k] - 1).face, mesh.points[v]));
    EXPECT_LE(farthest, 1.1 * BRep_Tool::MaxTolerance(shape, TopAbs_EDGE));

    // The mesh follows every edge from one end to the other.
    ShapeMap edges;
    for (const MaterialFace& f : faces) TopExp::MapShapes(f.face, TopAbs_EDGE, edges);
    std::vector<double> lengths(edges.Extent() + 1, 0);
    std::set<std::pair<int, int>> seen;
    for (const Segment& s : mesh.segments)
        if (seen.insert(std::minmax(s.a, s.b)).second)
            lengths.at(s.edge) += length(mesh.points[s.a], mesh.points[s.b]);
    for (int i = 1; i <= edges.Extent(); ++i) {
        if (BRep_Tool::Degenerated(TopoDS::Edge(edges(i)))) {
            EXPECT_EQ(lengths[i], 0);
            continue;
        }
        GProp_GProps properties;
        BRepGProp::LinearProperties(edges(i), properties);
        EXPECT_NEAR(lengths[i] / properties.Mass(), 1, error) << "edge " << i;
    }
    return mesh;
}

/// The code and a part of the text of the error that this gives.
void expectShapeError(const TopoDS_Shape& shape, ErrorCode code, const std::string& text)
{
    for (const SizeField& h : {SizeField(0.2), SizeField([](Point3) { return 0.2; })})
        expectError(code, text, [&] { triangulate(shape, h); });
}

// ---- Solids ----

TEST(Solids, OfAllKinds)
{
    struct Solid {
        std::string name;
        TopoDS_Shape shape;
        int euler;
        double size; ///< the radius of its sharpest bends
        double minAngle = 12;
    };
    const double all = 2 * PI;
    const std::vector<Solid> solids{
        {"box", box(0, 0, 0, 1, 2, 3), 2, 1},
        {"ball", ball(1, 2, 3, 1), 2, 1},
        {"zone of a ball", BRepPrimAPI_MakeSphere(at(0, 0, 0), 1, -0.5, 0.9), 2, 0.6},
        {"wedge of a ball", BRepPrimAPI_MakeSphere(at(0, 0, 0), 1, -PI / 2, PI / 2, 1), 2, 1},
        {"rod", rod(at(0, 0, 0), 1, 2), 2, 1},
        {"part of a rod", BRepPrimAPI_MakeCylinder(at(0, 0, 0), 1, 2, 4), 2, 1},
        {"cone", BRepPrimAPI_MakeCone(1, 0, 2), 2, 1},
        {"half of a cone", BRepPrimAPI_MakeCone(at(0, 0, 0), 1, 0, 2, PI), 2, 1},
        {"frustum", BRepPrimAPI_MakeCone(1, 0.4, 2), 2, 0.4},
        {"torus", BRepPrimAPI_MakeTorus(1, 0.4), 0, 0.4},
        {"part of a torus", BRepPrimAPI_MakeTorus(at(0, 0, 0), 1, 0.4, 3), 2, 0.4},
        {"box with round edges", rounded(box(0, 0, 0, 1, 2, 3), 0.25), 2, 0.25},
        {"box with a hole", without(box(-1, -1, 0, 2, 2, 1), rod(at(0, 0, -1), 0.5, 3)), 0, 0.5},
        {"box without a corner", without(box(0, 0, 0, 2, 2, 2), ball(2, 2, 2, 1)), 2, 1},
        {"cross", BRepAlgoAPI_Fuse(rod(at(0, 0, -2), 1, 4), rod(at(-2, 0, 0, {1, 0, 0}), 0.7, 4)),
         2, 0.7},
        {"two rods in one place",
         BRepAlgoAPI_Common(rod(at(0, 0, -2), 1, 4), rod(at(-2, 0, 0, {1, 0, 0}), 1, 4)), 2, 1},
        {"ball with a hole", without(ball(0, 0, 0, 1), rod(at(0.3, 0.1, -2), 0.4, 4)), 0, 0.4},
        {"ball with a hole at the poles", without(ball(0, 0, 0, 1), rod(at(0, 0, -2), 0.4, 4)), 0,
         0.4},
        {"ball without an octant", without(ball(0, 0, 0, 1), box(0, 0, 0, 2, 2, 2)), 2, 1},
        {"rod with a hole across the seam",
         without(rod(at(0, 0, 0), 1, 2), rod(at(0, 0, 1, {1, 0, 0}), 0.4, 4)), 2, 0.4},
        {"spline that was turned",
         BRepPrimAPI_MakeRevol(smoothEdge({{0.6, 0, 0}, {1, 0, 0.6}, {0.7, 0, 1.2}, {1.1, 0, 2}}),
                               gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), all),
         0, 0.5},
        {"wavy block",
         BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(wavySurface(7, 3, 0.2), 1e-7).Shape(),
                               gp_Vec(0, 0, 1)),
         2, 0.6},
        {"pipe", pipeAlong({{0, 0, 0}, {1, 0.5, 1}, {2, 0.2, 1.7}, {4, 0, 2.2}}, 0.3), 2, 0.3},
        {"rounded square to circle", loft(), 2, 0.5},
        {"ellipsoid", stretched(ball(0, 0, 0, 1), 1, 0.7, 1.4), 2, 0.35},
        {"hollow box",
         without(rounded(box(0, 0, 0, 1, 2, 3), 0.3),
                 rounded(box(0.1, 0.1, 0.1, 0.8, 1.8, 2.8), 0.2)),
         4, 0.2},
        {"half of a horn torus", hornTorus(), 2, 1, 0.5}, // its ends touch in a cusp
        {"ball as a spline", BRepBuilderAPI_NurbsConvert(ball(0, 0, 0, 1)), 2, 1},
        {"cone as a spline", BRepBuilderAPI_NurbsConvert(BRepPrimAPI_MakeCone(1, 0, 2)), 2, 1},
    };
    for (const Solid& solid : solids)
        for (const double h : {0.4, 0.2, 0.1}) {
            SCOPED_TRACE(solid.name + ", h " + std::to_string(h));
            const bool isClosed = solid.name != "spline that was turned";
            const double share = h / solid.size;
            const TriMesh mesh = checkShape(solid.shape, h, solid.euler, isClosed,
                                            0.22 * std::min(share * share, 0.6) + 1e-3);
            EXPECT_NEAR(edgeLengths(mesh).mean, 1, 0.15);
            EXPECT_GT(measure(mesh).minAngle, solid.minAngle);
        }
}

TEST(Solids, ThatWereMoved)
{
    gp_Trsf turn, shift, mirror;
    turn.SetRotation(gp_Ax1(gp_Pnt(1, 2, 3), gp_Dir(1, 1, 0.3)), 1.1);
    shift.SetTranslation(gp_Vec(10, -20, 5));
    mirror.SetMirror(gp_Ax2(gp_Pnt(1, 2, 3), gp_Dir(1, 1, 0.3)));
    const TopoDS_Shape solid = rounded(box(0, 0, 0, 1, 2, 3), 0.3);
    const TriMesh mesh = checkShape(solid, 0.2, 2, true, 0.1);
    // A location changes the place, not the mesh.
    const TriMesh moved = checkShape(solid.Moved(TopLoc_Location(shift * turn)), 0.2, 2, true, 0.1);
    EXPECT_NEAR(double(moved.triangles.size()) / double(mesh.triangles.size()), 1, 0.03);
    // The faces of a mirrored solid still face the outside, those of a reversed one do not.
    const TriMesh mirrored =
        checkShape(BRepBuilderAPI_Transform(solid, mirror).Shape(), 0.2, 2, true, 0.1);
    EXPECT_GT(volumeOf(mirrored), 0);
    const TriMesh reversed = triangulate(solid.Reversed(), 0.2);
    checkSurface(reversed, 2, true);
    EXPECT_NEAR(volumeOf(reversed), -volumeOf(mesh), 0.05);
}

TEST(Solids, OfAnySize)
{
    for (const double size : {1e-4, 1e-2, 1.0, 1e4, 1e7}) {
        SCOPED_TRACE(size);
        const TopoDS_Shape solid = BRepAlgoAPI_Cut(
            rod(at(0, 0, 0), size, 2 * size), rod(at(0, 0, size, {1, 0, 0}), 0.4 * size, 4 * size));
        checkShape(solid, 0.2 * size, 2, true, 0.07);
    }
    for (const double away : {1e3, 1e6, 1e9}) {
        SCOPED_TRACE(away);
        const TriMesh mesh = triangulate(rod(at(away, -2 * away, away), 1, 2), 0.2);
        checkSurface(mesh, 2, true);
        EXPECT_NEAR(areaOf(mesh), 6 * PI, 0.1);
        EXPECT_GT(measure(mesh).minAngle, 25);
    }
}

TEST(Solids, SmallerThanTheTriangles)
{
    // They keep their shape: the surface turns by about 45 degrees from one end of an edge to the
    // other.
    const std::vector<std::pair<TopoDS_Shape, int>> solids{
        {BRepPrimAPI_MakeCone(1, 0, 2), 2},   {BRepPrimAPI_MakeCone(0.5, 0, 2), 2},
        {BRepPrimAPI_MakeCone(1, 0, 0.5), 2}, {BRepPrimAPI_MakeCone(1, 0.5, 2), 2},
        {rod(at(0, 0, 0), 1, 2), 2},          {ball(0, 0, 0, 1), 2},
        {BRepPrimAPI_MakeTorus(1, 0.4), 0},   {rounded(box(0, 0, 0, 1, 2, 3), 0.4), 2}};
    for (std::size_t k = 0; k < solids.size(); ++k)
        for (const double h : {1., 2., 5., 1e3, 1e9}) {
            SCOPED_TRACE(std::to_string(k) + ", h " + std::to_string(h));
            const TriMesh mesh = checkShape(solids[k].first, h, solids[k].second, true, 0.18);
            EXPECT_LT(mesh.triangles.size(), 2000u);
        }
}

TEST(Solids, WithDetailsThatAreMuchSmallerThanTheTriangles)
{
    // The bends of tiny fillets are sharp for this mesh, holes keep their shape.
    checkShape(rounded(box(0, 0, 0, 1, 2, 3), 0.005), 0.4, 2, true, 0.25);
    checkShape(without(rod(at(0, 0, 0), 1, 2), rod(at(0, 0, 1, {1, 0.2, 0}), 0.02, 4)), 0.4, 2,
               true, 0.13);
    for (const double wall : {1e-1, 1e-2, 1e-4}) {
        SCOPED_TRACE(wall);
        const TopoDS_Shape tube = without(rod(at(0, 0, 0), 1, 2), rod(at(0, 0, -1), 1 - wall, 4));
        const TriMesh mesh = triangulate(tube, 0.3);
        checkSurface(mesh, 0, true);
        EXPECT_GT(volumeOf(mesh), 0);
        EXPECT_NEAR(areaOf(mesh) / areaOf(tube), 1, 0.02);
    }
}

TEST(Solids, DivideEachOther)
{
    const TopoDS_Shape block = box(0, 0, 0, 1, 1, 1);
    const std::vector<std::pair<TopoDS_Shape, int>> cases{
        {fused({block, box(1, 0, 0, 1, 1, 1)}), 2},
        {fused({block, box(1, 0.2, 0.3, 1, 0.5, 0.4)}), 2},
        {fused({block, ball(1, 0.5, 0.5, 0.3)}), 3},
        {fused({block, ball(0.5, 0.5, 0.5, 0.3)}), 2},
        {fused(
             {block, rod(at(0.5, 0.5, -0.5), 0.3, 2), rod(at(0.5, -0.5, 0.5, {0, 1, 0}), 0.2, 2)}),
         9},
    };
    for (std::size_t k = 0; k < cases.size(); ++k) {
        SCOPED_TRACE(k);
        const TopoDS_Shape& shape = cases[k].first;
        const TriMesh mesh = triangulate(shape, 0.1);
        checkSurface(mesh, ANY, true);
        checkSolids(mesh, shape, 0.004); // about h^2 / 8R
        int solids = 0;
        for (TopExp_Explorer it(shape, TopAbs_SOLID); it.More(); it.Next()) ++solids;
        EXPECT_EQ(solids, cases[k].second);
    }
}

TEST(Solids, WithCrescents)
{
    // One circle touches the other one from inside. Near that point a chord of the outer one cuts
    // through the inner one, unless it is much shorter than the chords of that.
    for (const double r : {0.5, 0.8, 0.9, 0.98})
        for (const double h : {0.3, 0.1}) {
            SCOPED_TRACE("r " + std::to_string(r) + ", h " + std::to_string(h));
            const TopoDS_Shape solid =
                without(rod(at(0, 0, 0), 1, 0.5), rod(at(1 - r, 0, 0), r, 0.5));
            const TriMesh mesh = triangulate(solid, h);
            checkSurface(mesh, ANY, true);
            for (const MaterialFace& f : facesOf(solid)) {
                EXPECT_NEAR(areas(mesh)[f.matID], areaOf(f.face), 0.3 * h * h);
            }
        }
}

TEST(Solids, ThatTouchInTheMiddleOfAFace)
{
    // Open CASCADE knows these points, but does not always tell where on the faces they are.
    const TopoDS_Shape shape = fused({box(-1, -1, -1, 2, 2, 2), ball(0, 0, 0, 1)});
    for (const double h : {0.5, 0.2}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = triangulate(shape, h);
        checkSurface(mesh, ANY, true);
        checkSolids(mesh, shape, 0.2 * h * h);
        for (const Point3 p : {Point3{1, 0, 0}, Point3{0, 1, 0}, Point3{0, 0, 1}, Point3{-1, 0, 0},
                               Point3{0, -1, 0}, Point3{0, 0, -1}}) {
            std::set<int> faces;
            for (std::size_t k = 0; k < mesh.triangles.size(); ++k)
                for (const int v : mesh.triangles[k])
                    if (length(mesh.points[v], p) < 1e-6) faces.insert(mesh.matID[k]);
            EXPECT_EQ(faces.size(), 2u) << p.x << ", " << p.y << ", " << p.z;
        }
    }
}

TEST(Solids, WithAHundredHoles)
{
    NCollection_List<TopoDS_Shape> plate, holes;
    plate.Append(box(0, 0, 0, 5, 5, 0.5));
    for (int i = 0; i < 100; ++i)
        holes.Append(rod(at(0.25 + 0.5 * (i % 10), 0.25 + 0.5 * (i / 10), -1), 0.1, 3));
    BRepAlgoAPI_Cut cut;
    cut.SetArguments(plate);
    cut.SetTools(holes);
    cut.Build();
    TriMesh mesh;
    EXPECT_LT(secondsOf([&] { mesh = triangulate(cut.Shape(), 0.1); }), PATIENCE);
    checkSurface(mesh, 2 - 2 * 100, true);
    EXPECT_EQ(areas(mesh).size(), 106u);
}

TEST(Solids, MaterialsOfTheirFaces)
{
    // facesOf gives every face its number; any other one can be put in its place.
    const TopoDS_Shape solid = rod(at(0, 0, 0), 1, 2);
    std::vector<MaterialFace> faces = facesOf(solid);
    ASSERT_EQ(faces.size(), 3u);
    for (int k = 0; k < 3; ++k) EXPECT_EQ(faces[k].matID, k + 1);
    for (MaterialFace& f : faces)
        f.matID = BRepAdaptor_Surface(f.face).GetType() == GeomAbs_Plane ? 7 : 3;
    const std::map<int, double> found = areas(triangulate(faces, 0.1));
    ASSERT_EQ(found.size(), 2u);
    EXPECT_NEAR(found.at(7), 2 * PI, 0.03);
    EXPECT_NEAR(found.at(3), 4 * PI, 0.03);
}

TEST(Solids, SizeAsAFunction)
{
    const TopoDS_Shape solid = without(box(-1, -1, 0, 2, 2, 1), rod(at(0, 0, -1), 0.5, 3));
    const Point3 fine{0.5, 0, 1};
    const SizeField h = [&](Point3 p) { return 0.02 + 0.2 * norm(p - fine); };
    const TriMesh mesh = checkShape(solid, h, 0, true, 0.05);
    const EdgeLengths lengths = edgeLengths(mesh);
    EXPECT_NEAR(lengths.mean, 1, 0.1);
    EXPECT_LT(lengths.deviation, 0.2);
    EXPECT_GT(measure(mesh).minAngle, 25);
    int near = 0;
    for (const Point3 p : mesh.points) near += norm(p - fine) < 0.1;
    EXPECT_GT(near, 30);
}

TEST(Solids, RefinedStepByStep)
{
    // A simulation finds out where its mesh is too coarse, and asks for a smaller size there.
    const TopoDS_Shape solid = rounded(box(0, 0, 0, 1, 2, 3), 0.3);
    const auto front = [](Point3 p) { return std::abs(p.z - 1.5 + 0.5 * p.x); };
    TriMesh mesh = triangulate(solid, 0.4);
    for (int round = 0; round < 3; ++round) {
        std::vector<double> size = mesh.h;
        for (std::size_t k = 0; k < size.size(); ++k)
            if (front(mesh.points[k]) < size[k]) size[k] = std::max(size[k] / 2, 0.05);
        mesh = triangulate(solid, interpolate(mesh, size));
        checkSurface(mesh, 2, true);
        EXPECT_NEAR(edgeLengths(mesh).mean, 1, 0.1);
    }
    EXPECT_GT(measure(mesh).minAngle, 25);
    for (std::size_t k = 0; k < mesh.points.size(); ++k)
        if (front(mesh.points[k]) < 0.02) {
            EXPECT_LT(mesh.h[k], 0.11);
        }
}

// ---- Ways to the same shape ----

TEST(ShapesFromElsewhere, FacesThatWereSewn)
{
    for (const TopoDS_Shape& solid :
         {box(0, 0, 0, 1, 1, 1), rod(at(0, 0, 0), 1, 2), rounded(box(0, 0, 0, 1, 2, 3), 0.3)}) {
        const std::vector<TopoDS_Face> pieces = piecesOf(solid);
        expectShapeError(together({pieces.begin(), pieces.end()}), ErrorCode::Crossing,
                         "BRepBuilderAPI_Sewing");
        checkShape(sewn(pieces), 0.2, 2, true, 0.1);
    }
}

TEST(ShapesFromElsewhere, WrittenAndRead)
{
    const TopoDS_Shape solid = without(ball(0, 0, 0, 1), rod(at(0.3, 0.1, -2), 0.4, 4));
    std::stringstream file;
    BRepTools::Write(solid, file);
    TopoDS_Shape copy;
    BRepTools::Read(copy, file, BRep_Builder());
    const TriMesh a = checkShape(solid, 0.2, 0, true, 0.07),
                  b = checkShape(copy, 0.2, 0, true, 0.07);
    EXPECT_NEAR(double(a.triangles.size()) / double(b.triangles.size()), 1, 0.02);
}

// ---- Faces ----

TEST(CurvedFaces, AnyParameters)
{
    // The largest one has parts where a step in u or v is 170 times as long as elsewhere.
    for (const double uneven : {1.0, 2.0, 3.0})
        for (const double h : {0.3, 0.1}) {
            SCOPED_TRACE(uneven);
            const TopoDS_Face face = BRepBuilderAPI_MakeFace(wavySurface(9, 3, 0.3, uneven), 1e-7);
            const TriMesh mesh = checkShape(face, h, 1, false, 0.05);
            EXPECT_NEAR(edgeLengths(mesh).mean, 1, 0.1);
            EXPECT_LT(edgeLengths(mesh).deviation, 0.2);
            EXPECT_GT(measure(mesh).minAngle, 25);
        }
    checkShape(
        BRepBuilderAPI_MakeFace(new Geom_OffsetSurface(wavySurface(7, 3, 0.2), 0.1), 1e-7).Face(),
        0.2, 1, false, 0.05);
}

TEST(CurvedFaces, FollowTheirOrientation)
{
    const TopoDS_Face face = faceOn(PIPE, {PIECE});
    for (const TopAbs_Orientation way : {TopAbs_FORWARD, TopAbs_REVERSED, TopAbs_INTERNAL}) {
        const TriMesh mesh = triangulate(TopoDS::Face(face.Oriented(way)), 0.2);
        checkSurface(mesh, 1, false);
        for (const std::array<int, 3>& t : mesh.triangles) {
            const Point3 p = mesh.points[t[0]], n = normalOf(mesh, t);
            EXPECT_EQ(p.x * n.x + p.y * n.y > 0, way != TopAbs_REVERSED);
        }
    }
}

TEST(CurvedFaces, HolesAndLinesAndPointsInside)
{
    const std::vector<gp_Pnt2d> hole{{0.5, 0.3}, {0.5, 0.7}, {1.5, 0.7}, {1.5, 0.3}};
    const TriMesh withHole = triangulate(faceOn(PIPE, {PIECE, hole}), 0.1);
    checkSurface(withHole, 0, false);
    EXPECT_NEAR(areaOf(withHole), 1.6, 0.01);

    TopoDS_Face face = faceOn(PIPE, {PIECE});
    TopExp_Explorer lines(faceOn(PIPE, {{{0.5, 0.5}, {1.5, 0.6}, {1, 0.8}}}), TopAbs_EDGE);
    const TopoDS_Edge inner = TopoDS::Edge(lines.Current().Oriented(TopAbs_INTERNAL));
    const gp_Pnt point = PIPE->Value(1.1, 0.35);
    TopoDS_Vertex vertex;
    BRep_Builder builder;
    builder.MakeVertex(vertex, point, 1e-7);
    face.Free(true);
    builder.Add(face, rawWire({inner}));
    builder.Add(face, vertex.Oriented(TopAbs_INTERNAL));
    builder.UpdateVertex(TopoDS::Vertex(vertex.Oriented(TopAbs_INTERNAL)), 1.1, 0.35, face, 1e-7);
    const TriMesh mesh = triangulate(face, 0.1);
    checkSurface(mesh, 1, false);
    ShapeMap edges;
    TopExp::MapShapes(face, TopAbs_EDGE, edges);
    double along = 0;
    for (const Segment& s : mesh.segments)
        if (s.edge == edges.FindIndex(inner)) {
            EXPECT_EQ(s.side, 0);
            along += length(mesh.points[s.a], mesh.points[s.b]);
        }
    EXPECT_NEAR(along, std::hypot(1, 0.1), 0.001);
    double nearest = 1;
    for (const Point3 p : mesh.points)
        nearest = std::min(nearest, length(p, {point.X(), point.Y(), point.Z()}));
    EXPECT_EQ(nearest, 0);
}

TEST(CurvedFaces, WithoutAnEdgeAtAPole)
{
    // An edge that is a single point in space can be missing.
    struct Case {
        TopoDS_Shape solid;
        int euler;
        bool isClosed;
    };
    for (const Case& c : {Case{ball(0, 0, 0, 1), 2, true},
                          {BRepPrimAPI_MakeCone(1, 0, 2), 1, false},
                          {BRepPrimAPI_MakeSphere(at(0, 0, 0), 1, 0, PI / 2, PI / 2), 1, false}}) {
        const TopoDS_Face whole = curvedFace(c.solid);
        std::vector<TopoDS_Shape> edges;
        for (TopExp_Explorer it(whole.Oriented(TopAbs_FORWARD), TopAbs_EDGE); it.More(); it.Next())
            if (!BRep_Tool::Degenerated(TopoDS::Edge(it.Current()))) edges.push_back(it.Current());
        TopoDS_Face face;
        BRep_Builder builder;
        builder.MakeFace(face, BRep_Tool::Surface(whole), 1e-7);
        builder.Add(face, rawWire(edges));
        const TriMesh a = triangulate(whole, 0.2), b = triangulate(face, 0.2);
        checkSurface(a, c.euler, c.isClosed);
        checkSurface(b, c.euler, c.isClosed);
        EXPECT_NEAR(areaOf(a), areaOf(b), 0.01);
    }
}

TEST(CurvedFaces, BandsWithOneFace)
{
    for (const int halfTurns : {0, 1, 2, 3}) {
        SCOPED_TRACE(halfTurns);
        const TopoDS_Face face = band(halfTurns);
        if (halfTurns % 2 == 0) { // Open CASCADE finds the common edge itself
            checkSurface(triangulate(face, 0.2), 0, false);
            continue;
        }
        expectShapeError(face, ErrorCode::Crossing, "BRepBuilderAPI_Sewing");
        // A Moebius strip has only one side, so it has places where its triangles face different
        // ones. Its boundary is one loop.
        const TriMesh mesh = triangulate(sewn({face}), 0.2);
        std::map<std::pair<int, int>, int> sides;
        for (const std::array<int, 3>& t : mesh.triangles)
            for (int i = 0; i < 3; ++i) ++sides[std::minmax(t[i], t[(i + 1) % 3])];
        EXPECT_EQ(mesh.points.size() + mesh.triangles.size(), sides.size());
        std::map<int, std::vector<int>> next;
        for (const auto& [side, count] : sides) {
            EXPECT_LE(count, 2);
            if (count == 2) continue;
            next[side.first].push_back(side.second);
            next[side.second].push_back(side.first);
        }
        int before = -1, now = next.begin()->first;
        std::size_t steps = 0;
        do {
            ASSERT_EQ(next[now].size(), 2u);
            const int after = next[now][next[now][0] == before];
            before = now;
            now = after;
            ++steps;
        } while (now != next.begin()->first);
        EXPECT_EQ(steps, next.size());
    }
}

TEST(CurvedFaces, SpiralsThatWindMoreThanOnce)
{
    for (const double height : {0.5, 1.0}) { // the second one covers itself
        const TriMesh mesh = triangulate(
            faceOn(
                PIPE,
                {{{0, 0}, {12, 4 * height - 1.5}, {12, 4 * height - 1.5 + height}, {0, height}}}),
            0.2);
        checkSurface(mesh, 1, false);
        EXPECT_NEAR(areaOf(mesh), 12 * height, 0.05);
    }
}

TEST(CurvedFaces, DentsInStepWithThePlacesThatAreLookedAt)
{
    // The border of this unit square is flat, and so is the surface between its 8 x 8 dents. If the
    // places were evenly spaced, all of them could be there, and it would look like a plane.
    constexpr int STEPS = 16, POLES = 2 * STEPS + 2;
    const auto placeOf = [](int pole) { // two at each knot, so the surface is smooth
        return std::clamp((pole / 2 + (pole % 2 ? 1 : -1) / 3.0) / STEPS, 0.0, 1.0);
    };
    NCollection_Array2<gp_Pnt> poles(1, POLES, 1, POLES);
    for (int i = 0; i < POLES; ++i)
        for (int j = 0; j < POLES; ++j)
            poles(i + 1, j + 1) =
                gp_Pnt(placeOf(i), placeOf(j), i / 2 % 2 == 1 && j / 2 % 2 == 1 ? -0.03 : 0);
    NCollection_Array1<double> knots(1, STEPS + 1);
    NCollection_Array1<int> multiplicities(1, STEPS + 1);
    multiplicities.Init(2);
    multiplicities(1) = multiplicities(STEPS + 1) = 4;
    for (int k = 0; k <= STEPS; ++k) knots(k + 1) = k;
    const TopoDS_Face face = BRepBuilderAPI_MakeFace(
        new Geom_BSplineSurface(poles, knots, knots, multiplicities, multiplicities, 3, 3), 1e-7);
    const TriMesh mesh = triangulate(face, 0.05);
    checkSurface(mesh, 1, false);
    std::set<std::pair<int, int>> dents;
    for (const Point3 p : mesh.points)
        if (p.z < -0.025) dents.insert({int(8 * p.x), int(8 * p.y)});
    EXPECT_EQ(dents.size(), 64);
}

TEST(CurvedFaces, CreaseInside)
{
    // The surface has a sharp edge at u = 1, but the face does not say so.
    NCollection_Array2<gp_Pnt> poles(1, 3, 1, 2);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 2; ++j) poles(i + 1, j + 1) = gp_Pnt(i, j, i == 1);
    NCollection_Array1<double> along(1, 3), across(1, 2);
    NCollection_Array1<int> alongCount(1, 3), acrossCount(1, 2);
    alongCount.Init(2);
    alongCount(2) = 1;
    acrossCount.Init(2);
    for (int i = 0; i < 3; ++i) along(i + 1) = i;
    across(1) = 0;
    across(2) = 1;
    const TopoDS_Face face = BRepBuilderAPI_MakeFace(
        new Geom_BSplineSurface(poles, along, across, alongCount, acrossCount, 1, 1), 1e-7);
    for (const double h : {0.3, 0.2, 0.1, 0.05}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = triangulate(face, h);
        checkSurface(mesh, 1, false);
        EXPECT_NEAR(areaOf(mesh), 2 * std::sqrt(2), 0.5 * h);
        for (const Point3 p : mesh.points) EXPECT_NEAR(p.z, p.x < 1 ? p.x : 2 - p.x, 1e-12);
    }

    // Open CASCADE can divide it there, and then the mesh is exact.
    ShapeUpgrade_ShapeDivideContinuity divided(face);
    EXPECT_TRUE(divided.Perform());
    const TriMesh mesh = triangulate(divided.Result(), 0.3);
    checkSurface(mesh, 1, false);
    EXPECT_NEAR(areaOf(mesh), 2 * std::sqrt(2), 1e-12);
    EXPECT_EQ(areas(mesh).size(), 2);
}

TEST(CurvedFaces, ShortEdgesAndSmallFaces)
{
    for (const double gap : {5e-8, 1e-5, 1e-3}) {
        SCOPED_TRACE(gap);
        const std::vector<gp_Pnt2d> corners{{0, 0}, {1, 0}, {1 + gap, 0}, {2, 0}, {2, 1}, {0, 1}};
        const TriMesh mesh = triangulate(faceOn(PIPE, {corners}), 0.2);
        checkSurface(mesh, 1, false);
        EXPECT_NEAR(areaOf(mesh), 2, 0.01);
        const std::vector<gp_Pnt2d> small{{0, 0}, {gap, 0}, {gap, gap}, {0, gap}},
            narrow{{0, 0}, {2, 0}, {2, gap}, {0, gap}};
        if (gap < 1e-6) continue; // the tolerance of Open CASCADE
        const TriMesh a = triangulate(faceOn(PIPE, {small}), 0.2),
                      b = triangulate(faceOn(PIPE, {narrow}), 0.2);
        checkSurface(a, 1, false);
        checkSurface(b, 1, false);
        EXPECT_NEAR(areaOf(a) / (gap * gap), 1, 1e-3);
        EXPECT_NEAR(areaOf(b) / (2 * gap), 1, 0.01);
    }
}

TEST(CurvedFaces, VerticesBesideTheirEdges)
{
    // The tolerance of a vertex can be large. The mesh goes through it, but not if h is so small
    // that the triangles would make a spike there.
    const double gap = 0.05;
    for (const TopoDS_Shape& solid :
         {rod(at(0, 0, 0), 0.5, 1), ball(0, 0, 0, 0.5), rounded(box(0, 0, 0, 1, 1, 1), 0.2),
          without(ball(0, 0, 0, 0.8), box(0, 0, 0, 1, 1, 1))}) {
        ShapeMap vertices;
        TopExp::MapShapes(solid, TopAbs_VERTEX, vertices);
        const TopoDS_Vertex vertex = TopoDS::Vertex(vertices(1));
        const gp_Pnt p =
            BRep_Tool::Pnt(vertex).Translated(gp_Vec(0.6 * gap, 0.64 * gap, 0.48 * gap));
        BRep_Builder().UpdateVertex(vertex, p, 1.01 * gap);
        for (const double h : {20 * gap, 5 * gap, 2 * gap, 1.1 * gap}) {
            SCOPED_TRACE(h);
            const TriMesh mesh = triangulate(solid, h);
            checkSurface(mesh, 2, true);
            EXPECT_EQ(
                std::count_if(mesh.points.begin(), mesh.points.end(),
                              [&](Point3 q) { return norm(q - Point3{p.X(), p.Y(), p.Z()}) == 0; }),
                1);
        }
        expectError(ErrorCode::SamplingFailed, "does not go through its vertices",
                    [&] { triangulate(solid, 0.5 * gap); });
    }
}

TEST(CurvedFaces, EdgesThatDoNotMeet)
{
    // Between their ends there is a gap at each corner, but the tolerance of the vertices covers
    // it.
    for (const double gap : {1e-5, 1e-3, 1e-2, 3e-2})
        for (const double way : {-1, 1}) { // the edges are too short, or cross each other
            SCOPED_TRACE(way * gap);
            TopoDS_Face face;
            BRep_Builder builder;
            builder.MakeFace(face, PIPE, 1e-7);
            TopoDS_Wire wire;
            builder.MakeWire(wire);
            std::vector<TopoDS_Vertex> vertices(4);
            for (int k = 0; k < 4; ++k)
                builder.MakeVertex(vertices[k], PIPE->Value(PIECE[k].X(), PIECE[k].Y()), 1.1 * gap);
            for (int k = 0; k < 4; ++k) {
                const gp_Vec2d along(PIECE[k], PIECE[(k + 1) % 4]);
                TopoDS_Edge edge;
                builder.MakeEdge(edge);
                builder.UpdateEdge(edge, new Geom2d_Line(PIECE[k], gp_Dir2d(along)), face, 1e-7);
                builder.Range(edge, face, -way * gap, along.Magnitude() + way * gap);
                builder.Add(edge, vertices[k].Oriented(TopAbs_FORWARD));
                builder.Add(edge, vertices[(k + 1) % 4].Oriented(TopAbs_REVERSED));
                builder.Add(wire, edge);
            }
            builder.Add(face, wire);
            BRepLib::BuildCurves3d(face);
            for (const double h : {0.5, 0.2, 0.05}) {
                const TriMesh mesh = triangulate(face, h);
                checkSurface(mesh, 1, false);
                EXPECT_NEAR(areaOf(mesh), 2, 0.02 + 6 * gap);
            }
        }
}

TEST(CurvedFaces, EdgesBesideTheirCurves)
{
    // Boolean operations leave edges whose two curves are apart if that is hard to avoid, and tell
    // so by a large tolerance. The mesh follows the one in space.
    const Handle(Geom_Surface) sphere = new Geom_SphericalSurface(gp_Ax3(gp_Ax2()), 1);
    const double gap = 0.02;
    const TopoDS_Face face = faceOn(sphere, {{{0, 0}, {2, 0}, {2, 1.3}, {0, 1.3}}});
    ShapeMap edges;
    TopExp::MapShapes(face, TopAbs_EDGE, edges);
    const TopoDS_Edge edge = TopoDS::Edge(edges(3));
    BRep_Builder builder;
    builder.UpdateEdge(edge, bentLine({2, 1.3}, {1, 1.3 + 2 * gap}, {0, 1.3}, 0, 2), face,
                       1.1 * gap);
    for (const double h : {20 * gap, 5 * gap, 2 * gap, 1.1 * gap, 0.5 * gap}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = triangulate(face, h);
        checkSurface(mesh, 1, false);
        EXPECT_GT(measure(mesh).minAngle, 20);
        double farthest = 0;
        for (const Point3 p : mesh.points) farthest = std::max(farthest, std::abs(norm(p) - 1));
        EXPECT_LT(farthest, 1e-5);
        for (const Segment& s : mesh.segments)
            if (s.edge == 3) {
                EXPECT_NEAR(mesh.points[s.a].z, std::sin(1.3), 1e-5);
            }
    }
}

// ---- Faces with flaws ----

TEST(BadCurvedFaces, LoopsThatEncloseNothing)
{
    const auto check = [](const std::vector<std::vector<gp_Pnt2d>>& loops, ErrorCode code,
                          const std::string& text) {
        expectShapeError(faceOn(PIPE, loops), code, text);
    };
    const double turn = 2 * PI;
    check({{{0, 0}, {0, 1}, {2, 1}, {2, 0}}}, ErrorCode::WrongLoops, "edge 1 runs the wrong way");
    check({PIECE, {{2.5, 0.3}, {2.5, 0.7}, {3.5, 0.7}, {3.5, 0.3}}}, ErrorCode::WrongLoops,
          "edge 6");
    // This hole is in the right place in space, but one turn away in the (u, v) plane.
    check({PIECE, {{turn + 0.5, 0.3}, {turn + 0.5, 0.7}, {turn + 1.5, 0.7}, {turn + 1.5, 0.3}}},
          ErrorCode::WrongLoops, "edge 6");
    check({{{0, 0}, {2, 1}, {2, 0}, {0, 1}}}, ErrorCode::Crossing, "edge 1 crosses");
    check({{{0, 0}, {2, 0}, {2, 1}, {1.5, -1}, {1, 1}, {0.5, -1}, {0, 1}}}, ErrorCode::Crossing,
          "edge 1 crosses or covers edge 3 in the (u, v) plane");

    const TopoDS_Face whole = faceOn(PIPE, {PIECE});
    std::vector<TopoDS_Shape> edges;
    for (TopExp_Explorer it(whole, TopAbs_EDGE); it.More(); it.Next())
        edges.push_back(it.Current());
    edges.pop_back();
    TopoDS_Face open;
    BRep_Builder builder;
    builder.MakeFace(open, PIPE, 1e-7);
    builder.Add(open, rawWire(edges));
    expectShapeError(open, ErrorCode::WrongLoops, "the wires do not enclose a domain");
}

TEST(BadCurvedFaces, SameFaceTwice)
{
    const TopoDS_Face face = curvedFace(ball(0, 0, 0, 1));
    const std::vector<MaterialFace> twice{{face, 1}, {TopoDS::Face(face.Reversed()), 2}};
    expectError(ErrorCode::WrongLoops, "faces[0] and faces[1] are the same one",
                [&] { triangulate(twice, 0.2); });
}

TEST(BadCurvedFaces, CurvesThatDoNotFit)
{
    // Without a curve in space, the one in the (u, v) plane is enough, but not the other way round.
    checkSurface(triangulate(faceOn(PIPE, {PIECE}, false), 0.2), 1, false);
    TopoDS_Face face;
    BRep_Builder builder;
    builder.MakeFace(face, PIPE, 1e-7);
    builder.Add(face, polygon({{1, 0, 0}, {1, 0, 1}, {0, 1, 1}}));
    expectShapeError(face, ErrorCode::SamplingFailed, "no curve in the (u, v) plane");

    // Curves that run at different speeds, also if the edge denies that.
    for (const bool isAdmitted : {true, false}) {
        SCOPED_TRACE(isAdmitted);
        const TopoDS_Face uneven = faceOn(PIPE, {PIECE});
        for (TopExp_Explorer it(uneven, TopAbs_EDGE); it.More(); it.Next()) {
            const TopoDS_Edge edge = TopoDS::Edge(it.Current());
            double first, last;
            const Handle(Geom2d_Curve) curve = BRep_Tool::CurveOnSurface(edge, uneven, first, last);
            const gp_Pnt2d a = curve->Value(first), b = curve->Value(last),
                           middle(0.8 * a.X() + 0.2 * b.X(), 0.8 * a.Y() + 0.2 * b.Y());
            builder.UpdateEdge(edge, bentLine(a, middle, b, first, last), uneven, 1e-6);
            if (!isAdmitted) continue;
            builder.SameParameter(edge, false);
            builder.SameRange(edge, false);
        }
        const TriMesh mesh = triangulate(uneven, 0.2);
        checkSurface(mesh, 1, false, [](Point3 p) { return 0.01 * (std::hypot(p.x, p.y) - 1); });
        EXPECT_NEAR(areaOf(mesh), 2, 0.01);
    }

    // Curves that are in different places, although the edge says that they are not. Triangles that
    // are larger than the gap can follow the one in space.
    const TopoDS_Face apart = faceOn(PIPE, {PIECE});
    const TopExp_Explorer first(apart, TopAbs_EDGE);
    builder.UpdateEdge(TopoDS::Edge(first.Current()), bentLine({0, 0}, {1, 0.6}, {2, 0}, 0, 2),
                       apart, 1e-6);
    expectShapeError(apart, ErrorCode::SamplingFailed,
                     "edge 1 is not where its curve in the (u, v) plane");
    const TriMesh coarse = triangulate(apart, 0.4);
    checkSurface(coarse, 1, false);
    EXPECT_NEAR(areaOf(coarse), 2, 0.02);
}

TEST(BadCurvedFaces, NothingToMesh)
{
    TopoDS_Face bare;
    BRep_Builder().MakeFace(bare, PIPE, 1e-7);
    expectShapeError(bare, ErrorCode::InvalidInput, "");
    expectShapeError(TopoDS_Shape(), ErrorCode::InvalidInput, "there are no faces");
    const gp_Cylinder endless(gp_Ax3(gp_Ax2()), 1);
    expectShapeError(BRepBuilderAPI_MakeFace(endless).Face(), ErrorCode::SamplingFailed,
                     "infinitely long");
    const TopoDS_Face face = faceOn(PIPE, {PIECE});
    const TopExp_Explorer corner(face, TopAbs_VERTEX);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    BRep_Builder().UpdateVertex(TopoDS::Vertex(corner.Current()), gp_Pnt(nan, 0, 0), 1e-7);
    expectShapeError(face, ErrorCode::SamplingFailed, "a vertex has a coordinate");
}

TEST(BadCurvedFaces, FoldsOfAPipe)
{
    // The path bends more sharply than the pipe is thick, so its surface folds back in one place.
    // Triangles that are larger than the fold can get around it.
    const TopoDS_Shape pipe =
        pipeAlong({{0, 0, 0}, {1, 0.5, 1}, {2, -0.5, 1.5}, {3, 0.5, 1}, {4, 0, 2}}, 0.3);
    int errors = 0;
    for (const double h : {0.5, 0.3, 0.1, 0.05}) {
        SCOPED_TRACE(h);
        try {
            checkSurface(triangulate(pipe, h), 2, true);
        } catch (const Error& error) {
            ++errors;
            EXPECT_EQ(error.code(), ErrorCode::SamplingFailed);
            EXPECT_NE(std::string(error.what()).find(" near ("), std::string::npos) << error.what();
        }
    }
    EXPECT_GE(errors, 1);
}

} // namespace
