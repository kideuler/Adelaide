// CAD faces through the public interface. The shapes are those of docs/algorithm.md, section 10,
// and what else a TopoDS_Face can contain.
#include "occt_support.hpp"

#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_NurbsConvert.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_Line.hxx>
#include <NCollection_Array2.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS_Shell.hxx>
#include <gp_Elips.hxx>
#include <gp_Trsf.hxx>

#include <random>

using namespace adelaide;

namespace {

const TopoDS_Wire LENS =
    wireOf({arc({0, 0, 0}, {1, -0.1, 0}, {2, 0, 0}), arc({2, 0, 0}, {1, 0.1, 0}, {0, 0, 0})});

// ---- Checks ----

ErrorCode errorOf(const TopoDS_Face& face, const SizeField& h, const Options& options = {})
{
    try {
        triangulate(face, h, options);
    } catch (const Error& e) {
        EXPECT_STRNE(e.what(), "");
        return e.code();
    }
    ADD_FAILURE() << "nothing was thrown";
    return {};
}

/// Meshes the face and checks everything that does not depend on its shape. The area may differ
/// by `areaError` from that of the face, because chords replace its curves.
TriMesh checkFace(const TopoDS_Face& face, const SizeField& h, int euler, double areaError = 1e-9)
{
    SCOPED_TRACE("checkFace");
    const TriMesh mesh = triangulate(face, h);
    const Point3 n = normalOf(face);
    double area = 0; // enclosed by the segments
    for (const Segment& s : mesh.segments) {
        const Point3 a = mesh.points[s.a], b = mesh.points[s.b];
        area += 0.5 * s.side *
                ((a.y * b.z - a.z * b.y) * n.x + (a.z * b.x - a.x * b.z) * n.y +
                 (a.x * b.y - a.y * b.x) * n.z);
        EXPECT_LE(length(a, b), 1.02 * std::max(mesh.h[s.a], mesh.h[s.b]));
    }
    EXPECT_NEAR(area, areaOf(face), areaError);
    checkMesh(mesh, area, euler, n);
    return mesh;
}

// ---- Tests ----

TEST(Face, Rectangle)
{
    const TopoDS_Face face = faceOf(rectangleWire(0, 0, 2, 1));
    for (const double h : {3.0, 0.5, 0.1, 0.03}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = checkFace(face, h, 1);
        checkSource(sampleFace(face, h), mesh);
        EXPECT_GT(measure(mesh).minAngle, 26);
        for (int edge = 1; edge <= 4; ++edge)
            EXPECT_EQ(segmentsOn(mesh, edge), std::ceil((edge % 2 ? 2 : 1) / h - 1e-6));
    }
}

TEST(Face, Disk)
{
    const TopoDS_Face face = faceOf(wireOf({circleEdge(3, 1, 2)}));
    for (const double h : {100.0, 2.0, 0.5, 0.1}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = checkFace(face, h, 1, h > 5 ? 8 : 0.6 * h * h);
        const int n = std::max(3, int(std::ceil(4 * PI / h)));
        ASSERT_EQ(int(mesh.segments.size()), n);
        for (const Segment& s : mesh.segments) {
            const Point3 a = mesh.points[s.a];
            EXPECT_NEAR(length(a, {3, 1, 0}), 2, 1e-12);
            EXPECT_NEAR(length(a, mesh.points[s.b]), 4 * std::sin(PI / n), 1e-9);
        }
        EXPECT_GT(measure(mesh).minAngle, 30);
    }
}

TEST(Face, ClosedSpline)
{
    std::vector<gp_Pnt> points;
    for (int k = 0; k < 10; ++k) {
        const double r = k % 2 ? 1 : 1.6, angle = 2 * PI * k / 10;
        points.emplace_back(r * std::cos(angle), r * std::sin(angle), 0);
    }
    const TopoDS_Face face = faceOf(wireOf({splineEdge(points)}));
    for (const double h : {0.3, 0.1, 0.03}) {
        SCOPED_TRACE(h);
        EXPECT_GT(measure(checkFace(face, h, 1, 3 * h * h)).minAngle, 30);
    }
}

TEST(Face, SharpCorners)
{
    for (const double degrees : {1.0, 10.0}) {
        SCOPED_TRACE(degrees);
        const double y = std::tan(degrees * PI / 180);
        const TriMesh mesh = checkFace(faceOf(polygon({{0, 0, 0}, {1, 0, 0}, {1, y, 0}})), 0.02, 1);
        EXPECT_GT(measure(mesh).minAngle, 0.5 * degrees);
    }
}

TEST(Face, Holes)
{
    const TopoDS_Wire left = wireOf({circleEdge(1, 1, 0.5)}),
                      right = wireOf({circleEdge(3, 1, 0.7)});
    const TopoDS_Face face =
        faceOf(rectangleWire(0, 0, 4, 2), {left, rectangleWire(1.8, 0.3, 2, 1.7), right});
    EXPECT_GT(measure(checkFace(face, 0.1, 1 - 3, 0.02)).minAngle, 25);
}

TEST(Face, SamplesAreEvenlySpaced)
{
    const gp_Ax2 axes(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
    const std::vector<gp_Pnt> uneven{{0, 0, 0}, {1, 0.1, 0}, {1.1, 0.3, 0}, {4, 3, 0}, {-3, 2, 0}};
    const std::vector<TopoDS_Edge> edges{
        circleEdge(0, 0, 5), BRepBuilderAPI_MakeEdge(gp_Elips(axes, 5, 3)),
        BRepBuilderAPI_MakeEdge(gp_Elips(axes, 5, 0.1)), splineEdge(uneven)};
    for (const TopoDS_Edge& edge : edges) {
        const double total = GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(edge), 1e-6);
        for (const int n : {3, 7, 100, 5000}) {
            SCOPED_TRACE(n);
            const TopoDS_Face face = rawFace({wireOf({edge})});
            EXPECT_EQ(sampleFace(face, total / (n + 0.3)).segments.size(), std::size_t(n + 1));
            const Mesh1D mesh = sampleFace(face, total / (n - 0.3));
            ASSERT_EQ(mesh.segments.size(), std::size_t(n));
            double sum = 0, longest = 0;
            for (const Segment& s : mesh.segments) {
                sum += length(mesh.points[s.a], mesh.points[s.b]);
                longest = std::max(longest, length(mesh.points[s.a], mesh.points[s.b]));
            }
            EXPECT_LT(longest, 1.01 * total / n);
            if (n >= 100) {
                EXPECT_NEAR(sum, total, 0.01 * total);
            }
        }
    }
}

void checkCommonEdges(const SizeField& h)
{
    const TopoDS_Shape box = BRepPrimAPI_MakeBox(1.0, 0.7, 0.3).Shape();
    std::map<const void*, std::vector<std::vector<Point3>>> points; // per edge, once per face
    int faces = 0;
    for (TopExp_Explorer it(box, TopAbs_FACE); it.More(); it.Next(), ++faces) {
        const TopoDS_Face face = TopoDS::Face(it.Current());
        const TriMesh mesh = checkFace(face, h, 1);
        ShapeMap edges;
        TopExp::MapShapes(face, TopAbs_EDGE, edges);
        for (int id = 1; id <= edges.Extent(); ++id) {
            std::vector<Point3> all;
            for (const Segment& s : mesh.segments)
                if (s.edge == id) all.insert(all.end(), {mesh.points[s.a], mesh.points[s.b]});
            points[edges(id).TShape().get()].push_back(all);
        }
    }
    EXPECT_EQ(faces, 6);
    EXPECT_EQ(points.size(), 12u);
    for (const auto& [edge, sides] : points) {
        ASSERT_EQ(sides.size(), 2u);
        ASSERT_EQ(sides[0].size(), sides[1].size());
        for (std::size_t k = 0; k < sides[0].size(); ++k) {
            const Point3 p = sides[0][k], q = sides[1][k];
            EXPECT_TRUE(p.x == q.x && p.y == q.y && p.z == q.z);
        }
    }
}

TEST(Face, NeighboursGetTheSamePointsOnTheirCommonEdge)
{
    checkCommonEdges(0.11);
    checkCommonEdges([](Point3 p) { return 0.05 + 0.1 * (p.x + p.y - p.z); });
}

TEST(Face, EdgesFollowAFunction)
{
    // Straight, round and closed edges.
    const TopoDS_Face face =
        faceOf(wireOf({line({0, 0, 0}, {3, 0, 0}), arc({3, 0, 0}, {3.5, 1, 0}, {3, 2, 0}),
                       line({3, 2, 0}, {0, 2, 0}), line({0, 2, 0}, {0, 0, 0})}),
               {wireOf({circleEdge(1, 1, 0.4)})});
    const auto h = [](Point3 p) {
        return 0.02 + 0.15 * std::abs(std::hypot(p.x - 1, p.y - 1) - 0.4);
    };
    const TriMesh mesh = checkFace(face, h, 0, 0.02);
    checkSizes(mesh, 0.3);
    for (std::size_t v = 0; v < mesh.points.size(); ++v) EXPECT_EQ(mesh.h[v], h(mesh.points[v]));
}

TEST(Face, ClosedEdgeFollowsAFunction)
{
    const auto h = [](Point3 p) { return 0.17 - 0.15 * p.x; };
    const Mesh1D mesh = sampleFace(faceOf(wireOf({circleEdge(0, 0, 1)})), h);
    EXPECT_EQ(mesh.segments.size(), 79u); // the integral of ds / h is 2 pi / 0.08
    for (const Segment& s : mesh.segments) {
        const Point3 p = mesh.points[s.a], q = mesh.points[s.b];
        EXPECT_NEAR(length(p, q) / h({(p.x + q.x) / 2, 0}), 0.98, 0.03);
    }
}

TEST(Face, FunctionThatJumpsOnAnEdge)
{
    // The places at which h is asked for on the edge are at most a tenth of its length apart.
    const TopoDS_Face face = faceOf(wireOf({circleEdge(0, 0, 1)}));
    for (const double angle : {0.0, 1.0, 2.0, 3.0, 4.0, 5.0}) {
        SCOPED_TRACE(angle);
        const auto h = [angle](Point3 p) {
            return std::hypot(p.x - std::cos(angle), p.y - std::sin(angle)) < 0.35 ? 0.03 : 0.4;
        };
        const TriMesh mesh = checkFace(face, h, 1, 0.1);
        checkSizes(mesh, 0.3);
        checkSource(sampleFace(face, h), mesh);
        EXPECT_EQ(*std::min_element(mesh.h.begin(), mesh.h.end()), 0.03);
    }
}

TEST(Face, FinePlaceBehindAChord)
{
    // Where any length will do, three segments are enough for a circle. They would cut it off.
    const TopoDS_Face face = faceOf(wireOf({circleEdge(0, 0, 1)}));
    for (const double angle : {1.0, 3.0, 5.0}) {
        SCOPED_TRACE(angle);
        const auto h = [angle](Point3 p) {
            const double x = 0.75 * std::cos(angle), y = 0.75 * std::sin(angle);
            return std::hypot(p.x - x, p.y - y) < 0.2 ? 0.03 : HUGE_VAL;
        };
        const TriMesh mesh = checkFace(face, h, 1, 0.1);
        checkGrowth(mesh, 0.3);
        EXPECT_EQ(*std::min_element(mesh.h.begin(), mesh.h.end()), 0.03);
    }
}

TEST(Face, GrowthIsLimitedBesideAThinGap)
{
    // The hole nearly touches the outline. Now and then the segments that show what is inside
    // cross each other there, although those of the mesh do not.
    for (int k = 18; k < 60; ++k) {
        SCOPED_TRACE(k);
        const double x = std::cos(0.1 * k), y = std::sin(0.1 * k);
        const TopoDS_Face face = faceOf(wireOf({circleEdge(0, 0, 1)}),
                                        {wireOf({circleEdge(0.5 * x, 0.5 * y, 0.499995)})});
        const auto h = [&](Point3 p) { return p.x * x + p.y * y < -0.5 ? 0.05 : 3.0; };
        try {
            const TriMesh mesh = triangulate(face, h);
            EXPECT_LT(*std::max_element(mesh.h.begin(), mesh.h.end()), 1);
        } catch (const Error& e) { // those of the mesh do so for some other k
            EXPECT_EQ(e.code(), ErrorCode::Crossing);
        }
    }
}

TEST(Face, NormalFollowsTheOrientation)
{
    const TopoDS_Face face =
        faceOf(rectangleWire(0, 0, 2, 1), {wireOf({circleEdge(0.6, 0.5, 0.3)})});
    ASSERT_EQ(normalOf(face).z, 1);
    checkFace(face, 0.1, 0, 0.01);

    const TopoDS_Face reversed = TopoDS::Face(face.Reversed());
    ASSERT_EQ(normalOf(reversed).z, -1);
    checkFace(reversed, 0.1, 0, 0.01);

    // INTERNAL faces of a solid count as FORWARD.
    const TriMesh internal = triangulate(TopoDS::Face(face.Oriented(TopAbs_INTERNAL)), 0.1);
    EXPECT_EQ(internal.triangles, triangulate(face, 0.1).triangles);
}

TEST(Face, Placement)
{
    const TopoDS_Face face =
        faceOf(rectangleWire(0, 0, 2, 1), {wireOf({circleEdge(0.6, 0.5, 0.3)})});
    gp_Trsf turn, shift, mirror;
    turn.SetRotation(gp_Ax1(gp_Pnt(1, 2, 3), gp_Dir(1, -2, 0.5)), 1.234);
    shift.SetTranslation(gp_Vec(100, -200, 300));
    mirror.SetMirror(gp_Ax2(gp_Pnt(1, 1, 1), gp_Dir(3, 1, 2)));

    // As a location that the face shares its geometry with...
    checkFace(TopoDS::Face(face.Moved(TopLoc_Location(shift * turn))), 0.1, 0, 0.01);
    checkFace(TopoDS::Face(face.Moved(TopLoc_Location(shift * turn)).Reversed()), 0.1, 0, 0.01);
    // ... and as new geometry.
    checkFace(TopoDS::Face(BRepBuilderAPI_Transform(face, mirror, true).Shape()), 0.1, 0, 0.01);
}

TEST(Face, PlaneAsASplineSurface)
{
    const TopoDS_Face face =
        faceOf(rectangleWire(0, 0, 2, 1), {wireOf({circleEdge(0.6, 0.5, 0.3)})});
    const TopoDS_Face spline = TopoDS::Face(BRepBuilderAPI_NurbsConvert(face).Shape());
    ASSERT_EQ(BRepAdaptor_Surface(spline).GetType(), GeomAbs_BSplineSurface);
    checkFace(spline, 0.1, 0, 0.01);
    checkFace(TopoDS::Face(spline.Reversed()), 0.1, 0, 0.01);
}

TEST(Face, LensThatLooksLikeALine)
{
    // With one segment per arc nothing is left between them.
    const TopoDS_Face face = faceOf(LENS);
    for (const Segment& s : sampleFace(face, 5).segments) EXPECT_EQ(s.a + s.b, 1);
    EXPECT_EQ(checkFace(face, 5, 1, 0.1).segments.size(), 4u);

    // It needs the same as a hole, and the straight edges need nothing.
    const TopoDS_Face around = faceOf(rectangleWire(-1, -1, 3, 1), {LENS});
    EXPECT_EQ(checkFace(around, 5, 0, 0.1).segments.size(), 4u + 4u);
}

TEST(Face, HoleBetweenAnArcAndItsChord)
{
    const TopoDS_Face face =
        faceOf(wireOf({line({-1, 0, 0}, {1, 0, 0}), arc({1, 0, 0}, {0, 1, 0}, {-1, 0, 0})}),
               {wireOf({circleEdge(0, 0.8, 0.1)})});
    checkFace(face, 4, 0, 0.6);
    checkFace(face, 0.1, 0, 0.02);
}

TEST(Face, PointBesideAChord)
{
    // At h = 0.5 the point would be just inside of a chord, and the triangle between them almost
    // flat. So a chord must leave some of the space between the point and the curve.
    const double angle = PI / 13, middle = std::cos(angle), r = middle - 0.05 * (1 - middle);
    const Point3 p{r * std::cos(angle), r * std::sin(angle)};
    TopoDS_Face face = faceOf(wireOf({circleEdge(0, 0, 1)}));
    BRep_Builder().Add(
        face, BRepBuilderAPI_MakeVertex(gp_Pnt(p.x, p.y, 0)).Vertex().Oriented(TopAbs_INTERNAL));
    const TriMesh mesh = checkFace(face, 0.5, 1, 0.2);
    for (const Segment& s : mesh.segments) {
        const Point3 a = mesh.points[s.a], b = mesh.points[s.b];
        const double area = (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x);
        EXPECT_GT(area / length(a, b), 0.1 * (1 - r));
    }
}

TEST(Face, HoleUnderAWave)
{
    // The upper side goes up and down again. Its middle lies on the chord between its ends, and
    // the chord goes through one hole and below the other.
    NCollection_Array1<gp_Pnt> poles(1, 4);
    poles(1) = gp_Pnt(4, 0, 0);
    poles(2) = gp_Pnt(2.7, -3, 0);
    poles(3) = gp_Pnt(1.3, 3, 0);
    poles(4) = gp_Pnt(0, 0, 0);
    const Handle(Geom_Curve) wave = new Geom_BezierCurve(poles);
    const TopoDS_Wire outline =
        wireOf({line({0, 0, 0}, {0, -3, 0}), line({0, -3, 0}, {4, -3, 0}),
                line({4, -3, 0}, {4, 0, 0}), BRepBuilderAPI_MakeEdge(wave)});
    for (const double y : {0.1, 0.4})
        for (const double h : {9.0, 4.0, 1.0, 0.2}) {
            SCOPED_TRACE(testing::Message() << "y " << y << ", h " << h);
            const TopoDS_Face face = faceOf(outline, {wireOf({circleEdge(0.9, y, 0.2)})});
            const double error = h > 1 ? 1.2 : 0.2; // the wave gets more points above the hole only
            checkFace(face, h, 0, error);
            checkFace(face, [h](Point3 p) { return h * (1 + 0.1 * p.x); }, 0, error);
        }
}

TEST(Face, ArcsThatTouch)
{
    // Between the arcs the domain or the hole gets thinner and thinner, so where they touch only
    // the right number of points on each of them keeps their chords apart.
    const auto horn = [](double x, double r1, double r2) { // a hole with its tip at (x, 0)
        const auto at = [x](double r, double angle) {
            return gp_Pnt(x - r + r * std::cos(angle), r * std::sin(angle), 0);
        };
        return wireOf({arc(at(r1, 0), at(r1, 1), at(r1, 2)), line(at(r1, 2), at(r2, 2)),
                       arc(at(r2, 2), at(r2, 1), at(r2, 0))});
    };
    for (const double h : {5.0, 0.5, 0.31, 0.13}) {
        SCOPED_TRACE(h);
        const double error = std::min(2.0, 2 * h * h);
        for (const double r : {0.5, 0.9, 0.98, 0.999}) {
            SCOPED_TRACE(r);
            const TopoDS_Wire outside = wireOf({circleEdge(-1, 0, 1)}),
                              inside = wireOf({circleEdge(-r, 0, r)});
            checkFace(faceOf(outside, {inside}), h, 0, error);
            checkFace(faceOf(rectangleWire(-3, -1, 1, 2), {horn(0, 1, r)}), h, 0, error);
            if (r < 0.6)
                for (const double r2 : {0.2, 0.29, 0.299})
                    checkFace(faceOf(outside, {inside, horn(-1.2, 0.3, r2)}), h, -1, error);
        }
    }
}

TEST(Face, ManyChordsThatCross)
{
    // Petals around a square, each with a hole that is close to its arc.
    const int n = 12;
    std::vector<TopoDS_Edge> outline;
    std::vector<TopoDS_Wire> holes;
    const auto at = [](double r, double k) {
        return gp_Pnt(r * std::cos(2 * PI * k / n), r * std::sin(2 * PI * k / n), 0);
    };
    for (int k = 0; k < n; ++k) {
        outline.push_back(arc(at(1, k), at(1.4, k + 0.5), at(1, k + 1)));
        const gp_Pnt middle = at(1.19, k + 0.5);
        holes.push_back(wireOf({circleEdge(middle.X(), middle.Y(), 0.2)}));
    }
    const TriMesh mesh = checkFace(faceOf(wireOf(outline), holes), 0.7, 1 - n, 1);
    // Every arc has got more points where its hole is near, and no hole has.
    for (int edge = 1; edge <= 2 * n; ++edge) EXPECT_EQ(segmentsOn(mesh, edge), edge <= n ? 5 : 3);
}

TEST(Face, SamplesThatTurnTheWrongWay)
{
    // Three points on this crescent run clockwise, although the edge runs counter-clockwise.
    std::vector<gp_Pnt> points;
    for (int k = 0; k <= 8; ++k)
        points.emplace_back(-std::sin(PI * k / 8), std::cos(PI * k / 8), 0);
    for (int k = 7; k >= 1; --k)
        points.emplace_back(-0.9 * std::sin(PI * k / 8), std::cos(PI * k / 8), 0);
    const TopoDS_Face face = faceOf(wireOf({splineEdge(points)}));
    ASSERT_EQ(sampleFace(face, 100).segments.size(), 3u);
    checkFace(face, 100, 1, 0.2);
    checkFace(face, 0.02, 1, 0.001);
}

TEST(Face, SlitToAHole)
{
    // One wire: around the square, along the slit, around the hole and back.
    const TopoDS_Edge slit = line({0, 0, 0}, {0.35, 0.5, 0});
    const TopoDS_Vertex corner = TopExp::FirstVertex(slit), tip = TopExp::LastVertex(slit);
    const TopoDS_Vertex b = BRepBuilderAPI_MakeVertex(gp_Pnt(1, 0, 0)),
                        c = BRepBuilderAPI_MakeVertex(gp_Pnt(1, 1, 0)),
                        d = BRepBuilderAPI_MakeVertex(gp_Pnt(0, 1, 0));
    const gp_Circ circle(gp_Ax2(gp_Pnt(0.5, 0.5, 0), gp_Dir(0, 0, 1), gp_Dir(-1, 0, 0)), 0.15);
    TopoDS_Wire wire;
    BRep_Builder builder;
    builder.MakeWire(wire);
    builder.Add(wire, BRepBuilderAPI_MakeEdge(corner, b).Edge());
    builder.Add(wire, BRepBuilderAPI_MakeEdge(b, c).Edge());
    builder.Add(wire, BRepBuilderAPI_MakeEdge(c, d).Edge());
    builder.Add(wire, BRepBuilderAPI_MakeEdge(d, corner).Edge());
    builder.Add(wire, slit);
    builder.Add(wire, BRepBuilderAPI_MakeEdge(circle, tip, tip).Edge().Reversed());
    builder.Add(wire, slit.Reversed());

    const TopoDS_Face face = rawFace({wire});
    const TriMesh mesh = checkFace(face, 0.05, 0, 0.002);
    int lines = 0;
    for (const Segment& s : mesh.segments) lines += s.side == 0;
    EXPECT_EQ(lines, std::ceil(std::hypot(0.35, 0.5) / 0.05));
}

TEST(Face, InternalEdgesAndVertices)
{
    TopoDS_Face face = faceOf(rectangleWire(0, 0, 1, 1));
    BRep_Builder builder;
    TopoDS_Wire wire;
    builder.MakeWire(wire);
    builder.Add(wire, arc({0.2, 0.2, 0}, {0.5, 0.4, 0}, {0.8, 0.2, 0}).Oriented(TopAbs_INTERNAL));
    builder.Add(face, wire);
    const gp_Pnt single(0.43, 0.77, 0);
    builder.Add(face, BRepBuilderAPI_MakeVertex(single).Vertex().Oriented(TopAbs_INTERNAL));

    const TriMesh mesh = checkFace(face, 0.1, 1);
    int lines = 0, found = 0;
    for (const Segment& s : mesh.segments) lines += s.side == 0;
    for (const Point3& p : mesh.points) found += length(p, {0.43, 0.77, 0}) == 0;
    EXPECT_EQ(lines, 8);
    EXPECT_EQ(found, 1);
    EXPECT_GT(measure(mesh).minAngle, 20);
}

TEST(Face, InternalVerticesOnEdges)
{
    // The segments have to go through them. An edge from (0, 0) to (2, 0) and an arc back. One
    // vertex is as far from its edge as its tolerance allows.
    TopoDS_Edge straight = line({0, 0, 0}, {2, 0, 0});
    TopoDS_Edge curved = arc({2, 0, 0}, {1, 1, 0}, {0, 0, 0});
    const Point3 p = addVertex(straight, 0.123, 1e-5), q = addVertex(curved, 0.777);
    for (const double h : {10.0, 0.1}) {
        SCOPED_TRACE(h);
        const TriMesh mesh =
            checkFace(rawFace({wireOf({straight, curved})}), h, 1, h > 1 ? 1 : 0.01);
        int through = 0;
        for (const Segment& s : mesh.segments)
            through += length(mesh.points[s.a], p) == 0 || length(mesh.points[s.a], q) == 0;
        EXPECT_EQ(through, 2);
    }
}

TEST(Face, InternalVertexAtTheEndOfAnEdge)
{
    // It is in the same place as the end, so it must not make a difference. After this rotation
    // the curves miss their vertices by a rounding error.
    gp_Trsf rotation;
    rotation.SetRotation(gp_Ax1(gp_Pnt(1, 2, 3), gp_Dir(1, 2, 2)), 0.7);
    for (const double where : {0, 1}) {
        SCOPED_TRACE(where);
        TopoDS_Edge edge = arc({0, 0, 0}, {1, -0.1, 0}, {2, 0, 0});
        addVertex(edge, where);
        const TopoDS_Face lens = faceOf(wireOf({edge, arc({2, 0, 0}, {1, 0.1, 0}, {0, 0, 0})}));
        const TopoDS_Face face =
            TopoDS::Face(BRepBuilderAPI_Transform(lens, rotation, true).Shape());
        EXPECT_EQ(checkFace(face, 5, 1, 0.1).segments.size(), 4u);
        checkFace(face, 0.05, 1, 0.01);
    }
}

TEST(Face, InternalVertexNearTheStartOfAClosedEdge)
{
    // The circle must not become a sliver.
    for (const double where : {0.0, 1e-3, 0.4, 0.999}) {
        SCOPED_TRACE(where);
        TopoDS_Edge edge = circleEdge(0, 0, 1);
        addVertex(edge, where);
        checkFace(faceOf(wireOf({edge})), 100, 1, 2);
    }
}

TEST(Face, EdgesShorterThanTheTolerance)
{
    // All of such an edge is in one place. It must not leave tiny triangles in the mesh.
    const TopoDS_Face pinhole =
        faceOf(rectangleWire(0, 0, 1, 1), {wireOf({circleEdge(0.43, 0.77, 5e-9)})});
    EXPECT_GT(measure(checkFace(pinhole, 0.1, 1)).minAngle, 20);

    // A square, but the edge at its corner (1, 1) is only 5e-8 long.
    const auto vertex = [](double x, double y) {
        return BRepBuilderAPI_MakeVertex(gp_Pnt(x, y, 0)).Vertex();
    };
    const TopoDS_Vertex a = vertex(0, 0), b = vertex(1, 0), c = vertex(1, 1 - 5e-8),
                        d = vertex(1, 1), e = vertex(0, 1);
    BRep_Builder builder;
    TopoDS_Edge tiny;
    builder.MakeEdge(tiny, new Geom_Line(BRep_Tool::Pnt(c), gp_Dir(0, 1, 0)), 1e-7);
    builder.Add(tiny, c.Oriented(TopAbs_FORWARD));
    builder.Add(tiny, d.Oriented(TopAbs_REVERSED));
    builder.Range(tiny, 0, 5e-8);
    TopoDS_Wire wire;
    builder.MakeWire(wire);
    for (const TopoDS_Edge& edge :
         {TopoDS_Edge(BRepBuilderAPI_MakeEdge(a, b)), TopoDS_Edge(BRepBuilderAPI_MakeEdge(b, c)),
          tiny, TopoDS_Edge(BRepBuilderAPI_MakeEdge(d, e)),
          TopoDS_Edge(BRepBuilderAPI_MakeEdge(e, a))})
        builder.Add(wire, edge);
    EXPECT_GT(measure(checkFace(rawFace({wire}), 0.1, 1, 1e-7)).minAngle, 20);
}

TEST(Face, TinyModel)
{
    // What is closer than 1e-7 is usually the same place, but not if h is that small. A vertex
    // beside an edge:
    TopoDS_Face face = faceOf(rectangleWire(0, 0, 1e-5, 1e-5));
    BRep_Builder().Add(
        face, BRepBuilderAPI_MakeVertex(gp_Pnt(4e-6, 8e-8, 0)).Vertex().Oriented(TopAbs_INTERNAL));
    const TriMesh mesh = triangulate(face, 1e-6);
    checkMesh(mesh, 1e-10, 1);
    EXPECT_EQ(segmentsOn(mesh, 1), 10);
    int found = 0;
    for (const Point3& p : mesh.points) found += length(p, {4e-6, 8e-8, 0}) == 0;
    EXPECT_EQ(found, 1);
    for (const Segment& s : mesh.segments) EXPECT_NE(mesh.points[s.a].y, 8e-8);
}

TEST(Face, EdgeWithoutA3dCurve)
{
    const Handle(Geom_Surface) plane = new Geom_Plane(XY);
    const Handle(Geom2d_Curve) circle =
        new Geom2d_Circle(gp_Ax2d(gp_Pnt2d(0, 0), gp_Dir2d(1, 0)), 1);
    const TopoDS_Edge edge = BRepBuilderAPI_MakeEdge(circle, plane);
    double first, last;
    ASSERT_TRUE(BRep_Tool::Curve(edge, first, last).IsNull());
    checkFace(BRepBuilderAPI_MakeFace(plane, wireOf({edge})), 0.1, 1, 0.01);
}

// Open CASCADE itself is not exact for the area of these faces.
TEST(Face, CornersInsideAnEdge)
{
    // An L as one closed edge. No corner may be cut off, however large h is.
    const std::vector<gp_Pnt> corners{{0, 0, 0}, {2, 0, 0}, {2, 1, 0}, {1, 1, 0},
                                      {1, 2, 0}, {0, 2, 0}, {0, 0, 0}};
    const TopoDS_Face face = faceOf(wireOf({polylineEdge(corners)}));
    for (const double h : {10.0, 0.3, 0.07}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = checkFace(face, h, 1, 0.1);
        EXPECT_NEAR(areas(mesh).at(0), 3, 1e-9);
        EXPECT_GE(mesh.segments.size(), 6u);
        EXPECT_LE(mesh.segments.size(), 6 + 8 / h);
    }
    const TriMesh mesh =
        checkFace(face, [](Point3 p) { return 0.02 + 0.2 * std::hypot(p.x - 1, p.y - 1); }, 1, 0.1);
    EXPECT_NEAR(areas(mesh).at(0), 3, 1e-9);
    checkSizes(mesh, 0.3);
}

TEST(Face, CornerBesideTheEndOfAnEdge)
{
    // Open CASCADE can cut a polyline just beside its corner. That must not give a tiny triangle.
    const gp_Pnt a(0, 0, 0), b(1, 0, 0), c(1, 1, 0);
    for (const double distance : {1e-8, 6e-8, 1e-6, 1e-4}) {
        SCOPED_TRACE(distance);
        const gp_Pnt beside(1, distance, 0);
        const TopoDS_Face face =
            faceOf(wireOf({polylineEdge({a, b, beside}), line(beside, c), line(c, a)}));
        for (const double h : {0.3, 0.05})
            EXPECT_GT(measure(checkFace(face, h, 1, 0.1)).minAngle, 20);
    }
}

TEST(Face, PolygonsThatStandForSmoothCurves)
{
    // They get as many points as h asks for, not one for each side. One polygon has 100 sides,
    // the other one trembles by a thousandth of h.
    const double h = 0.2;
    std::mt19937 random(3);
    std::uniform_real_distribution<double> error(-1e-3 * h, 1e-3 * h);
    for (const int n : {100, 10000}) {
        SCOPED_TRACE(n);
        std::vector<gp_Pnt> points;
        for (const Point3& p : circle(0, 0, 1, n)) {
            const double dx = n > 100 ? error(random) : 0, dy = n > 100 ? error(random) : 0;
            points.emplace_back(p.x + dx, p.y + dy, 0);
        }
        points.push_back(points.front());
        const TopoDS_Edge edge = polylineEdge(points);
        const double along = GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(edge));
        const TriMesh mesh = checkFace(faceOf(wireOf({edge})), h, 1, 0.5);
        EXPECT_EQ(mesh.segments.size(), std::ceil(along / h));
        EXPECT_NEAR(areas(mesh).at(0), PI, 0.03);
    }
}

TEST(FaceErrors, WiresAreOpen)
{
    const TopoDS_Wire wire = wireOf({line({0, 0, 0}, {1, 0, 0}), line({1, 0, 0}, {1, 1, 0})});
    EXPECT_EQ(errorOf(rawFace({wire}), 0.1), ErrorCode::OpenBoundary);
}

TEST(FaceErrors, OnlyEdgesAreNamed)
{
    // The segments of a face are not known to the caller.
    const TopoDS_Face open =
        rawFace({wireOf({line({0, 0, 0}, {1, 0, 0}), line({1, 0, 0}, {1, 1, 0})})});
    const TopoDS_Face bowTie = rawFace({polygon({{0, 0, 0}, {1, 1, 0}, {1, 0, 0}, {0, 1.1, 0}})});
    const TopoDS_Face holeOutside =
        rawFace({rectangleWire(0, 0, 1, 1), rectangleWire(2, 0, 3, 1).Reversed()});
    for (const TopoDS_Face& face : {open, bowTie, holeOutside})
        for (const double h : {0.1, 10.0}) {
            try {
                triangulate(face, h);
                ADD_FAILURE() << "nothing was thrown";
            } catch (const Error& e) {
                EXPECT_FALSE(e.edges().empty()) << e.what();
                for (const int edge : e.edges()) EXPECT_TRUE(edge >= 1 && edge <= 8) << edge;
                EXPECT_TRUE(e.segments().empty()) << e.what();
            }
        }
}

TEST(FaceErrors, WiresCross)
{
    const TopoDS_Face bowTie = rawFace({polygon({{0, 0, 0}, {1, 1, 0}, {1, 0, 0}, {0, 1.1, 0}})});
    EXPECT_EQ(errorOf(bowTie, 0.1), ErrorCode::Crossing);
    const TopoDS_Face holeOutside =
        rawFace({rectangleWire(0, 0, 1, 1), rectangleWire(2, 0, 3, 1).Reversed()});
    EXPECT_EQ(errorOf(holeOutside, 0.1), ErrorCode::WrongLoops);
    Options once; // then the two arcs become the same line
    once.maxHalvings = 0;
    EXPECT_EQ(errorOf(faceOf(LENS), 5, once), ErrorCode::Crossing);
    EXPECT_EQ(errorOf(faceOf(rectangleWire(-1, -1, 3, 1), {LENS}), 5, once), ErrorCode::Crossing);
}

TEST(FaceErrors, WireRunsClockwise)
{
    const TopoDS_Face face = rawFace({rectangleWire(0, 0, 1, 1).Reversed()});
    EXPECT_EQ(errorOf(face, 0.1), ErrorCode::WrongLoops);
}

TEST(FaceErrors, SampledSurfaceIsCurved)
{
    // Half a sphere, whose boundary lies in a plane. A 1D mesh could not tell what is inside.
    const TopoDS_Shell dome = BRepPrimAPI_MakeSphere(1.0, 0.0, PI / 2, 2 * PI).Shell();
    int curved = 0, flat = 0;
    for (TopExp_Explorer it(dome, TopAbs_FACE); it.More(); it.Next()) {
        const TopoDS_Face face = TopoDS::Face(it.Current());
        if (BRepAdaptor_Surface(face).GetType() == GeomAbs_Sphere) {
            expectError(ErrorCode::NotPlanar, "not a plane", [&] { sampleFaces({{face}}, 0.1); });
            ++curved;
        } else if (areaOf(face) > 0) {
            checkFace(face, 0.1, 1, 0.01);
            ++flat;
        }
    }
    EXPECT_EQ(curved, 1);
    EXPECT_EQ(flat, 1);
}

TEST(FaceErrors, SampledSurfaceIsCurvedWhereEdgesAreSmall)
{
    // A square that is 2e-5 high in the middle. That is nothing for long edges.
    NCollection_Array2<gp_Pnt> poles(1, 3, 1, 3);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            poles(i + 1, j + 1) = gp_Pnt(0.5 * i, 0.5 * j, i == 1 && j == 1 ? 8e-5 : 0);
    const TopoDS_Face face =
        BRepBuilderAPI_MakeFace(Handle(Geom_Surface)(new Geom_BezierSurface(poles)), 1e-7);
    checkFace(face, 0.1, 1, 1e-6);
    sampleFaces({{face}}, 0.1);
    for (const Point3 corner : {Point3{0, 0}, Point3{1, 0}, Point3{1, 1}, Point3{0, 1}})
        expectError(ErrorCode::NotPlanar, "not a plane", [&] {
            sampleFaces({{face}}, [=](Point3 p) { return 0.01 + 0.2 * length(p, corner); });
        });
}

TEST(FaceErrors, InputIsUseless)
{
    const TopoDS_Edge spline =
        splineEdge({{0, 0, 0}, {5, 0, 0}, {7, 2, 0}, {9, 7, 0}, {4, 5, 0}, {-1, 6, 0}});
    for (const TopoDS_Wire& wire :
         {rectangleWire(0, 0, 1, 1), wireOf({circleEdge(0, 0, 1)}), wireOf({spline})})
        for (const double h : {0.0, -1.0, 1e-9, 1e-25, 1e-300, std::nan(""), HUGE_VAL})
            EXPECT_EQ(errorOf(faceOf(wire), h), ErrorCode::InvalidInput) << h;
    EXPECT_EQ(errorOf(TopoDS_Face(), 0.1), ErrorCode::InvalidInput);
    EXPECT_EQ(errorOf(rawFace({}), 0.1), ErrorCode::InvalidInput);
    TopoDS_Face noSurface;
    BRep_Builder().MakeFace(noSurface);
    EXPECT_EQ(errorOf(noSurface, 0.1), ErrorCode::InvalidInput);
}

TEST(FaceErrors, FunctionIsNotASize)
{
    const TopoDS_Face face = faceOf(wireOf({circleEdge(0, 0, 1)}));
    const auto wrongInside = [](Point3 p) { return std::hypot(p.x, p.y) < 0.4 ? -1 : 0.1; };
    EXPECT_EQ(errorOf(face, wrongInside), ErrorCode::InvalidInput);
    EXPECT_EQ(errorOf(face, [](Point3) { return std::nan(""); }), ErrorCode::InvalidInput);
    EXPECT_EQ(errorOf(face, [](Point3) { return 7e-5; }), ErrorCode::InvalidInput); // 10^9
    const auto broken = [](Point3) -> double { throw std::out_of_range("no data here"); };
    EXPECT_THROW(triangulate(face, broken), std::out_of_range);
    EXPECT_THROW(sampleFace(face, broken), std::out_of_range);
}

TEST(FaceErrors, EdgeHasNoCurve)
{
    BRep_Builder builder;
    TopoDS_Edge empty;
    builder.MakeEdge(empty);
    builder.Add(empty, BRepBuilderAPI_MakeVertex(gp_Pnt(0, 0, 0)).Vertex());
    builder.Add(empty, BRepBuilderAPI_MakeVertex(gp_Pnt(1, 0, 0)).Vertex().Reversed());
    TopoDS_Wire wire;
    builder.MakeWire(wire);
    builder.Add(wire, empty);
    try {
        triangulate(rawFace({wire}), 0.1);
        FAIL();
    } catch (const Error& e) {
        EXPECT_EQ(e.code(), ErrorCode::SamplingFailed);
        EXPECT_EQ(e.edges(), std::vector<int>{1});
    }
}

} // namespace
