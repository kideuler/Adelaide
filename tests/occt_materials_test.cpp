// Several CAD faces, one matID each, in one mesh: docs/algorithm.md, sections 3 and 6.
#include "occt_support.hpp"

#include <BRepAdaptor_Curve.hxx>
#include <BRepAlgoAPI_BuilderAlgo.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <NCollection_List.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <gp_Trsf.hxx>

#include <functional>
#include <random>

using namespace adelaide;

namespace {

using Faces = std::vector<MaterialFace>;

// ---- Shapes ----

TopoDS_Face rectangleFace(double x0, double y0, double x1, double y1)
{
    return faceOf(rectangleWire(x0, y0, x1, y1));
}

/// A disk whose edge starts in the direction `start`.
TopoDS_Face disk(double x, double y, double r, double start = 0)
{
    const gp_Dir axis(0, 0, 1), first(std::cos(start), std::sin(start), 0);
    return faceOf(wireOf({BRepBuilderAPI_MakeEdge(gp_Circ({gp_Pnt(x, y, 0), axis, first}, r))}));
}

/// Cuts the faces where they overlap, so that they share their edges. Where several cover the
/// same place, the last one hides the others.
Faces flatten(const Faces& layers)
{
    NCollection_List<TopoDS_Shape> shapes;
    for (const MaterialFace& layer : layers) shapes.Append(layer.face);
    BRepAlgoAPI_BuilderAlgo fuse;
    fuse.SetArguments(shapes);
    fuse.Build();
    EXPECT_FALSE(fuse.HasErrors());

    Faces faces;
    for (const MaterialFace& layer : layers) {
        NCollection_List<TopoDS_Shape> pieces = fuse.Modified(layer.face);
        if (pieces.IsEmpty()) pieces.Append(layer.face);
        for (const TopoDS_Shape& piece : pieces) {
            const auto known = std::find_if(faces.begin(), faces.end(),
                                            [&](const auto& f) { return f.face.IsSame(piece); });
            if (known == faces.end())
                faces.push_back({TopoDS::Face(piece), layer.matID});
            else
                known->matID = layer.matID;
        }
    }
    return faces;
}

/// Adds a wire or a vertex to the face with this material.
void addTo(Faces& faces, int matID, const TopoDS_Shape& shape)
{
    for (MaterialFace& f : faces)
        if (f.matID == matID) {
            f.face.Free(true);
            BRep_Builder().Add(f.face, shape);
        }
}

/// The faces without anything in common: each has its own copy of the edges.
Faces separate(Faces faces)
{
    for (MaterialFace& f : faces) f.face = TopoDS::Face(BRepBuilderAPI_Copy(f.face).Shape());
    return faces;
}

// ---- Checks ----

Error errorOf(const Faces& faces, const SizeField& h, const Options& options = {})
{
    try {
        triangulate(faces, h, options);
    } catch (const Error& e) {
        return e;
    }
    ADD_FAILURE() << "nothing was thrown";
    return {ErrorCode::InvalidInput, ""};
}

/// Meshes the faces and checks that the mesh follows every edge, with the right material on
/// either side. Chords replace the curves, so areas may differ by `areaError`.
TriMesh checkFaces(const Faces& faces, const SizeField& h, int euler, double areaError = 1e-9)
{
    SCOPED_TRACE("checkFaces");
    const TriMesh mesh = triangulate(faces, h);
    std::map<int, double> expected;
    for (const MaterialFace& f : faces) expected[f.matID] += areaOf(f.face);
    double sum = 0;
    const std::map<int, double> found = areas(mesh);
    EXPECT_EQ(found.size(), expected.size());
    for (const auto& [mat, area] : found) {
        EXPECT_NEAR(area, expected[mat], areaError) << "material " << mat;
        sum += area;
    }
    checkMesh(mesh, sum, euler, normalOf(faces[0].face));

    // The materials next to each edge.
    ShapeMap edges;
    std::map<int, std::multiset<int>> materials;
    for (const MaterialFace& f : faces) {
        TopExp::MapShapes(f.face, TopAbs_EDGE, edges);
        for (TopExp_Explorer it(f.face, TopAbs_EDGE); it.More(); it.Next()) {
            std::multiset<int>& mats = materials[edges.FindIndex(it.Current())];
            mats.insert(f.matID);
            if (it.Current().Orientation() == TopAbs_INTERNAL) mats.insert(f.matID);
        }
    }
    std::map<int, std::vector<Segment>> segments;
    for (const Segment& s : mesh.segments) segments[s.edge].push_back(s);
    EXPECT_EQ(segments.size(), materials.size());

    for (const auto& [id, chain] : segments) {
        SCOPED_TRACE("edge " + std::to_string(id));
        const TopoDS_Edge edge = TopoDS::Edge(edges(id));
        std::map<int, int> ends; // how many segments of this edge end in a point
        double sumOfLengths = 0;
        for (const Segment& s : chain) {
            std::multiset<int> mats;
            if (s.side >= 0) mats.insert(s.matLeft);
            if (s.side <= 0) mats.insert(s.matRight);
            EXPECT_EQ(mats, materials.at(id));
            ++ends[s.a];
            ++ends[s.b];
            sumOfLengths += length(mesh.points[s.a], mesh.points[s.b]);
        }
        // The segments form one path along the whole edge, and their ends are on it.
        const double total = GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(edge));
        EXPECT_LE(sumOfLengths, total * (1 + 1e-6));
        EXPECT_GE(sumOfLengths, 0.8 * total);
        int open = 0;
        for (const auto& [v, count] : ends) {
            open += count == 1;
            EXPECT_LE(count, 2);
            const Point3 p = mesh.points[v];
            const TopoDS_Vertex vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(p.x, p.y, p.z));
            EXPECT_LT(BRepExtrema_DistShapeShape(vertex, edge).Value(), 1e-9);
        }
        EXPECT_EQ(open, BRep_Tool::IsClosed(edge) ? 0 : 2);
    }
    return mesh;
}

/// Every triangle must have the material that `at` tells for its middle.
void checkMaterials(const TriMesh& mesh, const std::function<int(double x, double y)>& at)
{
    for (std::size_t t = 0; t < mesh.triangles.size(); ++t) {
        double x = 0, y = 0;
        for (const int v : mesh.triangles[t]) {
            x += mesh.points[v].x / 3;
            y += mesh.points[v].y / 3;
        }
        ASSERT_EQ(mesh.matID[t], at(x, y)) << "at (" << x << ", " << y << ")";
    }
}

// ---- Tests ----

TEST(Faces, TwoWithACommonEdge)
{
    // Built by hand: the same edge is part of both wires.
    const auto vertex = [](double x, double y) -> TopoDS_Vertex {
        return BRepBuilderAPI_MakeVertex(gp_Pnt(x, y, 0));
    };
    const auto join = [](const TopoDS_Vertex& a, const TopoDS_Vertex& b) -> TopoDS_Edge {
        return BRepBuilderAPI_MakeEdge(a, b);
    };
    const TopoDS_Vertex a = vertex(0, 0), b = vertex(1, 0), c = vertex(3, 0), d = vertex(3, 2),
                        e = vertex(2, 2), f = vertex(0, 2);
    const TopoDS_Edge common = join(b, e);
    const TopoDS_Face left = faceOf(wireOf({join(a, b), common, join(e, f), join(f, a)}));
    const TopoDS_Face right = faceOf(wireOf({join(b, c), join(c, d), join(d, e), common}));
    ASSERT_NEAR(areaOf(left), 3, 1e-9);
    ASSERT_NEAR(areaOf(right), 3, 1e-9);

    for (const double h : {5.0, 0.5, 0.1}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = checkFaces({{left, 7}, {right, 8}}, h, 1);
        checkMaterials(mesh, [](double x, double y) { return x < 1 + y / 2 ? 7 : 8; });
        EXPECT_EQ(segmentsOn(mesh, 2), std::ceil(std::sqrt(5) / h));
        if (h < 1) {
            EXPECT_GT(measure(mesh).minAngle, 25);
        }

        // It does not matter which way the faces are turned: the first one decides.
        const TopoDS_Face turned = TopoDS::Face(right.Reversed());
        EXPECT_EQ(checkFaces({{left, 7}, {turned, 8}}, h, 1).triangles, mesh.triangles);
        checkFaces({{turned, 8}, {left, 7}}, h, 1);
    }
}

TEST(Faces, OneOverTheOther)
{
    // Two disks that overlap, in a rectangle, and one that sticks out of it. Three materials meet
    // where the circles cross each other and the outline.
    const Faces faces = flatten({{rectangleFace(0, 0, 4, 2), 1},
                                 {disk(1, 1, 0.6), 2},
                                 {disk(1.7, 1, 0.6), 3},
                                 {disk(4, 1.1, 0.7), 4}});
    ASSERT_GT(faces.size(), 4u);
    for (const double h : {0.5, 0.1, 0.04}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = checkFaces(faces, h, 1, 2 * h * h);
        const auto isIn = [h](double x, double y, double r) { // 0: too close to the circle to tell
            const double d = std::hypot(x, y) - r;
            return std::abs(d) < h * h / r / 4 ? 0 : d < 0 ? 1 : -1;
        };
        std::map<int, int> count;
        for (std::size_t t = 0; t < mesh.triangles.size(); ++t) {
            double x = 0, y = 0;
            for (const int v : mesh.triangles[t]) {
                x += mesh.points[v].x / 3;
                y += mesh.points[v].y / 3;
            }
            const int in2 = isIn(x - 1, y - 1, 0.6), in3 = isIn(x - 1.7, y - 1, 0.6),
                      in4 = isIn(x - 4, y - 1.1, 0.7);
            if (in2 * in3 * in4 == 0) continue;
            ASSERT_EQ(mesh.matID[t], in4 > 0 ? 4 : in3 > 0 ? 3 : in2 > 0 ? 2 : 1);
            ++count[mesh.matID[t]];
        }
        if (h < 0.2) {
            EXPECT_EQ(count.size(), 4u);
        }
    }
}

TEST(Faces, ThinLayerAroundAFibre)
{
    // The layer is far thinner than a chord is away from its arc.
    for (const double thickness : {0.1, 0.01, 1e-3})
        for (const double start : {0.0, 0.2}) { // of the inner circle: are the points side by side?
            SCOPED_TRACE(testing::Message() << thickness << " from " << start);
            const Faces faces = flatten({{rectangleFace(-2, -2, 2, 2), 1},
                                         {disk(0, 0, 1 + thickness), 2},
                                         {disk(0, 0, 1, start), 3}});
            const TriMesh mesh = checkFaces(faces, 0.5, 1, 0.3);
            for (const Segment& s : mesh.segments)
                if (s.side == 0) {
                    const std::set<int> sides{s.matLeft, s.matRight};
                    const Point3 a = mesh.points[s.a];
                    EXPECT_NEAR(std::hypot(a.x, a.y), 1 + (sides.count(1) ? thickness : 0), 1e-9);
                    EXPECT_EQ(sides.count(2), 1u);
                }
        }
}

TEST(Faces, InclusionBehindTheChordOfAnArc)
{
    // With three segments the outer circle would be a triangle, with the inclusion outside.
    const Faces faces = flatten({{disk(0, 0, 1), 1}, {disk(0.4, 0.7, 0.1), 2}});
    const TriMesh mesh = checkFaces(faces, 100, 1, 1.4);
    EXPECT_EQ(mesh.segments.size(), 4u + 3u);
    EXPECT_NEAR(areas(mesh).at(2), polygonArea(3, 0.1), 1e-9);
}

TEST(Faces, FibreThatTouchesTheEdgeOfItsCoating)
{
    // The coating ends in a cusp, where both circles have a common vertex. With a radius of 0.998
    // it is like the oil around a shaft that lies in its bearing.
    const TopoDS_Vertex v = BRepBuilderAPI_MakeVertex(gp_Pnt(0, 0, 0));
    const auto circleThrough = [&](double r) -> TopoDS_Edge {
        return BRepBuilderAPI_MakeEdge(gp_Circ({gp_Pnt(-r, 0, 0), {0, 0, 1}, {1, 0, 0}}, r), v, v);
    };
    for (const double r : {0.5, 0.9, 0.99, 0.998}) {
        const TopoDS_Wire outer = wireOf({circleThrough(1)}), inner = wireOf({circleThrough(r)});
        for (const double h : {5.0, 0.5, 0.13, 0.03}) {
            SCOPED_TRACE(testing::Message() << "r " << r << ", h " << h);
            const Faces faces{{rawFace({outer, inner.Reversed()}), 1}, {rawFace({inner}), 2}};
            checkFaces(faces, h, 1, std::min(2.0, 2 * h * h));
        }
    }
}

TEST(Faces, VertexNearAnInterface)
{
    // An INTERNAL vertex of the upper face that is below the chord of the interface.
    for (const double height : {0.01, 0.1}) {
        SCOPED_TRACE(height);
        const TopoDS_Face above =
            faceOf(wireOf({arc({0, 0, 0}, {1, -0.3, 0}, {2, 0, 0}), line({2, 0, 0}, {2, 2, 0}),
                           line({2, 2, 0}, {0, 2, 0}), line({0, 2, 0}, {0, 0, 0})}));
        Faces faces = flatten({{rectangleFace(0, -1, 2, 2), 1}, {above, 2}});
        ASSERT_EQ(faces.size(), 2u);
        const gp_Pnt p(1, -0.3 + height, 0);
        addTo(faces, 2, BRepBuilderAPI_MakeVertex(p).Vertex().Oriented(TopAbs_INTERNAL));
        const TriMesh mesh = checkFaces(faces, 5, 1, 0.15);
        int found = 0;
        for (std::size_t t = 0; t < mesh.triangles.size(); ++t)
            for (const int k : mesh.triangles[t])
                if (length(mesh.points[k], {1, -0.3 + height, 0}) < 1e-12) {
                    EXPECT_EQ(mesh.matID[t], 2);
                    ++found;
                }
        EXPECT_GE(found, 3);
    }
}

TEST(Faces, ZigzagInterface)
{
    // One edge with corners. The mesh must follow it exactly. (Open CASCADE itself is not exact
    // for the area of these faces.)
    const std::vector<gp_Pnt> corners{{0, 0.5, 0},    {0.45, 0.85, 0}, {0.8, 0.3, 0},
                                      {1.3, 0.75, 0}, {1.45, 0.25, 0}, {2, 0.55, 0}};
    const TopoDS_Edge zigzag = polylineEdge(corners);
    const TopoDS_Face below =
        faceOf(wireOf({line({0, 0, 0}, {2, 0, 0}), line({2, 0, 0}, corners.back()), zigzag,
                       line(corners.front(), {0, 0, 0})}));
    const Faces faces = flatten({{rectangleFace(0, 0, 2, 1), 2}, {below, 1}});
    ASSERT_EQ(faces.size(), 2u);
    for (const double h : {3.0, 0.21, 0.05}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = checkFaces(faces, h, 1, 0.2);
        EXPECT_NEAR(areas(mesh).at(1), 1.0625, 1e-9);
        EXPECT_NEAR(areas(mesh).at(2), 0.9375, 1e-9);
        for (const gp_Pnt& c : corners) {
            const auto isThere = [&](const Segment& s) {
                return s.side == 0 && (length(mesh.points[s.a], {c.X(), c.Y(), 0}) < 1e-12 ||
                                       length(mesh.points[s.b], {c.X(), c.Y(), 0}) < 1e-12);
            };
            EXPECT_TRUE(std::any_of(mesh.segments.begin(), mesh.segments.end(), isThere));
        }
    }
}

TEST(Faces, LinesInsideAFace)
{
    // INTERNAL edges stay in the mesh, with the same material on both sides.
    Faces faces = flatten({{rectangleFace(0, 0, 2, 1), 1}, {disk(1, 0.5, 0.3), 2}});
    BRep_Builder builder;
    TopoDS_Wire wire;
    builder.MakeWire(wire);
    builder.Add(wire, line({0.1, 0.1, 0}, {1.9, 0.1, 0}).Oriented(TopAbs_INTERNAL));
    addTo(faces, 1, wire);
    checkFaces(faces, 0.1, 1, 0.01);
}

TEST(Faces, AnyPlacement)
{
    const Faces flat = flatten({{rectangleFace(0, 0, 2, 1), 1},
                                {disk(0.7, 0.5, 0.3), 2},
                                {disk(0.95, 0.5, 0.2), 3},
                                {rectangleFace(1.5, 0, 2, 0.5), 4}});
    gp_Trsf turn, shift;
    turn.SetRotation(gp_Ax1(gp_Pnt(1, 2, 3), gp_Dir(1, -2, 0.5)), 1.234);
    shift.SetTranslation(gp_Vec(100, -200, 300));
    const TopLoc_Location place(shift * turn); // one object: else the edges would not be the same
    for (const bool reverse : {false, true}) {
        Faces faces = flat;
        for (MaterialFace& f : faces) f.face.Move(place);
        if (reverse) faces[0].face.Reverse();
        faces.back().face.Reverse();
        checkFaces(faces, 0.08, 1, 0.01);
    }
}

TEST(Faces, SeveralWithTheSameMaterial)
{
    // The edge between them stays, because you may want to find it again.
    for (const int mat : {5, 0}) {
        const Faces faces =
            flatten({{rectangleFace(0, 0, 1, 1), mat}, {rectangleFace(1, 0, 2, 1), mat}});
        const TriMesh mesh = checkFaces(faces, 0.1, 1);
        int between = 0;
        for (const Segment& s : mesh.segments) between += s.side == 0;
        EXPECT_EQ(between, 10);
    }
}

TEST(Faces, ApartOrTouchingInAPoint)
{
    const TopoDS_Face first = rectangleFace(0, 0, 1, 1);
    checkFaces({{first, 1}, {rectangleFace(2, 0, 3, 1), -2}}, 0.2, 2);
    checkFaces({{first, 1}, {rectangleFace(1, 1, 2, 2), 2}}, 0.2, 1); // one vertex on the other
    checkFaces(flatten({{first, 1}, {rectangleFace(1, 1, 2, 2), 2}}), 0.2, 1); // the same vertex
}

TEST(Faces, CornerOnACurve)
{
    // The corner of a square touches a disk where the circle has no vertex.
    const double t = 1, d = 0.5 * std::sqrt(0.5);
    const gp_Pnt corner(std::cos(t), std::sin(t), 0);
    const auto from = [&](double forward, double left) {
        return corner.Translated(gp_Vec(forward * std::cos(t) - left * std::sin(t),
                                        forward * std::sin(t) + left * std::cos(t), 0));
    };
    const TopoDS_Face square = faceOf(polygon({corner, from(d, -d), from(2 * d, 0), from(d, d)}));
    for (const double h : {5.0, 0.3, 0.07}) {
        SCOPED_TRACE(h);
        checkFaces({{disk(0, 0, 1), 1}, {square, 2}}, h, 1, std::min(2.0, 2 * h * h));
    }
}

TEST(Faces, ThinnerThanTheTolerance)
{
    // A lens between two arcs with common ends. Even if it is so thin that both arcs count as
    // one place, it is a face, and nothing is torn apart.
    const TopoDS_Vertex a = BRepBuilderAPI_MakeVertex(gp_Pnt(-1, 0, 0)),
                        b = BRepBuilderAPI_MakeVertex(gp_Pnt(1, 0, 0));
    const auto bow = [&](double height) -> TopoDS_Edge {
        const Handle(Geom_Curve) curve(
            GC_MakeArcOfCircle(gp_Pnt(-1, 0, 0), gp_Pnt(0, height, 0), gp_Pnt(1, 0, 0)).Value());
        return BRepBuilderAPI_MakeEdge(curve, a, b);
    };
    for (const double thickness : {0.1, 1e-3, 5e-8}) {
        SCOPED_TRACE(thickness);
        const TopoDS_Edge middle = bow(0.2), upper = bow(0.2 + thickness);
        const Faces faces{{faceOf(wireOf({bow(-1), middle})), 1},
                          {faceOf(wireOf({middle, upper})), 2},
                          {faceOf(wireOf({upper, bow(1)})), 3}};
        checkFaces(faces, 0.3, 1, 0.05);
    }
}

TEST(Faces, LooseVertices)
{
    // Open CASCADE makes them where curves do not quite meet, and tells how loose they are. They
    // can be off the plane, too.
    for (const double gap : {1e-5, 1e-3, 1e-2}) {
        SCOPED_TRACE(gap);
        const Faces faces = flatten({{rectangleFace(0, 0, 2, 1), 1}, {disk(1.8, 0.7, 0.5), 2}});
        TopoDS_Compound all;
        BRep_Builder builder;
        builder.MakeCompound(all);
        for (const MaterialFace& f : faces) builder.Add(all, f.face);
        ShapeMap vertices;
        TopExp::MapShapes(all, TopAbs_VERTEX, vertices);
        for (int i = 1; i <= vertices.Extent(); ++i) {
            const TopoDS_Vertex vertex = TopoDS::Vertex(vertices(i));
            const gp_Vec way(0.5 * std::cos(i), 0.5 * std::sin(i), i % 2 == 0 ? 0.8 : -0.8);
            builder.UpdateVertex(vertex, BRep_Tool::Pnt(vertex).Translated(gap * way), gap);
        }
        Options loose;
        loose.planeTolerance = 1;
        for (const double h : {0.7, 0.2, 0.05}) {
            SCOPED_TRACE(h);
            for (const TriMesh& mesh :
                 {triangulate(faces, h), triangulate(sampleFaces(faces, h), h, loose)}) {
                double highest = 0;
                for (const Point3 p : mesh.points) highest = std::max(highest, std::abs(p.z));
                EXPECT_NEAR(highest, 0.8 * gap, 1e-12);
                EXPECT_NEAR(areas(mesh).at(2), 0.25 * PI, 0.4 * PI * h * h + 3 * gap);
            }
        }
    }
}

TEST(Faces, LooseEdge)
{
    // The common edge of two squares leaves their plane, but by no more than its tolerance. It
    // depends only on the planes, not on their edges, which way the triangles are turned.
    const double gap = 0.05;
    const TopoDS_Vertex a = vertexAt(0, 0), b = vertexAt(1, 0), c = vertexAt(2, 0),
                        d = vertexAt(2, 1), e = vertexAt(1, 1), f = vertexAt(0, 1);
    const TopoDS_Edge common = BRepBuilderAPI_MakeEdge(
        GC_MakeArcOfCircle(gp_Pnt(1, 0, 0), gp_Pnt(1, 0.5, gap), gp_Pnt(1, 1, 0)).Value(), b, e);
    BRep_Builder().UpdateEdge(common, 1.1 * gap);
    const auto side = [](const TopoDS_Vertex& from, const TopoDS_Vertex& to) -> TopoDS_Edge {
        return BRepBuilderAPI_MakeEdge(from, to);
    };
    const TopoDS_Face left = rawFace({rawWire({side(a, b), common, side(e, f), side(f, a)})}),
                      right = rawFace(
                          {rawWire({side(b, c), side(c, d), side(d, e), common.Reversed()})});
    // Seen from the other side, or as a face inside of a solid.
    for (const TopoDS_Shape& other : {right.Reversed(), right.Oriented(TopAbs_INTERNAL)})
        for (const bool isFirst : {false, true}) {
            Faces faces{{left, 1}, {TopoDS::Face(other), 2}};
            if (isFirst) std::swap(faces[0], faces[1]);
            const TriMesh mesh = triangulate(faces, 0.2);
            checkMesh(mesh, 2, 1, normalOf(faces[0].face)); // seen from there
            for (const int mat : {1, 2}) EXPECT_NEAR(areas(mesh).at(mat), 1, 0.01);
        }
}

double fineAtTheDisk(Point3 p)
{
    return 0.01 + 0.2 * std::abs(std::hypot(p.x - 0.7, p.y - 0.5) - 0.3);
}

TEST(Faces, EdgesFollowAFunction)
{
    const Faces faces = flatten({{rectangleFace(0, 0, 2, 1), 3}, {disk(0.7, 0.5, 0.3), 5}});
    const TriMesh mesh = checkFaces(faces, fineAtTheDisk, 1, 1e-4);
    checkSizes(mesh, 0.3);
    EXPECT_LT(mesh.triangles.size(), triangulate(faces, 0.01).triangles.size() / 5);
}

TEST(Faces, SampleFacesGivesTheSameMesh)
{
    const Faces faces = flatten({{rectangleFace(0, 0, 2, 1), 3}, {disk(0.7, 0.5, 0.3), 5}});
    for (const SizeField& h : {SizeField(0.1), SizeField(fineAtTheDisk)}) {
        const Mesh1D boundary = sampleFaces(faces, h);
        for (const Segment& s : boundary.segments) {
            const std::pair<int, int> sides = std::minmax(s.matLeft, s.matRight);
            EXPECT_EQ(sides, s.side == 0 ? std::pair(3, 5) : std::pair(0, 3));
        }
        const TriMesh mesh = triangulate(boundary, h), direct = triangulate(faces, h);
        checkConformity(boundary, direct);
        EXPECT_EQ(mesh.triangles, direct.triangles);
        EXPECT_EQ(mesh.matID, direct.matID);
    }
    // Here the edges get more points than h asks for, because of what is beside them.
    const auto jump = [](Point3 p) { return p.x < 0.7 ? 0.02 : 0.2; };
    checkConformity(sampleFaces(faces, jump), triangulate(faces, jump));
}

TEST(FacesErrors, EdgesAreNotShared)
{
    // In the same place, or as close as Open CASCADE can tell. This must never give two meshes
    // that only look like one.
    std::mt19937 random(5);
    std::uniform_real_distribution<double> u(-1, 1);
    const std::vector<Faces> models{
        {{rectangleFace(0, 0, 1, 1), 1}, {rectangleFace(1, 0, 2, 1), 2}},
        {{rectangleFace(0, 0, 3, 1), 1}, {rectangleFace(1, 1, 2, 2), 2}},
        separate(flatten({{rectangleFace(0, 0, 2, 1), 1}, {disk(0.7, 0.5, 0.3), 2}}))};
    for (std::size_t k = 0; k < models.size(); ++k)
        for (const double error : {0.0, 1e-16, 1e-12, 1e-8}) {
            SCOPED_TRACE(testing::Message() << "model " << k << ", error " << error);
            Faces faces = models[k];
            gp_Trsf shift;
            shift.SetTranslation(gp_Vec(error * u(random), error * u(random), 0));
            faces[1].face =
                TopoDS::Face(BRepBuilderAPI_Transform(faces[1].face, shift, true).Shape());
            const Error e = errorOf(faces, 0.1);
            EXPECT_EQ(e.code(), ErrorCode::Crossing);
            EXPECT_NE(std::string(e.what()).find("BuilderAlgo"), std::string::npos) << e.what();
            EXPECT_GE(e.edges().size(), 2u);
        }
}

TEST(FacesErrors, CurvesAreNotShared)
{
    // Two faces on either side of an arc. One of them has it in one piece, the other in two. With
    // a large h that is one chord against two. They do not cross, so the hole is easy to miss.
    const auto on = [](double x) { return gp_Pnt(x, std::sqrt(2.6 * 2.6 - x * x) - 2.4, 0); };
    const gp_Pnt a = on(-1), b = on(0.2), c = on(1);
    const gp_Pnt low0(-1, -1, 0), low1(1, -1, 0), high0(-1, 1, 0), high1(1, 1, 0);
    const TopoDS_Face below =
        faceOf(wireOf({arc(a, on(0), c), line(c, low1), line(low1, low0), line(low0, a)}));
    const TopoDS_Face above = faceOf(wireOf({arc(a, on(-0.5), b), arc(b, on(0.5), c),
                                             line(c, high1), line(high1, high0), line(high0, a)}));
    for (const double error : {0.0, 1e-12, -1e-12, 5e-8, -5e-8})
        for (const double h : {5.0, 0.3, 0.1}) {
            SCOPED_TRACE(testing::Message() << "error " << error << ", h " << h);
            gp_Trsf shift;
            shift.SetTranslation(gp_Vec(0, error, 0));
            const TopoDS_Face moved =
                TopoDS::Face(BRepBuilderAPI_Transform(above, shift, true).Shape());
            const Error e = errorOf({{below, 1}, {moved, 2}}, h);
            EXPECT_EQ(e.code(), ErrorCode::Crossing) << e.what();
            ASSERT_FALSE(e.edges().empty());
            EXPECT_EQ(e.edges()[0], 1) << e.what();
        }
}

TEST(FacesErrors, FacesOverlap)
{
    const TopoDS_Face square = rectangleFace(0, 0, 2, 2);
    EXPECT_EQ(errorOf({{square, 1}, {rectangleFace(1, 1, 3, 3), 2}}, 0.3).code(),
              ErrorCode::Crossing);
    EXPECT_EQ(errorOf({{square, 1}, {rectangleFace(0.5, 0.5, 1, 1), 2}}, 0.3).code(),
              ErrorCode::WrongLoops);
    const Error twice = errorOf({{square, 1}, {square, 2}}, 0.3);
    EXPECT_EQ(twice.code(), ErrorCode::WrongLoops);
    EXPECT_NE(std::string(twice.what()).find("faces[0] and faces[1]"), std::string::npos)
        << twice.what();

    // A side of the second face is a line inside the first one.
    const TopoDS_Edge common = line({0.5, 1, 0}, {1.5, 1, 0});
    Faces faces{
        {square, 1},
        {faceOf(wireOf({common, line({1.5, 1, 0}, {1, 1.5, 0}), line({1, 1.5, 0}, {0.5, 1, 0})})),
         2}};
    addTo(faces, 1, wireOf({TopoDS::Edge(common.Oriented(TopAbs_INTERNAL))}));
    EXPECT_EQ(errorOf(faces, 0.3).code(), ErrorCode::WrongLoops);
}

TEST(FacesErrors, DifferentPlanes)
{
    // For triangles that is no problem, but there is no 1D mesh in one plane.
    const TopoDS_Face square = rectangleFace(0, 0, 1, 1);
    gp_Trsf up, tilt;
    up.SetTranslation(gp_Vec(2, 0, 0.1));
    tilt.SetRotation(gp_Ax1(gp_Pnt(2, 0, 0), gp_Dir(0, 1, 0)), 0.5);
    for (const gp_Trsf& move : {up, tilt}) {
        const TopoDS_Face other = TopoDS::Face(square.Moved(TopLoc_Location(move)));
        const Faces faces{{square, 1}, {other, 2}};
        expectError(ErrorCode::NotPlanar, "not in one plane", [&] { sampleFaces(faces, 0.2); });
        const std::map<int, double> area = areas(triangulate(faces, 0.2));
        EXPECT_NEAR(area.at(1), 1, 1e-12);
        EXPECT_NEAR(area.at(2), 1, 1e-12);
    }
}

TEST(FacesErrors, InputIsUseless)
{
    const MaterialFace square{rectangleFace(0, 0, 1, 1), 1};
    EXPECT_EQ(errorOf({}, 0.1).code(), ErrorCode::InvalidInput);
    EXPECT_EQ(errorOf({square, {}}, 0.1).code(), ErrorCode::InvalidInput);
    for (const double h : {0.0, -1.0, std::nan("")})
        EXPECT_EQ(errorOf({square}, h).code(), ErrorCode::InvalidInput);
}

TEST(FacesErrors, TooFewHalvings)
{
    // The message names the two circles that a coarse mesh cannot keep apart.
    const Faces faces = flatten({{disk(0, 0, 1.001), 1}, {disk(0, 0, 1, 0.2), 2}});
    Options options;
    options.maxHalvings = 1;
    const Error e = errorOf(faces, 0.5, options);
    EXPECT_EQ(e.code(), ErrorCode::Crossing);
    EXPECT_EQ(std::set<int>(e.edges().begin(), e.edges().end()), (std::set<int>{1, 2}));
    EXPECT_NE(std::string(e.what()).find("maxHalvings"), std::string::npos) << e.what();
}

} // namespace
