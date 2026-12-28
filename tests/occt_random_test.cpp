// Random CAD faces. See random_support.hpp for how to try more of them.
#include "occt_support.hpp"
#include "random_support.hpp"

#include <BRepAdaptor_Curve.hxx>
#include <BRepAlgoAPI_BuilderAlgo.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Line.hxx>
#include <TColgp_HArray1OfPnt.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <gp_Elips.hxx>

using namespace adelaide;

namespace {

/// A closed wire around (x, y) that is nowhere farther away than r.
TopoDS_Wire anyWire(Random& random, double x, double y, double r)
{
    const int kind = random.below(5), n = 1 + random.below(5);
    const double start = random.number(0, 2 * PI);
    if (kind == 0) return circleWire(r, n, start, x, y);
    if (kind == 1) {
        const gp_Dir up(0, 0, 1), longest(std::cos(start), std::sin(start), 0);
        const gp_Ax2 axes(gp_Pnt(x, y, 0), up, longest);
        return wireOf({BRepBuilderAPI_MakeEdge(gp_Elips(axes, r, r * random.number(0.05, 1)))});
    }
    const int count = n + (kind == 2 ? 7 : 3); // enough that the curve goes around (x, y) once
    std::vector<gp_Pnt> corners;
    for (int k = 0; k < count; ++k) {
        const double angle = start + 2 * PI * (k + random.number(0.1, 0.9)) / count,
                     distance = r * random.number(0.3, 1);
        corners.emplace_back(x + distance * std::cos(angle), y + distance * std::sin(angle), 0);
    }
    if (kind == 2) return wireOf({splineEdge(corners)});
    if (kind == 3) return polygon(corners);
    corners.push_back(corners[0]);
    return wireOf({polylineEdge(corners)});
}

TopoDS_Shape anySolid(Random& random)
{
    const gp_Pnt o(random.number(-1, 1), random.number(-1, 1), random.number(-1, 1));
    const gp_Dir up(0, 0, 1),
        anywhere(random.number(-1, 1), random.number(-1, 1), random.number(0.1, 1));
    const gp_Ax2 axes(o, random.oneIn(2) ? up : anywhere);
    const double r = random.number(0.3, 1.2), height = random.number(0.5, 2);
    switch (random.below(5)) {
    case 0: return BRepPrimAPI_MakeBox(axes, r, 2 * r, height);
    case 1: return BRepPrimAPI_MakeCylinder(axes, r, height);
    case 2: return BRepPrimAPI_MakeCone(axes, r, random.oneIn(2) ? 0 : 0.5 * r, height);
    case 3: return BRepPrimAPI_MakeSphere(axes, r);
    default: return BRepPrimAPI_MakeTorus(axes, r, random.number(0.2, 0.8) * r);
    }
}

/// A face in the xy plane, whose edges are replaced by many short lines.
struct Outline {
    std::vector<std::pair<gp_Pnt, gp_Pnt>> lines;
    double area = 0;
    double curves = 0; ///< the length of the curved edges
    int holes = -1;
    int tips = 0; ///< vertices that two wires have in common
    /// The largest distance between a vertex and the end of its edge, or the plane if it has none.
    double gap = 0;
    std::vector<gp_Pnt> inside; ///< places on the lines in the face

    explicit Outline(const TopoDS_Face& face)
    {
        ShapeMap known;
        for (TopExp_Explorer it(face, TopAbs_WIRE); it.More(); it.Next()) {
            holes += TopExp_Explorer(it.Current(), TopAbs_EDGE).Current().Orientation() !=
                     TopAbs_INTERNAL;
            ShapeMap vertices;
            TopExp::MapShapes(it.Current(), TopAbs_VERTEX, vertices);
            for (int v = 1; v <= vertices.Extent(); ++v) {
                if (known.Contains(vertices(v))) ++tips;
                known.Add(vertices(v));
            }
        }
        for (TopExp_Explorer it(face, TopAbs_EDGE); it.More(); it.Next()) {
            const TopoDS_Edge edge = TopoDS::Edge(it.Current());
            const BRepAdaptor_Curve curve(edge);
            const double first = curve.FirstParameter(), last = curve.LastParameter();
            const gp_Pnt from = BRep_Tool::Pnt(TopExp::FirstVertex(edge)),
                         to = BRep_Tool::Pnt(TopExp::LastVertex(edge));
            gap =
                std::max({gap, curve.Value(first).Distance(from), curve.Value(last).Distance(to)});
            if (edge.Orientation() == TopAbs_INTERNAL) { // a line in the face
                for (int k = 1; k < 64; k += 2)
                    inside.push_back(curve.Value(first + (last - first) * k / 64));
                continue;
            }
            const int n = curve.GetType() == GeomAbs_Line ? 1 : 3000;
            gp_Pnt a = curve.Value(first);
            for (int k = 1; k <= n; ++k) {
                const gp_Pnt b = curve.Value(first + (last - first) * k / n);
                const bool isReversed = edge.Orientation() == TopAbs_REVERSED;
                lines.emplace_back(isReversed ? b : a, isReversed ? a : b);
                if (n > 1) curves += a.Distance(b);
                a = b;
            }
        }
        for (TopExp_Explorer it(face, TopAbs_VERTEX, TopAbs_EDGE); it.More(); it.Next())
            gap = std::max(gap, std::abs(BRep_Tool::Pnt(TopoDS::Vertex(it.Current())).Z()));
        for (const auto& [a, b] : lines) area += 0.5 * (a.X() * b.Y() - a.Y() * b.X());
        if (area < 0)
            for (auto& [a, b] : lines) std::swap(a, b);
        area = std::abs(area);
    }

    /// How often the edges run around this place: once if it is in the face, else not at all.
    int windingAt(const gp_Pnt& p) const
    {
        int winding = 0;
        for (const auto& [a, b] : lines) {
            if ((a.Y() > p.Y()) == (b.Y() > p.Y())) continue;
            const double t = (p.Y() - a.Y()) / (b.Y() - a.Y());
            if (a.X() + t * (b.X() - a.X()) > p.X()) winding += b.Y() > a.Y() ? 1 : -1;
        }
        return winding;
    }
};

/// Whether no place belongs to two faces, no wire leaves its face, and the edges end less than h
/// from their vertices. Open CASCADE misses the intersection of two curves now and then.
bool areValid(const std::vector<Outline>& outlines, double h)
{
    for (const Outline& outline : outlines) {
        if (outline.gap > h) return false;
        for (const gp_Pnt& p : outline.inside)
            if (outline.windingAt(p) != 1) return false;
        for (std::size_t k = 0; k < outline.lines.size(); k += outline.curves > 0 ? 97 : 1) {
            const auto [a, b] = outline.lines[k];
            const gp_Vec along(a, b);
            if (along.Magnitude() == 0) continue;
            const gp_Vec left = 1e-5 / along.Magnitude() * gp_Vec(-along.Y(), along.X(), 0);
            for (const double side : {1, -1}) {
                int sum = 0;
                for (const Outline& other : outlines) {
                    const int winding = other.windingAt(a.Translated(0.5 * along + side * left));
                    if (winding < 0) return false;
                    sum += winding;
                }
                if (sum > 1) return false;
            }
        }
    }
    return true;
}

/// Puts the faces somewhere, triangulates them with any h, and checks the triangles of each face.
/// `finest`: how much smaller h may be in one place than elsewhere. If there are cusps, the mesh
/// may end before them.
void checkFaces(Random& random, const std::vector<TopoDS_Face>& shapes, double finest = 1e-7,
                bool haveCusps = false)
{
    // A place in space, a size, and which way they are turned. No gap gets smaller than 1e-6, since
    // for Open CASCADE everything that is closer than 1e-7 is in one place.
    gp_Trsf scaled, turned, moved, mirrored;
    const double scale = random.oneIn(2) ? 1 : random.size(0.1, 1e4);
    scaled.SetScale(gp_Pnt(0, 0, 0), scale);
    const gp_Dir axis(random.number(-1, 1), random.number(-1, 1), random.number(0.1, 1));
    if (random.oneIn(2)) turned.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), axis), random.number(0, 6));
    if (random.oneIn(2)) moved.SetTranslation(gp_Vec(9 * scale, -5 * scale, 7 * scale));
    if (random.oneIn(4)) mirrored.SetMirror(gp_Ax2(gp_Pnt(0, 0, 0), axis));
    // Sometimes they are made far away from there, and have a location that brings them back.
    gp_Trsf away;
    if (random.oneIn(4))
        away.SetTranslation(scale * random.size(1, 1e5) *
                            gp_Vec(random.number(-1, 1), random.number(-1, 1), 0.5));
    const TopLoc_Location back(away.Inverted());
    TopoDS_Compound all;
    BRep_Builder builder;
    builder.MakeCompound(all);
    for (const TopoDS_Face& face : shapes) builder.Add(all, face);
    BRepBuilderAPI_Transform placed(all, away * moved * turned * mirrored * scaled, true);
    std::vector<MaterialFace> faces;
    std::vector<Outline> outlines;
    for (const TopoDS_Face& face : shapes) {
        const TopoDS_Shape shape = placed.ModifiedShape(face).Moved(back);
        faces.push_back(
            {TopoDS::Face(random.oneIn(3) ? shape.Reversed() : shape), int(faces.size()) + 1});
        outlines.emplace_back(face);
    }

    // A number, or a function that is not more than that.
    const double h = scale * random.size(0.02, 3),
                 low = h * random.size(random.oneIn(2) ? finest : 0.05, 1);
    const bool isFunction = random.oneIn(3);
    TriMesh mesh;
    try {
        const std::vector<Point3> points = sampleFaces(faces, h).points; // the first is a vertex
        const Point3 fine = random.oneIn(2) ? points[0] : random.oneOf(points);
        const auto size = [=](Point3 p) { return std::min(h, low + 0.3 * length(p, fine)); };
        mesh = isFunction ? triangulate(faces, size) : triangulate(faces, h);
    } catch (const Error& e) {
        EXPECT_FALSE(areValid(outlines, low / scale)) << e.what();
        return;
    }

    struct Region {
        std::set<int> points;
        std::set<std::pair<int, int>> edges;
        int triangles = 0;
    };
    std::map<int, Region> regions;
    for (std::size_t t = 0; t < mesh.triangles.size(); ++t) {
        Region& region = regions[mesh.matID[t]];
        ++region.triangles;
        for (int i = 0; i < 3; ++i) {
            const int a = mesh.triangles[t][i], b = mesh.triangles[t][(i + 1) % 3];
            region.points.insert(a);
            region.edges.insert(std::minmax(a, b));
        }
    }
    std::map<int, double> found = areas(mesh);
    for (std::size_t k = 0; k < outlines.size(); ++k) {
        const int mat = faces[k].matID;
        const Outline& outline = outlines[k];
        const Region& region = regions[mat];
        const int euler = int(region.points.size()) - int(region.edges.size()) + region.triangles;
        if (!haveCusps && outline.tips == 0) {
            EXPECT_EQ(euler, 1 - outline.holes);
        }
        // Between a curve and a chord there is no more than if the curve were half a circle. And
        // Open CASCADE once made a vertex far outside of the plane, with a tolerance of 2.
        const double area = found[mat] / scale / scale, loose = 1e-6 + 10 * outline.gap;
        EXPECT_NEAR(area, outline.area, 0.16 * h / scale * outline.curves + loose);
        EXPECT_LE(area, 1.35 * outline.area + loose);
    }
    // The edges that Open CASCADE finds may leave the plane by their tolerance.
    const Point3 n = normalOf(faces[0].face), o = mesh.points[0];
    for (Point3& p : mesh.points) {
        const double height = (p.x - o.x) * n.x + (p.y - o.y) * n.y + (p.z - o.z) * n.z;
        p = {p.x - height * n.x, p.y - height * n.y, p.z - height * n.z};
    }
    checkMesh(mesh, areaOf(mesh), ANY, n);
}

TEST(RandomFaces, PlatesWithHoles)
{
    runCases(60, [](Random& random) {
        // Shapes in a square pattern, some of them almost touching each other.
        const double gap = random.size(1e-5, 0.3);
        const int n = 1 + random.below(3);
        std::vector<TopoDS_Wire> holes;
        std::vector<TopoDS_Face> faces;
        for (int k = 0; k < n * n; ++k) {
            if (random.oneIn(4)) continue;
            holes.push_back(anyWire(random, k % n + 0.5, k / n + 0.5, 0.5 * (1 - gap)));
            if (random.oneIn(3)) faces.push_back(faceOf(holes.back())); // one that is filled
        }
        faces.push_back(faceOf(rectangleWire(0, 0, n, n), holes));
        checkFaces(random, faces);
    });
}

TEST(RandomFaces, Partitions)
{
    runCases(60, [](Random& random) {
        // Open CASCADE divides shapes that overlap.
        NCollection_List<TopoDS_Shape> shapes;
        for (int k = 2 + random.below(4); k > 0; --k)
            shapes.Append(faceOf(anyWire(random, random.number(-0.7, 0.7), random.number(-0.7, 0.7),
                                         random.number(0.1, 1))));
        BRepAlgoAPI_BuilderAlgo fuse;
        fuse.SetArguments(shapes);
        fuse.Build();
        ASSERT_FALSE(fuse.HasErrors());
        std::vector<TopoDS_Face> faces;
        for (TopExp_Explorer it(fuse.Shape(), TopAbs_FACE); it.More(); it.Next())
            if (faces.empty() || !random.oneIn(5)) faces.push_back(TopoDS::Face(it.Current()));
        for (const TopoDS_Face& face : faces)
            if (!BRepCheck_Analyzer(face).IsValid()) return;
        checkFaces(random, faces, 1e-3); // the curves do not meet exactly
    });
}

TEST(RandomFaces, SectionsOfSolids)
{
    runCases(40, [](Random& random) {
        // Solids that may overlap divide a plane. Open CASCADE finds the curves in which they meet.
        const TopoDS_Face plane = BRepBuilderAPI_MakeFace(XY, -1.5, 1.5, -1.5, 1.5);
        NCollection_List<TopoDS_Shape> shapes;
        shapes.Append(plane);
        for (int k = 1 + random.below(4); k > 0; --k) shapes.Append(anySolid(random));
        BRepAlgoAPI_BuilderAlgo fuse;
        fuse.SetArguments(shapes);
        fuse.Build();
        ASSERT_FALSE(fuse.HasErrors());
        std::vector<TopoDS_Face> faces;
        for (NCollection_List<TopoDS_Shape>::Iterator it(fuse.Modified(plane)); it.More();
             it.Next())
            faces.push_back(TopoDS::Face(it.Value()));
        if (faces.empty()) return; // no solid is there
        checkFaces(random, faces, 1e-3);
    });
}

TEST(RandomSolids, CutAndJoined)
{
    runCases(60, [](Random& random) {
        TopoDS_Shape shape = anySolid(random);
        for (int k = random.below(4); k > 0; --k) {
            const TopoDS_Shape other = anySolid(random);
            TopoDS_Shape result;
            switch (random.below(4)) {
            case 0: result = BRepAlgoAPI_Cut(shape, other); break;
            case 1: result = BRepAlgoAPI_Common(shape, other); break;
            case 2: result = BRepAlgoAPI_Fuse(shape, other); break;
            default: { // several solids that share faces
                NCollection_List<TopoDS_Shape> both;
                both.Append(shape);
                both.Append(other);
                BRepAlgoAPI_BuilderAlgo fuse;
                fuse.SetArguments(both);
                fuse.Build();
                result = fuse.Shape();
            }
            }
            if (!result.IsNull() && !facesOf(result).empty()) shape = result;
        }
        if (!BRepCheck_Analyzer(shape).IsValid()) return; // Open CASCADE made a mistake

        const double h = random.size(0.03, 1);
        const Point3 fine{random.number(-1, 1), random.number(-1, 1), random.number(-1, 1)};
        const bool isFunction = random.oneIn(3);
        TriMesh mesh;
        try {
            const auto size = [&](Point3 p) { return h * (0.2 + 0.5 * norm(p - fine)); };
            mesh = isFunction ? triangulate(shape, size) : triangulate(shape, h);
        } catch (const Error& e) {
            // Sometimes the curves of Open CASCADE are full of loops near a pole, or do not end
            // where they should. Then the tolerance of the edges or of the vertices is large.
            const double tolerance = std::max(BRep_Tool::MaxTolerance(shape, TopAbs_EDGE),
                                              BRep_Tool::MaxTolerance(shape, TopAbs_VERTEX));
            EXPECT_GT(tolerance, 1e-3) << e.what();
            return;
        }
        checkSurface(mesh, ANY, true);
        const std::map<int, double> found = areas(mesh);
        const double largest = *std::max_element(mesh.h.begin(), mesh.h.end());
        for (const MaterialFace& f : facesOf(shape)) {
            // Triangles are plane, and so are the pieces of the edges.
            GProp_GProps edges;
            BRepGProp::LinearProperties(f.face, edges);
            const double area = areaOf(f.face), error = 0.15 * area + 0.12 * largest * edges.Mass();
            const auto it = found.find(f.matID);
            EXPECT_NEAR(it == found.end() ? 0 : it->second, area, error) << "face " << f.matID;
        }
        checkSolids(mesh, shape, 0.15 * largest);
    });
}

TEST(RandomFaces, ThinLayers)
{
    runCases(100, [](Random& random) {
        const int kind = random.below(5);
        const double gap = random.size(1e-5, 0.3);
        const auto arcs = [&](double r) {
            return circleWire(r, 1 + random.below(5), random.number(0, 2 * PI));
        };
        const auto wave = [&](double height, double shift) {
            // Through points at x = 0, 1, ...
            const Handle(TColgp_HArray1OfPnt) points = new TColgp_HArray1OfPnt(1, 6);
            for (int k = 0; k < 6; ++k)
                points->SetValue(k + 1, gp_Pnt(k, (k % 2 ? height : -height) + shift, 0));
            GeomAPI_Interpolate curve(points, false, 1e-9);
            curve.Perform();
            return TopoDS_Edge(BRepBuilderAPI_MakeEdge(curve.Curve()));
        };
        std::vector<TopoDS_Face> faces;
        TopoDS_Wire outline; // of a shape with cusps
        if (kind == 0) {     // a crescent, whose tips meet in one point
            const TopoDS_Vertex tip = vertexAt(1, 0);
            const auto circle = [&](double r) {
                const gp_Ax2 axes(gp_Pnt(1 - r, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0));
                return wireOf({BRepBuilderAPI_MakeEdge(gp_Circ(axes, r), tip, tip)});
            };
            const TopoDS_Wire inner = circle(1 - gap);
            outline = circle(1);
            faces = {faceOf(outline, {inner})};
            if (random.oneIn(2)) faces.push_back(faceOf(inner));
        }
        if (kind == 1) { // rings, one in the other
            const TopoDS_Wire outer = arcs(1), middle = arcs(1 - gap), inner = arcs((1 - gap) / 2);
            faces = {faceOf(outer, {middle}), faceOf(middle, {inner})};
        }
        if (kind == 2) { // a wavy layer
            const double height = random.number(0, 1);
            const TopoDS_Edge low = wave(height, 0), high = wave(height, gap);
            const gp_Pnt a(0, -height, 0), b(0, gap - height, 0), c(5, height, 0),
                d(5, gap + height, 0);
            faces = {faceOf(wireOf({low, line(c, d), high, line(b, a)}))};
        }
        if (kind == 3) { // a lens, perhaps with one flat side
            const TopoDS_Vertex a = vertexAt(-1, 0), b = vertexAt(1, 0);
            const auto side = [&](double height) {
                return height == 0 ? BRepBuilderAPI_MakeEdge(a, b).Edge()
                                   : arcBetween(a, {0, height, 0}, b);
            };
            const double height = random.oneIn(3) ? 0 : random.number(-0.7, 0.7);
            outline = wireOf({side(height), side(height + gap)});
            faces = {faceOf(outline)};
        }
        if (kind == 4) { // a drop with a single edge, which starts and ends in the cusp
            const double open = random.oneIn(2) ? 0 : gap;
            const std::vector<gp_Pnt> points{{0, 0, 0},
                                             {random.number(0.1, 0.5), open, 0},
                                             {1, random.number(0.1, 0.7), 0},
                                             {1, random.number(-0.7, -0.1), 0},
                                             {random.number(0.1, 0.5), -open, 0},
                                             {0, 0, 0}};
            outline = wireOf({BRepBuilderAPI_MakeEdge(bezier(points))});
            faces = {faceOf(outline)};
        }
        if (!outline.IsNull() && random.oneIn(2)) { // a hole for it in a plate, filled or not
            const TopoDS_Face plate = faceOf(rectangleWire(-1.5, -1.5, 1.5, 1.5), {outline});
            if (random.oneIn(2))
                faces.push_back(plate);
            else
                faces = {plate};
        }
        checkFaces(random, faces, 1e-7, !outline.IsNull());
    });
}

} // namespace

TEST(RandomFaces, AnyNumbers)
{
    // Faces of any size, at any distance from the origin, and any h. See Random.AnyNumbers.
    runCases(500, [](Random& random) {
        const double size = random.size(1e-40, 1e32),
                     far = random.oneIn(3) ? 0 : size * random.size(1, 1e18);
        const gp_Pnt o(far * random.number(-1, 1), random.oneIn(2) ? 0 : far, 0);
        const bool isTilted = random.oneIn(2);
        const gp_Ax2 axes = isTilted ? gp_Ax2(o, gp_Dir(0.3, -0.5, 0.8), gp_Dir(0.8, 0, -0.3))
                                     : gp_Ax2(o, gp_Dir(0, 0, 1));
        // Two halves of an ellipse: as one face, or the first one alone, or both with a line
        // between them. The vertices may be a little off the curves.
        const double flat = random.number(0.3, 1), shift = random.oneIn(2) ? 0 : 1e-8;
        const Handle(Geom_Curve) curve = new Geom_Ellipse(axes, size, flat * size);
        const gp_Pnt p = curve->Value(0), q = curve->Value(PI);
        const auto vertex = [&](const gp_Pnt& at) {
            TopoDS_Vertex v;
            BRep_Builder().MakeVertex(v, at.Translated(shift * gp_Vec(axes.Direction())), 1e-7);
            return v;
        };
        const TopoDS_Vertex a = vertex(p), b = vertex(q);
        const TopoDS_Edge first = rawEdge(curve, 0, PI, a, b),
                          second = rawEdge(curve, PI, 2 * PI, b, a);
        const auto faceOf = [&](const std::vector<TopoDS_Shape>& edges) {
            TopoDS_Face face;
            BRep_Builder().MakeFace(face, new Geom_Plane(gp_Pln(gp_Ax3(axes))), 1e-7);
            BRep_Builder().Add(face, rawWire(edges));
            return face;
        };
        std::vector<MaterialFace> faces{{faceOf({first, second}), 1}};
        double area = PI * flat * size * size;
        if (p.Distance(q) > 0 && random.oneIn(2)) {
            const TopoDS_Edge line =
                rawEdge(new Geom_Line(q, gp_Dir(gp_Vec(q, p))), 0, q.Distance(p), b, a);
            faces = {{faceOf({first, line}), 1}};
            if (random.oneIn(2))
                area *= 0.5;
            else
                faces.push_back({faceOf({second, line.Reversed()}), 2});
        }

        const double h = std::max(size / 30, random.oneIn(4) ? random.size(1e-35, 1e35)
                                                             : size * random.size(0.05, 5));
        const double largest = far + size;
        const bool mustWork = size > 1e-3 && largest < 1e29 && size > 1e-7 * largest && h < 1e30;
        try {
            const TriMesh mesh = random.oneIn(2) ? triangulate(faces, h)
                                                 : triangulate(faces, [h](Point3) { return h; });
            if (!mustWork) return;
            EXPECT_LT(areaOf(mesh), 1.001 * area);
            EXPECT_GT(areaOf(mesh), (h < size ? 0.8 : 0.2) * area);
            EXPECT_EQ(std::count(mesh.matID.begin(), mesh.matID.end(), 2) > 0, faces.size() == 2);
        } catch (const Error& e) {
            EXPECT_FALSE(mustWork) << e.what();
        }
    });
}
