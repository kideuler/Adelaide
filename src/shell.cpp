#include "shell.hpp"
#include "cad.hpp"
#include "middle.hpp"
#include "patchwork.hpp"
#include "stop.hpp"
#include "striptree.hpp"
#include "triangulate.hpp"

#include <BRepAdaptor_Surface.hxx>
#include <BRep_Tool.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_Curve.hxx>
#include <NCollection_Array1.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>
#include <Standard_NoSuchObject.hxx>
#include <Standard_OutOfMemory.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Pnt2d.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <optional>
#include <set>

namespace adelaide::detail {
namespace {

Vec2 toVec2(const gp_Pnt2d& p) { return {p.X(), p.Y()}; }

UvSurface uvSurfaceOf(const TopoDS_Face& face)
{
    const auto surface = std::make_shared<const BRepAdaptor_Surface>(face, false);
    return [surface](Vec2 x) {
        checkStop();
        gp_Pnt p;
        gp_Vec du, dv;
        try {
            surface->D1(x.x, x.y, p, du, dv);
            if (du.Crossed(dv).Magnitude() > 1e-12 * (du.SquareMagnitude() + dv.SquareMagnitude()))
                return SurfacePoint{toPoint3(p), toPoint3(du), toPoint3(dv)};
        } catch (const Standard_OutOfMemory&) {
            throw;
        } catch (const Standard_Failure&) { // it has none there
            p = surface->Value(x.x, x.y);
        }
        return SurfacePoint{toPoint3(p)};
    };
}

/// The place near x where the surface is closest to p. Nothing if that is not so near, or beside a
/// pole.
std::optional<Vec2> closestTo(const UvSurface& surface, Point3 p, Vec2 x)
{
    constexpr int MOST_STEPS = 10;
    const SurfacePoint start = surface(x);
    SurfacePoint here = start;
    const Vec2 from = x;
    for (int step = 0; step < MOST_STEPS; ++step) {
        const Metric m(here.du, here.dv);
        const Point3 way = p - here.p;
        const double along = dot(way, here.du), across = dot(way, here.dv),
                     width = m.E * m.G - m.F * m.F;
        if (!(width > 1e-12 * m.E * m.G)) return {};
        const Vec2 next =
            x + 1 / width * Vec2{m.G * along - m.F * across, m.E * across - m.F * along};
        const SurfacePoint there = surface(next);
        const double before = norm(way), after = norm(p - there.p);
        if (!(after < before)) break;
        x = next;
        here = there;
        if (after > 0.99 * before) break;
    }
    // Is the way there about as long in space as the derivatives tell at both of its ends?
    const Vec2 way = x - from;
    const double length = 1.25 * norm(here.p - start.p);
    if (Metric(start.du, start.dv).of(way) > length * length ||
        Metric(here.du, here.dv).of(way) > length * length)
        return {};
    return x;
}

/// In how many parts to divide the range of a parameter to see what a surface is like. The knots
/// are where its smooth parts end.
double partsIn(const NCollection_Array1<double>& knots, double from, double to)
{
    int parts = 1;
    for (int k = knots.Lower(); k <= knots.Upper(); ++k) parts += knots(k) > from && knots(k) < to;
    return std::clamp(2 * parts, 4, 64);
}

/// Whether two lines cross, cover or touch each other other than with a common end.
bool isInTheWay(const std::vector<Vec2>& points, const Segment& s, const Segment& t)
{
    for (const auto& [x, p] : {std::pair{s.a, s.b}, {s.b, s.a}})
        for (const auto& [y, q] : {std::pair{t.a, t.b}, {t.b, t.a}})
            if (x == y)
                return orient(points[x], points[p], points[q]) == 0 &&
                       dot(points[p] - points[x], points[q] - points[x]) > 0;
    const Vec2 a = points[s.a], b = points[s.b], c = points[t.a], d = points[t.b];
    const auto areApart = [](double x, double y) { return (x > 0 && y > 0) || (x < 0 && y < 0); };
    const double toC = orient(a, b, c), toD = orient(a, b, d);
    if (areApart(toC, toD) || areApart(orient(c, d, a), orient(c, d, b))) return false;
    if (toC != 0 || toD != 0) return true;
    const double length2 = dot(b - a, b - a), atC = dot(c - a, b - a), atD = dot(d - a, b - a);
    return std::max(atC, atD) >= 0 && std::min(atC, atD) <= length2;
}

/// Tells in terms of the CAD model what is wrong with a face.
Error explain(const Error& e, int face, bool areSeveral)
{
    std::string what = areSeveral ? "faces[" + std::to_string(face) + "]: " : "";
    if (e.code() == ErrorCode::Crossing && e.edges().size() >= 2)
        what += nameOf(e.edges()[0]) + " crosses or covers " + nameOf(e.edges()[1]);
    else if (e.code() == ErrorCode::WrongLoops || e.code() == ErrorCode::OpenBoundary)
        what += "the wires do not enclose a domain";
    else
        return {e.code(), what + e.what(), e.edges()};
    what += " in the (u, v) plane of the surface";
    if (e.code() == ErrorCode::WrongLoops && !e.edges().empty())
        what += ": the one with " + nameOf(e.edges()[0]) +
                " runs the wrong way or lies outside the others";
    return {e.code() == ErrorCode::Crossing ? e.code() : ErrorCode::WrongLoops,
            what + " (ShapeFix_Face may help)", e.edges()};
}

/// The area inside of a part of the (u, v) plane, < 0 if its loops run clockwise.
double areaOf(const Part& part)
{
    double area = 0;
    for (const Segment& s : part.segments)
        area += 0.5 * s.side *
                cross(part.points[s.a] - part.points[0], part.points[s.b] - part.points[0]);
    return area;
}

/// Faces that are joined where they share edges. For each face these are lines in the (u, v) plane
/// of its surface.
class Shell {
public:
    /// `sizes` are those that the caller wants.
    Shell(const std::vector<MaterialFace>& faces, const Sizes& sizes, const Options& options);

    /// The faces between few points on their edges.
    Patchwork outline() const;
    /// See Cutter.
    Patchwork cut(const Sizes& sizes, const std::vector<Tip>& tips,
                  std::vector<Sample>& surprises) const;

private:
    /// An edge as a face uses it. At a pole it is a straight line, else a curve.
    struct Use {
        int edge = 0;           ///< its number, or 0 if the face has none at a pole
        int side = 0;           ///< 1 if the face is on its left, -1 on its right, 0 on both sides
        int start = 0, end = 0; ///< points of the face
        opencascade::handle<Geom2d_Curve> curve;
        double first = 0, last = 0;         ///< parameters where the edge starts and ends
        std::shared_ptr<const Ruler> ruler; ///< if they do not run along with those of the edge
        UvSurface surface; ///< if the curve has to be moved on it to where the edge is in space
        bool isStraight = false;
        bool isAtPole = false;
    };
    struct Face {
        UvSurface surface;
        std::vector<Vec2> points; ///< its vertices. At a seam or at a pole one has several.
        std::vector<int> places;
        std::vector<Use> uses;
        Vec2 size; ///< of the box around it
        double width = 1, height = 1;
        int matID = 0;
        bool isReversed = false; ///< then the loops run clockwise
    };
    /// A point on an edge, and the piece from there to the next one.
    struct Node {
        double along; ///< the edge
        int place;
        int halvings = 0;
        bool isCoarse = false; ///< the piece needs another point
    };
    /// All edges, cut into pieces.
    struct Cuts {
        std::vector<std::unique_ptr<CadEdge>> edges; ///< by number. Some are not used.
        std::vector<std::vector<Node>> nodes;        ///< the last one of an edge has no piece
        std::vector<Place> places;
        std::size_t most =
            0; ///< so many places are enough to tell that pieces cannot be kept apart
    };
    /// A face between straight lines.
    struct Polygon {
        Part part;
        std::vector<std::pair<int, int>> pieces; ///< for each segment: the use, and the node
    };

    static constexpr int CHECKS = 4; ///< at so many places on an edge
    bool isSamePlace(const Cuts& cuts, int a, int b, double near) const;
    void requireCommonEdges(const Cuts& cuts) const;
    void addFace(const MaterialFace& face, const Cuts& cuts);
    void match(Use& use, const UvSurface& surface, const TopoDS_Edge& edge,
               const CadEdge& curve) const;
    int pointAt(Face& face, int place, Vec2 x) const;
    void closeGaps(Face& face) const;
    void addVertices(Face& face, const TopoDS_Face& shape, Vec2 low) const;
    Cuts start(const Sizes& sizes) const;
    Vec2 uvAt(const Use& use, const CadEdge& edge, double along) const;
    Polygon polygonOf(const Face& face, const Cuts& cuts) const;
    std::function<Vec2(double)> curveOf(const Face& face, const Cuts& cuts, const Polygon& polygon,
                                        int k) const;
    bool isCutOff(const Face& face, const Cuts& cuts, const Polygon& polygon, int k, int i) const;
    std::vector<int> coarseOnes(const Face& face, const Cuts& cuts, const Polygon& polygon) const;
    bool mark(Cuts& cuts, int edge, int node) const;
    void halve(Cuts& cuts, int edge) const;
    void separate(Cuts& cuts, std::vector<bool>& isOpen, std::vector<bool>& isNew) const;
    Patchwork assemble(Cuts cuts) const;

    ShapeMap edges_, vertices_;
    std::vector<Point3> points_;               // the vertices
    std::vector<int> first_;                   // of the vertices in the same place
    std::vector<bool> isUsed_, isAtPole_;      // edges
    std::vector<std::vector<int>> neighbours_; // the faces that use an edge
    std::vector<Face> faces_;
    Sizes sizes_;
    int maxHalvings_;
};

Shell::Shell(const std::vector<MaterialFace>& faces, const Sizes& sizes, const Options& options)
    : sizes_(sizes), maxHalvings_(options.maxHalvings)
{
    if (faces.empty()) throw Error(ErrorCode::InvalidInput, "there are no faces");
    ShapeMap shapes;
    for (const MaterialFace& f : faces) {
        requireSurface(f.face);
        const int count = shapes.Extent(), index = shapes.Add(f.face);
        if (index <= count)
            throw Error(ErrorCode::WrongLoops, "faces[" + std::to_string(index - 1) +
                                                   "] and faces[" + std::to_string(count) +
                                                   "] are the same one (facesOf gives each once)");
        TopExp::MapShapes(f.face, TopAbs_EDGE, edges_);
        TopExp::MapShapes(f.face, TopAbs_VERTEX, vertices_);
    }
    double largest = 0, least = HUGE_LENGTH;
    for (int i = 1; i <= vertices_.Extent(); ++i) {
        const Point3 p = placeOf(vertices_(i));
        points_.push_back(p);
        first_.push_back(i - 1);
        largest = std::max({largest, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
        least = std::min(least, sizes_(p));
    }
    requireExact(largest, least);
    isUsed_.resize(edges_.Extent() + 1, false);
    isAtPole_ = isUsed_;
    neighbours_.resize(isUsed_.size());
    for (const MaterialFace& f : faces)
        for (TopExp_Explorer it(f.face.Oriented(TopAbs_FORWARD), TopAbs_EDGE); it.More();
             it.Next()) {
            if (it.Current().Orientation() == TopAbs_EXTERNAL) continue;
            const int id = edges_.FindIndex(it.Current());
            isAtPole_[id] = BRep_Tool::Degenerated(TopoDS::Edge(it.Current()));
            isUsed_[id] = !isAtPole_[id];
        }

    // Open CASCADE takes what is closer than this for the same place.
    const Cuts all = start(sizes_);
    for (std::size_t id = 1; id < all.edges.size(); ++id) {
        if (!isUsed_[id] || all.edges[id]->curve.length() > Precision::Confusion()) continue;
        isUsed_[id] = false;
        isAtPole_[id] = true;
        const int a = first_[all.nodes[id].front().place], b = first_[all.nodes[id].back().place];
        for (int& first : first_)
            if (first == b) first = a;
    }
    for (const MaterialFace& f : faces) addFace(f, all);
    requireCommonEdges(all);
}

/// Whether two edges are so close to each other everywhere.
bool Shell::isSamePlace(const Cuts& cuts, int a, int b, double near) const
{
    const EdgeCurve &curve = cuts.edges[a]->curve, &other = cuts.edges[b]->curve;
    if (std::abs(curve.length() - other.length()) > 1e-2 * curve.length()) return false;
    std::array<double, CHECKS> onA, onB;
    for (int k = 0; k < CHECKS; ++k) {
        onA[k] = spread(k + 1, CHECKS + 1) * curve.length();
        onB[k] = other.closestTo(curve.at(onA[k]));
        if (norm(other.at(onB[k]) - curve.at(onA[k])) > near) return false;
    }
    // That can be right if they are the two sides of a narrow face. The way across that is short.
    for (const int f : neighbours_[a])
        for (const Use& s : faces_[f].uses)
            for (const Use& t : faces_[f].uses) {
                if (s.edge != a || t.edge != b) continue;
                bool isNarrow = true;
                for (int k = 0; k < CHECKS && isNarrow; ++k) {
                    const Vec2 middle =
                        0.5 * (uvAt(s, *cuts.edges[a], onA[k]) + uvAt(t, *cuts.edges[b], onB[k]));
                    isNarrow = norm(faces_[f].surface(middle).p - curve.at(onA[k])) <= near;
                }
                if (isNarrow) return false;
            }
    return true;
}

/// Throws Crossing if two edges are in the same place: the mesh would be torn apart there.
void Shell::requireCommonEdges(const Cuts& cuts) const
{
    struct Known {
        double key; ///< depends on where the edge is, but not on where it starts if it is a circle
        int edge;
        double tolerance;
    };
    std::vector<Known> all;
    double most = 0;
    for (int id = 1; id < int(isUsed_.size()); ++id) {
        if (!isUsed_[id]) continue;
        const EdgeCurve& curve = cuts.edges[id]->curve;
        const double tolerance =
            std::min(BRep_Tool::Tolerance(TopoDS::Edge(edges_(id))), 1e-3 * curve.length());
        Point3 middle;
        for (int k = 0; k < CHECKS; ++k)
            middle = middle + 1.0 / CHECKS * curve.at((k + 0.5) / CHECKS * curve.length());
        all.push_back({dot(middle, {0.57, 0.31, 0.76}), id, tolerance});
        most = std::max(most, tolerance);
    }
    std::sort(all.begin(), all.end(), [](const Known& a, const Known& b) { return a.key < b.key; });
    for (std::size_t i = 0; i < all.size(); ++i)
        for (std::size_t j = i + 1; j < all.size() && all[j].key - all[i].key <= 2 * most; ++j) {
            const auto [a, b] = std::minmax(all[i].edge, all[j].edge);
            if (isSamePlace(cuts, a, b, all[i].tolerance + all[j].tolerance))
                throw Error(ErrorCode::Crossing,
                            nameOf(a) + " and " + nameOf(b) +
                                " are in the same place, but the faces have to share one edge "
                                "there (BRepBuilderAPI_Sewing may help)",
                            {a, b});
        }
}

/// The number of a point of the face that is at x or almost, above this place.
int Shell::pointAt(Face& face, int place, Vec2 x) const
{
    for (std::size_t k = 0; k < face.points.size(); ++k) {
        const Vec2 d = face.points[k] - x;
        if (face.places[k] == place && std::abs(d.x) <= 1e-3 * face.size.x &&
            std::abs(d.y) <= 1e-3 * face.size.y)
            return int(k);
    }
    face.points.push_back(x);
    face.places.push_back(place);
    return int(face.points.size()) - 1;
}

/// Makes sure that the curve of an edge in the (u, v) plane is where its curve in space is, at the
/// same time.
void Shell::match(Use& use, const UvSurface& surface, const TopoDS_Edge& edge,
                  const CadEdge& line) const
{
    const double length = line.curve.length();
    const auto gap = [&] {
        double most = 0;
        for (int k = 0; k < CHECKS; ++k) {
            const double along = spread(k + 1, CHECKS + 1) * length;
            most = std::max(most, norm(surface(uvAt(use, line, along)).p - line.curve.at(along)));
        }
        return most;
    };
    const double tolerance = 2 * BRep_Tool::Tolerance(edge), h = sizes_(line.curve.at(length / 2)),
                 before = gap();
    if (BRep_Tool::SameParameter(edge) && before <= std::min(tolerance, 1e-4 * length)) return;
    // Their parameters do not run along with each other. But they have the same length.
    auto ruler = std::make_shared<Ruler>(use.first);
    ruler->extend([&](double t) { return surface(toVec2(use.curve->Value(t))).p; }, use.last,
                  sizes_);
    use.ruler = std::move(ruler);
    double now = gap();
    if (now > before) {
        use.ruler.reset();
        now = before;
    }
    if (now > 1e-4 * length && now <= std::max(tolerance, h)) {
        // The curves are apart. Move the one in the (u, v) plane, if it is easy to tell where to.
        constexpr int LOOKS = 32;
        bool isEasy = true;
        for (int k = 0; k < LOOKS && isEasy; ++k) {
            const double along = spread(k + 1, LOOKS + 1) * length;
            isEasy = closestTo(surface, line.curve.at(along), uvAt(use, line, along)).has_value();
        }
        if (isEasy) {
            use.surface = surface;
            use.isStraight = false;
            now = gap();
        }
    }
    // The tolerance can be a large one if a conversion failed.
    if (!(now <= std::max(std::min(tolerance, 1e-3 * length), h)))
        failAtEdge(ErrorCode::SamplingFailed, use.edge,
                   "is not where its curve in the (u, v) plane of a face is (ShapeFix_Edge may "
                   "help)");
}

void Shell::addFace(const MaterialFace& f, const Cuts& cuts)
{
    Face face;
    face.surface = uvSurfaceOf(f.face);
    face.matID = f.matID;
    // A face that is INTERNAL in its solid must not pass that on to its edges. Those of one that is
    // REVERSED run clockwise. That tells which side of the surface the triangles are to face.
    face.isReversed = f.face.Orientation() == TopAbs_REVERSED;
    const TopoDS_Face shape =
        TopoDS::Face(f.face.Oriented(face.isReversed ? TopAbs_REVERSED : TopAbs_FORWARD));
    Vec2 low{HUGE_LENGTH, HUGE_LENGTH}, high = -1.0 * low;
    std::vector<std::array<Vec2, 2>> ends;
    for (TopExp_Explorer it(shape, TopAbs_EDGE); it.More(); it.Next()) {
        const TopoDS_Edge edge = TopoDS::Edge(it.Current());
        const TopAbs_Orientation orientation = edge.Orientation();
        if (orientation == TopAbs_EXTERNAL) continue;
        Use use;
        use.edge = edges_.FindIndex(edge);
        use.side = orientation == TopAbs_FORWARD ? 1 : orientation == TopAbs_REVERSED ? -1 : 0;
        // Only a seam has two curves, one for each direction. On a Moebius strip both uses have the
        // same direction.
        TopoDS_Edge way = edge;
        if (BRep_Tool::IsClosed(edge, shape)) {
            for (const Use& other : face.uses)
                if (other.edge == use.edge && other.side == use.side)
                    way = TopoDS::Edge(edge.Reversed());
        } else {
            const auto known =
                std::find_if(face.uses.begin(), face.uses.end(),
                             [&](const Use& other) { return other.edge == use.edge; });
            if (known != face.uses.end()) {
                known->side += use.side;
                continue;
            }
        }
        use.curve = BRep_Tool::CurveOnSurface(way, shape, use.first, use.last);
        if (use.curve.IsNull())
            failAtEdge(ErrorCode::SamplingFailed, use.edge,
                       "has no curve in the (u, v) plane of its face (ShapeFix_Edge may help)");
        use.isAtPole = isAtPole_[use.edge];
        use.isStraight =
            use.isAtPole ||
            Geom2dAdaptor_Curve(use.curve, use.first, use.last).GetType() == GeomAbs_Line;
        constexpr int LOOKS = 16;
        for (int k = 0; k <= LOOKS; ++k) {
            const double t = use.first + (use.last - use.first) * spread(k, LOOKS);
            const Vec2 x = toVec2(use.curve->Value(t));
            if (!(std::abs(x.x) <= HUGE_LENGTH && std::abs(x.y) <= HUGE_LENGTH))
                failAtEdge(ErrorCode::SamplingFailed, use.edge,
                           "is infinitely long in the (u, v) plane of its face");
            low = {std::min(low.x, x.x), std::min(low.y, x.y)};
            high = {std::max(high.x, x.x), std::max(high.y, x.y)};
            if (k == 0) ends.push_back({x, x});
            ends.back()[1] = x;
        }
        if (!use.isAtPole) match(use, face.surface, edge, *cuts.edges[use.edge]);
        face.uses.push_back(std::move(use));
    }
    if (face.uses.empty()) throw Error(ErrorCode::InvalidInput, "a face has no edges");
    face.size = high - low;

    for (std::size_t k = 0; k < face.uses.size(); ++k) {
        Use& use = face.uses[k];
        const TopoDS_Edge edge = TopoDS::Edge(edges_(use.edge).Oriented(TopAbs_FORWARD));
        const TopoDS_Vertex a = TopExp::FirstVertex(edge), b = TopExp::LastVertex(edge);
        if (a.IsNull() || b.IsNull()) failAtEdge(ErrorCode::SamplingFailed, use.edge, "has no end");
        use.start = pointAt(face, first_[vertices_.FindIndex(a) - 1], ends[k][0]);
        use.end = pointAt(face, first_[vertices_.FindIndex(b) - 1], ends[k][1]);
    }
    face.uses.erase(
        std::remove_if(face.uses.begin(), face.uses.end(),
                       [](const Use& use) { return use.isAtPole && use.start == use.end; }),
        face.uses.end());
    closeGaps(face);
    addVertices(face, shape, low);

    const BRepAdaptor_Surface surface(shape, false);
    switch (surface.GetType()) {
    case GeomAbs_Plane:
    case GeomAbs_Cylinder:
    case GeomAbs_Cone:
    case GeomAbs_Sphere:
    case GeomAbs_Torus: break; // they are simple enough
    default:
        NCollection_Array1<double> u(1, surface.NbUIntervals(GeomAbs_CN) + 1),
            v(1, surface.NbVIntervals(GeomAbs_CN) + 1);
        surface.UIntervals(u, GeomAbs_CN);
        surface.VIntervals(v, GeomAbs_CN);
        face.width = partsIn(u, low.x, high.x);
        face.height = partsIn(v, low.y, high.y);
    }
    for (const Use& use : face.uses)
        if (neighbours_[use.edge].empty() || neighbours_[use.edge].back() != int(faces_.size()))
            neighbours_[use.edge].push_back(int(faces_.size()));
    faces_.push_back(std::move(face));
}

/// A loop can end at a vertex and go on at another point above the same vertex. If this is not far
/// away, the curves do not meet exactly, and the two points become one. Or a program has left out
/// the edge at a pole: above the straight line between the points the surface never leaves the
/// vertex.
void Shell::closeGaps(Face& face) const
{
    std::vector<int> balance(face.points.size(), 0);
    for (const Use& use : face.uses) {
        balance[use.start] += use.side;
        balance[use.end] -= use.side;
    }
    for (std::size_t a = 0; a < balance.size(); ++a)
        for (std::size_t b = 0; b < balance.size() && balance[a] < 0; ++b) {
            if (balance[b] <= 0 || face.places[a] != face.places[b]) continue;
            const Point3 p = points_[face.places[a]];
            const Vec2 way = face.points[b] - face.points[a];
            double away = 0;
            for (const double t : {0.25, 0.5, 0.75})
                away = std::max(away, norm(face.surface(face.points[a] + t * way).p - p));
            const TopoDS_Vertex vertex = TopoDS::Vertex(vertices_(face.places[a] + 1));
            const double tolerance = BRep_Tool::Tolerance(vertex), h = sizes_(p);
            const bool isShort =
                std::abs(way.x) <= 0.05 * face.size.x && std::abs(way.y) <= 0.05 * face.size.y;
            if (isShort && away <= std::min(2 * tolerance, h)) {
                face.points[a] = face.points[a] + 0.5 * way;
                for (Use& use : face.uses) {
                    if (use.start == int(b)) use.start = int(a);
                    if (use.end == int(b)) use.end = int(a);
                }
            } else if (away <= std::min(10 * tolerance, 0.02 * h)) {
                Use use;
                use.side = 1;
                use.start = int(a);
                use.end = int(b);
                use.isStraight = use.isAtPole = true;
                face.uses.push_back(use);
            } else {
                continue;
            }
            ++balance[a];
            --balance[b];
        }
}

/// The mesh gets a point at each vertex in the middle of a face. `low` is the lower corner of the
/// box around the face.
void Shell::addVertices(Face& face, const TopoDS_Face& shape, Vec2 low) const
{
    for (TopExp_Explorer it(shape, TopAbs_VERTEX, TopAbs_EDGE); it.More(); it.Next()) {
        if (it.Current().Orientation() == TopAbs_EXTERNAL) continue;
        const TopoDS_Vertex vertex = TopoDS::Vertex(it.Current());
        const int place = first_[vertices_.FindIndex(vertex) - 1];
        try {
            pointAt(face, place, toVec2(BRep_Tool::Parameters(vertex, shape)));
        } catch (const Standard_NoSuchObject&) {
            // Nobody has noted where on the surface it is, for example where another solid touches
            // the face there.
            constexpr int LOOKS = 32;
            const auto away = [&](Vec2 x) { return norm(face.surface(x).p - points_[place]); };
            Vec2 x = low;
            for (int i = 0; i < LOOKS; ++i)
                for (int j = 0; j < LOOKS; ++j) {
                    const Vec2 next =
                        low + 1.0 / LOOKS * Vec2{(i + 0.5) * face.size.x, (j + 0.5) * face.size.y};
                    if (away(next) < away(x)) x = next;
                }
            x = closestTo(face.surface, points_[place], x).value_or(x);
            if (away(x) <= 2 * BRep_Tool::Tolerance(vertex)) pointAt(face, place, x);
        }
    }
}

/// The edges between their vertices and corners.
Shell::Cuts Shell::start(const Sizes& sizes) const
{
    Cuts cuts;
    cuts.edges.resize(isUsed_.size());
    cuts.nodes.resize(isUsed_.size());
    std::vector<Point3> points = points_;
    for (std::size_t id = 1; id < isUsed_.size(); ++id) {
        if (!isUsed_[id]) continue;
        const TopoDS_Edge edge = TopoDS::Edge(edges_(int(id)).Oriented(TopAbs_FORWARD));
        try {
            cuts.edges[id] =
                std::make_unique<CadEdge>(edge, Segment{0, 0, int(id)}, sizes, vertices_, points);
        } catch (const Standard_OutOfMemory&) {
            throw;
        } catch (const Standard_Failure&) {
            failAtEdge(ErrorCode::SamplingFailed, int(id), "cannot be evaluated by Open CASCADE");
        }
        for (const auto& [along, point] : cuts.edges[id]->stops)
            cuts.nodes[id].push_back({along, point < int(first_.size()) ? first_[point] : point});
        // A vertex can be farther from its edges than h if its tolerance is large.
        const EdgeCurve& curve = cuts.edges[id]->curve;
        const auto& stops = cuts.edges[id]->stops;
        for (const auto& [along, point] : {stops.front(), stops.back()}) {
            const double h = sizes_(points[point]);
            if (!(norm(curve.at(along) - points[point]) <= std::max(h, 1e-3 * curve.length())))
                failAtEdge(ErrorCode::SamplingFailed, int(id), "does not go through its vertices");
        }
    }
    for (const Point3& p : points) cuts.places.push_back({p, int(cuts.places.size())});
    return cuts;
}

/// Where a point of the edge is in the (u, v) plane.
Vec2 Shell::uvAt(const Use& use, const CadEdge& edge, double along) const
{
    const EdgeCurve& curve = edge.curve;
    double t = 0;
    if (use.ruler) {
        t = use.ruler->parameterAt(along / curve.length() * use.ruler->length());
    } else {
        const double from = curve.parameterAt(0), to = curve.parameterAt(curve.length());
        t = curve.parameterAt(along);
        if (from != use.first || to != use.last)
            t = use.first + (t - from) / (to - from) * (use.last - use.first);
    }
    const Vec2 x = toVec2(use.curve->Value(t));
    return use.surface ? closestTo(use.surface, curve.at(along), x).value_or(x) : x;
}

Shell::Polygon Shell::polygonOf(const Face& face, const Cuts& cuts) const
{
    Polygon polygon;
    Part& part = polygon.part;
    part.surface = face.surface;
    part.points = face.points;
    part.places = face.places;
    part.matID = face.matID;
    part.width = face.width;
    part.height = face.height;
    for (int k = 0; k < int(face.uses.size()); ++k) {
        const Use& use = face.uses[k];
        Segment segment{use.start, use.end, use.edge, use.side};
        const std::vector<Node>& nodes = cuts.nodes[use.edge];
        for (int i = 1; i + 1 < int(nodes.size()) && !use.isAtPole; ++i) {
            segment.b = int(part.points.size());
            part.points.push_back(uvAt(use, *cuts.edges[use.edge], nodes[i].along));
            part.places.push_back(nodes[i].place);
            part.segments.push_back(segment);
            polygon.pieces.emplace_back(k, i - 1);
            segment.a = segment.b;
        }
        segment.b = use.end;
        part.segments.push_back(segment);
        polygon.pieces.emplace_back(k, use.isAtPole ? 0 : int(nodes.size()) - 2);
        part.isAtPole.resize(part.segments.size(), use.isAtPole);
    }
    return polygon;
}

/// The curve of piece k from its first end on.
std::function<Vec2(double)> Shell::curveOf(const Face& face, const Cuts& cuts,
                                           const Polygon& polygon, int k) const
{
    const auto [number, node] = polygon.pieces[k];
    const Use& use = face.uses[number];
    const double from = cuts.nodes[use.edge][node].along, to = cuts.nodes[use.edge][node + 1].along;
    const Vec2 start = polygon.part.points[polygon.part.segments[k].a];
    return [&, from, to, start](double part) {
        return uvAt(use, *cuts.edges[use.edge], from + part * (to - from)) - start;
    };
}

/// Whether an end of segment i is between segment k and its curve. It is enough if the segment
/// takes nine tenths of the space between the two.
bool Shell::isCutOff(const Face& face, const Cuts& cuts, const Polygon& polygon, int k, int i) const
{
    if (face.uses[polygon.pieces[k].first].isStraight) return false;
    const Segment &s = polygon.part.segments[k], &other = polygon.part.segments[i];
    const std::vector<Vec2>& points = polygon.part.points;
    const Vec2 d = points[s.b] - points[s.a];
    for (const int end : {other.a, other.b}) {
        const Vec2 x = points[end] - points[s.a];
        const double place = dot(x, d);
        if (end == s.a || end == s.b || !(place > 0 && place < dot(d, d))) continue;
        const auto curve = curveOf(face, cuts, polygon, k);
        double from = 0, to = 1;
        for (int step = 0; step < 24; ++step) {
            const double middle = 0.5 * (from + to);
            (dot(curve(middle), d) < place ? from : to) = middle;
        }
        const double height = cross(d, x) / cross(d, curve(from));
        if (height > -0.1 && height <= 1) return true;
    }
    return false;
}

/// The segments that need another point, because something is between them and their curves.
std::vector<int> Shell::coarseOnes(const Face& face, const Cuts& cuts, const Polygon& polygon) const
{
    const std::vector<Vec2>& points = polygon.part.points;
    const std::vector<Segment>& segments = polygon.part.segments;
    std::vector<int> all(segments.size()), coarse;
    for (std::size_t k = 0; k < all.size(); ++k) all[k] = int(k);
    const auto stripOf = [&](int k) { return Strip{points[segments[k].a], points[segments[k].b]}; };
    const StripTree tree(all, stripOf);
    for (const int k : all) {
        if (face.uses[polygon.pieces[k].first].isStraight) continue;
        Strip strip = stripOf(k);
        const Vec2 half = 0.5 * (strip.b - strip.a);
        strip.reach = 1.2 * norm(curveOf(face, cuts, polygon, k)(0.5) - half);
        // If two circles touch from inside, only the outer one needs more points. If the pieces of
        // both always were as long as before in relation to the others, nothing would change.
        if (tree.anyNear(strip, [&](int j) {
                const int i = all[j];
                return i != k && (isCutOff(face, cuts, polygon, k, i) ||
                                  (isInTheWay(points, segments[k], segments[i]) &&
                                   !isCutOff(face, cuts, polygon, i, k)));
            }))
            coarse.push_back(k);
    }
    return coarse;
}

/// Marks a piece that needs another point. Returns whether it can get one.
bool Shell::mark(Cuts& cuts, int edge, int node) const
{
    Node& start = cuts.nodes[edge][node];
    const double from = start.along, to = cuts.nodes[edge][node + 1].along,
                 middle = 0.5 * (from + to);
    if (start.halvings >= maxHalvings_ || middle == from || middle == to ||
        cuts.places.size() > cuts.most)
        return false;
    // Closer places are the same one for Open CASCADE.
    if (to - from <= 2 * Precision::Confusion()) return false;
    return start.isCoarse = true;
}

/// Puts a point in the middle of each piece that is marked.
void Shell::halve(Cuts& cuts, int edge) const
{
    std::vector<Node> nodes;
    for (std::size_t k = 0; k < cuts.nodes[edge].size(); ++k) {
        Node node = cuts.nodes[edge][k];
        const bool isCoarse = std::exchange(node.isCoarse, false);
        node.halvings += isCoarse;
        nodes.push_back(node);
        if (!isCoarse) continue;
        node.along = 0.5 * (node.along + cuts.nodes[edge][k + 1].along);
        node.place = int(cuts.places.size());
        cuts.places.push_back({cuts.edges[edge]->curve.at(node.along), node.place});
        nodes.push_back(node);
    }
    cuts.nodes[edge] = std::move(nodes);
}

/// Halves pieces until those of each face are apart, as far as that is possible. Looks at the faces
/// that are open, and marks those as new that change.
void Shell::separate(Cuts& cuts, std::vector<bool>& isOpen, std::vector<bool>& isNew) const
{
    for (std::set<int> changed{0}; !changed.empty();) {
        changed.clear();
        for (std::size_t f = 0; f < faces_.size(); ++f) {
            if (!isOpen[f]) continue;
            isOpen[f] = false;
            const std::vector<Use>& uses = faces_[f].uses;
            if (std::all_of(uses.begin(), uses.end(), [](const Use& u) { return u.isStraight; }))
                continue;
            const Polygon polygon = polygonOf(faces_[f], cuts);
            for (const int k : coarseOnes(faces_[f], cuts, polygon)) {
                const auto [use, node] = polygon.pieces[k];
                if (mark(cuts, uses[use].edge, node)) changed.insert(uses[use].edge);
            }
        }
        for (const int edge : changed) {
            halve(cuts, edge);
            for (const int f : neighbours_[edge]) isOpen[f] = isNew[f] = true;
        }
    }
}

Patchwork Shell::assemble(Cuts cuts) const
{
    cuts.most = std::max<std::size_t>(200000, 32 * cuts.places.size());
    std::vector<std::optional<Region>> regions(faces_.size());
    std::vector<bool> isOpen(faces_.size(), true), isNew = isOpen;
    while (true) {
        separate(cuts, isOpen, isNew);
        const auto next = std::find(isNew.begin(), isNew.end(), true);
        if (next == isNew.end()) break;
        const int f = int(next - isNew.begin());
        *next = false;
        const Polygon polygon = polygonOf(faces_[f], cuts);
        try {
            regions[f] = regionOf(polygon.part, cuts.places);
            if ((areaOf(polygon.part) < 0) != faces_[f].isReversed)
                throw Error(ErrorCode::WrongLoops, "", {polygon.part.segments[0].edge});
        } catch (const Error& e) {
            if (e.code() == ErrorCode::Stopped) throw;
            // A hole can lie between a curve and its chords, for example.
            std::set<int> changed;
            for (const auto& [k, node] : polygon.pieces) {
                const Use& use = faces_[f].uses[k];
                if (e.code() == ErrorCode::WrongLoops && polygon.pieces.size() < 20000 &&
                    !use.isStraight && mark(cuts, use.edge, node))
                    changed.insert(use.edge);
            }
            if (changed.empty()) throw explain(e, f, faces_.size() > 1);
            for (const int edge : changed) {
                halve(cuts, edge);
                for (const int other : neighbours_[edge]) isOpen[other] = isNew[other] = true;
            }
        }
    }
    Patchwork patchwork;
    for (std::optional<Region>& region : regions) patchwork.regions.push_back(std::move(*region));
    patchwork.places = std::move(cuts.places);
    return patchwork;
}

Patchwork Shell::outline() const
{
    Cuts cuts = start(sizes_);
    std::vector<std::vector<std::pair<const Face*, const Use*>>> curves(cuts.edges.size());
    for (const Face& face : faces_)
        for (const Use& use : face.uses)
            if (!use.isStraight) curves[use.edge].emplace_back(&face, &use);
    for (std::size_t id = 1; id < curves.size(); ++id) {
        if (curves[id].empty()) continue;
        const CadEdge& edge = *cuts.edges[id];
        const auto isBent = [&](double from, double middle, double to) {
            return std::any_of(curves[id].begin(), curves[id].end(), [&](const auto& curve) {
                const Vec2 size = curve.first->size;
                const auto at = [&](double along) {
                    const Vec2 x = uvAt(*curve.second, edge, along);
                    return Vec2{x.x / size.x, x.y / size.y};
                };
                const Vec2 a = at(from), b = at(to);
                return norm(at(middle) - 0.5 * (a + b)) > 0.02 * norm(b - a);
            });
        };
        for (int depth = 0; depth < 10; ++depth) {
            bool isDone = true;
            std::vector<Node>& nodes = cuts.nodes[id];
            for (std::size_t k = 0; k + 1 < nodes.size(); ++k) {
                const double from = nodes[k].along, to = nodes[k + 1].along;
                if (nodes[k].halvings < depth ||
                    (depth > 1 && !isBent(from, 0.5 * (from + to), to)))
                    continue;
                nodes[k].isCoarse = !(isDone = false);
            }
            if (isDone) break;
            halve(cuts, int(id));
        }
        for (Node& node : cuts.nodes[id]) node.halvings = 0;
    }
    return assemble(std::move(cuts));
}

Patchwork Shell::cut(const Sizes& sizes, const std::vector<Tip>& tips,
                     std::vector<Sample>& surprises) const
{
    Cuts cuts = start(sizes);
    std::vector<Line> lines; // from one node to the next
    for (std::size_t id = 1; id < cuts.edges.size(); ++id) {
        if (!cuts.edges[id]) continue;
        const auto at = [&curve = cuts.edges[id]->curve](double along) { return curve.at(along); };
        for (std::size_t k = 1; k < cuts.nodes[id].size(); ++k) {
            const Node &from = cuts.nodes[id][k - 1], &to = cuts.nodes[id][k];
            lines.push_back({at, from.along, to.along, from.place, to.place});
        }
    }
    const std::vector<std::vector<double>> ends = divide(lines, sizes, tips, surprises);
    std::size_t line = 0;
    for (std::size_t id = 1; id < cuts.edges.size(); ++id) {
        if (!cuts.edges[id]) continue;
        std::vector<Node> nodes{cuts.nodes[id][0]};
        for (std::size_t k = 1; k < cuts.nodes[id].size(); ++k, ++line) {
            if (ends[line].empty()) failTooManyPieces(int(id));
            for (std::size_t i = 0; i + 1 < ends[line].size(); ++i) {
                nodes.push_back({ends[line][i], int(cuts.places.size())});
                cuts.places.push_back({lines[line].at(ends[line][i]), int(cuts.places.size())});
            }
            nodes.push_back(cuts.nodes[id][k]);
        }
        cuts.nodes[id] = std::move(nodes);
    }
    return assemble(std::move(cuts));
}

} // namespace

TriMesh triangulateShell(const std::vector<MaterialFace>& faces, const SizeField& h,
                         const Options& options)
{
    const Shell shell(faces, Sizes(h), options);
    const auto cut = [&](const Sizes& sizes, const std::vector<Tip>& tips,
                         std::vector<Sample>& surprises) {
        return shell.cut(sizes, tips, surprises);
    };
    return triangulate(shell.outline(), cut, h, options);
}

} // namespace adelaide::detail
