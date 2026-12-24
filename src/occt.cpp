// CAD faces in, triangles out (docs/algorithm.md, sections 1 and 3). The only file that needs
// Open CASCADE.
#include "adelaide/occt.hpp"
#include "predicates.hpp"
#include "triangulate.hpp"

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_IndexedMap.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <algorithm>
#include <cmath>
#include <deque>
#include <functional>
#include <limits>
#include <map>
#include <numeric>

namespace adelaide {
namespace {

using detail::Sizes;
using detail::Vec2;
using ShapeMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

Point3 toPoint3(const gp_Pnt& p) { return {p.X(), p.Y(), p.Z()}; }

/// The curve of an edge, measured along its length.
/// (GCPnts_UniformAbscissa cuts a curve too, but can take a second for one long spline.)
class EdgeCurve {
public:
    EdgeCurve(const TopoDS_Edge& edge, const Sizes& sizes)
        : curve_(edge), u_{curve_.FirstParameter()}, s_{0}
    {
        NCollection_Array1<double> knots(1, curve_.NbIntervals(GeomAbs_CN) + 1);
        curve_.Intervals(knots, GeomAbs_CN);
        gp_Pnt last = curve_.Value(u_[0]);
        std::vector<std::size_t> joints; // entries of the table where a smooth part starts
        for (int i = 2; i <= knots.Upper(); ++i) {
            const double u = i < knots.Upper() ? knots(i) : curve_.LastParameter();
            if (u <= u_.back()) continue;
            joints.push_back(u_.size() - 1);
            const gp_Pnt p = curve_.Value(u);
            add(last, u, p, sizes, 0);
            last = p;
        }
        for (const std::size_t k : joints)
            if (k > 0 && isCorner(k, sizes)) corners_.push_back(s_[k]);
    }

    bool isStraight() const { return curve_.GetType() == GeomAbs_Line; }
    double length() const { return s_.back(); }
    /// How far along the curve its corners are. A polyline has some, for example.
    const std::vector<double>& corners() const { return corners_; }
    double lengthUpTo(double parameter) const { return interpolate(u_, s_, parameter); }
    Point3 at(double length) const { return toPoint3(curve_.Value(parameterAt(length))); }

private:
    double parameterAt(double length) const { return interpolate(s_, u_, length); }

    /// Whether entry k of the table is a corner. The curve must turn there by more than 20 degrees
    /// at once, and the way over the corner must be a detour that matters for the h there. So a
    /// curve that only trembles has no corners, and there is none right beside the end of an edge.
    bool isCorner(std::size_t k, const Sizes& sizes) const
    {
        const double u = u_[k];
        const gp_Pnt p = curve_.Value(u);
        const gp_Vec in(curve_.Value(u - 1e-3 * (u - u_[k - 1])), p),
            out(p, curve_.Value(u + 1e-3 * (u_[k + 1] - u)));
        if (std::atan2(in.CrossMagnitude(out), in.Dot(out)) < 0.35) return false;
        const double h = sizes(toPoint3(p));
        const gp_Pnt a = curve_.Value(parameterAt(s_[k] - 0.1 * h)),
                     b = curve_.Value(parameterAt(s_[k] + 0.1 * h));
        return a.Distance(p) + p.Distance(b) - a.Distance(b) > 0.003 * h;
    }

    /// Extends the table to parameter u in steps so small that the curve is almost straight, and
    /// that its speed hardly changes: between two entries the length is wrong by |a - b| / 8.
    void add(const gp_Pnt& first, double u, const gp_Pnt& last, const Sizes& sizes, int depth)
    {
        const double uMiddle = 0.5 * (u_.back() + u);
        const gp_Pnt middle = curve_.Value(uMiddle);
        const double a = first.Distance(middle), b = middle.Distance(last);
        const double h = sizes(toPoint3(middle));
        const bool isUneven = std::abs(a - b) > std::min(0.004 * h, 0.1 * (a + b));
        const bool coarse = a + b > 1e-4 * h && a + b < detail::MAX_PIECES * h &&
                            (isUneven || a + b > 1.0001 * first.Distance(last));
        if (depth < 3 || (coarse && depth < 20)) {
            add(first, uMiddle, middle, sizes, depth + 1);
            add(middle, u, last, sizes, depth + 1);
        } else {
            u_.push_back(uMiddle);
            s_.push_back(s_.back() + a);
            u_.push_back(u);
            s_.push_back(s_.back() + b);
        }
    }

    static double interpolate(const std::vector<double>& x, const std::vector<double>& y, double at)
    {
        const std::size_t k = std::lower_bound(x.begin(), x.end(), at) - x.begin();
        if (k == 0) return y.front();
        if (k == x.size()) return y.back();
        return y[k - 1] + (y[k] - y[k - 1]) * (at - x[k - 1]) / (x[k] - x[k - 1]);
    }

    BRepAdaptor_Curve curve_;
    std::vector<double> u_, s_; // parameters, and the length of the curve up to there
    std::vector<double> corners_;
};

/// An edge of the domain, ready to be cut into segments.
struct Edge {
    EdgeCurve curve;
    Segment segment; ///< what all of them have in common
    /// The points that the segments must go through: how far along the edge they are, and their
    /// numbers. These are the vertices of the edge and the corners of its curve.
    std::vector<std::pair<double, int>> stops;
    double longest = std::numeric_limits<double>::infinity(); ///< of a segment, whatever h is

    /// Adds the corners to `points`, which has the `vertices` already.
    Edge(const TopoDS_Edge& edge, const Segment& like, const Sizes& sizes, const ShapeMap& vertices,
         std::vector<Point3>& points)
        : curve(edge, sizes), segment(like)
    {
        int first = -1, last = -1;
        for (TopoDS_Iterator it(edge); it.More(); it.Next()) {
            const TopoDS_Vertex vertex = TopoDS::Vertex(it.Value());
            const int index = vertices.FindIndex(vertex) - 1;
            if (vertex.Orientation() == TopAbs_FORWARD) first = index;
            if (vertex.Orientation() == TopAbs_REVERSED) last = index;
            if (vertex.Orientation() == TopAbs_INTERNAL)
                stops.emplace_back(curve.lengthUpTo(BRep_Tool::Parameter(vertex, edge)), index);
        }
        if (first < 0 || last < 0)
            throw Error(ErrorCode::SamplingFailed,
                        "edge " + std::to_string(segment.edge) + " has no end", {segment.edge});
        for (const double corner : curve.corners()) {
            stops.emplace_back(corner, int(points.size()));
            points.push_back(curve.at(corner));
        }
        std::sort(stops.begin(), stops.end());
        stops.emplace(stops.begin(), 0, first);
        stops.emplace_back(curve.length(), last);
    }
};

/// The part of a curve that a segment replaces by a straight line.
struct Piece {
    const EdgeCurve* curve;
    double from, to; ///< along the curve
};

/// Adds the points and segments of an edge to the mesh, and what they stand for to `pieces`.
void cut(const Edge& edge, const Sizes& sizes, int halvings, Mesh1D& mesh,
         std::vector<Piece>& pieces)
{
    // No segment may be longer than h, and a closed edge has to become a triangle at least.
    const bool isClosed = edge.stops.front().second == edge.stops.back().second;
    const double longest = std::min(edge.longest, edge.curve.length() / (isClosed ? 3 : 1));
    const auto sizeAt = [&](double along) {
        return std::min(longest, sizes(edge.curve.at(along)));
    };
    Segment segment = edge.segment;
    for (std::size_t k = 1; k < edge.stops.size(); ++k) {
        double from = edge.stops[k - 1].first;
        const double end = edge.stops[k].first;
        const std::vector<double> ends = sizes.isUniform()
                                             ? detail::divide(from, end, sizeAt(from), halvings)
                                             : detail::divide(from, end, sizeAt, halvings);
        if (ends.empty())
            throw Error(ErrorCode::InvalidInput,
                        "h is too small for edge " + std::to_string(segment.edge), {segment.edge});

        segment.a = edge.stops[k - 1].second;
        for (std::size_t i = 0; i < ends.size(); ++i) {
            segment.b = edge.stops[k].second;
            if (i + 1 < ends.size()) {
                segment.b = int(mesh.points.size());
                mesh.points.push_back(edge.curve.at(ends[i]));
            }
            mesh.segments.push_back(segment);
            pieces.push_back({&edge.curve, from, ends[i]});
            segment.a = segment.b;
            from = ends[i];
        }
    }
}

void requireSurface(const TopoDS_Face& face)
{
    if (face.IsNull() || BRep_Tool::Surface(face).IsNull())
        throw Error(ErrorCode::InvalidInput, "the face has no surface");
}

/// The smallest h at a vertex of a face.
double leastSize(const TopoDS_Face& face, const Sizes& sizes)
{
    double least = std::numeric_limits<double>::infinity();
    for (TopExp_Explorer it(face, TopAbs_VERTEX); it.More(); it.Next())
        least = std::min(least, sizes(toPoint3(BRep_Tool::Pnt(TopoDS::Vertex(it.Current())))));
    return least;
}

/// The normal of a planar face. Throws NotPlanar if its surface is curved.
Point3 planeNormal(const TopoDS_Face& face, double h, double tolerance)
{
    const BRepAdaptor_Surface surface(face, false);
    const bool isPlane = surface.GetType() == GeomAbs_Plane;
    double u0 = 0, u1 = 0, v0 = 0, v1 = 0;
    if (!isPlane) BRepTools::UVBounds(face, u0, u1, v0, v1);

    gp_Pnt middle;
    gp_Vec du, dv;
    surface.D1(0.5 * (u0 + u1), 0.5 * (v0 + v1), middle, du, dv);
    gp_Vec normal = du.Crossed(dv);
    if (normal.Magnitude() > 0) normal.Normalize();
    double height = 0, size = 0; // of the surface around its middle
    constexpr int N = 8;
    for (int i = 0; i <= N && !isPlane; ++i)
        for (int j = 0; j <= N; ++j) {
            const gp_Vec d(middle, surface.Value(u0 + (u1 - u0) * i / N, v0 + (v1 - v0) * j / N));
            height = std::max(height, std::abs(d.Dot(normal)));
            size = std::max(size, d.Magnitude());
        }
    if (!(normal.Magnitude() > 0 && height <= tolerance * std::min(h, size)))
        throw Error(ErrorCode::NotPlanar, "the surface of the face is not a plane");
    if (face.Orientation() == TopAbs_REVERSED) normal.Reverse();
    return {normal.X(), normal.Y(), normal.Z()};
}

/// The edges and vertices of all faces, each of them once.
struct Domain {
    ShapeMap edges, vertices;   ///< 1-based; they ignore the orientation
    std::vector<Point3> points; ///< the vertices, then the corners in the middle of an edge
    std::deque<Edge> curves;    ///< of the edges that are in use
    Point3 normal; ///< of the first face; if there are several, all are turned that way
    gp_Ax2 plane;  ///< through the first vertex

    gp_Vec fromOrigin(const Point3& p) const { return {plane.Location(), gp_Pnt(p.x, p.y, p.z)}; }
    double height(const Point3& p) const { return fromOrigin(p).Dot(plane.Direction()); }
    Vec2 flat(const Point3& p) const
    {
        const gp_Vec v = fromOrigin(p);
        return {v.Dot(plane.XDirection()), v.Dot(plane.YDirection())};
    }
};

/// `turned[f]` tells to look at face f from its other side.
Domain collect(const std::vector<TopoDS_Face>& faces, const std::vector<bool>& turned,
               const Sizes& sizes)
{
    Domain domain;
    for (const TopoDS_Face& face : faces) {
        TopExp::MapShapes(face, TopAbs_EDGE, domain.edges);
        TopExp::MapShapes(face, TopAbs_VERTEX, domain.vertices);
    }
    for (int i = 1; i <= domain.vertices.Extent(); ++i)
        domain.points.push_back(toPoint3(BRep_Tool::Pnt(TopoDS::Vertex(domain.vertices(i)))));

    // The faces on either side of each edge: 1 for the first, 0 for none.
    std::vector<int> left(domain.edges.Extent() + 1, 0), right = left;
    std::vector<std::pair<int, int>> lines; // INTERNAL edges, and their faces
    for (int f = 1; f <= int(faces.size()); ++f) {
        const TopoDS_Face& face = faces[f - 1];
        const auto take = [&](int& side, int id) {
            if (side != 0)
                throw Error(ErrorCode::WrongLoops,
                            side == f
                                ? "a face uses edge " + std::to_string(id) + " twice"
                                : "faces[" + std::to_string(side - 1) + "] and faces[" +
                                      std::to_string(f - 1) + "] are on the same side of edge " +
                                      std::to_string(id) + ", so they overlap",
                            {id});
            side = f;
        };
        // A face that is INTERNAL in its solid must not pass that on to its edges.
        const bool isReversed = (face.Orientation() == TopAbs_REVERSED) != turned[f - 1];
        const TopoDS_Shape oriented = face.Oriented(isReversed ? TopAbs_REVERSED : TopAbs_FORWARD);
        for (TopExp_Explorer it(oriented, TopAbs_EDGE); it.More(); it.Next()) {
            const TopoDS_Edge edge = TopoDS::Edge(it.Current());
            const int id = domain.edges.FindIndex(edge);
            if (BRep_Tool::Degenerated(edge)) continue;
            if (edge.Orientation() == TopAbs_FORWARD) take(left[id], id);
            if (edge.Orientation() == TopAbs_REVERSED) take(right[id], id);
            if (edge.Orientation() == TopAbs_INTERNAL) lines.emplace_back(id, f);
        }
    }
    for (const auto& [id, f] : lines)
        if (left[id] == 0 && right[id] == 0) left[id] = right[id] = f;

    for (int id = 1; id <= domain.edges.Extent(); ++id) {
        if (left[id] == 0 && right[id] == 0) continue; // degenerated or EXTERNAL
        const TopoDS_Edge edge = TopoDS::Edge(domain.edges(id).Oriented(TopAbs_FORWARD));
        // An edge with a face on both sides is a line inside the domain, like an INTERNAL one.
        // Until the end, the "material" next to it is the number of the face.
        const Segment segment{0, 0, id, (left[id] != 0) - (right[id] != 0), left[id], right[id]};
        try {
            domain.curves.emplace_back(edge, segment, sizes, domain.vertices, domain.points);
        } catch (const Standard_Failure&) {
            throw Error(ErrorCode::SamplingFailed,
                        "Open CASCADE cannot evaluate edge " + std::to_string(id), {id});
        }
    }
    return domain;
}

double norm(Vec2 a) { return std::hypot(a.x, a.y); }
double angle(Vec2 a, Vec2 b) { return std::atan2(cross(a, b), dot(a, b)); }

/// The angle through which a point is seen to move from x while it follows a curve from
/// p = at(s) to q = at(t), where s and t are lengths along the curve.
double turning(const std::function<Vec2(double)>& at, double s, Vec2 p, double t, Vec2 q, Vec2 x,
               int depth = 0)
{
    const bool isFar = norm(p - x) + norm(q - x) > 1.25 * (t - s); // so it cannot go around x
    if (isFar || depth == 20) return angle(p - x, q - x);
    const double middle = 0.5 * (s + t);
    const Vec2 m = at(middle);
    return turning(at, s, p, middle, m, x, depth + 1) + turning(at, middle, m, t, q, x, depth + 1);
}

/// Finds the place where the curve from p = at(s) to q = at(t) passes x, at no more than about
/// this distance. Returns how far along the curve it is, or a negative number.
double findOn(const std::function<Vec2(double)>& at, double s, Vec2 p, double t, Vec2 q, Vec2 x,
              double distance)
{
    if (!(norm(p - x) + norm(q - x) <= 1.25 * (t - s) + 2 * distance)) return -1;
    const double middle = 0.5 * (s + t);
    if (t - s < 0.1 * distance || middle == s || middle == t)
        return norm(p - x) <= distance ? s : -1;
    const Vec2 m = at(middle);
    const double found = findOn(at, s, p, middle, m, x, distance);
    return found >= 0 ? found : findOn(at, middle, m, t, q, x, distance);
}

/// Finds points near a curve. This is a k-d tree: the middle entry of a branch divides the others
/// into two halves, by x and by y in turn.
class PointTree {
public:
    explicit PointTree(const std::vector<Vec2>& points) : P(points), order_(points.size())
    {
        std::iota(order_.begin(), order_.end(), 0);
        build(0, int(order_.size()), &Vec2::x);
    }

    /// Calls test(k) for all points that a curve of this length from a to b can pass, and for a
    /// few others, until it returns true.
    template <class Test>
    bool anyNear(Vec2 a, Vec2 b, double length, const Test& test) const
    {
        // The curve cannot leave an ellipse with the focal points a and b. This is a box around it.
        const double c = 1.1 * length,
                     reach = 0.5 * std::sqrt(std::max(0.0, c * c - dot(b - a, b - a)));
        const Vec2 lo{std::min(a.x, b.x) - reach, std::min(a.y, b.y) - reach};
        const Vec2 hi{std::max(a.x, b.x) + reach, std::max(a.y, b.y) + reach};
        return any(0, int(order_.size()), &Vec2::x, lo, hi, test);
    }

private:
    using Axis = double Vec2::*;
    static Axis other(Axis axis) { return axis == &Vec2::x ? &Vec2::y : &Vec2::x; }

    void build(int from, int to, Axis axis)
    {
        if (to - from < 2) return;
        const int middle = (from + to) / 2;
        std::nth_element(order_.begin() + from, order_.begin() + middle, order_.begin() + to,
                         [&](int j, int k) { return P[j].*axis < P[k].*axis; });
        build(from, middle, other(axis));
        build(middle + 1, to, other(axis));
    }

    template <class Test>
    bool any(int from, int to, Axis axis, Vec2 lo, Vec2 hi, const Test& test) const
    {
        if (from == to) return false;
        const int middle = (from + to) / 2, k = order_[middle];
        return test(k) ||
               (P[k].*axis >= lo.*axis && any(from, middle, other(axis), lo, hi, test)) ||
               (P[k].*axis <= hi.*axis && any(middle + 1, to, other(axis), lo, hi, test));
    }

    const std::vector<Vec2>& P;
    std::vector<int> order_;
};

std::string nameOf(int edge) { return edge == 0 ? "a vertex" : "edge " + std::to_string(edge); }

/// Tells in terms of the CAD model what is wrong with it.
Error explain(ErrorCode code, const std::vector<int>& edges, bool severalFaces)
{
    const std::string face = severalFaces ? "faces" : "face";
    std::string what = "the wires of the " + face + " do not enclose a domain";
    if (code == ErrorCode::Crossing)
        what = nameOf(edges[0]) + " of the " + face + " crosses or covers " + nameOf(edges[1]);
    else if (!edges.empty())
        what += ": the one with edge " + std::to_string(edges[0]) +
                " runs the wrong way or lies outside the others";
    what += severalFaces ? " (faces must not overlap, and must share the edges where they touch: "
                           "see BRepAlgoAPI_BuilderAlgo)"
                         : " (ShapeFix_Face may help)";
    return {code == ErrorCode::Crossing ? code : ErrorCode::WrongLoops, what, edges};
}

/// The part of an edge between two of its vertices.
struct Span {
    const Edge* edge;
    double from, to; ///< along the edge
};

/// Whether two spans are in the same place with nothing between them. Then a mesh with points on
/// each of them would be torn apart there. A face between them is all right, however thin it is.
bool areTorn(const Domain& domain, const Span& a, const Span& b, double touching)
{
    const auto onA = [&](double part) {
        return domain.flat(a.edge->curve.at(a.from + part * (a.to - a.from)));
    };
    const auto onB = [&](double along) { return domain.flat(b.edge->curve.at(along)); };
    if (findOn(onB, b.from, onB(b.from), b.to, onB(b.to), onA(0.5), touching) < 0) return false;

    const double quarter = 0.25 * (b.to - b.from);
    const Vec2 x = onA(0.25);
    const bool isSameWay = norm(x - onB(b.from + quarter)) < norm(x - onB(b.to - quarter));
    const Segment &s = a.edge->segment, &t = b.edge->segment;
    const int left = isSameWay ? t.matLeft : t.matRight, right = isSameWay ? t.matRight : t.matLeft;
    return !(left != 0 && left == s.matRight) && !(right != 0 && right == s.matLeft);
}

/// Joins what is in the same place: such vertices become one, and an edge gets a point where it
/// passes a vertex. Throws Crossing if two faces touch there without a common edge.
/// A point may be as far from the plane as this tolerance, in units of h.
void connect(Domain& domain, const Sizes& sizes, double tolerance, bool severalFaces)
{
    // Open CASCADE takes what is closer than this for the same place.
    double touching = Precision::Confusion();
    std::vector<Vec2> places;
    for (const Point3& p : domain.points) {
        const double h = sizes(p);
        touching = std::min(touching, 1e-6 * h);
        if (!(std::abs(domain.height(p)) <= tolerance * h))
            throw Error(ErrorCode::NotPlanar, severalFaces ? "the faces are not in one plane"
                                                           : "a vertex is not in the plane");
        places.push_back(domain.flat(p));
    }
    const PointTree tree(places);
    std::vector<int> first(places.size()); // of the vertices in the same place
    for (int v = 0; v < int(places.size()); ++v) {
        first[v] = v;
        tree.anyNear(places[v], places[v], 2 * touching, [&](int other) {
            const bool isSame = other < v && norm(places[other] - places[v]) <= touching;
            if (isSame) first[v] = first[other];
            return isSame;
        });
        domain.points[v] = domain.points[first[v]];
    }

    std::map<std::pair<int, int>, std::vector<Span>> spans; // by the vertices at the ends
    for (Edge& edge : domain.curves) {
        for (auto& stop : edge.stops) stop.second = first[stop.second];
        const double length = edge.curve.length();
        if (edge.stops.front().second == edge.stops.back().second && length <= 4 * touching) {
            edge.stops.resize(1); // all of it is in one place
            continue;
        }

        const auto at = [&](double along) { return domain.flat(edge.curve.at(along)); };
        const Vec2 p = at(0), q = at(length);
        tree.anyNear(p, q, length, [&](int v) {
            const auto isHere = [&](const auto& stop) { return stop.second == v; };
            if (first[v] != v || std::any_of(edge.stops.begin(), edge.stops.end(), isHere))
                return false;
            const double along = findOn(at, 0, p, length, q, places[v], touching);
            if (along >= 0) edge.stops.insert(edge.stops.end() - 1, {along, v});
            return false; // go on with the others
        });
        std::sort(edge.stops.begin() + 1, edge.stops.end() - 1);

        for (std::size_t k = 1; k < edge.stops.size(); ++k) {
            const Span span{&edge, edge.stops[k - 1].first, edge.stops[k].first};
            if (span.to - span.from <= 4 * touching) continue;
            const auto ends = std::minmax(edge.stops[k - 1].second, edge.stops[k].second);
            std::vector<Span>& others = spans[ends];
            for (const Span& other : others)
                if (areTorn(domain, span, other, touching))
                    throw explain(ErrorCode::Crossing,
                                  {other.edge->segment.edge, edge.segment.edge}, severalFaces);
            others.push_back(span);
        }
    }
}

Domain collect(const std::vector<MaterialFace>& faces, const Sizes& sizes, double planeTolerance)
{
    if (faces.empty()) throw Error(ErrorCode::InvalidInput, "there are no faces");
    std::vector<TopoDS_Face> shapes;
    std::vector<bool> turned;
    Point3 normal;
    for (const MaterialFace& f : faces) {
        requireSurface(f.face);
        Point3 n;
        try {
            n = planeNormal(f.face, leastSize(f.face, sizes), planeTolerance);
        } catch (const Standard_Failure&) {
            throw Error(ErrorCode::SamplingFailed, "Open CASCADE cannot evaluate the surface");
        }
        if (shapes.empty()) normal = n;
        shapes.push_back(f.face);
        turned.push_back(n.x * normal.x + n.y * normal.y + n.z * normal.z < 0);
    }
    Domain domain = collect(shapes, turned, sizes);
    domain.normal = normal;
    if (domain.points.empty()) return domain;
    const Point3 o = domain.points[0];
    domain.plane = gp_Ax2(gp_Pnt(o.x, o.y, o.z), gp_Dir(normal.x, normal.y, normal.z));
    try {
        connect(domain, sizes, 2 * planeTolerance, faces.size() > 1);
    } catch (const Standard_Failure&) {
        throw Error(ErrorCode::SamplingFailed, "Open CASCADE cannot evaluate an edge");
    }
    return domain;
}

/// The 1D mesh, and the piece of a curve that each segment stands for.
Mesh1D sample(const Domain& domain, const Sizes& sizes, const std::vector<int>& halvings,
              std::vector<Piece>& pieces)
{
    Mesh1D mesh;
    mesh.points = domain.points;
    pieces.clear();
    for (const Edge& edge : domain.curves) {
        const int id = edge.segment.edge;
        const int times = id < int(halvings.size()) ? std::max(halvings[id], 0) : 0;
        try {
            cut(edge, sizes, times, mesh, pieces);
        } catch (const Standard_Failure&) {
            throw Error(ErrorCode::SamplingFailed,
                        "Open CASCADE cannot evaluate edge " + std::to_string(id), {id});
        }
    }
    return mesh;
}

/// Replaces the numbers of the faces by their matID.
void nameMaterials(std::vector<Segment>& segments, const std::vector<MaterialFace>& faces)
{
    for (Segment& s : segments)
        for (int* mat : {&s.matLeft, &s.matRight})
            if (*mat != 0) *mat = faces.at(*mat - 1).matID;
}

/// Finds the edges that need more points because something lies between a segment and the curve
/// that it stands for. That would end up on the wrong side of the edge, and what it belongs to
/// would cross the segment. Nothing else can go wrong (docs/algorithm.md, section 3.2).
/// Returns with each such edge another one that is in its way, or 0 if that is a single point.
/// Unless `strict`, this includes edges that something would come far too close to.
std::map<int, int> findCoarseEdges(const Mesh1D& mesh, const std::vector<Piece>& pieces,
                                   const Domain& domain, bool strict)
{
    std::map<int, int> coarse;
    if (pieces.empty()) return coarse;
    std::vector<Vec2> points;
    for (const Point3& p : mesh.points) points.push_back(domain.flat(p));
    std::vector<int> edgeAt(points.size(), 0);
    for (const Segment& s : mesh.segments) edgeAt[s.a] = edgeAt[s.b] = s.edge;
    const PointTree tree(points);

    using Place = std::pair<double, double>;
    std::map<std::pair<Place, Place>, std::size_t> joined; // two vertices: the piece between them
    for (std::size_t k = 0; k < pieces.size(); ++k) {
        const Segment& s = mesh.segments[k];
        const Vec2 a = points[s.a], b = points[s.b], d = b - a;
        const EdgeCurve& curve = *pieces[k].curve;
        const double from = pieces[k].from, to = pieces[k].to;
        if (norm(d) == 0) continue; // two vertices in the same place

        // Only one curve between two vertices can be a single segment.
        if (std::max(s.a, s.b) < int(domain.points.size())) {
            std::pair<Place, Place> ends({a.x, a.y}, {b.x, b.y});
            if (ends.second < ends.first) std::swap(ends.first, ends.second);
            const auto [it, isFirst] = joined.emplace(ends, k);
            const int other = mesh.segments[it->second].edge;
            if (!isFirst && !curve.isStraight()) coarse.emplace(s.edge, other);
            if (!isFirst && !pieces[it->second].curve->isStraight()) coarse.emplace(other, s.edge);
        }
        if (curve.isStraight() || coarse.count(s.edge)) continue;

        const auto at = [&](double along) { return domain.flat(curve.at(along)); };
        const Vec2 m = at(0.5 * (from + to));
        const double chord = norm(d), length = std::max(to - from, norm(m - a) + norm(b - m));
        const auto isBetween = [&](Vec2 x) { // twice pi if it is, else 0
            return std::abs(turning(at, from, a, to, b, x) + angle(b - x, a - x)) > 4;
        };
        const auto isCutOff = [&](Vec2 x) {
            const double toA = norm(x - a), toB = norm(x - b);
            if (toA + toB > 1.1 * length || std::min(toA, toB) < 1e-6 * length) return false;
            if (chord < 1e-9 * length) return isBetween(x);
            const Vec2 normal = 1 / chord * Vec2{-d.y, d.x};
            const double height = dot(x - a, normal), least = 1e-9 * length;
            const Vec2 foot = x - height * normal;
            if (std::abs(height) <= least) // on the segment
                return isBetween(foot + least * normal) || isBetween(foot - least * normal);
            // Too close: the segment takes nine tenths of the space between x and the curve.
            return isBetween(x) || (!strict && isBetween(foot - 9 * height * normal));
        };
        tree.anyNear(a, b, length, [&](int v) {
            return v != s.a && v != s.b && isCutOff(points[v]) &&
                   coarse.emplace(s.edge, edgeAt[v]).second;
        });
    }
    return coarse;
}

/// The 1D mesh with as many points as it takes to keep all edges apart, if maxHalvings allows it.
Mesh1D sampleApart(const Domain& domain, const Sizes& sizes, int maxHalvings,
                   std::vector<Piece>& pieces)
{
    std::vector<int> halvings(domain.edges.Extent() + 1, 0);
    for (;;) {
        const Mesh1D mesh = sample(domain, sizes, halvings, pieces);
        bool isDone = true;
        for (const auto& [id, other] : findCoarseEdges(mesh, pieces, domain, false))
            if (halvings[id] < maxHalvings) {
                ++halvings[id];
                isDone = false;
            }
        if (isDone) return mesh;
    }
}

Options onThisSide(const Domain& domain, Options options)
{
    options.interior = Interior::Left;
    options.normal = domain.normal;
    return options;
}

/// h as it can be used in these faces, see Sizes.
Sizes limitSizes(const std::vector<MaterialFace>& faces, const SizeField& h, const Options& options)
{
    const Sizes wanted(h);
    if (wanted.isUniform()) return wanted;
    std::vector<std::array<Point3, 3>> triangles;
    // Short segments show better what is inside. But if they cross each other, long ones may not.
    for (const double part : {0.1, 1.0}) {
        try {
            Domain domain = collect(faces, wanted, options.planeTolerance);
            for (Edge& edge : domain.curves)
                if (!edge.curve.isStraight()) edge.longest = part * edge.curve.length();
            std::vector<Piece> pieces;
            const Mesh1D outline = sampleApart(domain, wanted, options.maxHalvings, pieces);
            triangles = detail::trianglesIn(outline, wanted, onThisSide(domain, options));
            break;
        } catch (const Error&) {
            // What is wrong with the faces shows when they are to be triangulated.
        }
    }
    return triangles.empty() ? wanted : Sizes(h, triangles);
}

} // namespace

Mesh1D sampleFace(const TopoDS_Face& face, const SizeField& h, const std::vector<int>& halvings)
{
    requireSurface(face);
    const Sizes sizes = limitSizes({{face, 0}}, h, {});
    std::vector<Piece> pieces;
    const Domain domain = collect({face}, {false}, sizes);
    Mesh1D mesh = sample(domain, sizes, halvings, pieces);
    nameMaterials(mesh.segments, {{face, 0}});
    return mesh;
}

Mesh1D sampleFaces(const std::vector<MaterialFace>& faces, const SizeField& h,
                   const std::vector<int>& halvings)
{
    const Sizes sizes = limitSizes(faces, h, {});
    std::vector<Piece> pieces;
    const Domain domain = collect(faces, sizes, Options().planeTolerance);
    Mesh1D mesh = sample(domain, sizes, halvings, pieces);
    nameMaterials(mesh.segments, faces);
    return mesh;
}

TriMesh triangulate(const TopoDS_Face& face, const SizeField& h, const Options& options)
{
    return triangulate(std::vector<MaterialFace>{{face, 0}}, h, options);
}

TriMesh triangulate(const std::vector<MaterialFace>& faces, const SizeField& h,
                    const Options& options)
{
    const Sizes sizes = limitSizes(faces, h, options);
    const Domain domain = collect(faces, sizes, options.planeTolerance);
    std::vector<Piece> pieces;
    const Mesh1D boundary = sampleApart(domain, sizes, options.maxHalvings, pieces);
    for (const auto& [id, other] : findCoarseEdges(boundary, pieces, domain, true))
        throw Error(ErrorCode::Crossing,
                    nameOf(id) + " crosses or covers " + nameOf(other) +
                        ", or needs more points to keep clear of it: then use a larger "
                        "maxHalvings or a smaller h",
                    {id, other});
    try {
        TriMesh mesh = detail::triangulate(boundary, sizes, onThisSide(domain, options));
        nameMaterials(mesh.segments, faces);
        for (int& mat : mesh.matID) mat = faces.at(mat - 1).matID;
        return mesh;
    } catch (const Error& e) {
        if (e.code() != ErrorCode::Crossing && e.code() != ErrorCode::WrongLoops &&
            e.code() != ErrorCode::WrongMaterials)
            throw;
        throw explain(e.code(), e.edges(), faces.size() > 1);
    }
}

} // namespace adelaide
