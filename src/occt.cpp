// CAD faces in, triangles out (docs/algorithm.md, sections 1 and 3). The only file that needs
// Open CASCADE.
#include "adelaide/occt.hpp"
#include "environment.hpp"
#include "striptree.hpp"
#include "triangulate.hpp"

#include <Adaptor3d_Curve.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_OffsetCurve.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_IndexedMap.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>
#include <Standard_OutOfMemory.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <functional>
#include <limits>
#include <map>
#include <new>
#include <numeric>
#include <set>

namespace adelaide {
namespace {

using detail::operator+;
using detail::operator-;
using detail::operator*;
using detail::Sizes;
using detail::Strip;
using detail::Vec2;
using ShapeMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

Point3 toPoint3(const gp_Pnt& p) { return {p.X(), p.Y(), p.Z()}; }

/// Runs f. What Open CASCADE throws becomes an Error.
template <class F>
auto guarded(const F& f)
{
    const detail::PlainArithmetic plain;
    try {
        return f();
    } catch (const Standard_OutOfMemory&) {
        throw std::bad_alloc();
    } catch (const Standard_Failure&) {
        throw Error(ErrorCode::SamplingFailed, "Open CASCADE cannot evaluate the faces");
    }
}

[[noreturn]] void fail(ErrorCode code, int edge, const std::string& what)
{
    throw Error(code, "edge " + std::to_string(edge) + " " + what, {edge});
}

[[noreturn]] void failTooManyPieces(int edge)
{
    fail(ErrorCode::InvalidInput, edge,
         "would be cut into more than 10 million pieces: h is too small, or they are halved too "
         "often");
}

/// The largest number that occurs when a point of the curve is computed. The center of a flat arc
/// is far away, for example.
double largestNumber(const Adaptor3d_Curve& curve)
{
    const auto reach = [](const gp_Pnt& p) { return p.Distance(gp::Origin()); };
    const double ends = std::max(reach(curve.Value(curve.FirstParameter())),
                                 reach(curve.Value(curve.LastParameter())));
    const auto farthest = [&](const auto& spline) {
        double most = 0;
        for (int k = 1; k <= spline->NbPoles(); ++k) most = std::max(most, reach(spline->Pole(k)));
        return most;
    };
    switch (curve.GetType()) {
    case GeomAbs_Line: return ends + reach(curve.Line().Location());
    case GeomAbs_Circle: return reach(curve.Circle().Location()) + curve.Circle().Radius();
    case GeomAbs_Ellipse: return reach(curve.Ellipse().Location()) + curve.Ellipse().MajorRadius();
    case GeomAbs_Hyperbola: return ends + reach(curve.Hyperbola().Location());
    case GeomAbs_Parabola: return ends + reach(curve.Parabola().Location());
    case GeomAbs_BezierCurve: return farthest(curve.Bezier());
    case GeomAbs_BSplineCurve: return farthest(curve.BSpline());
    case GeomAbs_OffsetCurve:
        return ends + largestNumber(GeomAdaptor_Curve(curve.OffsetCurve()->BasisCurve()));
    default: return ends;
    }
}

/// The curve of an edge, measured along its length.
/// (GCPnts_UniformAbscissa cuts a curve too, but can take a second for one long spline.)
class EdgeCurve {
public:
    /// `id` is for messages.
    EdgeCurve(const TopoDS_Edge& edge, int id, const Sizes& sizes)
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
        if (!(length() <= detail::HUGE_LENGTH))
            fail(ErrorCode::SamplingFailed, id, "is infinitely long or not defined everywhere");
        if (sizes.isUniform() && length() > detail::MAX_PIECES * sizes({})) failTooManyPieces(id);
        for (const std::size_t k : joints)
            if (k > 0 && isCorner(k, sizes)) corners_.push_back(s_[k]);
        // It may have been far away before it was moved to its place.
        const double moved = 2 * curve_.Trsf().TranslationPart().Modulus();
        error_ = std::min(2e-15 * (largestNumber(curve_) + moved), Precision::Confusion());
    }

    bool isStraight() const { return curve_.GetType() == GeomAbs_Line; }
    double length() const { return s_.back(); }
    /// Rounding errors can change the distance between two points by so much.
    double error() const { return error_; }
    /// How far along the curve its corners are. A polyline has some, for example.
    const std::vector<double>& corners() const { return corners_; }
    double lengthUpTo(double parameter) const { return interpolate(u_, s_, parameter); }
    Point3 at(double length) const { return toPoint3(curve_.Value(parameterAt(length))); }

    /// How long the curve is from one place to another, and rather more than less. It would not do
    /// to subtract them: between two entries of the table they are not so exact, because the speed
    /// of the curve is not quite constant.
    double lengthBetween(double from, double to) const
    {
        if (isStraight() || curve_.GetType() == GeomAbs_Circle) return to - from;
        const double u = parameterAt(from), v = parameterAt(to);
        const auto part = [&](double a, double b) {
            return lengthOf(curve_.Value(a), curve_.Value(0.5 * (a + b)), curve_.Value(b), 1);
        };
        const std::size_t first = std::upper_bound(u_.begin(), u_.end(), u) - u_.begin(),
                          end = std::lower_bound(u_.begin(), u_.end(), v) - u_.begin();
        if (first >= end) return part(u, v); // there is no entry between them
        return part(u, u_[first]) + (s_[end - 1] - s_[first]) + part(u_[end - 1], v);
    }

private:
    double parameterAt(double length) const { return interpolate(s_, u_, length); }

    /// The length of a short curve through three points: that of the chords, and a bit more. With
    /// twice as many chords the error is about a quarter, so the sum would end at a third more.
    static double lengthOf(const gp_Pnt& a, const gp_Pnt& b, const gp_Pnt& c, double more = 1.0 / 3)
    {
        const double two = a.Distance(b) + b.Distance(c);
        return two + more * (two - a.Distance(c));
    }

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
    /// that its speed hardly changes: between two entries a place is wrong by |a - b| / 8.
    void add(const gp_Pnt& first, double u, const gp_Pnt& last, const Sizes& sizes, int depth)
    {
        const double uMiddle = 0.5 * (u_.back() + u);
        const gp_Pnt middle = curve_.Value(uMiddle);
        const double a = first.Distance(middle), b = middle.Distance(last);
        const bool isFinite = a + b <= detail::HUGE_LENGTH;
        const double h = isFinite ? sizes(toPoint3(middle)) : 1;
        const bool isUneven = std::abs(a - b) > std::min(0.004 * h, 0.1 * (a + b));
        const bool coarse = a + b > 1e-4 * h && a + b < detail::MAX_PIECES * h &&
                            (isUneven || a + b > 1.0001 * first.Distance(last));
        if (isFinite && (depth < 3 || (coarse && depth < 20 && u_.size() < 10000000))) {
            add(first, uMiddle, middle, sizes, depth + 1);
            add(middle, u, last, sizes, depth + 1);
        } else {
            const double longer = a + b > 0 ? lengthOf(first, middle, last) / (a + b) : 1;
            u_.push_back(uMiddle);
            s_.push_back(s_.back() + longer * a);
            u_.push_back(u);
            s_.push_back(s_.back() + longer * b);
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
    double error_;
};

/// An edge of the domain, ready to be cut into segments.
struct Edge {
    EdgeCurve curve;
    Segment segment; ///< what all of them have in common
    /// The points that the segments must go through: how far along the edge they are, and their
    /// numbers. These are the vertices of the edge and the corners of its curve.
    std::vector<std::pair<double, int>> stops;

    /// Adds the corners to `points`, which has the `vertices` already.
    Edge(const TopoDS_Edge& edge, const Segment& like, const Sizes& sizes, const ShapeMap& vertices,
         std::vector<Point3>& points)
        : curve(edge, like.edge, sizes), segment(like)
    {
        int first = -1, last = -1;
        for (TopoDS_Iterator it(edge); it.More(); it.Next()) {
            const TopoDS_Vertex vertex = TopoDS::Vertex(it.Value());
            const TopAbs_Orientation place = vertex.Orientation();
            if (place == TopAbs_EXTERNAL) continue;
            const int index = vertices.FindIndex(vertex) - 1;
            double along = 0;
            if (place == TopAbs_FORWARD) first = index;
            if (place == TopAbs_REVERSED) {
                last = index;
                along = curve.length();
            }
            if (place == TopAbs_INTERNAL) {
                along = curve.lengthUpTo(BRep_Tool::Parameter(vertex, edge));
                stops.emplace_back(along, index);
            }
            // The mesh goes through the vertices, so the curve has to do that too.
            const double gap = detail::norm(curve.at(along) - points[index]);
            if (!(gap <= BRep_Tool::Tolerance(vertex)) && !(gap <= 0.1 * sizes(points[index])))
                fail(ErrorCode::SamplingFailed, segment.edge, "does not go through its vertices");
        }
        if (first < 0 || last < 0) fail(ErrorCode::SamplingFailed, segment.edge, "has no end");
        for (const double corner : curve.corners()) {
            stops.emplace_back(corner, int(points.size()));
            points.push_back(curve.at(corner));
        }
        std::sort(stops.begin(), stops.end());
        stops.emplace(stops.begin(), 0, first);
        stops.emplace_back(curve.length(), last);
    }
};

void requireSurface(const TopoDS_Face& face)
{
    if (face.IsNull() || BRep_Tool::Surface(face).IsNull())
        throw Error(ErrorCode::InvalidInput, "the face has no surface");
}

Point3 placeOf(const TopoDS_Shape& vertex)
{
    const Point3 p = toPoint3(BRep_Tool::Pnt(TopoDS::Vertex(vertex)));
    if (!(detail::norm(p) <= detail::HUGE_LENGTH))
        throw Error(ErrorCode::SamplingFailed,
                    "a vertex has a coordinate that is not a number up to 1e30");
    return p;
}

/// The smallest h at a vertex of a face.
double leastSize(const TopoDS_Face& face, const Sizes& sizes)
{
    double least = std::numeric_limits<double>::infinity();
    for (TopExp_Explorer it(face, TopAbs_VERTEX); it.More(); it.Next())
        least = std::min(least, sizes(placeOf(it.Current())));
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
    if (!(normal.Magnitude() > 0 && (isPlane || height <= tolerance * std::min(h, size))))
        throw Error(ErrorCode::NotPlanar, "the surface of the face is not a plane");
    if (face.Orientation() == TopAbs_REVERSED) normal.Reverse();
    return {normal.X(), normal.Y(), normal.Z()};
}

/// The edges and vertices of all faces, each of them once.
struct Domain {
    ShapeMap edges, vertices;   ///< 1-based; they ignore the orientation
    std::vector<Point3> points; ///< the vertices, then the corners in the middle of an edge
    std::vector<int> single;    ///< vertices that no edge goes through
    std::deque<Edge> curves;    ///< of the edges that are in use
    double error = 0;           ///< the largest one of the curves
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
        domain.points.push_back(placeOf(domain.vertices(i)));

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
            domain.error = std::max(domain.error, domain.curves.back().curve.error());
        } catch (const Standard_OutOfMemory&) {
            throw;
        } catch (const Standard_Failure&) {
            fail(ErrorCode::SamplingFailed, id, "cannot be evaluated by Open CASCADE");
        }
    }
    return domain;
}

/// Curves are measured with small errors, so they may be longer than that by this factor.
constexpr double SPARE = 1 + 1e-4;

/// Where a curve of this length from a to b can be: in an ellipse with the focal points a and b.
Strip stripOf(Vec2 a, Vec2 b, double length)
{
    const double c = SPARE * length;
    return {a, b, 0.5 * std::sqrt(std::max(0.0, c * c - dot(b - a, b - a)))};
}

/// Finds points near a curve.
class PointTree {
public:
    struct Place {
        Vec2 x;
        int owner; ///< what the point belongs to
    };

    /// New points get a tree of their own, but trees of about the same size are joined.
    void add(std::vector<Place> points)
    {
        while (!trees_.empty() && trees_.back().points.size() < 2 * points.size()) {
            const std::vector<Place>& others = trees_.back().points;
            points.insert(points.end(), others.begin(), others.end());
            trees_.pop_back();
        }
        if (points.empty()) return;
        detail::StripTree tree(points, [](const Place& p) { return Strip{p.x, p.x}; });
        trees_.push_back({std::move(points), std::move(tree)});
    }

    /// Calls test(place) for all points in the strip, and for a few others, until it returns true.
    template <class Test>
    bool anyNear(const Strip& strip, const Test& test) const
    {
        return std::any_of(trees_.begin(), trees_.end(), [&](const Tree& t) {
            return t.tree.anyNear(strip, [&](int i) { return test(t.points[i]); });
        });
    }

private:
    struct Tree {
        std::vector<Place> points;
        detail::StripTree tree;
    };
    std::vector<Tree> trees_;
};

double angle(Vec2 a, Vec2 b) { return std::atan2(cross(a, b), dot(a, b)); }

/// The angle through which a point is seen to move from x while it follows a curve from p = at(s)
/// to q = at(t), where s and t are lengths along the curve. It is not longer than `length`.
double turning(const std::function<Vec2(double)>& at, double s, Vec2 p, double t, Vec2 q,
               double length, Vec2 x, int depth = 0)
{
    // Outside of the ellipse with the focal points p and q the curve cannot go around x.
    length = std::min(length, 1.25 * (t - s));
    if (norm(p - x) + norm(q - x) > length || depth == 20) return angle(p - x, q - x);
    const double middle = 0.5 * (s + t);
    const Vec2 m = at(middle);
    return turning(at, s, p, middle, m, length - norm(q - m), x, depth + 1) +
           turning(at, middle, m, t, q, length - norm(m - p), x, depth + 1);
}

/// Whether the curve from p = at(s) to q = at(t) passes x at no more than about this distance.
bool passes(const std::function<Vec2(double)>& at, double s, Vec2 p, double t, Vec2 q, Vec2 x,
            double distance)
{
    if (!(norm(p - x) + norm(q - x) <= 1.25 * (t - s) + 2 * distance)) return false;
    const double middle = 0.5 * (s + t);
    if (t - s < 0.1 * distance || middle == s || middle == t) return norm(p - x) <= distance;
    const Vec2 m = at(middle);
    return passes(at, s, p, middle, m, x, distance) || passes(at, middle, m, t, q, x, distance);
}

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
    if (!passes(onB, b.from, onB(b.from), b.to, onB(b.to), onA(0.5), touching)) return false;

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
    touching = std::max(touching, domain.error);
    std::vector<PointTree::Place> vertices;
    for (const Vec2 p : places) vertices.push_back({p, int(vertices.size())});
    PointTree all, tree; // of all vertices, and of one in each place
    all.add(vertices);
    std::vector<int> first(places.size()); // of the vertices in the same place
    for (int v = 0; v < int(places.size()); ++v) {
        first[v] = v;
        all.anyNear({places[v], places[v], touching}, [&](const PointTree::Place& other) {
            const bool isSame = other.owner < v && norm(other.x - places[v]) <= touching;
            if (isSame) first[v] = first[other.owner];
            return isSame;
        });
        domain.points[v] = domain.points[first[v]];
    }
    const auto isCopy = [&](const PointTree::Place& p) { return first[p.owner] != p.owner; };
    vertices.erase(std::remove_if(vertices.begin(), vertices.end(), isCopy), vertices.end());
    tree.add(vertices);

    std::map<std::pair<int, int>, std::vector<Span>> spans;   // by the vertices at the ends
    std::vector<const Edge*> lastUse(places.size(), nullptr); // of each vertex
    for (Edge& edge : domain.curves) {
        for (auto& stop : edge.stops) {
            stop.second = first[stop.second];
            lastUse[stop.second] = &edge;
        }
        const double length = edge.curve.length();
        if (edge.stops.front().second == edge.stops.back().second && length <= 4 * touching) {
            edge.stops.resize(1); // all of it is in one place
            continue;
        }

        // Follows the curve from p = at(s) to q = at(t) where other vertices are near. It is not
        // longer than `most`.
        const auto at = [&](double along) { return domain.flat(edge.curve.at(along)); };
        const auto isOther = [&](int v) { return lastUse[v] != &edge; };
        const std::function<void(double, Vec2, double, Vec2, double)> follow =
            [&](double s, Vec2 p, double t, Vec2 q, double most) {
                most = std::min(most, 1.25 * (t - s));
                const Strip strip = stripOf(p, q, most + 2 * touching);
                if (!tree.anyNear(strip, [&](const PointTree::Place& vertex) {
                        return isOther(vertex.owner) && areClose(strip, {vertex.x, vertex.x});
                    }))
                    return;
                const double middle = 0.5 * (s + t);
                if (t - s >= 0.1 * touching && middle != s && middle != t) {
                    const Vec2 m = at(middle);
                    follow(s, p, middle, m, most - norm(q - m));
                    follow(middle, m, t, q, most - norm(m - p));
                    return;
                }
                tree.anyNear({p, p, touching}, [&](const PointTree::Place& vertex) {
                    if (!isOther(vertex.owner) || norm(vertex.x - p) > touching) return false;
                    edge.stops.insert(edge.stops.end() - 1, {s, vertex.owner});
                    lastUse[vertex.owner] = &edge;
                    return false; // go on with the others
                });
            };
        const std::vector<std::pair<double, int>> own = edge.stops;
        for (std::size_t k = 1; k < own.size(); ++k) {
            const double from = own[k - 1].first, to = own[k].first;
            follow(from, at(from), to, at(to), SPARE * edge.curve.lengthBetween(from, to));
        }
        std::sort(edge.stops.begin() + 1, edge.stops.end() - 1);
        for (std::size_t k = edge.stops.size() - 1; k > 0; --k)
            if (edge.stops[k].second == edge.stops[k - 1].second && // both are in one place
                edge.stops[k].first - edge.stops[k - 1].first <= 4 * touching)
                edge.stops.erase(edge.stops.begin() + (k > 1 ? k - 1 : k));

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
    for (const PointTree::Place& p : vertices)
        if (!lastUse[p.owner]) domain.single.push_back(p.owner);
}

Domain collect(const std::vector<MaterialFace>& faces, const Sizes& sizes, double planeTolerance)
{
    if (faces.empty()) throw Error(ErrorCode::InvalidInput, "there are no faces");
    std::vector<TopoDS_Face> shapes;
    std::vector<bool> turned;
    Point3 normal;
    for (const MaterialFace& f : faces) {
        requireSurface(f.face);
        const Point3 n = planeNormal(f.face, leastSize(f.face, sizes), planeTolerance);
        if (shapes.empty()) normal = n;
        shapes.push_back(f.face);
        turned.push_back(n.x * normal.x + n.y * normal.y + n.z * normal.z < 0);
    }
    Domain domain = collect(shapes, turned, sizes);
    domain.normal = normal;
    if (domain.points.empty()) return domain;
    const Point3 o = domain.points[0];
    domain.plane = gp_Ax2(gp_Pnt(o.x, o.y, o.z), gp_Dir(normal.x, normal.y, normal.z));
    connect(domain, sizes, 2 * planeTolerance, faces.size() > 1);
    return domain;
}

/// How long the pieces of an edge may be, whatever h is: these are parts of its length. Straight
/// edges ignore the second.
struct Range {
    double shortest = 0, longest = 1;
};

/// After so many, a piece is far too short to see.
constexpr int MANY_HALVINGS = 40;

/// The edges of a domain, cut into pieces. A straight segment stands for each piece.
class Sampling {
public:
    Sampling(const Domain& domain, const Sizes& sizes, const Range& range = {});

    /// Halves all pieces of edge e, halvings[e] times.
    void halve(const std::vector<int>& halvings);

    /// Halves pieces until all edges are apart. If maxHalvings are not enough for that, returns an
    /// edge that needs more, and what is in its way: another edge, or 0 for a vertex.
    std::vector<int> keepApart(int maxHalvings);

    /// Halves more of them until no face gets much larger than it is, as far as that is possible.
    /// To be called after keepApart, if that was successful.
    void keepAreas(int maxHalvings);

    Mesh1D mesh() const;

    /// What is closer than this counts as one place.
    double tolerance() const { return tolerance_; }

    /// Places on the edges from which h grows much faster than the sizes said.
    std::vector<detail::Sample> surprises;

private:
    /// A point on an edge, and the piece of its curve from there to the next one.
    struct Node {
        double along = 0;  ///< how far along the curve the point is
        double length = 0; ///< of all pieces up to there
        Point3 point;
        Vec2 flat;                 ///< the point in the plane
        int vertex = -1;           ///< its number, if this is a point of the domain
        std::uint8_t halvings = 0; ///< how often the piece has been halved
        bool isNew = true;         ///< nobody has looked at the piece yet
        bool isCoarse = false;     ///< it needs another point
    };

    struct Line {
        const Edge* edge = nullptr;
        std::vector<Node> nodes; ///< the last one has no piece
        double gap = 0;          ///< between the curve and a point on it, at most
        /// The area on the left of the straight line from the first point to the last, up to the
        /// segments.
        double area = 0;
        /// The areas between the segments and the curve, and the number of pieces: sums over the
        /// pieces that have been halved so many times.
        std::vector<double> bulges, counts;

        int number() const { return edge->segment.edge; }
        bool isStraight() const { return edge->curve.isStraight(); }
        int pieces() const { return int(nodes.size()) - 1; }
        /// Of the way from one point to another.
        double between(int k, int l) const { return nodes[l].length - nodes[k].length + 2 * gap; }

        /// The same sums if every piece were halved until it has been halved that often at least.
        /// Four times less is left between a curve and its segments when they are halved.
        double bulgeAt(int level) const { return sumAt(bulges, level, -2); }
        double countAt(int level) const { return sumAt(counts, level, 1); }
        static double sumAt(const std::vector<double>& sums, int level, int power)
        {
            double sum = 0;
            for (int h = 0; h < int(sums.size()); ++h)
                sum += std::ldexp(sums[h], power * std::max(level - h, 0));
            return sum;
        }
    };

    /// A point of a curve, and how far along it is.
    struct Place {
        double along;
        Vec2 x;
    };

    /// What was a piece when the tree was made. It may have been halved since then.
    struct Stretch {
        Strip strip; ///< the curve does not leave it
        int line;
        double from, to; ///< along the curve
    };

    enum { NOTHING = -2, VERTEX = -1 }; // where the number of a line is expected

    Node nodeAt(const Line& line, double along) const;
    void append(Line& line, Node node) const;
    void cut(const Edge& edge, const Sizes& sizes, const Range& range);
    void halveCoarse(int l, std::vector<PointTree::Place>& added);
    void raise(int l, int level, std::vector<PointTree::Place>& added);
    Place between(const EdgeCurve& curve, const Place& a, const Place& b) const;
    double bulge(const EdgeCurve& curve, const Place& a, const Place& x, const Place& b,
                 double parts) const;
    void measure(Line& line) const;
    double countPieces() const;
    void plantTree();
    bool isBetween(const Line& line, int k, Vec2 x) const;
    bool isCutOff(const Line& line, int k, Vec2 x, bool strict) const;
    int inTheWay(int l, int k, bool strict) const;
    std::vector<int> findCrossing() const;
    bool markCoarse(Line& line, int from, int to, Vec2 x) const;
    std::set<int> findCoarse(const std::vector<int>& changed,
                             const std::vector<PointTree::Place>& added);
    bool refine(std::vector<int> changed, std::vector<PointTree::Place> added, int maxHalvings);
    std::vector<int> levelsForAreas(int maxHalvings) const;

    const Domain* domain_;
    std::vector<Line> lines_;
    /// The lines that joined two vertices in one piece at first.
    std::map<std::pair<int, int>, std::vector<int>> direct_;
    PointTree points_; // of all lines
    std::vector<Stretch> stretches_;
    detail::StripTree tree_; // of the stretches
    double tolerance_ = 0;
    double mostPieces_ = 0; // of all lines together
};

Sampling::Sampling(const Domain& domain, const Sizes& sizes, const Range& range) : domain_(&domain)
{
    for (const Edge& edge : domain.curves)
        if (edge.stops.size() > 1) cut(edge, sizes, range);

    double largest = 0, shortest = detail::HUGE_LENGTH;
    for (int l = 0; l < int(lines_.size()); ++l)
        for (int k = 0; k < lines_[l].pieces(); ++k) {
            const Node &a = lines_[l].nodes[k], &b = lines_[l].nodes[k + 1];
            const Point3 p = a.point;
            largest = std::max({largest, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
            shortest = std::min(shortest, b.length - a.length);
            if (a.vertex >= 0 && b.vertex >= 0)
                direct_[std::minmax(a.vertex, b.vertex)].push_back(l);
        }
    tolerance_ = detail::samePlace(largest, shortest, domain.error);
    for (Line& line : lines_) line.gap = std::max(line.gap, tolerance_);
}

Sampling::Node Sampling::nodeAt(const Line& line, double along) const
{
    Node node;
    node.along = along;
    node.point = line.edge->curve.at(along);
    node.flat = domain_->flat(node.point);
    return node;
}

/// Makes this the last point of the line.
void Sampling::append(Line& line, Node node) const
{
    if (!line.nodes.empty()) {
        const Node& last = line.nodes.back();
        node.length = last.length + line.edge->curve.lengthBetween(last.along, node.along);
    }
    line.nodes.push_back(node);
}

void Sampling::cut(const Edge& edge, const Sizes& sizes, const Range& range)
{
    const std::vector<std::pair<double, int>>& stops = edge.stops;
    Line line;
    line.edge = &edge;
    const auto addVertex = [&](double along, int vertex) {
        Node node = nodeAt(line, along);
        const Point3 place = domain_->points[vertex];
        line.gap = std::max(line.gap, detail::norm(place - node.point));
        node.point = place;
        node.flat = domain_->flat(place);
        node.vertex = vertex;
        append(line, node);
    };
    addVertex(0, stops[0].second);
    for (std::size_t k = 1; k < stops.size(); ++k) {
        const double from = stops[k - 1].first, to = stops[k].first;
        // No segment may be longer than h, and a loop has to become a triangle at least.
        double longest = edge.curve.length();
        if (!edge.curve.isStraight()) longest *= range.longest;
        if (stops.front().second == stops.back().second)
            longest = std::min(longest, stops.back().first / 3);
        if (stops[k - 1].second == stops[k].second) longest = std::min(longest, (to - from) / 3);
        const auto sizeAt = [&](double along) {
            const double h = sizes(edge.curve.at(along));
            return std::min(longest, std::max(range.shortest * edge.curve.length(), h));
        };
        std::vector<double> jumps;
        const std::vector<double> ends =
            sizes.isUniform() ? detail::divide(from, to, sizeAt(from))
                              : detail::divide(from, to, sizeAt, sizes.slope(), jumps);
        if (ends.empty()) failTooManyPieces(edge.segment.edge);
        for (const double along : jumps) {
            const Point3 p = edge.curve.at(along);
            surprises.push_back({p, sizes(p)});
        }
        for (std::size_t i = 0; i + 1 < ends.size(); ++i) append(line, nodeAt(line, ends[i]));
        addVertex(to, stops[k].second);
    }
    lines_.push_back(std::move(line));
}

/// Puts a point in the middle of each piece that is marked, and adds these points to the list.
void Sampling::halveCoarse(int l, std::vector<PointTree::Place>& added)
{
    Line& line = lines_[l];
    const EdgeCurve& curve = line.edge->curve;
    std::vector<Node> nodes;
    nodes.reserve(line.nodes.size() +
                  std::count_if(line.nodes.begin(), line.nodes.end(),
                                [](const Node& node) { return node.isCoarse; }));
    double length = 0; // of all pieces so far
    for (int k = 0; k <= line.pieces(); ++k) {
        Node node = line.nodes[k];
        const Node& next = line.nodes[std::min(k + 1, line.pieces())];
        const double old = next.length - node.length, half = 0.5 * (node.along + next.along);
        const bool isHalved = node.isCoarse && half != node.along && half != next.along;
        node.length = length;
        node.halvings += node.isCoarse;
        node.isNew = node.isNew || isHalved;
        node.isCoarse = false;
        nodes.push_back(node);
        if (!isHalved) { // or there is no number between its ends
            length += old;
            continue;
        }
        Node middle = nodeAt(line, half);
        middle.halvings = node.halvings;
        middle.length = length + curve.lengthBetween(node.along, half);
        length = middle.length + curve.lengthBetween(half, next.along);
        added.push_back({middle.flat, l});
        nodes.push_back(middle);
    }
    line.nodes = std::move(nodes);
}

/// Halves pieces of the line until every one has been halved that often at least.
void Sampling::raise(int l, int level, std::vector<PointTree::Place>& added)
{
    for (bool isDone = false; !isDone;) {
        isDone = true;
        Line& line = lines_[l];
        for (int k = 0; k < line.pieces(); ++k)
            if (line.nodes[k].halvings < level) line.nodes[k].isCoarse = !(isDone = false);
        if (!isDone) halveCoarse(l, added);
    }
}

void Sampling::halve(const std::vector<int>& halvings)
{
    std::vector<PointTree::Place> added;
    for (int l = 0; l < int(lines_.size()); ++l) {
        const int number = lines_[l].number();
        if (number >= int(halvings.size()) || halvings[number] <= 0) continue;
        if (std::ldexp(lines_[l].pieces(), halvings[number]) > detail::MAX_PIECES)
            failTooManyPieces(number);
        raise(l, halvings[number], added);
    }
}

Mesh1D Sampling::mesh() const
{
    Mesh1D mesh;
    mesh.points = domain_->points;
    for (const Line& line : lines_) {
        Segment segment = line.edge->segment;
        segment.a = line.nodes[0].vertex;
        for (int k = 1; k <= line.pieces(); ++k) {
            const Node& node = line.nodes[k];
            segment.b = node.vertex >= 0 ? node.vertex : int(mesh.points.size());
            if (node.vertex < 0) mesh.points.push_back(node.point);
            mesh.segments.push_back(segment);
            segment.a = segment.b;
        }
    }
    return mesh;
}

double Sampling::countPieces() const
{
    double pieces = 0;
    for (const Line& line : lines_) pieces += line.pieces();
    return pieces;
}

void Sampling::plantTree()
{
    stretches_.clear();
    for (int l = 0; l < int(lines_.size()); ++l) {
        const Line& line = lines_[l];
        for (int k = 0; k < line.pieces() && !line.isStraight(); ++k) {
            const Node &a = line.nodes[k], &b = line.nodes[k + 1];
            stretches_.push_back(
                {stripOf(a.flat, b.flat, line.between(k, k + 1)), l, a.along, b.along});
        }
    }
    tree_ = detail::StripTree(stretches_, [](const Stretch& s) { return s.strip; });
}

/// Whether x is between piece k of the line and its segment.
bool Sampling::isBetween(const Line& line, int k, Vec2 x) const
{
    const Node &a = line.nodes[k], &b = line.nodes[k + 1];
    const double length = SPARE * line.between(k, k + 1);
    if (norm(x - a.flat) + norm(x - b.flat) > length) return false;
    const auto at = [&](double along) { return domain_->flat(line.edge->curve.at(along)); };
    // The way along the curve and back leads around x if it is between them, else past it.
    return std::abs(turning(at, a.along, a.flat, b.along, b.flat, length, x) +
                    angle(b.flat - x, a.flat - x)) > 4;
}

/// Whether piece k of the line needs more points, because x is between it and its segment. Unless
/// `strict`, it is enough if the segment comes far too close to x.
bool Sampling::isCutOff(const Line& line, int k, Vec2 x, bool strict) const
{
    const Vec2 a = line.nodes[k].flat, b = line.nodes[k + 1].flat, d = b - a;
    const double length = line.between(k, k + 1), chord = norm(d), toA = norm(x - a),
                 toB = norm(x - b);
    if (toA + toB > SPARE * length || std::min(toA, toB) <= line.gap || chord == 0) return false;
    if (chord < 1e-9 * length) return isBetween(line, k, x);
    const Vec2 normal = 1 / chord * Vec2{-d.y, d.x};
    const double height = dot(x - a, normal);
    const Vec2 foot = x - height * normal;
    if (std::abs(height) <= tolerance_) // on the segment, which will be split there
        return !strict && (isBetween(line, k, foot + tolerance_ * normal) ||
                           isBetween(line, k, foot - tolerance_ * normal));
    // On the curve, or almost, is as good as in front of it. Too close: the segment takes nine
    // tenths of the space between x and the curve.
    return isBetween(line, k, x) ||
           isBetween(line, k, x - std::copysign(0.5 * tolerance_, height) * normal) ||
           (!strict && isBetween(line, k, foot - 9 * height * normal));
}

/// What is in the way of piece k of line l: a point of another line, a single VERTEX, or NOTHING.
/// That is so if something lies between the segment and the curve that it stands for. It would end
/// up on the wrong side of the edge, and what it belongs to would cross the segment. Nothing else
/// can go wrong (docs/algorithm.md, section 3.2).
int Sampling::inTheWay(int l, int k, bool strict) const
{
    const Line& line = lines_[l];
    if (line.isStraight()) return NOTHING;
    const Node &a = line.nodes[k], &b = line.nodes[k + 1];
    if (a.vertex >= 0 && b.vertex >= 0) {
        // Only one curve between two vertices can be a single segment.
        const std::vector<int>& twins = direct_.at(std::minmax(a.vertex, b.vertex));
        if (twins.size() > 1) return twins[twins[0] == l];
    }
    int other = NOTHING;
    points_.anyNear(stripOf(a.flat, b.flat, line.between(k, k + 1)),
                    [&](const PointTree::Place& p) {
                        if (isCutOff(line, k, p.x, strict)) other = p.owner;
                        return other != NOTHING;
                    });
    return other;
}

/// An edge that is not apart from others, and what is in its way. Empty if there is none.
std::vector<int> Sampling::findCrossing() const
{
    for (int l = 0; l < int(lines_.size()); ++l)
        for (int k = 0; k < lines_[l].pieces(); ++k)
            if (const int other = inTheWay(l, k, true); other != NOTHING)
                return {lines_[l].number(), other == VERTEX ? 0 : lines_[other].number()};
    return {};
}

/// Marks what needs another point because of x, of the pieces between two points of the line.
bool Sampling::markCoarse(Line& line, int from, int to, Vec2 x) const
{
    if (to <= from) return false; // a piece without a length
    if (to - from == 1) {
        Node& node = line.nodes[from];
        if (node.isNew || node.isCoarse || !isCutOff(line, from, x, false)) return false;
        return node.isCoarse = true;
    }
    if (norm(x - line.nodes[from].flat) + norm(x - line.nodes[to].flat) >
        SPARE * line.between(from, to))
        return false;
    const int middle = (from + to) / 2;
    const bool isFirst = markCoarse(line, from, middle, x);
    return markCoarse(line, middle, to, x) || isFirst;
}

/// Marks the pieces that need another point. Looks at those that are new, which can only be in the
/// lines that have changed, and at the others where points were added. Returns the lines in which
/// some are marked.
std::set<int> Sampling::findCoarse(const std::vector<int>& changed,
                                   const std::vector<PointTree::Place>& added)
{
    std::set<int> coarse;
    std::size_t pieces = 0, fresh = 0; // of curved lines, and those of them that are new
    for (const Line& line : lines_)
        if (!line.isStraight()) pieces += line.pieces();
    for (const int l : changed) {
        Line& line = lines_[l];
        for (int k = 0; k < line.pieces() && !line.isStraight(); ++k) {
            if (!line.nodes[k].isNew) continue;
            ++fresh;
            if (inTheWay(l, k, false) == NOTHING) continue;
            line.nodes[k].isCoarse = true;
            coarse.insert(l);
        }
    }

    if (!added.empty() && fresh < pieces) {
        if (pieces > 2 * stretches_.size()) plantTree();
        for (const PointTree::Place& p : added)
            tree_.anyNear({p.x, p.x}, [&](int i) {
                const Stretch& s = stretches_[i];
                std::vector<Node>& nodes = lines_[s.line].nodes;
                const auto indexOf = [&](double along) {
                    const auto isBefore = [](const Node& n, double x) { return n.along < x; };
                    return int(std::lower_bound(nodes.begin(), nodes.end(), along, isBefore) -
                               nodes.begin());
                };
                if (markCoarse(lines_[s.line], indexOf(s.from), indexOf(s.to), p.x))
                    coarse.insert(s.line);
                return false; // go on with the others
            });
    }
    for (const int l : changed)
        for (Node& node : lines_[l].nodes) node.isNew = false;
    return coarse;
}

/// Halves pieces until none of them is too coarse. Looks first at what has changed and at what is
/// near the points that were added there, then at what this changes. Returns false if some need
/// more than maxHalvings.
bool Sampling::refine(std::vector<int> changed, std::vector<PointTree::Place> added,
                      int maxHalvings)
{
    bool areEnough = true;
    double pieces = countPieces();
    while (!changed.empty()) {
        points_.add(added);
        const std::set<int> coarse = findCoarse(changed, added);
        changed.clear();
        added.clear();
        for (const int l : coarse) {
            for (Node& node : lines_[l].nodes) {
                if (!node.isCoarse) continue;
                if (node.halvings < maxHalvings && pieces < mostPieces_)
                    ++pieces;
                else
                    node.isCoarse = areEnough = false;
            }
            const std::size_t before = added.size();
            halveCoarse(l, added);
            if (added.size() > before) changed.push_back(l);
        }
    }
    return areEnough;
}

std::vector<int> Sampling::keepApart(int maxHalvings)
{
    maxHalvings = std::min(maxHalvings, MANY_HALVINGS);
    std::vector<int> all(lines_.size()), lineAt(domain_->points.size(), NOTHING);
    std::iota(all.begin(), all.end(), 0);
    for (const int v : domain_->single) lineAt[v] = VERTEX;
    std::vector<PointTree::Place> places;
    for (const int l : all)
        for (const Node& node : lines_[l].nodes) {
            if (node.vertex >= 0) lineAt[node.vertex] = l;
            if (node.vertex < 0) places.push_back({node.flat, l});
        }
    for (std::size_t v = 0; v < lineAt.size(); ++v)
        if (lineAt[v] != NOTHING) places.push_back({domain_->flat(domain_->points[v]), lineAt[v]});

    // If many edges overlap each other, it would take too long to go on until all are at the end.
    mostPieces_ = std::min(detail::MAX_PIECES, std::max(1e6, 32 * countPieces()));
    if (refine(all, places, maxHalvings)) return {};
    return findCrossing();
}

/// The place in the middle of the curve from a to b.
Sampling::Place Sampling::between(const EdgeCurve& curve, const Place& a, const Place& b) const
{
    const double along = 0.5 * (a.along + b.along);
    return {along, domain_->flat(curve.at(along))};
}

/// The area between a curve from a to b, whose middle is x, and the straight line. It is > 0 if the
/// curve is on the right of the line. The whole curve is so many times as long as this part.
double Sampling::bulge(const EdgeCurve& curve, const Place& a, const Place& x, const Place& b,
                       double parts) const
{
    const auto area = [](const Place& p, const Place& q, const Place& r) {
        return 0.5 * cross(q.x - p.x, r.x - p.x);
    };
    const Place first = between(curve, a, x), second = between(curve, x, b);
    const double large = area(a, x, b), small = area(a, first, x) + area(x, second, b);
    // In a flat arc the two small triangles are a quarter of the large one, the next four are a
    // quarter of these, and so on. If that is almost so, the difference tells what to add.
    const double difference = small - 0.25 * large, chord = norm(b.x - a.x);
    const double error = std::abs(difference) * std::min(4 * std::abs(difference / large), 1.0);
    // The area of a thin face is what is left of much larger ones, so it needs small errors. But
    // few points can miss what a curve is like.
    if (parts >= 4096 || (parts >= 8 && !(error > 0.01 * Precision::Confusion() * chord)))
        return large + 4.0 / 3 * small + 4.0 / 45 * difference;
    return large + bulge(curve, a, first, x, 2 * parts) + bulge(curve, x, second, b, 2 * parts);
}

void Sampling::measure(Line& line) const
{
    const EdgeCurve& curve = line.edge->curve;
    const Vec2 o = line.nodes[0].flat;
    line.area = 0;
    line.bulges.clear();
    line.counts.clear();
    for (int k = 0; k < line.pieces(); ++k) {
        const Node &from = line.nodes[k], &to = line.nodes[k + 1];
        line.area += 0.5 * cross(from.flat - o, to.flat - o);
        if (from.halvings >= line.counts.size()) {
            line.bulges.resize(from.halvings + 1, 0);
            line.counts.resize(from.halvings + 1, 0);
        }
        ++line.counts[from.halvings];
        if (line.isStraight()) continue;
        const Place a{from.along, from.flat}, b{to.along, to.flat};
        line.bulges[from.halvings] += bulge(curve, a, between(curve, a, b), b,
                                            curve.length() / std::abs(to.along - from.along));
    }
}

/// How often all pieces of each line have to be halved, so that no face gets larger by more than a
/// quarter. Thin layers do on the outer side of a curve, unless the segments on their other side
/// take as much away.
std::vector<int> Sampling::levelsForAreas(int maxHalvings) const
{
    struct Face {
        std::vector<int> lines;      ///< around it
        double area = 0, length = 0; ///< of the face itself, and of its edges
        double gain = 0;             ///< of area by the segments
    };
    std::map<int, Face> faces;
    std::vector<int> levels(lines_.size(), 0);
    double pieces = countPieces();
    const auto canBeHalved = [&](int l) {
        return levels[l] < maxHalvings &&
               pieces + lines_[l].countAt(levels[l] + 1) - lines_[l].countAt(levels[l]) <=
                   mostPieces_;
    };
    const auto gainOf = [&](int l, int face, int level) { // what this line adds to the face
        const double bulge = lines_[l].bulgeAt(level);
        return lines_[l].edge->segment.matLeft == face ? -bulge : bulge;
    };
    for (int l = 0; l < int(lines_.size()); ++l) {
        const Line& line = lines_[l];
        while (line.counts[levels[l]] == 0) ++levels[l];
        const Segment& s = line.edge->segment;
        if (s.matLeft == s.matRight) continue; // a line in the middle of a face
        for (const int face : {s.matLeft, s.matRight}) {
            if (face == 0) continue;
            Face& f = faces[face];
            f.lines.push_back(l);
            const Vec2 o = lines_[f.lines[0]].nodes[0].flat, a = line.nodes.front().flat,
                       b = line.nodes.back().flat;
            f.area += (face == s.matLeft ? 1 : -1) *
                      (0.5 * cross(a - o, b - o) + line.area + line.bulgeAt(0));
            f.length += line.nodes.back().length;
            f.gain += gainOf(l, face, 0);
        }
    }

    std::vector<int> open; // faces to look at
    for (const auto& [face, f] : faces) open.push_back(face);
    while (!open.empty()) {
        const int face = open.back();
        const Face& f = faces.at(face);
        open.pop_back();
        // Open CASCADE takes what is thinner than this for nothing.
        if (f.gain <= 0.25 * f.area || f.area <= Precision::Confusion() * f.length) continue;
        const auto perLength = [&](int l) {
            return gainOf(l, face, levels[l]) / lines_[l].nodes.back().length;
        };
        double most = 0; // that a line adds per length
        for (const int l : f.lines)
            if (canBeHalved(l)) most = std::max(most, perLength(l));
        if (most == 0) continue;
        for (const int l : f.lines) {
            if (!canBeHalved(l) || perLength(l) < 0.5 * most) continue;
            const double less = gainOf(l, face, levels[l]) - gainOf(l, face, levels[l] + 1);
            pieces += lines_[l].countAt(levels[l] + 1) - lines_[l].countAt(levels[l]);
            ++levels[l];
            const Segment& s = lines_[l].edge->segment;
            for (const int side : {s.matLeft, s.matRight}) {
                if (side == 0) continue;
                faces.at(side).gain += side == face ? -less : less;
                open.push_back(side);
            }
        }
    }
    return levels;
}

void Sampling::keepAreas(int maxHalvings)
{
    maxHalvings = std::min(maxHalvings, MANY_HALVINGS);
    for (Line& line : lines_) measure(line);
    for (int most = maxHalvings; most > 0;) {
        const std::vector<int> levels = levelsForAreas(most);
        Sampling finer = *this;
        std::vector<int> changed;
        std::vector<PointTree::Place> added;
        for (int l = 0; l < int(lines_.size()); ++l) {
            finer.raise(l, levels[l], added);
            if (finer.lines_[l].pieces() > lines_[l].pieces()) changed.push_back(l);
        }
        if (changed.empty()) return;
        if (!finer.refine(changed, added, maxHalvings) && !finer.findCrossing().empty()) {
            // The new points are in the way of other lines, which cannot be halved so often.
            most = *std::max_element(levels.begin(), levels.end()) - 1;
            continue;
        }
        for (std::size_t l = 0; l < lines_.size(); ++l)
            if (finer.lines_[l].pieces() > lines_[l].pieces()) finer.measure(finer.lines_[l]);
        *this = std::move(finer);
    }
}

/// Replaces the number of a face by its matID. 0 stands for the outside.
void nameMaterial(int& mat, const std::vector<MaterialFace>& faces)
{
    if (mat != 0) mat = faces.at(mat - 1).matID;
}
void nameMaterials(std::vector<Segment>& segments, const std::vector<MaterialFace>& faces)
{
    for (Segment& s : segments) {
        nameMaterial(s.matLeft, faces);
        nameMaterial(s.matRight, faces);
    }
}

Options onThisSide(const Domain& domain, Options options)
{
    options.interior = Interior::Left;
    options.normal = domain.normal;
    return options;
}

/// Triangles that fill the faces, with the points of this sampling and more where that is too
/// coarse. None if that fails: what is wrong with the faces shows when they are to be triangulated.
std::vector<std::array<Point3, 3>> trianglesIn(const Domain& domain, Sampling sampling,
                                               const Sizes& sizes, const Options& options)
{
    try {
        sampling.keepApart(options.maxHalvings);
        return detail::trianglesIn(sampling.mesh(), sizes, onThisSide(domain, options),
                                   sampling.tolerance());
    } catch (const Error& e) {
        if (e.code() == ErrorCode::InvalidInput) throw;
        return {};
    }
}

/// h as it can be used in these faces, see Sizes.
Sizes limitSizes(const std::vector<MaterialFace>& faces, const SizeField& h, const Options& options)
{
    const Sizes wanted(h);
    if (wanted.isUniform()) return wanted;
    try {
        const Domain domain = collect(faces, wanted, options.planeTolerance);
        // Few points will do. Short segments show better what is inside. But if they cross each
        // other, long ones may not.
        for (const double longest : {0.1, 1.0}) {
            const auto triangles =
                trianglesIn(domain, Sampling(domain, wanted, {1e-3, longest}), wanted, options);
            if (!triangles.empty()) return Sizes(h, triangles);
        }
    } catch (const Error& e) {
        if (e.code() == ErrorCode::InvalidInput) throw;
    }
    return wanted;
}

/// Cuts the edges into pieces of these sizes, and lowers the sizes if that shows that they are too
/// large.
Sampling sample(const Domain& domain, Sizes& sizes, const Options& options)
{
    for (int round = 0;; ++round) {
        Sampling sampling(domain, sizes);
        if (sampling.surprises.empty() || round == detail::MOST_ROUNDS) return sampling;
        std::vector<detail::Sample> surprises = std::move(sampling.surprises);
        sizes.lookAgain(trianglesIn(domain, std::move(sampling), sizes, options),
                        std::move(surprises));
    }
}

/// Tells early if h, a number, is far too small: before there are millions of points on the edges.
void requireFewTriangles(const Domain& domain, const Sizes& sizes)
{
    double pieces = 0;
    for (const Edge& edge : domain.curves) pieces += edge.curve.length() / sizes({});
    if (pieces < 1e5) return;
    const Mesh1D rough = Sampling(domain, sizes, {0.1, 0.1}).mesh();
    const Point3 o = rough.points[0];
    Point3 area; // of all faces
    for (const Segment& s : rough.segments)
        area = area + 0.5 * ((s.matLeft != 0) - (s.matRight != 0)) *
                          detail::cross(rough.points[s.a] - o, rough.points[s.b] - o);
    const double expected = detail::countTriangles(detail::norm(area), sizes({}));
    if (expected > 1e10) detail::failTooMany(expected);
}

TriMesh fill(const std::vector<MaterialFace>& faces, const SizeField& h, const Options& options)
{
    detail::validate(options);
    Sizes sizes = limitSizes(faces, h, options);
    const Domain domain = collect(faces, sizes, options.planeTolerance);
    if (sizes.isUniform()) requireFewTriangles(domain, sizes);
    Sampling sampling = sample(domain, sizes, options);
    const std::vector<int> close = sampling.keepApart(options.maxHalvings);
    if (!close.empty())
        throw Error(ErrorCode::Crossing,
                    nameOf(close[0]) + " crosses or covers " + nameOf(close[1]) +
                        ", or needs more points to keep clear of it: then use a larger "
                        "maxHalvings or a smaller h",
                    close);
    sampling.keepAreas(options.maxHalvings);
    const Mesh1D boundary = sampling.mesh();
    if (boundary.segments.empty())
        throw Error(ErrorCode::InvalidInput, "the faces have no edges that are longer than 1e-7, "
                                             "the tolerance of Open CASCADE");
    try {
        TriMesh mesh =
            detail::triangulate(boundary, sizes, onThisSide(domain, options), sampling.tolerance());
        nameMaterials(mesh.segments, faces);
        for (int& mat : mesh.matID) nameMaterial(mat, faces);
        return mesh;
    } catch (const Error& e) {
        if (e.code() != ErrorCode::Crossing && e.code() != ErrorCode::WrongLoops &&
            e.code() != ErrorCode::WrongMaterials)
            throw;
        throw explain(e.code(), e.edges(), faces.size() > 1);
    }
}

} // namespace

Mesh1D sampleFace(const TopoDS_Face& face, const SizeField& h, const std::vector<int>& halvings)
{
    return guarded([&] {
        requireSurface(face);
        Sizes sizes = limitSizes({{face, 0}}, h, {});
        const Domain domain = collect({face}, {false}, sizes);
        Sampling sampling = sample(domain, sizes, {});
        sampling.halve(halvings);
        Mesh1D mesh = sampling.mesh();
        nameMaterials(mesh.segments, {{face, 0}});
        return mesh;
    });
}

Mesh1D sampleFaces(const std::vector<MaterialFace>& faces, const SizeField& h,
                   const std::vector<int>& halvings)
{
    return guarded([&] {
        Sizes sizes = limitSizes(faces, h, {});
        const Domain domain = collect(faces, sizes, Options().planeTolerance);
        Sampling sampling = sample(domain, sizes, {});
        sampling.halve(halvings);
        Mesh1D mesh = sampling.mesh();
        nameMaterials(mesh.segments, faces);
        return mesh;
    });
}

TriMesh triangulate(const TopoDS_Face& face, const SizeField& h, const Options& options)
{
    return triangulate(std::vector<MaterialFace>{{face, 0}}, h, options);
}

TriMesh triangulate(const std::vector<MaterialFace>& faces, const SizeField& h,
                    const Options& options)
{
    return guarded([&] { return fill(faces, h, options); });
}

} // namespace adelaide
