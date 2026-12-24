// CAD face in, triangles out (docs/algorithm.md, sections 1 and 3). The only file that needs
// Open CASCADE.
#include "adelaide/occt.hpp"
#include "predicates.hpp"

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_IndexedMap.hxx>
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
#include <set>

namespace adelaide {
namespace {

using detail::Vec2;
using ShapeMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

constexpr double MAX_PIECES = 1e7; // of one edge
constexpr int INNER = 6;           // points of the curve that are compared with a chord

/// The length of the curve of an edge as a function of its parameter, and the other way round.
/// (GCPnts_UniformAbscissa cuts a curve too, but can take a second for one long spline.)
class ArcLength {
public:
    ArcLength(const BRepAdaptor_Curve& curve, double h)
        : curve_(curve), h_(h), u_{curve.FirstParameter()}, s_{0}
    {
        NCollection_Array1<double> knots(1, curve.NbIntervals(GeomAbs_CN) + 1);
        curve.Intervals(knots, GeomAbs_CN);
        gp_Pnt last = curve.Value(u_[0]);
        for (int i = 2; i <= knots.Upper(); ++i) {
            const double u = i < knots.Upper() ? knots(i) : curve.LastParameter();
            if (u <= u_.back()) continue;
            const gp_Pnt p = curve.Value(u);
            add(last, u, p, 0);
            last = p;
        }
    }

    double total() const { return s_.back(); }
    double upTo(double parameter) const { return interpolate(u_, s_, parameter); }
    double parameter(double length) const { return interpolate(s_, u_, length); }

private:
    /// Extends the table to parameter u in steps so small that the curve is almost straight, and
    /// that its speed hardly changes: between two entries the length is wrong by |a - b| / 8.
    void add(const gp_Pnt& first, double u, const gp_Pnt& last, int depth)
    {
        const double uMiddle = 0.5 * (u_.back() + u);
        const gp_Pnt middle = curve_.Value(uMiddle);
        const double a = first.Distance(middle), b = middle.Distance(last);
        const bool coarse = a + b > 1e-4 * h_ && a + b < MAX_PIECES * h_ &&
                            (std::abs(a - b) > 0.004 * h_ || a + b > 1.0001 * first.Distance(last));
        if (depth < 3 || (coarse && depth < 20)) {
            add(first, uMiddle, middle, depth + 1);
            add(middle, u, last, depth + 1);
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

    const BRepAdaptor_Curve& curve_;
    double h_;
    std::vector<double> u_, s_; // parameters, and the length of the curve up to there
};

/// Adds the points and segments of an edge to the mesh. If there is a list `inner`, it gets INNER
/// points of the curve for every segment, evenly spaced between its ends.
void sampleEdge(const TopoDS_Edge& edge, int id, int w, double h, int halvings,
                const ShapeMap& vertices, Mesh1D& mesh, std::vector<Point3>* inner)
{
    const BRepAdaptor_Curve curve(edge);
    const ArcLength length(curve, h);

    int first = -1, last = -1;
    std::vector<std::pair<double, int>> stops; // the vertices, and how far along the edge they are
    for (TopoDS_Iterator it(edge); it.More(); it.Next()) {
        const TopoDS_Vertex vertex = TopoDS::Vertex(it.Value());
        const int index = vertices.FindIndex(vertex) - 1;
        if (vertex.Orientation() == TopAbs_FORWARD) first = index;
        if (vertex.Orientation() == TopAbs_REVERSED) last = index;
        if (vertex.Orientation() == TopAbs_INTERNAL)
            stops.emplace_back(length.upTo(BRep_Tool::Parameter(vertex, edge)), index);
    }
    if (first < 0 || last < 0)
        throw Error(ErrorCode::SamplingFailed, "edge " + std::to_string(id) + " has no end", {id});
    std::sort(stops.begin(), stops.end());
    stops.emplace(stops.begin(), 0, first);
    stops.emplace_back(length.total(), last);

    // No segment may be longer than h, and a closed edge has to become a triangle at least.
    const double longest = first == last ? std::min(h, length.total() / 3) : h;
    for (std::size_t k = 1; k < stops.size(); ++k) {
        const double start = stops[k - 1].first, end = stops[k].first;
        double pieces = 1;
        if (end > start)
            pieces = std::ldexp(std::max(1.0, std::ceil((end - start) / longest - 1e-6)), halvings);
        if (!(pieces <= MAX_PIECES))
            throw Error(ErrorCode::InvalidInput, "h is too small for edge " + std::to_string(id),
                        {id});

        const auto at = [&](double i) {
            const gp_Pnt p = curve.Value(length.parameter(start + (end - start) * i / pieces));
            return Point3{p.X(), p.Y(), p.Z()};
        };
        int from = stops[k - 1].second;
        for (int i = 1; i <= int(pieces); ++i) {
            int to = stops[k].second;
            if (i < int(pieces)) {
                to = int(mesh.points.size());
                mesh.points.push_back(at(i));
            }
            mesh.segments.push_back({from, to, id, w});
            for (int j = 1; inner && j <= INNER; ++j)
                inner->push_back(at(i - double(j) / (INNER + 1)));
            from = to;
        }
    }
}

void validate(const TopoDS_Face& face, double h)
{
    if (!(h > 0) || !std::isfinite(h))
        throw Error(ErrorCode::InvalidInput, "h must be positive and finite");
    if (face.IsNull() || BRep_Tool::Surface(face).IsNull())
        throw Error(ErrorCode::InvalidInput, "the face has no surface");
}

/// sampleFace. `inner` is optional, see sampleEdge.
Mesh1D sample(const TopoDS_Face& face, double h, const std::vector<int>& halvings,
              std::vector<Point3>* inner)
{
    validate(face, h);
    ShapeMap edges, vertices; // 1-based; they ignore the orientation
    TopExp::MapShapes(face, TopAbs_EDGE, edges);
    TopExp::MapShapes(face, TopAbs_VERTEX, vertices);

    Mesh1D mesh;
    for (int i = 1; i <= vertices.Extent(); ++i) {
        const gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(vertices(i)));
        mesh.points.push_back({p.X(), p.Y(), p.Z()});
    }

    // An edge that is used in both directions (a slit) ends up with w = 0, like an INTERNAL one.
    std::vector<int> w(edges.Extent() + 1, 0);
    std::vector<bool> used(edges.Extent() + 1, false);
    // A face that is INTERNAL in its solid must not pass that on to its edges.
    const bool isReversed = face.Orientation() == TopAbs_REVERSED;
    const TopoDS_Shape oriented = face.Oriented(isReversed ? TopAbs_REVERSED : TopAbs_FORWARD);
    for (TopExp_Explorer it(oriented, TopAbs_EDGE); it.More(); it.Next()) {
        const int id = edges.FindIndex(it.Current());
        if (it.Current().Orientation() == TopAbs_FORWARD) ++w[id];
        if (it.Current().Orientation() == TopAbs_REVERSED) --w[id];
        if (it.Current().Orientation() != TopAbs_EXTERNAL) used[id] = true;
    }

    for (int id = 1; id <= edges.Extent(); ++id) {
        const TopoDS_Edge edge = TopoDS::Edge(edges(id).Oriented(TopAbs_FORWARD));
        if (!used[id] || BRep_Tool::Degenerated(edge)) continue;
        const int times = id < int(halvings.size()) ? std::max(halvings[id], 0) : 0;
        try {
            sampleEdge(edge, id, w[id], h, times, vertices, mesh, inner);
        } catch (const Standard_Failure&) {
            throw Error(ErrorCode::SamplingFailed,
                        "Open CASCADE cannot evaluate edge " + std::to_string(id), {id});
        }
    }
    return mesh;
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

/// A segment of the 1D mesh, seen in the plane of the face.
struct Chord {
    Vec2 a, b;
    int edge, w;
    double left = 0, right = 0; ///< how far the curve goes to its left and to its right

    double bulge() const { return std::max(left, right); }
};

std::vector<Chord> chordsOf(const TopoDS_Face& face, double h, const Point3& normal,
                            const std::vector<int>& halvings)
{
    std::vector<Point3> inner;
    const Mesh1D mesh = sample(face, h, halvings, &inner);
    const gp_Ax2 plane(gp_Pnt(0, 0, 0), gp_Dir(normal.x, normal.y, normal.z));
    const auto flat = [&](const Point3& p) {
        const gp_Vec v(p.x, p.y, p.z);
        return Vec2{v.Dot(plane.XDirection()), v.Dot(plane.YDirection())};
    };
    std::vector<Chord> chords;
    for (std::size_t k = 0; k < mesh.segments.size(); ++k) {
        const Segment& s = mesh.segments[k];
        Chord c{flat(mesh.points[s.a]), flat(mesh.points[s.b]), s.edge, s.w};
        const Vec2 d = c.b - c.a;
        const double length = std::max(std::hypot(d.x, d.y), 1e-9 * h);
        for (int j = 0; j < INNER; ++j) {
            const double height = cross(d, flat(inner[INNER * k + j]) - c.a) / length;
            c.left = std::max(c.left, height);
            c.right = std::max(c.right, -height);
        }
        chords.push_back(c);
    }
    return chords;
}

/// Chords cross where only a thin strip separates two curves. Tells if that strip is a part of the
/// domain. Otherwise it is a hole, or a gap in the outline.
bool domainIsThin(const Chord& p, const Chord& q, double h, const std::vector<Chord>& boundary)
{
    if (p.w == 0 || q.w == 0) return true; // a line inside the domain
    const Vec2 e = p.b - p.a, f = q.b - q.a;
    double t = cross(q.a - p.a, f) / cross(e, f); // they cross at p.a + t * e
    if (!(t > 0 && t < 1)) {                      // or have a part in common
        const auto fraction = [&](Vec2 x) {
            return std::clamp(dot(x - p.a, e) / dot(e, e), 0.0, 1.0);
        };
        t = 0.5 * (fraction(q.a) + fraction(q.b));
    }
    // A point next to it, on the domain's side of p, but not of q. If the domain is thin, this
    // is beyond the domain; if a hole is thin, it is beyond the hole.
    const auto inwards = [](const Chord& c, Vec2 d) {
        return double(c.w) / std::hypot(d.x, d.y) * Vec2{-d.y, d.x};
    };
    const Vec2 x = p.a + t * e + 1e-6 * h * (inwards(p, e) - inwards(q, f));
    int wind = 0;
    for (const Chord& c : boundary) {
        const double side = cross(c.b - c.a, x - c.a);
        if (c.a.y <= x.y && c.b.y > x.y && side > 0) wind += c.w;
        if (c.b.y <= x.y && c.a.y > x.y && side < 0) wind -= c.w;
    }
    return wind <= 0;
}

/// Chords can be in conflict where the curves are not. This finds the edges that need more
/// points. Returns false if more points cannot help.
/// The conflict names segments by their index.
bool refine(const TopoDS_Face& face, double h, const Error& conflict, const Options& options,
            std::vector<int>& halvings)
{
    const std::vector<Chord> chords = chordsOf(face, h, options.normal, halvings);
    const auto isStraight = [h](const Chord& c) { return c.bulge() < 1e-9 * h; };
    std::set<int> edges;
    if (conflict.code() == ErrorCode::Crossing) {
        std::set<std::pair<int, int>> seen;
        for (std::size_t k = 0; k < conflict.edges().size(); k += 2) {
            const Chord &p = chords[conflict.edges()[k]], &q = chords[conflict.edges()[k + 1]];
            if (!seen.emplace(p.edge, q.edge).second) continue;
            // The chord that cuts into the thin strip between the two curves is to blame, whether
            // the strip is a part of the domain or a hole. The other one is on the far side of its
            // curve: with more points it would come even closer.
            const bool thinDomain = domainIsThin(p, q, h, chords);
            const auto blame = [&](const Chord& c) {
                if (isStraight(c)) return -HUGE_VAL;
                if (c.w == 0) return c.bulge();
                const bool stripIsLeft = (c.w > 0) == thinDomain;
                const double beyond = stripIsLeft ? c.right : c.left;
                return beyond > 0 ? beyond : -c.bulge();
            };
            const Chord& worse = blame(p) >= blame(q) ? p : q;
            if (isStraight(worse)) return false;
            edges.insert(worse.edge);
        }
    } else {
        double worst = 0;
        for (const Chord& c : chords) worst = std::max(worst, c.bulge());
        for (const Chord& c : chords) // halving divides the bulge by 4
            if (!isStraight(c) && c.bulge() > worst / 4) edges.insert(c.edge);
    }
    for (const int id : edges)
        if (++halvings[id] > options.maxHalvings) return false;
    return !edges.empty();
}

/// The conflict in terms of the edges of the face.
Error explain(const Error& conflict, const Mesh1D& boundary)
{
    std::vector<int> ids;
    for (const int i : conflict.edges()) ids.push_back(boundary.segments[i].edge);
    std::string what = "the wires of the face do not enclose a domain";
    if (conflict.code() == ErrorCode::Crossing)
        what = "edge " + std::to_string(ids[0]) + " of the face crosses or covers edge " +
               std::to_string(ids[1]);
    else if (!ids.empty())
        what += ": the one with edge " + std::to_string(ids[0]) +
                " runs the wrong way or lies outside the others";
    return {conflict.code(), what + " (ShapeFix_Face or a larger maxHalvings may help)",
            std::move(ids)};
}

} // namespace

Mesh1D sampleFace(const TopoDS_Face& face, double h, const std::vector<int>& halvings)
{
    return sample(face, h, halvings, nullptr);
}

TriMesh triangulate(const TopoDS_Face& face, double h, const Options& options)
{
    validate(face, h);
    Options directed = options;
    directed.interior = Interior::Left;
    try {
        directed.normal = planeNormal(face, h, options.planeTolerance);
    } catch (const Standard_Failure&) {
        throw Error(ErrorCode::SamplingFailed, "Open CASCADE cannot evaluate the surface");
    }

    ShapeMap edges;
    TopExp::MapShapes(face, TopAbs_EDGE, edges);
    std::vector<int> halvings(edges.Extent() + 1, 0);
    for (;;) {
        const Mesh1D boundary = sampleFace(face, h, halvings);
        Mesh1D numbered = boundary; // here the edge of a segment is its own index
        for (std::size_t i = 0; i < numbered.segments.size(); ++i)
            numbered.segments[i].edge = int(i);
        try {
            TriMesh mesh = triangulate(numbered, h, directed);
            for (Segment& s : mesh.segments) s.edge = boundary.segments[s.edge].edge;
            return mesh;
        } catch (const Error& e) {
            if (e.code() != ErrorCode::Crossing && e.code() != ErrorCode::WrongLoops) throw;
            if (!refine(face, h, e, directed, halvings)) throw explain(e, boundary);
        }
    }
}

} // namespace adelaide
