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

/// Tells where to cut a curve between u0 and u1 into pieces of equal length.
/// (GCPnts_UniformAbscissa does that too, but can take a second for one long spline.)
class ArcLength {
public:
    ArcLength(const BRepAdaptor_Curve& curve, double u0, double u1, double h)
        : curve_(curve), h_(h), u_{u0}, s_{0}
    {
        NCollection_Array1<double> knots(1, curve.NbIntervals(GeomAbs_CN) + 1);
        curve.Intervals(knots, GeomAbs_CN);
        gp_Pnt last = curve.Value(u0);
        for (int i = 2; i <= knots.Upper(); ++i) {
            const double u = i < knots.Upper() ? std::min(knots(i), u1) : u1;
            if (u <= u_.back()) continue;
            const gp_Pnt p = curve.Value(u);
            add(last, u, p, 0);
            last = p;
        }
    }

    double total() const { return s_.back(); }

    /// The parameter where a fraction of the total length is reached; 0 < fraction < 1.
    double parameter(double fraction) const
    {
        const double s = fraction * total();
        const std::size_t k = std::lower_bound(s_.begin() + 1, s_.end() - 1, s) - s_.begin();
        return u_[k - 1] + (u_[k] - u_[k - 1]) * (s - s_[k - 1]) / (s_[k] - s_[k - 1]);
    }

private:
    /// Extends the table to parameter u in steps so small that the curve is almost straight, and
    /// that its speed hardly changes: between two entries the length is wrong by |a - b| / 8.
    void add(const gp_Pnt& first, double u, const gp_Pnt& last, int depth)
    {
        const double uMiddle = 0.5 * (u_.back() + u);
        const gp_Pnt middle = curve_.Value(uMiddle);
        const double a = first.Distance(middle), b = middle.Distance(last);
        const bool coarse = a + b > 1e-4 * h_ &&
                            (std::abs(a - b) > 0.004 * h_ || a + b > 1.0001 * first.Distance(last));
        if (depth < 3 || (coarse && depth < 40)) {
            add(first, uMiddle, middle, depth + 1);
            add(middle, u, last, depth + 1);
        } else {
            u_.push_back(uMiddle);
            s_.push_back(s_.back() + a);
            u_.push_back(u);
            s_.push_back(s_.back() + b);
        }
    }

    const BRepAdaptor_Curve& curve_;
    double h_;
    std::vector<double> u_, s_; // parameters, and the length of the curve up to there
};

/// Adds points on an edge to the mesh and returns the indices of all points along it.
std::vector<int> sampleEdge(const TopoDS_Edge& edge, int id, double h, int halvings,
                            const ShapeMap& vertices, Mesh1D& mesh)
{
    // The vertices: both ends, and INTERNAL ones in between.
    std::vector<std::pair<double, int>> stops;
    for (TopoDS_Iterator it(edge); it.More(); it.Next()) {
        const TopoDS_Vertex vertex = TopoDS::Vertex(it.Value());
        if (vertex.Orientation() != TopAbs_EXTERNAL)
            stops.emplace_back(BRep_Tool::Parameter(vertex, edge), vertices.FindIndex(vertex) - 1);
    }
    std::sort(stops.begin(), stops.end());
    const int parts = int(stops.size()) - 1;
    if (parts < 1)
        throw Error(ErrorCode::SamplingFailed, "edge " + std::to_string(id) + " has no end", {id});

    const bool closed = stops.front().second == stops.back().second;
    const BRepAdaptor_Curve curve(edge);
    std::vector<int> chain{stops.front().second};
    for (int k = 0; k < parts; ++k) {
        const ArcLength length(curve, stops[k].first, stops[k + 1].first, h);
        // A closed edge has to become a triangle at least.
        const double atLeast = closed && length.total() > 0 ? (parts + 2) / parts : 1;
        // Rounded up, because no segment may be longer than h.
        const double pieces =
            std::ldexp(std::max(atLeast, std::ceil(length.total() / h - 1e-6)), halvings);
        if (!(pieces <= 1e7))
            throw Error(ErrorCode::InvalidInput, "h is too small for edge " + std::to_string(id));
        for (int i = 1; i < int(pieces); ++i) {
            const gp_Pnt p = curve.Value(length.parameter(i / pieces));
            chain.push_back(int(mesh.points.size()));
            mesh.points.push_back({p.X(), p.Y(), p.Z()});
        }
        chain.push_back(stops[k + 1].second);
    }
    return chain;
}

void validate(const TopoDS_Face& face, double h)
{
    if (!(h > 0) || !std::isfinite(h))
        throw Error(ErrorCode::InvalidInput, "h must be positive and finite");
    if (face.IsNull() || BRep_Tool::Surface(face).IsNull())
        throw Error(ErrorCode::InvalidInput, "the face has no surface");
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
    double bulge; ///< how far the curve is on the left of the chord, or on its right if negative
};

std::vector<Chord> chordsOf(const TopoDS_Face& face, double h, const Point3& normal,
                            std::vector<int> halvings)
{
    for (int& n : halvings) ++n; // now every second point is the middle of a segment
    const Mesh1D mesh = sampleFace(face, h, halvings);
    const gp_Ax2 plane(gp_Pnt(0, 0, 0), gp_Dir(normal.x, normal.y, normal.z));
    const auto flat = [&](int k) {
        const gp_Vec p(mesh.points[k].x, mesh.points[k].y, mesh.points[k].z);
        return Vec2{p.Dot(plane.XDirection()), p.Dot(plane.YDirection())};
    };
    std::vector<Chord> chords;
    for (std::size_t k = 0; k < mesh.segments.size(); k += 2) {
        const Segment &first = mesh.segments[k], &second = mesh.segments[k + 1];
        const Vec2 a = flat(first.a), middle = flat(first.b), b = flat(second.b);
        const double length = std::max(std::hypot(b.x - a.x, b.y - a.y), 1e-9 * h);
        chords.push_back({a, b, first.edge, first.w, cross(b - a, middle - a) / length});
    }
    return chords;
}

/// Tells if p and q cross because the domain is thin there. Otherwise a hole is.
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
    const auto isStraight = [h](const Chord& c) { return std::abs(c.bulge) < 1e-9 * h; };
    std::set<int> edges;
    if (conflict.code() == ErrorCode::Crossing) {
        std::set<std::pair<int, int>> seen;
        for (std::size_t k = 0; k < conflict.edges().size(); k += 2) {
            const Chord &p = chords[conflict.edges()[k]], &q = chords[conflict.edges()[k + 1]];
            if (!seen.emplace(p.edge, q.edge).second) continue;
            // Where the domain is thin, the chord that cuts into it is to blame. The other one is
            // on the far side of its curve, and with more points it would come even closer. Where
            // a hole is thin, it is the other way round.
            const int sign = domainIsThin(p, q, h, chords) ? -1 : 1;
            const auto blame = [&](const Chord& c) {
                return isStraight(c) ? -HUGE_VAL
                       : c.w == 0    ? std::abs(c.bulge)
                                     : sign * c.w * c.bulge;
            };
            const Chord& worse = blame(p) >= blame(q) ? p : q;
            if (isStraight(worse)) return false;
            edges.insert(worse.edge);
        }
    } else {
        double worst = 0;
        for (const Chord& c : chords) worst = std::max(worst, std::abs(c.bulge));
        for (const Chord& c : chords) // halving divides the bulge by 4
            if (!isStraight(c) && std::abs(c.bulge) > worst / 4) edges.insert(c.edge);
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
    return {conflict.code(), what + " (ShapeFix_Face may help)", std::move(ids)};
}

} // namespace

Mesh1D sampleFace(const TopoDS_Face& face, double h, const std::vector<int>& halvings)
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
    std::vector<std::vector<int>> chain(edges.Extent() + 1);
    std::vector<int> w(edges.Extent() + 1, 0);
    // A face that is INTERNAL in its solid must not pass that on to its edges.
    const bool isReversed = face.Orientation() == TopAbs_REVERSED;
    const TopoDS_Shape oriented = face.Oriented(isReversed ? TopAbs_REVERSED : TopAbs_FORWARD);
    for (TopExp_Explorer it(oriented, TopAbs_EDGE); it.More(); it.Next()) {
        const TopoDS_Edge edge = TopoDS::Edge(it.Current());
        if (BRep_Tool::Degenerated(edge) || edge.Orientation() == TopAbs_EXTERNAL) continue;
        const int id = edges.FindIndex(edge);
        if (edge.Orientation() == TopAbs_FORWARD) ++w[id];
        if (edge.Orientation() == TopAbs_REVERSED) --w[id];
        if (!chain[id].empty()) continue;
        const int times = id < int(halvings.size()) ? std::max(halvings[id], 0) : 0;
        try {
            chain[id] = sampleEdge(TopoDS::Edge(edge.Oriented(TopAbs_FORWARD)), id, h, times,
                                   vertices, mesh);
        } catch (const Standard_Failure&) {
            throw Error(ErrorCode::SamplingFailed,
                        "Open CASCADE cannot evaluate edge " + std::to_string(id), {id});
        }
    }

    for (int id = 1; id <= edges.Extent(); ++id)
        for (std::size_t k = 1; k < chain[id].size(); ++k)
            mesh.segments.push_back({chain[id][k - 1], chain[id][k], id, w[id]});
    return mesh;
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
