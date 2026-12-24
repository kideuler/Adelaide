// CAD face in, triangles out (docs/algorithm.md, sections 1 and 3). The only file that needs
// Open CASCADE.
#include "adelaide/occt.hpp"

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
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <algorithm>
#include <cmath>
#include <set>

namespace adelaide {
namespace {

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

/// Chords can be in conflict where the curves are not. This decides which edges get more points.
/// Returns false if more points cannot help.
///
/// The conflict names segments of `boundary` by their index. If two of them cross because the
/// domain is thin there, the one that cuts into the domain is to blame. The other one lies on the
/// far side of its curve, and with more points it would come even closer. Where a hole is thin, it
/// is the other way round.
bool refine(const TopoDS_Face& face, double h, const Mesh1D& boundary, const Error& conflict,
            bool holeIsThin, const Options& options, std::vector<int>& halvings)
{
    // If all pieces are halved, segment i becomes 2i and 2i + 1, with a point of the curve between.
    std::vector<int> more = halvings;
    for (int& n : more) ++n;
    const Mesh1D halves = sampleFace(face, h, more);
    const auto point = [&](int k) {
        return gp_Pnt(halves.points[k].x, halves.points[k].y, halves.points[k].z);
    };
    const gp_Vec normal(options.normal.x, options.normal.y, options.normal.z);
    const double tiny = 1e-9 * h;
    std::vector<double> bulge; // how far the curve is on the left of each segment
    for (std::size_t k = 0; k < halves.segments.size(); k += 2) {
        const gp_Pnt a = point(halves.segments[k].a), middle = point(halves.segments[k].b),
                     b = point(halves.segments[k + 1].b);
        bulge.push_back(gp_Vec(a, b).Crossed(gp_Vec(a, middle)).Dot(normal) /
                        std::max(a.Distance(b), tiny));
    }

    std::set<int> edges;
    if (conflict.code() == ErrorCode::Crossing) {
        const auto blame = [&](int i) {
            const int w = boundary.segments[i].w; // 0: the domain is on both sides
            return w == 0 ? std::abs(bulge[i]) : holeIsThin ? w * bulge[i] : -w * bulge[i];
        };
        for (std::size_t k = 0; k < conflict.edges().size(); k += 2) {
            const int i = conflict.edges()[k], j = conflict.edges()[k + 1];
            const int worse = blame(i) >= blame(j) ? i : j;
            if (std::abs(bulge[worse]) < tiny) return false; // a straight line
            edges.insert(boundary.segments[worse].edge);
        }
    } else {
        double worst = tiny;
        for (const double x : bulge) worst = std::max(worst, std::abs(x));
        for (std::size_t i = 0; i < bulge.size(); ++i) // halving divides the bulge by 4
            if (std::abs(bulge[i]) > worst / 4) edges.insert(boundary.segments[i].edge);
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
    bool holeIsThin = false;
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
            if (refine(face, h, boundary, e, holeIsThin, directed, halvings)) continue;
            if (holeIsThin) throw explain(e, boundary);
            holeIsThin = true; // start again
            std::fill(halvings.begin(), halvings.end(), 0);
        }
    }
}

} // namespace adelaide
