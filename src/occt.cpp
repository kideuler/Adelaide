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

namespace adelaide {
namespace {

using ShapeMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

/// Tells where to cut a curve between u0 and u1 into pieces of equal length.
/// (GCPnts_UniformAbscissa does that too, but can take a second for one long spline.)
class ArcLength {
public:
    ArcLength(const BRepAdaptor_Curve& curve, double u0, double u1, double h)
        : curve_(curve), tiny_(1e-4 * h), u_{u0}, s_{0}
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
    /// Extends the table to parameter u in steps so small that the curve is almost straight and
    /// its speed almost constant.
    void add(const gp_Pnt& first, double u, const gp_Pnt& last, int depth)
    {
        const double uMiddle = 0.5 * (u_.back() + u);
        const gp_Pnt middle = curve_.Value(uMiddle);
        const double a = first.Distance(middle), b = middle.Distance(last);
        const bool coarse = a + b > tiny_ && (std::abs(a - b) > 0.01 * (a + b) ||
                                              a + b > 1.0001 * first.Distance(last));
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
    double tiny_;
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

    // A closed edge has to become a triangle at least.
    const bool closed = stops.front().second == stops.back().second;
    const double atLeast = closed ? (parts + 2) / parts : 1;
    const BRepAdaptor_Curve curve(edge);
    std::vector<int> chain{stops.front().second};
    for (int k = 0; k < parts; ++k) {
        const ArcLength length(curve, stops[k].first, stops[k + 1].first, h);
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

} // namespace

Mesh1D sampleFace(const TopoDS_Face& face, double h, const std::vector<int>& refinement)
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
    for (TopExp_Explorer wire(oriented, TopAbs_WIRE); wire.More(); wire.Next())
        for (TopExp_Explorer it(wire.Current(), TopAbs_EDGE); it.More(); it.Next()) {
            const TopoDS_Edge edge = TopoDS::Edge(it.Current());
            if (BRep_Tool::Degenerated(edge) || edge.Orientation() == TopAbs_EXTERNAL) continue;
            const int id = edges.FindIndex(edge);
            if (edge.Orientation() == TopAbs_FORWARD) ++w[id];
            if (edge.Orientation() == TopAbs_REVERSED) --w[id];
            if (!chain[id].empty()) continue;
            const int halvings = id < int(refinement.size()) ? std::max(refinement[id], 0) : 0;
            try {
                chain[id] = sampleEdge(TopoDS::Edge(edge.Oriented(TopAbs_FORWARD)), id, h, halvings,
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
    directed.normal = planeNormal(face, h, options.planeTolerance);
    std::vector<int> refinement;
    for (int retry = 0;; ++retry) {
        const Mesh1D boundary = sampleFace(face, h, refinement);
        try {
            return triangulate(boundary, h, directed);
        } catch (const Error& e) {
            if (e.code() != ErrorCode::BoundaryConflict) throw;
            if (retry >= options.maxRetries)
                throw Error(e.code(),
                            std::string(e.what()) + "; is the face valid? ShapeFix_Face may help",
                            e.edges());
            // Chords that cross: the edges need more points.
            for (const int id : e.edges()) {
                if (id >= int(refinement.size())) refinement.resize(id + 1, 0);
                ++refinement[id];
            }
        }
    }
}

} // namespace adelaide
