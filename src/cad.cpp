#include "cad.hpp"

#include <Adaptor3d_Curve.hxx>
#include <BRep_Tool.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_OffsetCurve.hxx>
#include <NCollection_Array1.hxx>
#include <Precision.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp.hxx>

#include <algorithm>
#include <cmath>
#include <optional>

namespace adelaide::detail {

Point3 placeOf(const TopoDS_Shape& vertex)
{
    const Point3 p = toPoint3(BRep_Tool::Pnt(TopoDS::Vertex(vertex)));
    if (!(norm(p) <= HUGE_LENGTH))
        throw Error(ErrorCode::SamplingFailed,
                    "a vertex has a coordinate that is not a number up to 1e30");
    return p;
}

void requireSurface(const TopoDS_Face& face)
{
    if (face.IsNull() || BRep_Tool::Surface(face).IsNull())
        throw Error(ErrorCode::InvalidInput, "the face has no surface");
}

void failAtEdge(ErrorCode code, int edge, const std::string& what)
{
    throw Error(code, "edge " + std::to_string(edge) + " " + what, {edge});
}

void failTooManyPieces(int edge)
{
    failAtEdge(
        ErrorCode::InvalidInput, edge,
        "would be cut into more than 10 million pieces: h is too small, or they are halved too "
        "often");
}

std::string nameOf(int edge) { return edge == 0 ? "a vertex" : "edge " + std::to_string(edge); }

// ---- Curves ----

namespace {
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

/// How far a line or a circle moves per unit of its parameter.
std::optional<double> constantSpeed(const Adaptor3d_Curve& curve)
{
    if (curve.GetType() == GeomAbs_Line) return 1;
    if (curve.GetType() == GeomAbs_Circle) return curve.Circle().Radius();
    return {};
}
} // namespace

EdgeCurve::EdgeCurve(const TopoDS_Edge& edge, int id, const Sizes& sizes)
    : curve_(edge), ruler_(curve_.FirstParameter())
{
    NCollection_Array1<double> knots(1, curve_.NbIntervals(GeomAbs_CN) + 1);
    curve_.Intervals(knots, GeomAbs_CN);
    std::vector<std::size_t> joints; // entries of the table where a smooth part starts
    for (int i = 2; i <= knots.Upper(); ++i) {
        const double u = i < knots.Upper() ? knots(i) : curve_.LastParameter();
        if (u <= ruler_.parameter(ruler_.size() - 1)) continue;
        joints.push_back(ruler_.size() - 1);
        if (const std::optional<double> speed = constantSpeed(curve_))
            ruler_.extend(u, *speed * (u - ruler_.parameter(ruler_.size() - 1)));
        else
            ruler_.extend(placeAt(), u, sizes);
    }
    if (!(length() <= HUGE_LENGTH))
        failAtEdge(ErrorCode::SamplingFailed, id, "is infinitely long or not defined everywhere");
    if (sizes.isUniform() && length() > MAX_PIECES * sizes({})) failTooManyPieces(id);
    for (const std::size_t k : joints)
        if (k > 0 && isCorner(k, sizes)) corners_.push_back(ruler_.lengthAt(k));
    // It may have been far away before it was moved to its place.
    const double moved = 2 * curve_.Trsf().TranslationPart().Modulus();
    error_ = std::min(2e-15 * (largestNumber(curve_) + moved), Precision::Confusion());
}

bool EdgeCurve::isCorner(std::size_t k, const Sizes& sizes) const
{
    const double u = ruler_.parameter(k), before = ruler_.parameter(k - 1),
                 after = ruler_.parameter(k + 1), along = ruler_.lengthAt(k);
    const gp_Pnt p = curve_.Value(u);
    const gp_Vec in(curve_.Value(u - 1e-3 * (u - before)), p),
        out(p, curve_.Value(u + 1e-3 * (after - u)));
    if (std::atan2(in.CrossMagnitude(out), in.Dot(out)) < 0.35) return false;
    const double h = sizes(toPoint3(p));
    const gp_Pnt a = curve_.Value(parameterAt(along - 0.1 * h)),
                 b = curve_.Value(parameterAt(along + 0.1 * h));
    return a.Distance(p) + p.Distance(b) - a.Distance(b) > 0.003 * h;
}

double EdgeCurve::closestTo(Point3 p) const
{
    const auto away = [&](double along) { return norm(at(along) - p); };
    const double step = length() / 32;
    double closest = 0;
    for (int k = 1; k <= 32; ++k)
        if (away(k * step) < away(closest)) closest = k * step;
    // From there on it falls towards one place between the neighbours.
    double from = std::max(closest - step, 0.0), to = std::min(closest + step, length());
    for (int k = 0; k < 60; ++k) {
        const double third = (to - from) / 3, a = from + third, b = to - third;
        if (away(a) < away(b))
            to = b;
        else
            from = a;
    }
    return away(from) < away(closest) ? from : closest;
}

// ---- Edges ----

CadEdge::CadEdge(const TopoDS_Edge& edge, const Segment& like, const Sizes& sizes,
                 const ShapeMap& vertices, std::vector<Point3>& points)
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
        const double gap = norm(curve.at(along) - points[index]);
        if (!(gap <= BRep_Tool::Tolerance(vertex)) && !(gap <= 0.1 * sizes(points[index])))
            failAtEdge(ErrorCode::SamplingFailed, segment.edge, "does not go through its vertices");
    }
    if (first < 0 || last < 0) failAtEdge(ErrorCode::SamplingFailed, segment.edge, "has no end");
    for (const double corner : curve.corners()) {
        stops.emplace_back(corner, int(points.size()));
        points.push_back(curve.at(corner));
    }
    std::sort(stops.begin(), stops.end());
    stops.emplace(stops.begin(), 0, first);
    stops.emplace_back(curve.length(), last);
}

} // namespace adelaide::detail
