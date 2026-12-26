// What planar and curved CAD faces have in common (docs/algorithm.md, section 3).
#pragma once

#include "adelaide/occt.hpp"
#include "ruler.hpp"

#include <BRepAdaptor_Curve.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS_Edge.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace adelaide::detail {

using ShapeMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

inline Point3 toPoint3(const gp_Pnt& p) { return {p.X(), p.Y(), p.Z()}; }
inline Point3 toPoint3(const gp_Vec& v) { return {v.X(), v.Y(), v.Z()}; }

/// Where a vertex is.
Point3 placeOf(const TopoDS_Shape& vertex);

void requireSurface(const TopoDS_Face& face);

[[noreturn]] void failAtEdge(ErrorCode code, int edge, const std::string& what);
[[noreturn]] void failTooManyPieces(int edge);
/// For messages. The number 0 stands for a vertex.
std::string nameOf(int edge);

/// The curve of an edge, measured along its length.
/// (GCPnts_UniformAbscissa cuts a curve too, but can take a second for one long spline.)
class EdgeCurve {
public:
    /// `id` is for messages.
    EdgeCurve(const TopoDS_Edge& edge, int id, const Sizes& sizes);

    bool isStraight() const { return curve_.GetType() == GeomAbs_Line; }
    double length() const { return ruler_.length(); }
    /// Rounding errors can change the distance between two points by so much.
    double error() const { return error_; }
    /// How far along the curve its corners are. A polyline has some, for example.
    const std::vector<double>& corners() const { return corners_; }
    double lengthUpTo(double parameter) const { return ruler_.lengthUpTo(parameter); }
    double parameterAt(double length) const { return ruler_.parameterAt(length); }
    Point3 at(double length) const { return placeAt()(parameterAt(length)); }

    /// How far along the curve the place is that is closest to p.
    double closestTo(Point3 p) const;

    /// How long the curve is from one place to another, and rather more than less.
    double lengthBetween(double from, double to) const
    {
        if (isStraight() || curve_.GetType() == GeomAbs_Circle) return to - from;
        return ruler_.lengthBetween(placeAt(), from, to);
    }

private:
    std::function<Point3(double)> placeAt() const
    {
        return [this](double parameter) { return toPoint3(curve_.Value(parameter)); };
    }

    /// Whether entry k of the table is a corner. The curve must turn there by more than 20 degrees
    /// at once, and the way over the corner must be a detour that matters for the h there. So a
    /// curve that only trembles has no corners, and there is none right beside the end of an edge.
    bool isCorner(std::size_t k, const Sizes& sizes) const;

    BRepAdaptor_Curve curve_;
    Ruler ruler_;
    std::vector<double> corners_;
    double error_;
};

/// An edge of the domain, ready to be cut into segments.
struct CadEdge {
    EdgeCurve curve;
    Segment segment; ///< what all of them have in common
    /// The points that the segments must go through: how far along the edge they are, and their
    /// numbers. These are the vertices of the edge and the corners of its curve.
    std::vector<std::pair<double, int>> stops;

    /// Adds the corners to `points`, which has the `vertices` already.
    CadEdge(const TopoDS_Edge& edge, const Segment& like, const Sizes& sizes,
            const ShapeMap& vertices, std::vector<Point3>& points);
};

} // namespace adelaide::detail
