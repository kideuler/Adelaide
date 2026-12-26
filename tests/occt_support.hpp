// CAD shapes for the tests.
#pragma once

#include "adelaide/occt.hpp"
#include "surface_support.hpp"

#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepGProp.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <GProp_GProps.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Plane.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>

namespace adelaide {

using ShapeMap = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

inline const gp_Pln XY(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));

inline TopoDS_Vertex vertexAt(double x, double y)
{
    TopoDS_Vertex vertex;
    BRep_Builder().MakeVertex(vertex, gp_Pnt(x, y, 0), 1e-7);
    return vertex;
}

inline TopoDS_Edge line(const gp_Pnt& a, const gp_Pnt& b) { return BRepBuilderAPI_MakeEdge(a, b); }

inline TopoDS_Edge arc(const gp_Pnt& a, const gp_Pnt& middle, const gp_Pnt& b)
{
    return BRepBuilderAPI_MakeEdge(Handle(Geom_Curve)(GC_MakeArcOfCircle(a, middle, b).Value()));
}

inline TopoDS_Edge arcBetween(const TopoDS_Vertex& a, const gp_Pnt& middle, const TopoDS_Vertex& b)
{
    const GC_MakeArcOfCircle arc(BRep_Tool::Pnt(a), middle, BRep_Tool::Pnt(b));
    return BRepBuilderAPI_MakeEdge(Handle(Geom_Curve)(arc.Value()), a, b);
}

/// A whole circle as one edge.
inline TopoDS_Edge circleEdge(double x, double y, double r)
{
    return BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(x, y, 0), gp_Dir(0, 0, 1)), r));
}

/// The Bezier curve with these control points.
inline Handle(Geom_Curve) bezier(const std::vector<gp_Pnt>& points)
{
    NCollection_Array1<gp_Pnt> poles(1, int(points.size()));
    for (std::size_t k = 0; k < points.size(); ++k) poles(int(k) + 1) = points[k];
    return new Geom_BezierCurve(poles);
}

/// One closed edge: a cubic spline with these control points.
inline TopoDS_Edge splineEdge(const std::vector<gp_Pnt>& points)
{
    const int n = int(points.size());
    NCollection_Array1<gp_Pnt> poles(1, n);
    NCollection_Array1<double> knots(1, n + 1);
    NCollection_Array1<int> multiplicities(1, n + 1);
    for (int k = 0; k < n; ++k) poles(k + 1) = points[k];
    for (int k = 0; k <= n; ++k) knots(k + 1) = k;
    multiplicities.Init(1);
    const Handle(Geom_Curve) curve = new Geom_BSplineCurve(poles, knots, multiplicities, 3, true);
    return BRepBuilderAPI_MakeEdge(curve);
}

/// Straight lines from point to point, but one edge: a spline of degree 1.
inline TopoDS_Edge polylineEdge(const std::vector<gp_Pnt>& points)
{
    const int n = int(points.size());
    NCollection_Array1<gp_Pnt> poles(1, n);
    NCollection_Array1<double> knots(1, n);
    NCollection_Array1<int> multiplicities(1, n);
    multiplicities.Init(1);
    multiplicities(1) = multiplicities(n) = 2;
    for (int k = 1; k <= n; ++k) {
        poles(k) = points[k - 1];
        knots(k) = k;
    }
    const Handle(Geom_Curve) curve = new Geom_BSplineCurve(poles, knots, multiplicities, 1);
    return BRepBuilderAPI_MakeEdge(curve);
}

inline TopoDS_Wire wireOf(const std::vector<TopoDS_Edge>& edges)
{
    BRepBuilderAPI_MakeWire wire;
    for (const TopoDS_Edge& e : edges) wire.Add(e);
    return wire;
}

/// A circle around (x, y), split into so many arcs. The first one starts at this angle.
inline TopoDS_Wire circleWire(double r, int arcs, double start, double x = 0, double y = 0)
{
    const gp_Dir up(0, 0, 1), first(std::cos(start), std::sin(start), 0);
    const gp_Circ whole(gp_Ax2(gp_Pnt(x, y, 0), up, first), r);
    if (arcs == 1) return wireOf({BRepBuilderAPI_MakeEdge(whole)});
    std::vector<TopoDS_Vertex> ends;
    for (const Point3& p : circle(x, y, r, arcs, start)) ends.push_back(vertexAt(p.x, p.y));
    std::vector<TopoDS_Edge> edges;
    for (int k = 0; k < arcs; ++k)
        edges.push_back(BRepBuilderAPI_MakeEdge(whole, ends[k], ends[(k + 1) % arcs]));
    return wireOf(edges);
}

inline TopoDS_Wire polygon(const std::vector<gp_Pnt>& points)
{
    BRepBuilderAPI_MakePolygon wire;
    for (const gp_Pnt& p : points) wire.Add(p);
    wire.Close();
    return wire;
}

inline TopoDS_Wire rectangleWire(double x0, double y0, double x1, double y1)
{
    return polygon({{x0, y0, 0}, {x1, y0, 0}, {x1, y1, 0}, {x0, y1, 0}});
}

/// The part of the xy plane inside the first wire and outside the others. All wires run
/// counter-clockwise.
inline TopoDS_Face faceOf(const TopoDS_Wire& outline, const std::vector<TopoDS_Wire>& holes = {})
{
    BRepBuilderAPI_MakeFace face(XY, outline);
    for (const TopoDS_Wire& hole : holes) face.Add(TopoDS::Wire(hole.Reversed()));
    return face;
}

/// Puts an INTERNAL vertex on an edge, somewhere between its start (0) and its end (1), or
/// beside it, if its tolerance is to make up for that.
inline Point3 addVertex(TopoDS_Edge& edge, double fraction, double beside = 0)
{
    double first, last;
    const Handle(Geom_Curve) curve = BRep_Tool::Curve(edge, first, last);
    const double parameter = first + fraction * (last - first);
    const gp_Pnt p = curve->Value(parameter).Translated(gp_Vec(0, beside, 0));
    const TopoDS_Vertex vertex =
        TopoDS::Vertex(BRepBuilderAPI_MakeVertex(p).Vertex().Oriented(TopAbs_INTERNAL));
    edge.Free(true);
    BRep_Builder builder;
    builder.Add(edge, vertex);
    builder.UpdateVertex(vertex, parameter, edge, std::max(1e-7, 2 * beside));
    return {p.X(), p.Y(), p.Z()};
}

/// The part of a curve between these parameters. Open CASCADE does not check whether it is really
/// one, or whether it goes from a to b.
inline TopoDS_Edge rawEdge(const opencascade::handle<Geom_Curve>& curve, double first, double last,
                           const TopoDS_Vertex& a, const TopoDS_Vertex& b)
{
    TopoDS_Edge edge;
    BRep_Builder builder;
    builder.MakeEdge(edge, curve, 1e-7);
    builder.Add(edge, a.Oriented(TopAbs_FORWARD));
    builder.Add(edge, b.Oriented(TopAbs_REVERSED));
    builder.Range(edge, first, last);
    return edge;
}

inline TopoDS_Wire rawWire(const std::vector<TopoDS_Shape>& edges)
{
    TopoDS_Wire wire;
    BRep_Builder builder;
    builder.MakeWire(wire);
    for (const TopoDS_Shape& e : edges) builder.Add(wire, e);
    return wire;
}

/// A face whose wires are not checked by Open CASCADE.
inline TopoDS_Face rawFace(const std::vector<TopoDS_Shape>& wires)
{
    TopoDS_Face face;
    BRep_Builder builder;
    builder.MakeFace(face, new Geom_Plane(XY), 1e-7);
    for (const TopoDS_Shape& wire : wires) builder.Add(face, wire);
    return face;
}

// ---- Properties ----

// By default Open CASCADE is wrong by up to 1 % for splines, so tell it how exact to be.
inline double areaOf(const TopoDS_Shape& shape)
{
    GProp_GProps properties;
    BRepGProp::SurfaceProperties(shape, properties, 1e-6);
    return std::abs(properties.Mass());
}

inline double volumeOf(const TopoDS_Shape& shape)
{
    GProp_GProps properties;
    BRepGProp::VolumeProperties(shape, properties, 1e-6);
    return properties.Mass();
}

inline Point3 normalOf(const TopoDS_Face& face)
{
    gp_Pnt p;
    gp_Vec du, dv;
    BRepAdaptor_Surface(face).D1(0, 0, p, du, dv);
    gp_Vec n = du.Crossed(dv).Normalized();
    if (face.Orientation() == TopAbs_REVERSED) n.Reverse();
    return {n.X(), n.Y(), n.Z()};
}

inline int segmentsOn(const TriMesh& mesh, int edge)
{
    return int(std::count_if(mesh.segments.begin(), mesh.segments.end(),
                             [edge](const Segment& s) { return s.edge == edge; }));
}

/// What every solid gets of this mesh of a whole shape is closed, also where it shares a face with
/// another one, and encloses the same volume as the solid if triangles may be so far `away` from
/// the surface.
inline void checkSolids(const TriMesh& mesh, const TopoDS_Shape& shape, double away)
{
    SCOPED_TRACE("checkSolids");
    ShapeMap faces;
    TopExp::MapShapes(shape, TopAbs_FACE, faces);
    for (TopExp_Explorer solid(shape, TopAbs_SOLID); solid.More(); solid.Next()) {
        std::map<int, int> sides;   // 1 if the solid is behind the face of the map, -1 if before it
        std::map<int, int> balance; // of the edges, 0 if the faces are turned the right way
        ShapeMap edges;
        for (TopExp_Explorer it(solid.Current(), TopAbs_FACE); it.More(); it.Next()) {
            const TopAbs_Orientation way = it.Current().Orientation();
            if (way == TopAbs_INTERNAL || way == TopAbs_EXTERNAL) continue;
            const int id = faces.FindIndex(it.Current());
            sides[id] = way == faces(id).Orientation() ? 1 : -1;
            for (TopExp_Explorer edge(it.Current(), TopAbs_EDGE); edge.More(); edge.Next()) {
                const TopAbs_Orientation direction = edge.Current().Orientation();
                if (!BRep_Tool::Degenerated(TopoDS::Edge(edge.Current())))
                    balance[edges.Add(edge.Current())] +=
                        (direction == TopAbs_FORWARD) - (direction == TopAbs_REVERSED);
            }
        }
        const bool isRight = std::all_of(balance.begin(), balance.end(),
                                         [](const auto& edge) { return edge.second == 0; });
        std::map<std::pair<int, int>, int> open;
        double volume = 0;
        for (std::size_t k = 0; k < mesh.triangles.size(); ++k) {
            const auto side = sides.find(mesh.matID[k]);
            if (side == sides.end()) continue;
            const std::array<int, 3>& t = mesh.triangles[k];
            volume += side->second *
                      dot(mesh.points[t[0]], cross(mesh.points[t[1]], mesh.points[t[2]])) / 6;
            for (int i = 0; i < 3; ++i) {
                const int a = t[i], b = t[(i + 1) % 3];
                open[std::minmax(a, b)] += (a < b ? 1 : -1) * side->second;
            }
        }
        for (const auto& [edge, count] : open)
            ASSERT_EQ(isRight ? count : count % 2, 0) << "a solid is open";
        if (isRight) {
            EXPECT_NEAR(volume, volumeOf(solid.Current()), away * areaOf(solid.Current()));
        }
    }
}

} // namespace adelaide
