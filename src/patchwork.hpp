// Meshes of surfaces that consist of several parts (docs/algorithm.md, section 12).
#pragma once

#include "sheet.hpp"
#include "survey.hpp"

#include <functional>
#include <vector>

namespace adelaide::detail {

/// A domain in the (u, v) plane, filled with triangles between the points of its boundary.
struct Domain {
    Vec2 size;              ///< of the box around it
    Vec2 scale;             ///< turns (u, v) into coordinates of the mesh, which is about a square
    std::vector<int> first; ///< for each point the first one in the same place
    Cdt mesh;
};

/// Throws an Error if the segments do not enclose a domain.
Domain enclose(const std::vector<Vec2>& points, std::vector<Segment> segments, Interior rule);

/// A place in a triangle.
struct Probe {
    Vec2 x;
    std::array<Vec2, 3> corners;
};
/// Places that are spread evenly over a mesh.
std::vector<Probe> probesIn(const Cdt& mesh);

/// A place in space where points of a boundary are. At a seam, two points of one part are in the
/// same place.
struct Place {
    Point3 p;
    int source = -1; ///< see TriMesh::source
};

/// The surface above a place in the (u, v) plane. Derivatives that are not known are not finite.
using UvSurface = std::function<SurfacePoint(Vec2)>;

/// A part of a surface with its boundary, both in the (u, v) plane.
struct Part {
    UvSurface surface;
    std::vector<Vec2> points;
    std::vector<int> places; ///< for each point the number of its place
    std::vector<Segment> segments;
    std::vector<bool> isAtPole; ///< for each segment whether all of it is in one place in space
    int matID = 0;              ///< the material where the segments name none
    /// The box around it is divided in so many parts at least to see what the surface is like.
    double width = 8, height = 8;
};

/// A part that is ready to be filled.
struct Region {
    /// Has only the points of the boundary, still without h. Lengths in the flat mesh are about
    /// those in space.
    SurfaceMesh mesh;
    Shape shape;          ///< the surface above the flat mesh
    Vec2 size;            ///< of the box around the flat mesh
    double width, height; ///< see Part
};

/// Throws an Error if its segments do not enclose a domain. w tells on which side of them it is.
Region regionOf(Part part, const std::vector<Place>& places);

/// A surface that is ready to be filled.
struct Patchwork {
    std::vector<Region> regions;
    std::vector<Place> places;
};

/// A line on a surface from one place to another. at(s) is the point after a length s.
struct Line {
    std::function<Point3(double)> at;
    double from, to; ///< such lengths
    int start, end;  ///< the numbers of the places
};

/// Cuts a line into pieces of these sizes, and returns where they end: none if there would be more
/// than 10 million. Where the line comes from a tip, the first piece ends where a ring around the
/// tip is at least 3 sizes long. Adds the places to `surprises` from which h grows much faster than
/// it seemed.
std::vector<double> divide(const Line& line, const Sizes& sizes, const std::vector<Tip>& tips,
                           std::vector<Sample>& surprises);

/// Cuts the boundary of a surface into such pieces.
using Cutter = std::function<Patchwork(const Sizes& sizes, const std::vector<Tip>& tips,
                                       std::vector<Sample>& surprises)>;

/// Fills a surface with triangles. The segments of `outline` may be long: it only has to tell where
/// the surface is.
TriMesh triangulate(Patchwork outline, const Cutter& cut, const SizeField& h,
                    const Options& options);

} // namespace adelaide::detail
