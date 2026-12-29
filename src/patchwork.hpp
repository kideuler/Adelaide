// Meshes of surfaces that consist of several parts (docs/algorithm.md, section 11).
#pragma once

#include "lines.hpp"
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
/// The size of a step in a domain, compared to that of the domain.
double shareOf(Vec2 step, Vec2 size);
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
    std::vector<int> given;     ///< for each segment its number for the caller, if that matters
    std::vector<bool> isAtPole; ///< for each segment whether all of it is in one place in space
    int matID = 0;              ///< the material where the segments name none
    /// The box around it is divided in so many parts at least to see what the surface is like.
    double width = 8, height = 8;
    /// Two looks at the same place can be so far from each other.
    double noise = 0;
};

/// A part that is ready to be filled.
struct Region {
    /// Has only the points of the boundary, still without h. Lengths in the flat mesh are about
    /// those in space.
    SurfaceMesh mesh;
    Shape shape;                 ///< the surface above the flat mesh
    Vec2 size;                   ///< of the box around the flat mesh
    double width, height, noise; ///< see Part
};

/// Throws an Error if its segments do not enclose a domain. Segment::side tells where that is, and
/// Error::segments() are indices in part.segments.
Region regionOf(Part part, const std::vector<Place>& places);
/// The area of the surface there, about.
double areaOf(const Region& region);

/// A surface that is ready to be filled.
struct Patchwork {
    std::vector<Region> regions;
    std::vector<Place> places;
};

/// Cuts the boundary of a surface into pieces, see `divide`.
using Cutter = std::function<Patchwork(const Sizes& sizes, const std::vector<Tip>& tips,
                                       std::vector<Sample>& surprises)>;

/// Fills a surface with triangles. The segments of `outline` may be long: it only has to tell where
/// the surface is.
TriMesh triangulate(Patchwork outline, const Cutter& cut, const SizeField& h,
                    const Options& options);

} // namespace adelaide::detail
