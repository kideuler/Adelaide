// The surface of a solid, checked and tidied up (docs/algorithm.md, section 12).
#pragma once

#include "point3.hpp"

#include <array>
#include <string>
#include <vector>

namespace adelaide::detail {

/// A surface in which no two points are in the same place, and no triangle is flat.
struct Skin {
    std::vector<Point3> points;
    std::vector<int> source; ///< the index of each point in the surface that was given, or NONE
    std::vector<Facet> facets;
    std::vector<int> given; ///< the index of each facet there, or of the one it is a part of

    std::vector<std::array<int, 3>> triangles() const;
    /// For messages. They use the numbers that the caller knows.
    std::string nameOfPoint(int v) const;
    std::string nameOfFacet(int g) const;
    /// Throws an error that is about these facets.
    [[noreturn]] void fail(ErrorCode code, const std::string& what, std::vector<int> about) const;
};

/// Throws InvalidInput if a number is wrong.
void validate(const Mesh2D& surface);

/// The surface without copies of points and without flat facets.
Skin tidied(const Mesh2D& surface);

/// The same, and two facets with the same corners become one, with all that they say. Throws
/// WrongLoops or WrongMaterials if that is a contradiction.
Skin skinOf(const Mesh2D& surface, Interior rule);

/// Throws OpenBoundary if the facets do not form closed surfaces.
void requireClosed(const Skin& skin, Interior rule);

/// Throws Crossing if facets meet anywhere else than at common corners and edges, or if a point
/// without facets is on one.
void requireNoCrossings(const Skin& skin);

} // namespace adelaide::detail
