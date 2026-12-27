// Exact checks of the triangles around a solid (docs/algorithm.md, section 12).
#pragma once

#include "point3.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace adelaide::detail {

/// Whether the points are in one line.
bool isFlat(Point3 a, Point3 b, Point3 c);

/// Pairs of triangles that meet in another place than the corners and edges that they share. They
/// must not be flat, and no two points may be in the same place. Stops after `most` pairs.
std::vector<std::array<int, 2>> findCrossings(const std::vector<Point3>& points,
                                              const std::vector<std::array<int, 3>>& triangles,
                                              std::size_t most);

/// A point that no triangle uses but that lies on one, and that triangle, or NONE twice.
std::array<int, 2> findPointOnTriangle(const std::vector<Point3>& points,
                                       const std::vector<std::array<int, 3>>& triangles);

} // namespace adelaide::detail
