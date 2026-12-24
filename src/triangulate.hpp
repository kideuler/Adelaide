// What 1D meshes and CAD faces have in common.
#pragma once

#include "adelaide/adelaide.hpp"
#include "sizes.hpp"

namespace adelaide::detail {

/// Triangles that fill the domain. All their corners are points of its boundary.
std::vector<std::array<Point3, 3>> trianglesIn(const Mesh1D& boundary, const Sizes& sizes,
                                               const Options& options);

/// adelaide::triangulate with sizes that need no more changes.
TriMesh triangulate(const Mesh1D& boundary, const Sizes& sizes, const Options& options);

} // namespace adelaide::detail
