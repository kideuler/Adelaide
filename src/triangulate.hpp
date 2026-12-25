// What 1D meshes and CAD faces have in common.
#pragma once

#include "adelaide/adelaide.hpp"
#include "sizes.hpp"

#include <algorithm>
#include <optional>

namespace adelaide::detail {

/// Points that are closer to each other than this count as one: they differ by rounding errors.
/// `largest` is the largest coordinate and `least` the smallest h. `error` tells by how much the
/// distance between two points may be wrong already.
inline double samePlace(double largest, double least, double error = 0)
{
    return std::max(std::min(std::max(1e-12 * largest, 10 * error), 1e-3 * least), error);
}

/// Where h is much smaller in some place on a line than anywhere that has been looked at, cutting
/// the line shows that. Then there is another look, and everything is cut again, at most so often.
constexpr int MOST_ROUNDS = 10;

/// Throws InvalidInput if an option makes no sense.
void validate(const Options& options);

/// Throws InvalidInput because h would lead to so many triangles.
[[noreturn]] void failTooMany(double triangles);

/// Triangles that fill the domain. All their corners are points of its boundary. If that is made
/// of the edges of CAD faces, `cadTolerance` tells what is in the same place, and the domain ends
/// where a segment names no material.
std::vector<std::array<Point3, 3>> trianglesIn(const Mesh1D& boundary, const Sizes& sizes,
                                               const Options& options,
                                               std::optional<double> cadTolerance = {});

/// adelaide::triangulate with sizes that need no more changes. `cadTolerance` as in trianglesIn.
TriMesh triangulate(const Mesh1D& boundary, const Sizes& sizes, const Options& options,
                    std::optional<double> cadTolerance = {});

} // namespace adelaide::detail
