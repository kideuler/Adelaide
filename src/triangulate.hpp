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

/// Whether there is no use in trying something else after this error.
inline bool isFinal(const Error& e)
{
    return e.code() == ErrorCode::InvalidInput || e.code() == ErrorCode::Stopped;
}

/// Throws InvalidInput if an option makes no sense.
void validate(const Options& options);
/// Throws InvalidInput if a number is not finite, or if a segment refers to no point.
void validate(const Mesh1D& mesh);

/// Throws InvalidInput if h is less than this part of the largest coordinate. Numbers as large as
/// that are not exact enough for it.
void requireExact(double largest, double h, double part = 1e-12);

/// Throws InvalidInput because h, or what else is the cause, would lead to so many triangles.
[[noreturn]] void failTooMany(double count, const std::string& cause = "h",
                              const std::string& ofWhat = "triangles");
/// Does that if they are more than a billion.
void requireFew(double triangles, const std::string& cause = "h");

/// For each point the first one in the same place, which may be the point itself.
std::vector<int> weld(const std::vector<Point3>& points, double tolerance);

/// Cuts the segments into pieces that are as long as they are to be. Adds the places to `surprises`
/// from which h grows much faster than it seemed.
Mesh1D cutSegments(const Mesh1D& boundary, const Sizes& sizes, std::vector<Sample>& surprises);

/// Throws OpenBoundary if the segments do not form closed loops.
void requireClosedLoops(const Mesh1D& mesh, Interior rule);

/// Triangles that fill the domain. All their corners are points of its boundary. If that is made
/// of the edges of CAD faces, `cadTolerance` tells what is in the same place, and the domain ends
/// where a segment names no material.
std::vector<std::array<Point3, 3>> trianglesIn(const Mesh1D& boundary, const Sizes& sizes,
                                               const Options& options,
                                               std::optional<double> cadTolerance = {});

/// adelaide::triangulate with sizes that need no more changes. `cadTolerance` as in trianglesIn.
/// `count` is about how many triangles there will be, if the sizes are for more than this domain.
TriMesh triangulate(const Mesh1D& boundary, const Sizes& sizes, const Options& options,
                    std::optional<double> cadTolerance = {}, std::optional<double> count = {});

} // namespace adelaide::detail
