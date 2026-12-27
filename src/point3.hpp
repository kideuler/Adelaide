// Vector arithmetic for points in space.
#pragma once

#include "adelaide/adelaide.hpp"

#include <cmath>
#include <tuple>

namespace adelaide::detail {

/// No coordinate and no length may be larger than this, and neither h nor the domain smaller than
/// its inverse. The predicates are exact for coordinates between 1e-42 and 1e60. This is well
/// within that.
constexpr double HUGE_LENGTH = 1e30;

inline Point3 operator+(Point3 a, Point3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Point3 operator-(Point3 a, Point3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Point3 operator*(double s, Point3 a) { return {s * a.x, s * a.y, s * a.z}; }
inline double dot(Point3 a, Point3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline double norm(Point3 a) { return std::sqrt(dot(a, a)); }
inline Point3 cross(Point3 a, Point3 b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

/// An order that does not depend on how the points are numbered.
inline bool before(Point3 a, Point3 b) { return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z); }

} // namespace adelaide::detail
