// Geometric predicates whose sign is always right, after Shewchuk (docs/algorithm.md, ref. 4).
#pragma once

#include <cmath>

namespace adelaide::detail {

struct Vec2 {
    double x = 0, y = 0;
};

inline Vec2 operator+(Vec2 a, Vec2 b) { return {a.x + b.x, a.y + b.y}; }
inline Vec2 operator-(Vec2 a, Vec2 b) { return {a.x - b.x, a.y - b.y}; }
inline Vec2 operator*(double s, Vec2 a) { return {s * a.x, s * a.y}; }
inline double dot(Vec2 a, Vec2 b) { return a.x * b.x + a.y * b.y; }
inline double cross(Vec2 a, Vec2 b) { return a.x * b.y - a.y * b.x; }

// The slow paths, taken when rounding could have changed the sign.
double turnExact(Vec2 a, Vec2 b, Vec2 c, Vec2 d);
double incircleAdapt(Vec2 a, Vec2 b, Vec2 c, Vec2 d, double permanent);

/// > 0 if the direction from c to d is to the left of that from a to b, < 0 if it is to the right,
/// 0 if they are parallel. Only the sign is exact.
inline double turn(Vec2 a, Vec2 b, Vec2 c, Vec2 d)
{
    constexpr double eps = 0x1p-53;
    const double left = (b.x - a.x) * (d.y - c.y);
    const double right = (b.y - a.y) * (d.x - c.x);
    const double det = left - right;
    const double bound = (3 + 16 * eps) * eps * (std::abs(left) + std::abs(right));
    return std::abs(det) >= bound ? det : turnExact(a, b, c, d);
}

/// > 0 if a, b, c turn left, < 0 if they turn right, 0 if they are collinear.
/// Only the sign is exact.
inline double orient(Vec2 a, Vec2 b, Vec2 c) { return turn(c, a, c, b); }

/// > 0 if d is strictly inside the circle through a, b, c (counter-clockwise), < 0 if it is
/// strictly outside, 0 if it is on the circle. Only the sign is exact.
inline double incircle(Vec2 a, Vec2 b, Vec2 c, Vec2 d)
{
    constexpr double eps = 0x1p-53;
    const double adx = a.x - d.x, ady = a.y - d.y;
    const double bdx = b.x - d.x, bdy = b.y - d.y;
    const double cdx = c.x - d.x, cdy = c.y - d.y;

    const double bc = bdx * cdy, cb = cdx * bdy;
    const double ca = cdx * ady, ac = adx * cdy;
    const double ab = adx * bdy, ba = bdx * ady;
    const double aLift = adx * adx + ady * ady;
    const double bLift = bdx * bdx + bdy * bdy;
    const double cLift = cdx * cdx + cdy * cdy;

    const double det = aLift * (bc - cb) + bLift * (ca - ac) + cLift * (ab - ba);
    const double permanent = aLift * (std::abs(bc) + std::abs(cb)) +
                             bLift * (std::abs(ca) + std::abs(ac)) +
                             cLift * (std::abs(ab) + std::abs(ba));
    const double bound = (10 + 96 * eps) * eps * permanent;
    return std::abs(det) > bound ? det : incircleAdapt(a, b, c, d, permanent);
}

} // namespace adelaide::detail
