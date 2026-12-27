// Predicates for points in space whose sign is always right (docs/algorithm.md, section 12).
#pragma once

#include "point3.hpp"

#include <array>

namespace adelaide::detail {

// The slow paths, taken when rounding could have changed the sign.
double orientAdapt(Point3 a, Point3 b, Point3 c, Point3 d);
double insphereAdapt(Point3 a, Point3 b, Point3 c, Point3 d, Point3 e);

/// > 0 if d is on the side of the plane abc from which a, b and c are counter-clockwise, < 0 if it
/// is on the other side, 0 if it is in the plane. Then the tetrahedron a, b, c, d is positive.
/// Only the sign is exact.
inline double orient(Point3 a, Point3 b, Point3 c, Point3 d)
{
    const double ux = b.x - a.x, uy = b.y - a.y, uz = b.z - a.z;
    const double vx = c.x - a.x, vy = c.y - a.y, vz = c.z - a.z;
    const double wx = d.x - a.x, wy = d.y - a.y, wz = d.z - a.z;
    const double yz = vy * wz, zy = vz * wy, zx = vz * wx, xz = vx * wz, xy = vx * wy, yx = vy * wx;
    const double det = ux * (yz - zy) + uy * (zx - xz) + uz * (xy - yx);
    const double size = std::abs(ux) * (std::abs(yz) + std::abs(zy)) +
                        std::abs(uy) * (std::abs(zx) + std::abs(xz)) +
                        std::abs(uz) * (std::abs(xy) + std::abs(yx));
    // The last number is for underflow.
    return std::abs(det) > 8e-16 * size + 1e-250 ? det : orientAdapt(a, b, c, d);
}

/// > 0 if e is strictly inside the sphere through the corners of the positive tetrahedron a, b, c,
/// d, < 0 if it is strictly outside, 0 if it is on the sphere. Only the sign is exact.
inline double insphere(Point3 a, Point3 b, Point3 c, Point3 d, Point3 e)
{
    const double ax = a.x - e.x, ay = a.y - e.y, az = a.z - e.z;
    const double bx = b.x - e.x, by = b.y - e.y, bz = b.z - e.z;
    const double cx = c.x - e.x, cy = c.y - e.y, cz = c.z - e.z;
    const double dx = d.x - e.x, dy = d.y - e.y, dz = d.z - e.z;
    const double axby = ax * by, bxay = bx * ay, bxcy = bx * cy, cxby = cx * by;
    const double cxdy = cx * dy, dxcy = dx * cy, dxay = dx * ay, axdy = ax * dy;
    const double axcy = ax * cy, cxay = cx * ay, bxdy = bx * dy, dxby = dx * by;
    const double ab = axby - bxay, bc = bxcy - cxby, cd = cxdy - dxcy;
    const double da = dxay - axdy, ac = axcy - cxay, bd = bxdy - dxby;
    const double a2 = ax * ax + ay * ay + az * az, b2 = bx * bx + by * by + bz * bz;
    const double c2 = cx * cx + cy * cy + cz * cz, d2 = dx * dx + dy * dy + dz * dz;
    const double det = (a2 * (bz * cd - cz * bd + dz * bc) - b2 * (cz * da + dz * ac + az * cd)) +
                       (c2 * (dz * ab + az * bd + bz * da) - d2 * (az * bc - bz * ac + cz * ab));

    const double sab = std::abs(axby) + std::abs(bxay), sbc = std::abs(bxcy) + std::abs(cxby);
    const double scd = std::abs(cxdy) + std::abs(dxcy), sda = std::abs(dxay) + std::abs(axdy);
    const double sac = std::abs(axcy) + std::abs(cxay), sbd = std::abs(bxdy) + std::abs(dxby);
    const double saz = std::abs(az), sbz = std::abs(bz), scz = std::abs(cz), sdz = std::abs(dz);
    const double size =
        a2 * (sbz * scd + scz * sbd + sdz * sbc) + b2 * (scz * sda + sdz * sac + saz * scd) +
        c2 * (sdz * sab + saz * sbd + sbz * sda) + d2 * (saz * sbc + sbz * sac + scz * sab);
    return std::abs(det) > 1.8e-15 * size + 1e-220 ? det : insphereAdapt(a, b, c, d, e);
}

/// The same as `insphere`, but the marked corners, one to three of them, count as infinitely far
/// away. Then the inside of the sphere is a half space. The border of that is parallel to the lines
/// between them, and goes through the other corners.
double inHalfSpace(Point3 a, Point3 b, Point3 c, Point3 d, Point3 e,
                   const std::array<bool, 4>& isFar);

/// Twice the area of triangle abc as a vector, on the side from which it looks counter-clockwise,
/// and its product with ad. That is the value of `orient`.
struct Estimate {
    Point3 normal;
    double volume;
    double error; ///< The volume is not farther off, even if all coordinates have been rounded.
};
Estimate estimate(Point3 a, Point3 b, Point3 c, Point3 d);

} // namespace adelaide::detail
