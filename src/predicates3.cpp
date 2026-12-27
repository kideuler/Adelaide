#include "predicates3.hpp"
#include "exact.hpp"

#include <algorithm>
#include <array>
#include <cfloat>
#include <cstdint>
#include <cstring>
#include <initializer_list>

// The error bounds hold for IEEE double arithmetic without reordering or excess precision.
#if defined(__FAST_MATH__) || defined(__ASSOCIATIVE_MATH__) || defined(_M_FP_FAST) ||              \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "Adelaide needs exact predicates: compile it without -ffast-math or /fp:fast"
#endif
static_assert(FLT_EVAL_METHOD == 0, "Adelaide needs plain double arithmetic (on x86, use SSE2)");

namespace adelaide::detail {
namespace {

/// high + low, a number with about 32 decimal digits. No operation has a relative error of more
/// than 8 * 2^-106, compared to the sum of the sizes if it is a sum.
struct Two {
    double high, low;
};

Two normalized(double high, double low) // |high| >= |low|
{
    const double sum = high + low;
    return {sum, low - (sum - high)};
}

/// a - b, without any error
Two difference(double a, double b)
{
    const double sum = a - b, minusB = sum - a;
    return {sum, (a - (sum - minusB)) - (b + minusB)};
}

/// a * b, without any error
Two product(double a, double b)
{
    const auto split = [](double x) {
        const double large = 134217729 * x, high = large - (large - x);
        return Two{high, x - high};
    };
    const double p = a * b;
    const auto [aHigh, aLow] = split(a);
    const auto [bHigh, bLow] = split(b);
    return {p, ((aHigh * bHigh - p) + aHigh * bLow + aLow * bHigh) + aLow * bLow};
}

Two operator*(Two a, Two b)
{
    const Two p = product(a.high, b.high);
    return normalized(p.high, p.low + (a.high * b.low + a.low * b.high));
}

Two operator-(Two a, Two b)
{
    const Two high = difference(a.high, b.high), low = difference(a.low, b.low);
    const Two sum = normalized(high.high, high.low + low.high);
    return normalized(sum.high, sum.low + low.low);
}

Two operator+(Two a, Two b) { return a - Two{-b.high, -b.low}; }

double sizeOf(Two a) { return std::abs(a.high); }

struct Vector {
    Two x, y, z;
};

Vector difference(Point3 a, Point3 b)
{
    return {difference(a.x, b.x), difference(a.y, b.y), difference(a.z, b.z)};
}

/// Whether no product of five such numbers, or of parts of them, can get too small for a double.
/// 0 is fine.
bool isPlain(const Vector& v)
{
    const auto isFine = [](double x) {
        return x == 0 || (std::abs(x) > 1e-45 && std::abs(x) < 1e45);
    };
    return isFine(v.x.high) && isFine(v.x.low) && isFine(v.y.high) && isFine(v.y.low) &&
           isFine(v.z.high) && isFine(v.z.low);
}

/// The largest power of 2 that divides all these numbers, or 0 if they had to be rounded.
double unitOf(std::initializer_list<Vector> vectors)
{
    double unit = 1e300;
    for (const Vector& v : vectors)
        for (const Two& x : {v.x, v.y, v.z}) {
            if (x.low != 0) return 0;
            if (x.high == 0) continue;
            std::uint64_t bits;
            std::memcpy(&bits, &x.high, sizeof bits);
            const bool isPower = (bits & 0xfffffffffffff) == 0;
            bits &= bits - 1; // takes away the last digit that is 1
            double rest;
            std::memcpy(&rest, &bits, sizeof rest);
            unit = std::min(unit, isPower ? std::abs(x.high) : std::abs(x.high - rest));
        }
    return unit;
}

/// The number of which `orient` returns the sign.
Big volumeOf(const std::array<Point3, 4>& p)
{
    const Big x(p[0].x), y(p[0].y), z(p[0].z);
    const auto from = [&](Point3 q) {
        return std::array<Big, 3>{Big(q.x) - x, Big(q.y) - y, Big(q.z) - z};
    };
    const auto u = from(p[1]), v = from(p[2]), w = from(p[3]);
    return u[0] * (v[1] * w[2] - v[2] * w[1]) + u[1] * (v[2] * w[0] - v[0] * w[2]) +
           u[2] * (v[0] * w[1] - v[1] * w[0]);
}

} // namespace

double orientAdapt(Point3 a, Point3 b, Point3 c, Point3 d)
{
    const Vector u = difference(b, a), v = difference(c, a), w = difference(d, a);
    if (isPlain(u) && isPlain(v) && isPlain(w)) {
        const Two yz = v.y * w.z, zy = v.z * w.y, zx = v.z * w.x, xz = v.x * w.z, xy = v.x * w.y,
                  yx = v.y * w.x;
        const double size = sizeOf(u.x) * (sizeOf(yz) + sizeOf(zy)) +
                            sizeOf(u.y) * (sizeOf(zx) + sizeOf(xz)) +
                            sizeOf(u.z) * (sizeOf(xy) + sizeOf(yx));
        if (size == 0) return 0;
        const Two det = u.x * (yz - zy) + u.y * (zx - xz) + u.z * (xy - yx);
        if (sizeOf(det) > 0x1p-99 * size) return det.high;
        // On a grid there is no error at all: all numbers are multiples of a power of 2, and small.
        if (const double unit = unitOf({u, v, w}); size < 0x1p53 * unit * unit * unit)
            return det.high;
    }
    return volumeOf({a, b, c, d}).sign();
}

double insphereAdapt(Point3 a, Point3 b, Point3 c, Point3 d, Point3 e)
{
    const Vector u = difference(a, e), v = difference(b, e), w = difference(c, e),
                 t = difference(d, e);
    if (isPlain(u) && isPlain(v) && isPlain(w) && isPlain(t)) {
        const auto lift = [](const Vector& p) { return p.x * p.x + p.y * p.y + p.z * p.z; };
        struct Minor {
            Two value;
            double size;
        };
        const auto xy = [](const Vector& p, const Vector& q) {
            const Two l = p.x * q.y, r = q.x * p.y;
            return Minor{l - r, sizeOf(l) + sizeOf(r)};
        };
        const auto volume = [](const Vector& p, const Vector& q, const Vector& r, const Minor& pq,
                               const Minor& pr, const Minor& qr) {
            return Minor{p.z * qr.value - q.z * pr.value + r.z * pq.value,
                         sizeOf(p.z) * qr.size + sizeOf(q.z) * pr.size + sizeOf(r.z) * pq.size};
        };
        const Minor ab = xy(u, v), ac = xy(u, w), ad = xy(u, t), bc = xy(v, w), bd = xy(v, t),
                    cd = xy(w, t);
        const Minor bcd = volume(v, w, t, bc, bd, cd), acd = volume(u, w, t, ac, ad, cd),
                    abd = volume(u, v, t, ab, ad, bd), abc = volume(u, v, w, ab, ac, bc);
        const Two a2 = lift(u), b2 = lift(v), c2 = lift(w), d2 = lift(t);
        const Two det = (a2 * bcd.value - b2 * acd.value) + (c2 * abd.value - d2 * abc.value);
        const double size = sizeOf(a2) * bcd.size + sizeOf(b2) * acd.size + sizeOf(c2) * abd.size +
                            sizeOf(d2) * abc.size;
        if (sizeOf(det) > 0x1p-98 * size) return det.high;
        if (const double unit = unitOf({u, v, w, t}), square = unit * unit;
            size < 0x1p53 * square * square * unit)
            return det.high;
    }

    struct Row {
        Big x, y, z, square;
    };
    const Big ex(e.x), ey(e.y), ez(e.z);
    const auto row = [&](Point3 p) {
        Row r{Big(p.x) - ex, Big(p.y) - ey, Big(p.z) - ez, {}};
        r.square = r.x * r.x + r.y * r.y + r.z * r.z;
        return r;
    };
    const Row p = row(a), q = row(b), r = row(c), s = row(d);
    const auto xy = [](const Row& k, const Row& l) { return k.x * l.y - l.x * k.y; };
    const auto zs = [](const Row& k, const Row& l) { return k.z * l.square - l.z * k.square; };
    const Big det = xy(p, q) * zs(r, s) - xy(p, r) * zs(q, s) + xy(p, s) * zs(q, r) +
                    xy(q, r) * zs(p, s) - xy(q, s) * zs(p, r) + xy(r, s) * zs(p, q);
    return -det.sign();
}

double inHalfSpace(Point3 a, Point3 b, Point3 c, Point3 d, Point3 e,
                   const std::array<bool, 4>& isFar)
{
    // The determinant of `insphere` is a sum of four volumes times the squares of the distances
    // to e. If the square is the same huge number for some corners, only their volumes matter.
    const std::array<std::array<Point3, 4>, 4> volumes{
        {{e, b, c, d}, {a, e, c, d}, {a, b, e, d}, {a, b, c, e}}};
    if (isFar[0] + isFar[1] + isFar[2] + isFar[3] == 1)
        for (std::size_t i = 0; i < 4; ++i)
            if (isFar[i]) return orient(volumes[i][0], volumes[i][1], volumes[i][2], volumes[i][3]);
    double sum = 0, error = 0;
    for (std::size_t i = 0; i < 4; ++i) {
        if (!isFar[i]) continue;
        const auto [normal, volume, bound] =
            estimate(volumes[i][0], volumes[i][1], volumes[i][2], volumes[i][3]);
        sum += volume;
        error += bound + 1e-15 * std::abs(volume);
    }
    if (std::abs(sum) > error) return sum;
    Big exact;
    for (std::size_t i = 0; i < 4; ++i)
        if (isFar[i]) exact = exact + volumeOf(volumes[i]);
    return exact.sign();
}

Estimate estimate(Point3 a, Point3 b, Point3 c, Point3 d)
{
    const auto absolute = [](Point3 p) {
        return Point3{std::abs(p.x), std::abs(p.y), std::abs(p.z)};
    };
    // How far off the differences can be: each coordinate is one of the two doubles around the true
    // one, and then comes the rounding of the difference.
    const auto error = [](double p, double q, double r, double s) {
        return 0x1p-50 * std::max({std::abs(p), std::abs(q), std::abs(r), std::abs(s)});
    };
    const Point3 e{error(a.x, b.x, c.x, d.x), error(a.y, b.y, c.y, d.y), error(a.z, b.z, c.z, d.z)};
    const Point3 u = b - a, v = c - a, w = d - a, n = cross(u, v);
    const Point3 s = absolute(u) + absolute(v) + e, t = absolute(w) + e, m = absolute(n);
    const Point3 ofNormal{e.y * s.z + e.z * s.y, e.z * s.x + e.x * s.z, e.x * s.y + e.y * s.x};
    return {n, dot(n, w), 2 * (dot(ofNormal, t) + dot(m, e)) + 1e-250};
}

} // namespace adelaide::detail
