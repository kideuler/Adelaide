// Numbers without rounding errors, and the predicates for points in space.
#include "exact.hpp"

#include "predicates3.hpp"
#include "random_support.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdint>

using namespace adelaide;
using namespace adelaide::detail;

namespace {

int signOf(double x) { return (x > 0) - (x < 0); }

/// The predicates, straight from their definition.
Big volumeReference(Point3 a, Point3 b, Point3 c, Point3 d)
{
    const auto minus = [](double p, double q) { return Big(p) - Big(q); };
    const Big ux = minus(b.x, a.x), uy = minus(b.y, a.y), uz = minus(b.z, a.z);
    const Big vx = minus(c.x, a.x), vy = minus(c.y, a.y), vz = minus(c.z, a.z);
    const Big wx = minus(d.x, a.x), wy = minus(d.y, a.y), wz = minus(d.z, a.z);
    return ux * (vy * wz - vz * wy) + uy * (vz * wx - vx * wz) + uz * (vx * wy - vy * wx);
}

int orientReference(Point3 a, Point3 b, Point3 c, Point3 d)
{
    return volumeReference(a, b, c, d).sign();
}

int insphereReference(Point3 a, Point3 b, Point3 c, Point3 d, Point3 e)
{
    struct Row {
        Big x, y, z, w;
    };
    std::vector<Row> r;
    for (const Point3 p : {a, b, c, d}) {
        const Big x = Big(p.x) - Big(e.x), y = Big(p.y) - Big(e.y), z = Big(p.z) - Big(e.z);
        r.push_back({x, y, z, x * x + y * y + z * z});
    }
    const auto without = [&](int k) { // the determinant of x, y, z in the other rows
        const Row &p = r[k == 0], &q = r[k <= 1 ? 2 : 1], &s = r[k == 3 ? 2 : 3];
        return p.x * (q.y * s.z - q.z * s.y) + p.y * (q.z * s.x - q.x * s.z) +
               p.z * (q.x * s.y - q.y * s.x);
    };
    return (r[0].w * without(0) - r[1].w * without(1) + r[2].w * without(2) - r[3].w * without(3))
        .sign();
}

/// A whole number that a double can hold, with up to this many bits.
double integer(Random& random, int bits)
{
    const double range = std::ldexp(1.0, bits);
    return std::floor(random.number(-range, range));
}

#ifdef __SIZEOF_INT128__

__extension__ typedef __int128 Int;

TEST(Exact, SumsAndProductsMatchIntegerArithmetic)
{
    Random random(1);
    int zeros = 0;
    for (int i = 0; i < 100000; ++i) {
        const int bits = 1 + i % 53;
        const auto any = [&] { return std::int64_t(integer(random, bits)); };
        const std::int64_t a = any(), b = any();
        // Often a b - e d + c is 0 or close to that.
        const std::int64_t e = random.oneIn(4) ? any() : a + random.below(3) - 1;
        const std::int64_t d = random.oneIn(4) ? any() : b;
        const std::int64_t c = random.oneIn(4) ? any() : (random.below(3) - 1) * b;
        const Int expected = Int(a) * b - Int(e) * d + c;
        const int sign = (expected > 0) - (expected < 0);
        zeros += sign == 0;
        const double unit = std::ldexp(1.0, random.below(201) - 100);
        const Big A = double(a) * unit, B = double(b) * unit, E = double(e) * unit,
                  D = double(d) * unit, C = Big(double(c) * unit) * Big(unit);
        ASSERT_EQ((A * B - E * D + C).sign(), sign);
        ASSERT_EQ((C + A * B + -(D * E)).sign(), sign);
        ASSERT_EQ((E * D - (C + B * A)).sign(), -sign);
        ASSERT_EQ(((A * B + C) - (A * B + C)).sign(), 0);
    }
    EXPECT_GT(zeros, 1000);
}

#endif

TEST(Exact, SumsKeepWhatIsFarBelowTheRest)
{
    const Big tiny = 1e-300, huge = 1e300;
    EXPECT_EQ((huge + tiny - huge - tiny).sign(), 0);
    EXPECT_EQ((huge + tiny - huge).sign(), 1);
    EXPECT_EQ((tiny - (huge + tiny) + huge).sign(), 0);
    EXPECT_EQ(quotient(huge * huge + tiny - huge * huge, Big(1)), 1e-300);
    EXPECT_EQ(Big(0.0).sign(), 0);
    EXPECT_EQ(Big(-0.0).sign(), 0);
    EXPECT_EQ((Big() * huge).sign(), 0);
    EXPECT_EQ(Big(5e-324).sign(), 1);
    EXPECT_EQ(quotient(Big(5e-324) * huge, huge), 5e-324);
}

// Up to a certain number of digits there is no memory from the heap.
TEST(Exact, NumbersOfAnyLength)
{
    Random random(7);
    for (int i = 0; i < 20000; ++i) {
        const auto any = [&] {
            Big x = random.number(-1, 1);
            for (int k = random.below(12); k > 0; --k)
                x = random.oneIn(2) ? x * Big(random.number(-1, 1))
                                    : x + Big(random.number(-1, 1) * random.size(1e-20, 1e20));
            return x;
        };
        const Big a = any(), b = any(), c = any();
        ASSERT_EQ(((a + b) * (a - b) - (a * a - b * b)).sign(), 0);
        ASSERT_EQ((a * (b + c) - c * a - b * a).sign(), 0);
        ASSERT_EQ((a + b - a).sign(), b.sign());
        Big copy = a;
        copy = copy * b;
        ASSERT_EQ((copy - b * a).sign(), 0);
        if (b.sign() != 0) {
            ASSERT_NEAR(quotient(a * b, b * b) / quotient(a, b), 1, 1e-15);
            ASSERT_NEAR(ratio(a, b) / quotient(a, b), 1, 1e-15);
        }
    }
}

TEST(Exact, QuotientIsOneOfTheTwoDoublesAroundIt)
{
    Random random(2);
    for (int i = 0; i < 50000; ++i) {
        const auto any = [&] { return random.size(1e-60, 1e60) * (random.oneIn(2) ? 1 : -1); };
        const Big a = Big(any()) * Big(any()) + Big(any()), b = Big(any()) + Big(any());
        if (b.sign() == 0) continue;
        const double q = quotient(a, b);
        const Big below = Big(std::nextafter(q, -1e300)) * b,
                  above = Big(std::nextafter(q, 1e300)) * b;
        ASSERT_GE((above - a).sign() * b.sign(), 0);
        ASSERT_LE((below - a).sign() * b.sign(), 0);

        const double x = any();
        ASSERT_EQ(quotient(Big(x) * b, b), x); // the quotient itself, as a double can hold it
        ASSERT_EQ(quotient(b * Big(x), -b), -x);
    }
}

// Integer points that are almost in one plane, in units from 1e-42 on.
TEST(Predicates3, OrientMatchesTheDefinition)
{
    Random random(3);
    int zeros = 0;
    for (int i = 0; i < 100000; ++i) {
        const int bits = 4 + i % 48;
        const double unit = std::ldexp(1.0, i % 286 - 138);
        const auto far = [&] { return integer(random, bits - 3); };
        const Point3 a{far(), far(), far()}, u{far(), far(), far()}, v{far(), far(), far()};
        const auto near = [&] { return random.oneIn(4) ? random.below(3) - 1 : 0; };
        const double s = random.below(5) - 2, t = random.below(5) - 2;
        const Point3 d{a.x + s * u.x + t * v.x + near(), a.y + s * u.y + t * v.y + near(),
                       a.z + s * u.z + t * v.z + near()};
        const Point3 A = unit * a, B = unit * (a + u), C = unit * (a + v), D = unit * d;

        const int expected = orientReference(A, B, C, D);
        zeros += expected == 0;
        ASSERT_EQ(signOf(orient(A, B, C, D)), expected);
        ASSERT_EQ(signOf(orientAdapt(A, B, C, D)), expected);
        ASSERT_EQ(orientExact(A, B, C, D), expected);
        ASSERT_EQ(signOf(orient(B, C, A, D)), expected);
        ASSERT_EQ(signOf(orient(D, C, B, A)), expected);
        ASSERT_EQ(signOf(orient(B, A, C, D)), -expected);
    }
    EXPECT_GT(zeros, 10000); // the hard case was really exercised
}

// Integer points of one sphere, and one that is almost on it.
TEST(Predicates3, InsphereMatchesTheDefinition)
{
    Random random(4);
    int zeros = 0, all = 0;
    for (int i = 0; i < 100000; ++i) {
        const int bits = 3 + i % 46;
        const double unit = std::ldexp(1.0, i % 280 - 138);
        const auto far = [&] { return integer(random, bits); };
        const Point3 o{far(), far(), far()};
        std::array<double, 3> r{far(), far(), far()};
        const auto onSphere = [&] {
            std::array<double, 3> p = r;
            for (int k = 2; k > 0; --k) std::swap(p[k], p[random.below(k + 1)]);
            for (double& x : p)
                if (random.oneIn(2)) x = -x;
            return o + Point3{p[0], p[1], p[2]};
        };
        Point3 a = unit * onSphere(), b = unit * onSphere();
        const Point3 c = unit * onSphere(), d = unit * onSphere();
        const auto near = [&] { return random.oneIn(4) ? random.below(3) - 1 : 0; };
        const Point3 step{double(near()), double(near()), double(near())};
        const Point3 e = unit * (onSphere() + step);
        const int side = orientReference(a, b, c, d);
        if (side == 0) continue;
        if (side < 0) std::swap(a, b);

        const int expected = insphereReference(a, b, c, d, e);
        ++all;
        zeros += expected == 0;
        ASSERT_EQ(signOf(insphere(a, b, c, d, e)), expected);
        ASSERT_EQ(signOf(insphereAdapt(a, b, c, d, e)), expected);
        ASSERT_EQ(signOf(insphere(b, c, a, d, e)), expected);
        ASSERT_EQ(signOf(insphere(d, c, b, a, e)), expected);
    }
    EXPECT_GT(all, 50000);
    EXPECT_GT(zeros, 5000);
}

// Some corners are so far away that all other distances are nothing against that. On the grid many
// points are just on the border of the half space.
TEST(Predicates3, SpheresThroughCornersFarAway)
{
    Random random(8);
    int zeros = 0;
    for (int i = 0; i < 50000; ++i) {
        const double unit = i % 3 == 0 ? 1 : random.size(1e-30, 1e30);
        const int range = 1 + random.below(6);
        const auto any = [&] {
            const auto x = [&] { return unit * (random.below(2 * range + 1) - range); };
            return Point3{x(), x(), x()};
        };
        std::array<Point3, 4> p{any(), any(), any(), any()};
        const Point3 e = any();
        const int side = orientReference(p[0], p[1], p[2], p[3]);
        if (side == 0) continue;
        if (side < 0) std::swap(p[0], p[1]);
        std::array<bool, 4> isFar{};
        while (!isFar[0] && !isFar[1] && !isFar[2] && !isFar[3])
            for (bool& x : isFar) x = random.oneIn(2);
        if (isFar[0] && isFar[1] && isFar[2] && isFar[3]) continue;

        // The linear function that is 1 at the corners far away and 0 at the others
        Big value;
        for (int k = 0; k < 4; ++k) {
            if (!isFar[k]) continue;
            std::array<Point3, 4> q = p;
            q[k] = e;
            value = value + volumeReference(q[0], q[1], q[2], q[3]);
        }
        const int expected = value.sign();
        zeros += expected == 0;
        ASSERT_EQ(signOf(inHalfSpace(p[0], p[1], p[2], p[3], e, isFar)), expected);
        ASSERT_EQ(signOf(inHalfSpace(p[1], p[2], p[0], p[3], e,
                                     {isFar[1], isFar[2], isFar[0], isFar[3]})),
                  expected);
    }
    EXPECT_GT(zeros, 1000);
}

TEST(Predicates3, EstimatesAreNotFartherOffThanTheySay)
{
    Random random(9);
    int decided = 0;
    for (int i = 0; i < 50000; ++i) {
        // Exact points, of which only the rounded positions are known. They can be far away, and
        // almost in one plane.
        const double away = random.oneIn(2) ? 0 : random.size(1, 1e12);
        const double height = random.size(1e-18, 1);
        std::array<ExactPoint, 4> p;
        for (ExactPoint& q : p) {
            const auto x = [&](double size) {
                return Big(away) + Big(random.number(-size, size)) +
                       Big(random.number(-size, size) * 1e-20);
            };
            q = {x(1), x(1), x(height), Big(1)};
        }
        const auto minus = [&](int k) {
            return std::array{p[k].x - p[0].x, p[k].y - p[0].y, p[k].z - p[0].z};
        };
        const auto u = minus(1), v = minus(2), w = minus(3);
        const Big volume = u[0] * (v[1] * w[2] - v[2] * w[1]) + u[1] * (v[2] * w[0] - v[0] * w[2]) +
                           u[2] * (v[0] * w[1] - v[1] * w[0]);
        const Estimate e = estimate(rounded(p[0]), rounded(p[1]), rounded(p[2]), rounded(p[3]));
        const Big off = volume - Big(e.volume);
        ASSERT_LE((off - Big(e.error)).sign(), 0);
        ASSERT_GE((off + Big(e.error)).sign(), 0);
        decided += std::abs(e.volume) > e.error;
    }
    EXPECT_GT(decided, 25000); // they would be of no use if they said too little
}

TEST(Predicates3, SignsAreAsDocumented)
{
    const Point3 a{0, 0, 0}, b{1, 0, 0}, c{0, 1, 0}, d{0, 0, 1};
    EXPECT_GT(orient(a, b, c, d), 0); // seen from d, a, b and c run counter-clockwise
    EXPECT_LT(orient(a, b, c, {0, 0, -1}), 0);
    EXPECT_EQ(orient(a, b, c, {5, 7, 0}), 0);
    EXPECT_GT(insphere(a, b, c, d, {0.5, 0.5, 0.5}), 0);
    EXPECT_LT(insphere(a, b, c, d, {2, 2, 2}), 0);
    EXPECT_EQ(insphere(a, b, c, d, {1, 1, 1}), 0);
}

TEST(Predicates3, LastBitsCount)
{
    // The differences of these coordinates are not doubles, so the exact path must carry the rest.
    const Point3 a{1, 0, 0}, b{0, 1, 0}, c{0, 0, 1}, d{-1, 0, 0}, e{0, -1, 0};
    ASSERT_GT(orient(a, c, b, d), 0);
    EXPECT_EQ(insphere(a, c, b, d, e), 0);
    EXPECT_GT(insphere(a, c, b, d, {0, -1 + 0x1p-53, 0}), 0);
    EXPECT_LT(insphere(a, c, b, d, {0, -1 - 0x1p-52, 0}), 0);
    EXPECT_LT(insphere(a, c, b, d, {0x1p-60, -1, 0}), 0);
    EXPECT_GT(insphere(a, c, b, d, {0x1p-60, -1 + 0x1p-53, 0}), 0);
    for (int i = 0; i < 32; ++i)
        for (int j = 0; j < 32; ++j) {
            const Point3 p{0.5 + i * 0x1p-53, 0.5 + j * 0x1p-53, 0.3};
            ASSERT_EQ(signOf(orient({12, 12, 0}, {24, 24, 0}, {12, 12, 7}, p)), signOf(i - j));
        }
}

// ---- Points that no doubles can hold ----

Point3 anyPoint(Random& random)
{
    const auto x = [&] { return random.number(-1, 1); };
    return {x(), x(), x()};
}

TEST(ExactPoints, LineMeetsPlaneExactly)
{
    Random random(5);
    for (int i = 0; i < 2000; ++i) {
        const Point3 a = anyPoint(random), b = anyPoint(random), x = anyPoint(random),
                     y = anyPoint(random), z = anyPoint(random), other = anyPoint(random);
        const ExactPoint p = meet(a, b, x, y, z);
        ASSERT_EQ(p.w.sign(), 1);
        ASSERT_EQ(orientExact(x, y, z, p), 0);
        // Every plane through the line has the point.
        ASSERT_EQ(orientExact(a, b, other, p), 0);
        ASSERT_EQ(orientExact(a, b, y, p), 0);
        // The same from lines and planes that meet in it.
        const ExactPoint q = meet(ExactPoint(x) + Point3{0, 0, 0}, p, a, b, other);
        ASSERT_TRUE(q == p);
        const Point3 r = rounded(p);
        const Point3 off = difference(r, p);
        ASSERT_LE(std::abs(off.x), 3e-16 * std::abs(r.x));
        ASSERT_LE(std::abs(off.y), 3e-16 * std::abs(r.y));
        ASSERT_LE(std::abs(off.z), 3e-16 * std::abs(r.z));
    }
}

TEST(ExactPoints, PointsAlongALine)
{
    runCases(200, [](Random& random) {
        const auto [a, b, x, y, z] =
            std::array{anyPoint(random), anyPoint(random), anyPoint(random), anyPoint(random),
                       anyPoint(random)};
        if (orientExact(x, y, z, a) == orientExact(x, y, z, b)) return;
        const ExactPoint p = meet(a, b, x, y, z), way = pointAt(p, -1, a); // from a to p
        EXPECT_TRUE(pointAt(a, 1, way) == p);
        EXPECT_TRUE(pointAt(a, 0, way) == ExactPoint(a));
        const ExactPoint half = pointAt(a, 0.5, way), rest = pointAt(p, -1, half);
        EXPECT_TRUE(pointAt(half, 1, rest) == p);
        EXPECT_TRUE(pointAt(a, 1, rest) == half);
        EXPECT_FALSE(pointAt(a, 0x1p-60, way) == ExactPoint(a) && !(p == ExactPoint(a)));
    });
}

TEST(ExactPoints, HeightIsRightFarBelowTheRoundingErrors)
{
    Random random(6);
    for (int i = 0; i < 2000; ++i) {
        const Point3 a = anyPoint(random), b = anyPoint(random), c = anyPoint(random);
        const ExactPoint p = meet(anyPoint(random), anyPoint(random), a, b, c);
        EXPECT_EQ(heightAbove(a, b, c, p).height, 0);
        const Point3 n = heightAbove(a, b, c, p).normal;
        EXPECT_NEAR(norm(n), 1, 1e-15);
        const Point3 step = random.size(1e-60, 1e-20) * n;
        EXPECT_NEAR(heightAbove(a, b, c, p + step).height / norm(step), 1, 1e-12);
        const Point3 d = difference(p, p + step);
        EXPECT_NEAR(norm(d - step), 0, 1e-15 * norm(step));
        EXPECT_GT(orientExact(a, b, c, p + step), 0);
    }
}

TEST(ExactPoints, ShortenedPointsAreCloseAndHaveFewDigits)
{
    Random random(7);
    ExactPoint p = anyPoint(random);
    for (int i = 0; i < 300; ++i) {
        // Each of these lines goes through the point before.
        p = meet(p, anyPoint(random), anyPoint(random), anyPoint(random), anyPoint(random));
        const double error = random.size(1e-40, 1e-10);
        const ExactPoint q = shortened(p, error);
        const Point3 d = difference(p, q);
        ASSERT_LE(std::max({std::abs(d.x), std::abs(d.y), std::abs(d.z)}), error);
        p = q; // without this, it would take ever more time
    }
    const Point3 whole = anyPoint(random);
    EXPECT_TRUE(shortened(whole, 1e-3) == ExactPoint(whole));
}

} // namespace
