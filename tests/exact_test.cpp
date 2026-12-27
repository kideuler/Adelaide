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
int orientReference(Point3 a, Point3 b, Point3 c, Point3 d)
{
    const auto minus = [](double p, double q) { return Big(p) - Big(q); };
    const Big ux = minus(b.x, a.x), uy = minus(b.y, a.y), uz = minus(b.z, a.z);
    const Big vx = minus(c.x, a.x), vy = minus(c.y, a.y), vz = minus(c.z, a.z);
    const Big wx = minus(d.x, a.x), wy = minus(d.y, a.y), wz = minus(d.z, a.z);
    return (ux * (vy * wz - vz * wy) + uy * (vz * wx - vx * wz) + uz * (vx * wy - vy * wx)).sign();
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
