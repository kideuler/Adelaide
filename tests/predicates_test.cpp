#include "predicates.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdint>
#include <random>

using namespace adelaide::detail;

namespace {

int sign(double x) { return (x > 0) - (x < 0); }

#ifdef __SIZEOF_INT128__

__extension__ typedef __int128 Int; // wide enough for the determinants below

int sign(Int x) { return (x > 0) - (x < 0); }

struct IntPoint {
    std::int64_t x, y;
};

Vec2 scaled(IntPoint p, double unit) { return {unit * double(p.x), unit * double(p.y)}; }

int orientReference(IntPoint a, IntPoint b, IntPoint c)
{
    return sign(Int(a.x - c.x) * (b.y - c.y) - Int(a.y - c.y) * (b.x - c.x));
}

int incircleReference(IntPoint a, IntPoint b, IntPoint c, IntPoint d)
{
    const Int adx = a.x - d.x, ady = a.y - d.y;
    const Int bdx = b.x - d.x, bdy = b.y - d.y;
    const Int cdx = c.x - d.x, cdy = c.y - d.y;
    return sign((adx * adx + ady * ady) * (bdx * cdy - cdx * bdy) +
                (bdx * bdx + bdy * bdy) * (cdx * ady - adx * cdy) +
                (cdx * cdx + cdy * cdy) * (adx * bdy - bdx * ady));
}

TEST(Predicates, OrientMatchesIntegerArithmetic)
{
    std::mt19937_64 random(1);
    int zeros = 0;
    for (int i = 0; i < 200000; ++i) {
        // Points within a few units of a line through far-apart grid points.
        const std::int64_t range = std::int64_t(1) << (4 + i % 48);
        std::uniform_int_distribution<std::int64_t> far(-range, range), near(-1, 1);
        const IntPoint a{far(random), far(random)}, step{far(random) / 4, far(random) / 4};
        const IntPoint b{a.x + step.x, a.y + step.y};
        const IntPoint c{a.x + 3 * step.x + near(random), a.y + 3 * step.y + near(random)};
        const double unit = std::ldexp(1.0, i % 21 - 10);

        const int expected = orientReference(a, b, c);
        zeros += expected == 0;
        ASSERT_EQ(sign(orient(scaled(a, unit), scaled(b, unit), scaled(c, unit))), expected);
        ASSERT_EQ(
            sign(turnExact(scaled(c, unit), scaled(a, unit), scaled(c, unit), scaled(b, unit))),
            expected);
        ASSERT_EQ(sign(orient(scaled(b, unit), scaled(a, unit), scaled(c, unit))), -expected);
    }
    EXPECT_GT(zeros, 1000); // the hard case was really exercised
}

TEST(Predicates, TurnMatchesIntegerArithmetic)
{
    std::mt19937_64 random(3);
    int zeros = 0;
    for (int i = 0; i < 200000; ++i) {
        // Two lines that are almost parallel, far apart from each other.
        const std::int64_t range = std::int64_t(1) << (4 + i % 48);
        std::uniform_int_distribution<std::int64_t> far(-range, range), near(-1, 1);
        const IntPoint a{far(random), far(random)}, c{far(random), far(random)};
        const IntPoint step{far(random) / 4, far(random) / 4};
        const IntPoint b{a.x + step.x, a.y + step.y};
        const IntPoint d{c.x + 2 * step.x + near(random), c.y + 2 * step.y + near(random)};
        const double unit = std::ldexp(1.0, i % 21 - 10);

        const int expected = sign(Int(b.x - a.x) * (d.y - c.y) - Int(b.y - a.y) * (d.x - c.x));
        zeros += expected == 0;
        const Vec2 A = scaled(a, unit), B = scaled(b, unit), C = scaled(c, unit);
        const Vec2 D = scaled(d, unit);
        ASSERT_EQ(sign(turn(A, B, C, D)), expected);
        ASSERT_EQ(sign(turnExact(A, B, C, D)), expected);
        ASSERT_EQ(sign(turn(C, D, A, B)), -expected);
    }
    EXPECT_GT(zeros, 1000);
}

TEST(Predicates, IncircleMatchesIntegerArithmetic)
{
    std::mt19937_64 random(2);
    int zeros = 0;
    for (int i = 0; i < 200000; ++i) {
        // Four points of one circle (centre +- (p, q) and its quarter turns), one of them nudged.
        const std::int64_t range = std::int64_t(1) << (4 + i % 23);
        std::uniform_int_distribution<std::int64_t> far(-range, range), near(-1, 1);
        const std::int64_t p = far(random), q = far(random);
        const IntPoint o{far(random), far(random)};
        IntPoint a{o.x + p, o.y + q}, b{o.x - q, o.y + p}, c{o.x - p, o.y - q};
        const IntPoint d{o.x + q + near(random), o.y - p + near(random)};
        if (orientReference(a, b, c) == 0) continue;
        const double unit = std::ldexp(1.0, i % 21 - 10);

        const int expected = incircleReference(a, b, c, d);
        zeros += expected == 0;
        const Vec2 A = scaled(a, unit), B = scaled(b, unit), C = scaled(c, unit);
        const Vec2 D = scaled(d, unit);
        ASSERT_EQ(sign(incircle(A, B, C, D)), expected);
        ASSERT_EQ(sign(incircle(B, C, A, D)), expected);
        ASSERT_EQ(sign(incircle(B, A, C, D)), -expected);
    }
    EXPECT_GT(zeros, 1000);
}

#endif

TEST(Predicates, OrientSeesTheLastBit)
{
    // A classic failure of the plain formula: a point next to the line y = x.
    const Vec2 b{12, 12}, c{24, 24};
    for (int i = 0; i < 64; ++i)
        for (int j = 0; j < 64; ++j) {
            const Vec2 a{0.5 + i * 0x1p-53, 0.5 + j * 0x1p-53};
            ASSERT_EQ(sign(orient(a, b, c)), sign(a.y - a.x)) << i << ' ' << j;
        }
}

TEST(Predicates, IncircleUsesTheRoundedOffPartOfTheDifferences)
{
    // d - 1 is not representable, so the exact path must carry the tails.
    const Vec2 a{1, 0}, b{0, 1}, c{-1, 0};
    EXPECT_GT(incircle(a, b, c, {0, -1 + 0x1p-53}), 0);
    EXPECT_LT(incircle(a, b, c, {0, -1 - 0x1p-52}), 0);
    EXPECT_EQ(incircle(a, b, c, {0, -1}), 0);
    EXPECT_GT(incircle(a, b, c, {0x1p-60, -1 + 0x1p-53}), 0);
    EXPECT_LT(incircle(a, b, c, {0x1p-60, -1}), 0);
}

} // namespace
