// The search for strips that are close to each other, compared with looking at all of them.
#include "striptree.hpp"

#include <gtest/gtest.h>

#include <random>
#include <set>

using namespace adelaide::detail;

namespace {

/// How far two strips are apart, and less than 0 if they overlap.
double gapBetween(const Strip& s, const Strip& t)
{
    const double apart = isAcross(s, t)
                             ? 0
                             : std::min({distance(s.a, t.a, t.b), distance(s.b, t.a, t.b),
                                         distance(t.a, s.a, s.b), distance(t.b, s.a, s.b)});
    return apart - s.reach - t.reach;
}

/// Strips of many lengths and widths, and points among them.
class RandomStrips {
public:
    explicit RandomStrips(unsigned seed) : random_(seed) {}

    double number(double from, double to)
    {
        return std::uniform_real_distribution<double>(from, to)(random_);
    }
    double size() { return std::pow(10, number(-9, 0)); }
    Vec2 place() { return {number(-1, 1), number(-1, 1)}; }

    Strip next()
    {
        const Vec2 a = place();
        const double length = number(0, 4) < 1 ? 0 : size(), angle = number(0, 7);
        return {a, a + length * Vec2{std::cos(angle), std::sin(angle)},
                number(0, 3) < 1 ? 0 : 0.1 * size()};
    }

    /// Pieces of lines that are very close to each other and run across the axes.
    std::vector<Strip> layers(int n)
    {
        const double angle = number(0, 7), apart = 1e-3 * size();
        const Vec2 along{std::cos(angle), std::sin(angle)}, up{-along.y, along.x};
        std::vector<Strip> strips;
        for (int k = 0; k < n; ++k) {
            const Vec2 a = 0.02 * (k % 50) * along + (k / 50) * apart * up;
            strips.push_back({a, a + 0.02 * along, 0.1 * apart});
            if (number(0, 2) < 1) std::swap(strips.back().a, strips.back().b);
        }
        return strips;
    }

private:
    std::mt19937 random_;
};

TEST(StripTree, AreClose)
{
    RandomStrips random(1);
    int close = 0;
    for (int k = 0; k < 100000; ++k) {
        const Strip s = random.next();
        Strip t = random.next();
        if (k % 2 == 0) { // move it to where the answer is not obvious
            const Vec2 step = random.size() * random.place() - t.a;
            t = {s.a + step + t.a, s.a + step + t.b, t.reach};
        }
        const double gap = gapBetween(s, t);
        close += gap < 0;
        if (gap < -1e-14) {
            EXPECT_TRUE(areClose(s, t)) << gap;
            EXPECT_TRUE(areClose(t, s)) << gap;
        }
        if (gap > 1e-11) {
            EXPECT_FALSE(areClose(s, t)) << gap;
        }
    }
    EXPECT_GT(close, 10000);
    EXPECT_LT(close, 90000);
}

TEST(StripTree, FindsAllThatAreClose)
{
    for (unsigned seed = 0; seed < 300; ++seed) {
        SCOPED_TRACE(seed);
        RandomStrips random(seed);
        const int n = int(random.number(0, 300));
        std::vector<Strip> strips = seed % 3 == 0 ? random.layers(n) : std::vector<Strip>();
        while (int(strips.size()) < n) strips.push_back(random.next());
        const StripTree tree(strips, [](const Strip& s) { return s; });

        for (int k = 0; k < 30; ++k) {
            const Strip strip = k % 3 == 0 && n > 0 ? strips[k * n / 30] : random.next();
            std::set<int> found;
            EXPECT_FALSE(tree.anyNear(strip, [&](int i) {
                EXPECT_TRUE(found.insert(i).second) << "found twice";
                return false;
            }));
            const double shortest = random.size();
            std::set<int> foundLong;
            const auto keep = [&](int i) { return foundLong.insert(i).second && false; };
            tree.anyNear(strip, keep, shortest);
            for (int i = 0; i < n; ++i)
                if (gapBetween(strip, strips[i]) < -1e-14) {
                    EXPECT_EQ(found.count(i), 1u);
                    EXPECT_TRUE(foundLong.count(i) == 1 ||
                                norm(strips[i].b - strips[i].a) < shortest);
                }
            // It must stop at the first thing that passes the test.
            int calls = 0;
            EXPECT_EQ(tree.anyNear(strip, [&](int) { return ++calls > 0; }), !found.empty());
            EXPECT_EQ(calls, found.empty() ? 0 : 1);
        }
    }
}

TEST(StripTree, LooksAtFewOthers)
{
    // Boxes around these would all overlap, whatever the angle is.
    for (unsigned seed = 0; seed < 10; ++seed) {
        SCOPED_TRACE(seed);
        std::vector<Strip> strips = RandomStrips(seed).layers(50 * 200);
        const StripTree tree(strips, [](const Strip& s) { return s; });
        long calls = 0;
        for (const Strip& s : strips) tree.anyNear(s, [&](int) { return ++calls < 0; });
        EXPECT_LT(double(calls) / double(strips.size()), 30);
    }
}

} // namespace
