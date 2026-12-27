// The exact checks of the triangles around a solid.
#include "crossings.hpp"

#include "exact.hpp"
#include "random_support.hpp"
#include "solid_support.hpp"

#include <gtest/gtest.h>

using namespace adelaide;
using namespace adelaide::detail;

namespace {

using Corners = std::array<int, 3>;

std::size_t crossings(const std::vector<Point3>& points, const std::vector<Corners>& triangles)
{
    return findCrossings(points, triangles, 1000000).size();
}

std::size_t crossings(const Mesh2D& surface)
{
    std::vector<Corners> triangles;
    for (const Facet& f : surface.facets) triangles.push_back({f.a, f.b, f.c});
    return crossings(surface.points, triangles);
}

TEST(Crossings, KnownPairs)
{
    // The first triangle is 0, 1, 2. The others are at various places around it.
    const std::vector<Point3> p{{0, 0, 0}, {4, 0, 0}, {0, 4, 0},  {1, 1, 1},  {1, 1, -1},
                                {5, 5, 0}, {1, 1, 0}, {2, 0, 0},  {2, 0, 1},  {2, -1, 0},
                                {9, 9, 9}, {8, 9, 9}, {-4, 0, 0}, {6, 0, 0},  {4, 4, 0},
                                {2, 1, 0}, {1, 2, 0}, {0, -1, 5}, {0, 0, -2}, {8, 0, 0}};
    struct Case {
        const char* what;
        Corners other;
        bool isCrossing;
    };
    const Corners first{0, 1, 2};
    for (const Case& c : std::vector<Case>{
             {"far away", {3, 10, 11}, false},
             {"an edge goes through it", {3, 4, 5}, true},
             {"a corner is on it", {6, 3, 10}, true},
             {"a corner is on its edge", {7, 8, 10}, true},
             {"an edge touches its edge", {8, 9, 10}, false},
             {"an edge crosses its edge", {8, 9, 4}, true},
             {"they share an edge", {0, 1, 3}, false},
             {"they share an edge, in one plane beside each other", {0, 1, 9}, false},
             {"they share an edge, in one plane on top of each other", {0, 1, 14}, true},
             {"they share a corner", {0, 3, 4}, true},
             {"they share a corner and nothing else", {0, 3, 17}, false},
             {"they share a corner, in one plane apart", {1, 13, 5}, false},
             {"they share a corner, in one plane and overlap", {0, 5, 15}, true},
             {"a common corner, and an edge along an edge", {0, 13, 3}, true},
             {"a common corner, and an edge along an edge of the same line", {1, 19, 3}, false},
             {"one inside the other", {6, 15, 16}, true},
             {"the other plane has only a corner of it", {0, 12, 18}, false},
         }) {
        SCOPED_TRACE(c.what);
        // Neither the order of the triangles nor of their corners matters.
        for (int k = 0; k < 6; ++k) {
            Corners a = first, b = c.other;
            std::rotate(a.begin(), a.begin() + k % 3, a.end());
            std::rotate(b.begin(), b.begin() + k / 2, b.end());
            if (k % 2) std::swap(b[0], b[1]);
            EXPECT_EQ(crossings(p, {a, b}), c.isCrossing);
            EXPECT_EQ(crossings(p, {b, a}), c.isCrossing);
        }
    }
}

/// The part of a convex polygon where the sign of `orient` with the plane xyz is this or 0.
std::vector<ExactPoint> clipped(const std::vector<ExactPoint>& polygon, const ExactPoint& x,
                                const ExactPoint& y, const ExactPoint& z, int sign)
{
    std::vector<ExactPoint> rest;
    for (std::size_t k = 0; k < polygon.size(); ++k) {
        const ExactPoint &p = polygon[k], &q = polygon[(k + 1) % polygon.size()];
        const int atP = sign * orientExact(x, y, z, p), atQ = sign * orientExact(x, y, z, q);
        if (atP >= 0) rest.push_back(p);
        if (atP * atQ < 0) rest.push_back(meet(p, q, x, y, z));
    }
    return rest;
}

/// Whether two triangles meet anywhere else than at common corners and edges. This computes the
/// polygon that they have in common.
bool isCrossingReference(const std::vector<Point3>& points, const Corners& s, const Corners& t)
{
    const Point3 a = points[t[0]], b = points[t[1]], c = points[t[2]];
    std::vector<ExactPoint> both{points[s[0]], points[s[1]], points[s[2]]};
    both = clipped(clipped(both, a, b, c, 1), a, b, c, -1); // in the plane of t
    Point3 away{1, 0, 0};
    if (orient(a, b, c, a + away) == 0) away = {0, 1, 0};
    if (orient(a, b, c, a + away) == 0) away = {0, 0, 1};
    for (const auto& [p, q, r] : {std::array{a, b, c}, {b, c, a}, {c, a, b}})
        both = clipped(both, p, q, p + away, orientExact(p, q, p + away, r));

    std::vector<Point3> common;
    for (const int v : s)
        if (std::find(t.begin(), t.end(), v) != t.end()) common.push_back(points[v]);
    for (const ExactPoint& p : both) {
        bool isFine = false;
        for (const Point3& q : common) isFine |= p == ExactPoint(q);
        if (common.size() == 2 && !isFine) { // on the common edge?
            const Point3 q = common[0], r = common[1];
            isFine = true;
            for (const Point3 off : {Point3{1, 0, 0}, {0, 1, 0}, {0, 0, 1}})
                isFine &= orientExact(q, r, q + off, p) == 0;
        }
        if (!isFine) return true;
    }
    return false;
}

TEST(Crossings, MatchTheExactIntersectionOfAnyTwoTriangles)
{
    int found = 0, cases = 0;
    runCases(20000, [&](Random& random) {
        // Few places, so that most corners, edges and planes have to do with each other.
        const int side = 2 + random.below(4), flat = random.below(3);
        std::vector<Point3> points;
        for (int k = 0; k < 6; ++k)
            points.push_back({double(random.below(side)), double(random.below(side)),
                              flat == 0 ? 0 : double(random.below(side))});
        // Points in the same place have the same number.
        const auto number = [&](int k) {
            int first = 0;
            while (norm(points[first] - points[k]) > 0) ++first;
            return first;
        };
        const Corners s{number(0), number(1), number(2)}, t{number(3), number(4), number(5)};
        if (sorted(s) == sorted(t) || isFlat(points[s[0]], points[s[1]], points[s[2]]) ||
            isFlat(points[t[0]], points[t[1]], points[t[2]]))
            return;
        const bool expected = isCrossingReference(points, s, t);
        EXPECT_EQ(isCrossingReference(points, t, s), expected);
        EXPECT_EQ(crossings(points, {s, t}), expected);
        found += expected;
        ++cases;
    });
    if (!std::getenv("ADELAIDE_TEST_CASE")) {
        EXPECT_GT(found, 1000);
        EXPECT_GT(cases - found, 1000);
    }
}

TEST(Crossings, AreFoundAmongMany)
{
    runCases(60, [](Random& random) {
        // Many of the triangles have a corner in common. Then other pairs come into question.
        const int side = random.oneIn(2) ? 0 : 4 + random.below(5), hubs = 1 + random.below(3);
        const double height = random.oneIn(3) ? 0 : random.oneIn(2) ? 1 : 0.1;
        std::vector<Point3> points{{0, 0, 0}};
        std::set<std::array<double, 3>> seen{{0, 0, 0}};
        while (points.size() < 60) {
            const auto x = [&] {
                return side ? double(random.below(2 * side + 1) - side) : random.number(-1, 1);
            };
            const Point3 p{x(), x(), height * x()};
            if (seen.insert({p.x, p.y, p.z}).second) points.push_back(p);
        }
        std::vector<Corners> triangles;
        std::set<Corners> known;
        for (int k = 0; k < 120; ++k) {
            const Corners t{random.oneIn(5) ? random.below(60) : random.below(hubs),
                            random.below(60), random.below(60)};
            if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) continue;
            if (isFlat(points[t[0]], points[t[1]], points[t[2]])) continue;
            if (known.insert(sorted(t)).second) triangles.push_back(t);
        }
        std::set<std::array<int, 2>> expected;
        for (int g = 0; g < int(triangles.size()); ++g)
            for (int k = g + 1; k < int(triangles.size()); ++k)
                if (crossings(points, {triangles[g], triangles[k]})) expected.insert({g, k});
        const auto found = findCrossings(points, triangles, 1000000);
        EXPECT_EQ(found.size(), expected.size());
        EXPECT_EQ((std::set<std::array<int, 2>>(found.begin(), found.end())), expected);
        if (expected.size() > 5) {
            EXPECT_EQ(findCrossings(points, triangles, 5).size(), 5u);
        }
    });
}

TEST(Crossings, SurfacesHaveNone)
{
    EXPECT_EQ(crossings(block()), 0u);
    EXPECT_EQ(crossings(sphere(4)), 0u);
    EXPECT_EQ(crossings(torus(40, 20)), 0u);
    EXPECT_EQ(crossings(prism(40, 0.05)), 0u);
    Mesh2D two = sphere(2);
    add(two, sphere(2, 0.99)); // the polyhedra are about 0.02 apart from their spheres
    EXPECT_EQ(crossings(two), 0u);
    add(two, sphere(2, 1, {1.5, 0, 0}));
    EXPECT_GT(crossings(two), 20u);
}

// Thousands of triangles at a point once took quadratic time.
TEST(Crossings, AreFastWhereManyTrianglesMeet)
{
    const int n = 20000;
    std::vector<Point3> points = circle(0, 0, 1, n);
    points.push_back({0, 0, 0});
    points.push_back({0, 0, 1});
    std::vector<Corners> triangles;
    for (int k = 0; k < n; ++k)
        for (const int hub : {n, n + 1}) triangles.push_back({k, (k + 1) % n, hub});
    EXPECT_LT(secondsOf([&] { EXPECT_EQ(crossings(points, triangles), 0u); }), PATIENCE);
}

TEST(Crossings, FlatTrianglesAreSeenExactly)
{
    EXPECT_TRUE(isFlat({0, 0, 0}, {1, 1, 1}, {3, 3, 3}));
    EXPECT_TRUE(isFlat({1, 2, 3}, {1, 2, 3}, {4, 5, 6}));
    EXPECT_FALSE(isFlat({0, 0, 0}, {1, 1, 1}, {3, 3, std::nextafter(3, 4)}));
    EXPECT_FALSE(isFlat({0, 0, 0}, {1e-30, 0, 0}, {0, 1e-30, 0}));
    EXPECT_FALSE(isFlat({1e15, 0, 0}, {1e15 + 1, 0, 0}, {1e15, 1e-15, 0}));
}

TEST(Crossings, PointsOnTriangles)
{
    const Mesh2D cube = block();
    std::vector<Corners> triangles;
    for (const Facet& f : cube.facets) triangles.push_back({f.a, f.b, f.c});
    const auto find = [&](Point3 p) {
        std::vector<Point3> points = cube.points;
        points.push_back(p);
        const auto [v, g] = findPointOnTriangle(points, triangles);
        if (v == NONE) return std::string("nothing");
        EXPECT_EQ(v, 8);
        return "side " + std::to_string(cube.facets.at(g).face);
    };
    EXPECT_EQ(find({0.5, 0.5, 0.5}), "nothing");
    EXPECT_EQ(find({5, 5, 5}), "nothing");
    EXPECT_EQ(find({0.3, 0.4, 0}), "side 0");
    EXPECT_EQ(find({0.3, 0.4, 0x1p-60}), "nothing");
    EXPECT_EQ(find({0.3, 0.4, 1}), "side 1");
    EXPECT_EQ(find({0.5, 0.5, 1}), "side 1"); // on the diagonal of that side
    EXPECT_NE(find({0, 0, 0.5}), "nothing");  // on an edge
}

} // namespace
