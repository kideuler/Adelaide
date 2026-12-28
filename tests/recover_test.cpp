// The surface becomes a part of the mesh.
#include "recover.hpp"

#include "crossings.hpp"
#include "random_support.hpp"
#include "solid_support.hpp"

#include <gtest/gtest.h>

using namespace adelaide;
using namespace adelaide::detail;

namespace {

/// Makes the facets faces of a Delaunay mesh of their points, and checks everything about it. The
/// library tries it with other random numbers if this fails. Here it must not.
RecoveryCount recover(const Mesh2D& surface, RecoveryLimits limits = {}, std::uint64_t seed = 0)
{
    std::vector<Tets::Face> facets;
    for (const Facet& f : surface.facets) facets.push_back({f.a, f.b, f.c});
    Tets mesh = delaunay(surface.points, seed);
    Recovery recovery(mesh, facets, limits);
    try {
        recovery.run();
    } catch (const Stuck& e) {
        ADD_FAILURE() << e.what();
        return recovery.count;
    }
    EXPECT_EQ(defects(mesh), "");
    EXPECT_FALSE(mesh.hasExact()) << "a point has no position";
    for (const Vertex& v : mesh.V)
        EXPECT_TRUE(v.tet == NONE || v.kind != Kind::Temp) << "a point is left on the surface";
    std::size_t locks = 0;
    for (const Tet& t : mesh.T)
        if (t.v[0] != NONE)
            for (const Link link : t.n) locks += !link.isEnd() && link.isLocked();
    EXPECT_EQ(locks, 2 * facets.size()) << "other faces are locked too";
    for (const Tets::Face& f : facets) {
        const int t = mesh.findEdge(f[0], f[1]) == NONE ? NONE : mesh.findFace(f[0], f[1], f[2]);
        if (t == NONE) {
            ADD_FAILURE() << "a facet is missing";
            continue;
        }
        for (int i = 0; i < 4; ++i)
            if (sorted(mesh.T[t].face(i)) == sorted(f)) {
                EXPECT_TRUE(mesh.T[t].n[i].isLocked());
            }
    }
    for (std::size_t v = 0; v < surface.points.size(); ++v)
        EXPECT_EQ(norm(mesh.at(int(v)) - surface.points[v]), 0) << "a point has moved";
    return recovery.count;
}

/// All that is not needed for most surfaces is turned off, apart from the last resort.
constexpr RecoveryLimits EXACT_ONLY{false, false, false};
/// The same, but the triangles in one plane may be covered all at once.
constexpr RecoveryLimits WITH_PLANES{false, false, true};

// Without points inside, no tetrahedra fit into those that lean inwards. Close to the limit of 60
// degrees for three sides the diagonals almost meet.
TEST(Recovery, TwistedPrisms)
{
    int added = 0;
    for (int n = 3; n <= 10; ++n)
        for (int k = -6; k <= 6; ++k)
            for (const double height : {0.1, 1.0, 10.0}) {
                SCOPED_TRACE(std::to_string(n) + " sides, " + std::to_string(k));
                const Mesh2D surface = prism(n, 0.999 * k / 6 * PI / n, height);
                added += recover(surface).helpers;
                if (HasFailure()) return;
            }
    EXPECT_GT(added, 20);
}

TEST(Recovery, LastResortAlone)
{
    for (const RecoveryLimits& limits : {EXACT_ONLY, WITH_PLANES}) {
        SCOPED_TRACE(limits.planes);
        int exactly = 0;
        for (int n = 3; n <= 8; ++n)
            for (int k = -6; k <= 6; k += 2)
                exactly += recover(prism(n, 0.999 * k / 6 * PI / n), limits).exactly;
        exactly += recover(sphere(1), limits).exactly;
        exactly += recover(torus(8, 5), limits).exactly;
        exactly += recover(stripBox(10), limits).exactly;
        runCases(25,
                 [&](Random& random) { exactly += recover(cells(random, 25, 3), limits).exactly; });
        if (!std::getenv("ADELAIDE_TEST_CASE")) {
            EXPECT_GT(exactly, 300);
        }
    }
}

// Some random numbers lead into a tangle that would take minutes. Then it is better to start again.
TEST(Recovery, LimitOfExactPoints)
{
    const Mesh2D surface = stripBox(10);
    std::vector<Tets::Face> facets;
    for (const Facet& f : surface.facets) facets.push_back({f.a, f.b, f.c});
    const auto run = [&](double points) {
        RecoveryLimits limits = EXACT_ONLY;
        limits.points = points;
        Tets mesh = delaunay(surface.points, 0);
        Recovery(mesh, facets, limits).run();
    };
    EXPECT_THROW(run(0.1), Stuck);
    EXPECT_NO_THROW(run(1000));
}

// If a point beside the surface finds no place with doubles, there are other ways.
TEST(Recovery, PointsThatFindNoPlace)
{
    RecoveryLimits limits = EXACT_ONLY;
    limits.placeFails = 50;
    for (int n = 3; n <= 5; ++n)
        for (int k = -6; k <= 6; k += 3) recover(prism(n, 0.999 * k / 6 * PI / n), limits);
    runCases(10, [&](Random& random) { recover(cells(random, 25, 3), limits); });
}

TEST(Recovery, SolidsThatShareWalls)
{
    runCases(150, [](Random& random) { recover(cells(random, 40, 3)); });
}

Mesh2D flattened(const Mesh2D& surface, double height)
{
    return mapped(surface, [&](Point3 p) { return Point3{p.x, p.y, height * p.z}; });
}

TEST(Recovery, FlatSolids)
{
    runCases(200, [](Random& random) {
        const double height = random.size(1e-14, 1e-1);
        recover(flattened(cells(random, 40, 3), height));
    });
}

// The walls of these meet at angles of 1e-6 and much less. The direction between two of them was
// nothing but rounding errors once, so that no point beside their edge was ever between them. And
// the points went closer to the surface each time, down to 1e-319.
TEST(Recovery, FlatSolidsWithoutHelp)
{
    runCases(60, [](Random& random) {
        const double height = random.size(1e-12, 1e-6);
        recover(flattened(cells(random, 6, 3), height), EXACT_ONLY);
    });
}

// Many points of a grid are in one plane, up to rounding errors. A helper was caught between two
// triangles there, with nothing but steps that led out of the solid.
TEST(Recovery, FlatGrid)
{
    Random random(3877);
    random.number(0, 1);
    const Mesh2D surface = cells(random, 25, 3);
    for (const double height : {1.0, 1e-3, 1e-5, 1e-6, 1e-8, 1e-11}) {
        SCOPED_TRACE(height);
        recover(flattened(surface, height));
    }
}

// The last resort once failed at edges with only one facet.
TEST(Recovery, WallsWithFreeEdges)
{
    for (const RecoveryLimits limits : {RecoveryLimits{}, EXACT_ONLY})
        runCases(limits.swaps ? 200 : 60, [&](Random& random) {
            const double keep = random.number(0.1, 0.9);
            const auto some = [&](const Facet&) { return random.number(0, 1) < keep; };
            const int n = 3 + random.below(8);
            const Mesh2D surface = random.oneIn(2) ? cells(random, 25, 3)
                                                   : prism(n, random.number(-0.999, 0.999) * PI / n,
                                                           random.size(0.1, 10));
            const Mesh2D walls = thinned(surface, some);
            if (!walls.facets.empty()) recover(walls, limits);
        });
}

/// A cylinder whose ends are fans around a point of the rim, or around the middle.
Mesh2D fans(int n, bool isAroundMiddle)
{
    if (!isAroundMiddle) return prism(n, 0);
    Mesh2D surface = prism(n, 0);
    surface.points.push_back({0, 0, 0});
    surface.points.push_back({0, 0, 1});
    surface.facets.erase(surface.facets.begin(), surface.facets.begin() + 2 * (n - 2));
    for (int i = 0; i < n; ++i) {
        const int j = (i + 1) % n;
        surface.facets.push_back({2 * n, j, i, 0});
        surface.facets.push_back({2 * n + 1, n + i, n + j, 1});
    }
    return surface;
}

// The tips of 18 notches almost cross each other in 81 places. With exact points all over their
// edges, every helper once was next to several others, and it took minutes or ended nowhere.
TEST(Recovery, NotchesThatAlmostMeet)
{
    const double time = secondsOf([] {
        recover(notchedBlock(9, 1e-4));
        for (const double gap : {1e-2, 1e-5, 1e-9, 1e-13})
            for (const std::uint64_t seed : {0, 1, 2, 3}) {
                SCOPED_TRACE(std::to_string(gap) + ", seed " + std::to_string(seed));
                recover(notchedBlock(4, gap, 0.03), {}, seed);
            }
    });
    EXPECT_LT(time, PATIENCE);
}

// Most of the triangles at the sides of these plates were not in the Delaunay mesh. The points that
// replaced them got so close to each other that no number could hold the distance any more.
TEST(Recovery, CoarseAboveAndFineBelow)
{
    for (const double thickness : {1e-2, 1e-3, 1e-4, 1e-8}) {
        SCOPED_TRACE(thickness);
        for (const int m : {1, 4}) {
            const RecoveryCount count = recover(plate(40, m, thickness));
            EXPECT_EQ(count.exactly + count.facetsExactly, 0);
        }
    }
}

// Here the sides are not on the convex hull, and nothing is in the Delaunay mesh by chance.
TEST(Recovery, BentPlates)
{
    const std::vector<std::pair<std::string, std::function<Point3(Point3)>>> bends{
        {"cylinder",
         [](Point3 p) {
             return Point3{(1 - p.z) * std::sin(p.x), p.y, 1 - (1 - p.z) * std::cos(p.x)};
         }},
        {"saddle", [](Point3 p) { return p + Point3{0, 0, 0.3 * (p.x * p.x - p.y * p.y)}; }},
        {"twisted", [](Point3 p) { return p + Point3{0, 0, 0.5 * p.x * p.y}; }},
        {"cap", [](Point3 p) {
             const Point3 way{p.x - 0.5, p.y - 0.5, 1};
             return (1 + p.z) / norm(way) * way;
         }}};
    const double time = secondsOf([&] {
        for (const auto& [name, bend] : bends)
            for (const double thickness : {1e-2, 1e-3, 1e-5}) {
                SCOPED_TRACE(name + ", " + std::to_string(thickness));
                recover(mapped(plate(30, 30, thickness), bend));
                if (thickness > 1e-3) recover(mapped(plate(40, 10, thickness), bend));
            }
    });
    EXPECT_LT(time, PATIENCE);
}

TEST(Recovery, Sheets)
{
    runCases(300, [](Random& random) { recover(anySheet(random, 12)); });
}

// Two swaps in one plane once undid each other until the budget was used up, and after each swap
// everything in the way was looked up again. In a fan around a point of the rim nearly all edges
// cross the way of others. With swaps alone, each one that failed made the next ones harder.
TEST(Recovery, FansInOnePlane)
{
    const double time = secondsOf([&] {
        for (const bool isAroundMiddle : {true, false})
            for (const int n : {100, 400, 1500, 4000}) {
                SCOPED_TRACE(n);
                const RecoveryCount count = recover(fans(n, isAroundMiddle), {}, n);
                EXPECT_EQ(count.exactly + count.facetsExactly, 0);
                EXPECT_LT(count.helpers, 20);
            }
    });
    EXPECT_LT(time, PATIENCE);
}

// If the points of such a plane are off by rounding, all the space between them was full of flat
// tetrahedra, which hid nearly every edge. It took minutes, with exact points everywhere.
TEST(Recovery, FansInRoughPlanes)
{
    int exactly = 0, helpers = 0, count = 0;
    const double time = secondsOf([&] {
        for (const int n : {50, 100, 300, 1000})
            for (const double step : {1e-16, 0.0, 1e-7, 1e-6})
                for (const bool isAroundMiddle : {true, false}) {
                    SCOPED_TRACE(std::to_string(n) + " points, " + std::to_string(step));
                    Random random(++count);
                    const Mesh2D surface = turned(fans(n, isAroundMiddle), random, step);
                    const RecoveryCount c = recover(surface, {}, count);
                    exactly += c.exactly + c.facetsExactly;
                    helpers += c.helpers;
                }
    });
    EXPECT_LT(time, PATIENCE);
    EXPECT_LT(exactly, count);
    EXPECT_LT(helpers, 5 * count);
}

// Long edges without points cross hundreds of others here. Covering the fans around their ends one
// triangle at a time made ever more points, closer and closer to the surface.
TEST(Recovery, Forks)
{
    const double time = secondsOf([&] {
        for (const double gap : {0.125, 0.015625}) {
            const RecoveryCount count = recover(fork(128, 0.0625, gap, 0.125, 0.0078125));
            EXPECT_LT(count.helpers, 60);
        }
        // The angle between the two bars is so small that they were taken for one plane.
        int exactly = 0, helpers = 0, count = 0;
        for (const double slope : {0.01, 0.001, 0.0})
            for (const double step : {-1.0, 1e-16, 0.0, 1e-7}) {
                Random random(++count);
                const Mesh2D level = fork(100, 0.05, 0.1, 0.1, slope);
                const RecoveryCount c =
                    recover(step < 0 ? level : turned(level, random, step), {}, count);
                exactly += c.exactly + c.facetsExactly;
                helpers += c.helpers;
            }
        EXPECT_LT(exactly, 15 * count);
        EXPECT_LT(helpers, 30 * count);
    });
    EXPECT_LT(time, PATIENCE);
}

// Pins stand between the teeth of a comb, so that lots of other edges go through the plane of its
// needles. Each of these needed exact points in hundreds of places, one needle after the other. It
// took minutes for a few plugs with such combs.
TEST(Recovery, CombsWithPins)
{
    int exactly = 0, helpers = 0, count = 0;
    const double time = secondsOf([&] {
        for (const int n : {12, 24, 36})
            for (const double width : {0.02, 0.0085, 0.004})
                for (const double height : {0.3, 0.03})
                    for (const double step : {1e-16, 0.0, 1e-6}) {
                        SCOPED_TRACE(std::to_string(n) + " teeth, " + std::to_string(width) + ", " +
                                     std::to_string(height) + ", " + std::to_string(step));
                        Mesh2D surface = comb(n, width, height);
                        for (int k = 1; k < n; ++k) {
                            const double x = double(k) / n, w = 0.1 / n;
                            add(surface, block({x - w, 1.2 * width, -2 * width},
                                               {x + w, 1.8 * width, height + 2 * width}));
                        }
                        Random random(++count);
                        const RecoveryCount c = recover(turned(surface, random, step), {}, count);
                        exactly += c.exactly + c.facetsExactly;
                        helpers += c.helpers;
                    }
    });
    EXPECT_LT(time, PATIENCE);
    EXPECT_LT(exactly, 10 * count);
    EXPECT_LT(helpers, 60 * count);
}

// Here lots of points are on straight edges, too. In a flat box, two of these on opposite sides
// have flat tetrahedra between them, right through the inside. The rounding is up to a quarter of
// the height of the flattest triangles.
TEST(Recovery, StripsInRoughPlanes)
{
    int exactly = 0, helpers = 0, count = 0;
    const double time = secondsOf([&] {
        for (const Point3 size : {Point3{1, 1, 1}, Point3{2, 1, 0.3}})
            for (const int n : {20, 40, 80, 120})
                for (const double step : {1e-16, 0.0, 0.1 / (n * n), 0.25 / (n * n)})
                    for (int k = 0; k < 4; ++k) {
                        SCOPED_TRACE(std::to_string(n) + " points, " + std::to_string(step));
                        Random random(++count);
                        const Mesh2D box = mapped(stripBox(n), [&](Point3 p) {
                            return Point3{size.x * p.x, size.y * p.y, size.z * p.z};
                        });
                        ASSERT_NEAR(volumeOf(box), size.x * size.y * size.z, 1e-12);
                        const RecoveryCount c = recover(turned(box, random, step), {}, count);
                        exactly += c.exactly + c.facetsExactly;
                        helpers += c.helpers;
                    }
    });
    EXPECT_LT(time, PATIENCE);
    EXPECT_LT(exactly, count);
    EXPECT_LT(helpers, 5 * count);
}

TEST(Recovery, GoodSurfacesNeedLittle)
{
    for (const Mesh2D& surface : {sphere(3), torus(60, 24), prism(6, 0), block()}) {
        const RecoveryCount count = recover(surface);
        EXPECT_LT(count.bySwaps + count.byHelpers, 0.05 * count.edges + 5);
        EXPECT_EQ(count.exactly + count.facetsExactly, 0);
        // Some solids have no mesh without a point inside, however simple they look.
        EXPECT_LE(count.helpers, 5);
    }
}

} // namespace
