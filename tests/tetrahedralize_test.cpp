// The surface of a solid in, tetrahedra out.
#include "random_support.hpp"
#include "solid_support.hpp"

#include <limits>
#include <utility>

using namespace adelaide;

namespace {

constexpr double INF = std::numeric_limits<double>::infinity();

/// A block whose edges are at most h long.
Mesh2D fineBlock(double h, Point3 low = {0, 0, 0}, Point3 high = {1, 1, 1})
{
    return splitLongEdges(block(low, high), h);
}

// ---- Shapes ----

TEST(Tetrahedralize, Cube)
{
    const Mesh2D surface = fineBlock(0.1);
    const TetMesh mesh = tetrahedralize(surface, 0.1);
    checkSolid(surface, mesh, 1);
    const SolidQuality q = measure(mesh);
    EXPECT_GT(q.minAngle, 25);
    EXPECT_GT(q.shareOfGoodEdges, 0.95);
    // The mean edge is about as long as h.
    EXPECT_NEAR(q.meanEdge, 0.1, 0.01);
    EXPECT_NEAR(double(mesh.tets.size()), 9000, 1000);
}

TEST(Tetrahedralize, Sphere)
{
    const Mesh2D surface = sphere(4);
    const double h = 0.069; // the mean length of the edges of its surface
    const TetMesh mesh = tetrahedralize(surface, h);
    checkSolid(surface, mesh, volumeOf(surface));
    const SolidQuality q = measure(mesh);
    EXPECT_GT(q.minAngle, 28);
    EXPECT_GT(q.shareOfGoodEdges, 0.95);
}

TEST(Tetrahedralize, EmptyVolumeGetsNoPointsThatItDoesNotNeed)
{
    const Mesh2D surface = tetrahedron({0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1});
    const TetMesh mesh = tetrahedralize(surface, 1);
    checkSolid(surface, mesh, 1.0 / 6);
    EXPECT_EQ(mesh.tets.size(), 1u);
    EXPECT_EQ(mesh.points.size(), 4u);
}

TEST(Tetrahedralize, HAsLongAsYouLike)
{
    // The edges beside the surface follow its triangles, whatever h is.
    const Mesh2D surface = fineBlock(0.25);
    for (const double h : {0.25, 1.0, 1e30}) {
        const TetMesh mesh = tetrahedralize(surface, h);
        checkSolid(surface, mesh, 1);
        EXPECT_GT(measure(mesh).minAngle, 20);
    }
    const TetMesh infinite = tetrahedralize(surface, [](Point3) { return INF; });
    checkSolid(surface, infinite, 1);
}

TEST(Tetrahedralize, Torus)
{
    const Mesh2D surface = torus(48, 18);
    const TetMesh mesh = tetrahedralize(surface, 0.13);
    checkSolid(surface, mesh, volumeOf(surface));
    EXPECT_GT(measure(mesh).minAngle, 20);
}

TEST(Tetrahedralize, Cavities)
{
    Mesh2D surface = sphere(3, 1);
    add(surface, reversed(sphere(2, 0.4, {0.3, 0, 0})));
    add(surface, reversed(sphere(2, 0.2, {-0.5, 0, 0})));
    const TetMesh mesh = tetrahedralize(surface, 0.15);
    checkSolid(surface, mesh, volumeOf(surface));
    EXPECT_GT(measure(mesh).minAngle, 15);
    for (const auto& t : mesh.tets) {
        Point3 middle;
        for (const int v : t) middle = middle + 0.25 * mesh.points[v];
        EXPECT_GT(length(middle, {0.3, 0, 0}), 0.35);
    }
}

TEST(Tetrahedralize, SeveralSolids)
{
    Mesh2D surface = sphere(2);
    add(surface, sphere(2, 1, {3, 0, 0}));
    Mesh2D shell = sphere(3, 2, {0, 5, 0}); // with another solid in its cavity
    add(shell, reversed(sphere(3, 1.5, {0, 5, 0})));
    add(shell, sphere(2, 1, {0, 5, 0}));
    add(surface, shell);
    checkSolid(surface, tetrahedralize(surface, 0.4), volumeOf(surface));
}

TEST(Tetrahedralize, SolidsThatTouch)
{
    // In a point and along an edge. Points in the same place count as one.
    Mesh2D surface = block();
    add(surface, block({1, 1, 1}, {2, 2, 2}));
    add(surface, block({-1, 0, 1}, {0, 1, 2}));
    const TetMesh mesh = tetrahedralize(surface, 0.7);
    checkSolid(mesh, 3);
    EXPECT_EQ(std::count_if(mesh.source.begin(), mesh.source.end(), [](int k) { return k >= 0; }),
              24 - 3);
}

// These solids have no mesh without a point inside.
TEST(Tetrahedralize, TwistedPrisms)
{
    for (int n = 3; n <= 8; ++n)
        for (const double angle : {-0.99, -0.5, 0.5, 0.99}) {
            SCOPED_TRACE(std::to_string(n) + " sides, " + std::to_string(angle));
            const Mesh2D surface = prism(n, angle * PI / n);
            checkSolid(surface, tetrahedralize(surface, 1), volumeOf(surface));
        }
}

// The same if the ends are so close to each other that there is only one number between them for z,
// or none.
TEST(Tetrahedralize, NoRoom)
{
    const auto after = [](double x) { return std::nextafter(x, 1e300); };
    const auto between = [](double low, double high) {
        return mapped(prism(3, 0.5 * PI / 3),
                      [&](Point3 p) { return Point3{p.x, p.y, p.z == 0 ? low : high}; });
    };
    for (const double low : {1.0, 1e-3, -1000.0}) {
        SCOPED_TRACE(low);
        const Mesh2D surface = between(low, after(after(low)));
        const TetMesh mesh = tetrahedralize(surface, 10);
        checkSolid(surface, mesh, volumeOf(surface));
        ASSERT_EQ(mesh.points.size(), 7u);
        EXPECT_EQ(mesh.points[6].z, after(low));
    }
    expectError(ErrorCode::NoRoom, "too close to each other",
                [&] { tetrahedralize(between(1, after(1)), 10); });
}

// The front once tried places between the two sides again and again, and looked through thousands
// of tetrahedra each time.
TEST(Tetrahedralize, ThinPlates)
{
    for (const auto& [n, m, thickness] :
         {std::tuple(60, 1, 1e-3), std::tuple(40, 40, 1e-3), std::tuple(40, 5, 1e-7)}) {
        SCOPED_TRACE(thickness);
        const Mesh2D surface = plate(n, m, thickness);
        TetMesh mesh;
        EXPECT_LT(secondsOf([&] { mesh = tetrahedralize(surface, 0.3); }), PATIENCE);
        checkSolid(surface, mesh, thickness);
    }
}

TEST(Tetrahedralize, NotchesThatAlmostMeet)
{
    for (const auto& [n, gap, twist] :
         {std::tuple(9, 1e-4, 0.0), std::tuple(4, 1e-9, 0.02), std::tuple(3, 1e-3, 0.1)}) {
        SCOPED_TRACE(gap);
        const Mesh2D surface = notchedBlock(n, gap, twist);
        TetMesh mesh;
        EXPECT_LT(secondsOf([&] { mesh = tetrahedralize(surface, 0.5); }), PATIENCE);
        checkSolid(surface, mesh, volumeOf(surface));
    }
}

TEST(Tetrahedralize, SidesInAnyDirection)
{
    // The points of a side that is turned are in one plane only up to rounding errors. Tetrahedra
    // that are as flat as these errors once stayed there.
    Random random(1);
    const auto any = [&] {
        const double x = random.number(-1, 1), y = random.number(-1, 1);
        return Point3{x, y, random.number(-1, 1)};
    };
    for (int n = 3; n <= 12; ++n) {
        const Point3 a = any(), b = any(), x = 1 / detail::norm(a) * a,
                     z = 1 / detail::norm(detail::cross(a, b)) * detail::cross(a, b),
                     y = detail::cross(z, x);
        const Mesh2D surface = mapped(splitLongEdges(prism(n, 0), 0.2 + 0.05 * n),
                                      [&](Point3 p) { return p.x * x + p.y * y + p.z * z; });
        const TetMesh mesh = tetrahedralize(surface, 0.2 + 0.05 * n);
        checkSolid(surface, mesh, volumeOf(surface));
        EXPECT_GT(measure(mesh).minAngle, 8) << n << " sides";
    }
}

TEST(Tetrahedralize, PointsInside)
{
    Mesh2D surface = fineBlock(0.3);
    const std::size_t old = surface.points.size();
    for (const Point3 p : {Point3{0.5, 0.5, 0.5}, {0.51, 0.5, 0.5}, {0.2, 0.7, 0.1}})
        surface.points.push_back(p);
    surface.points.push_back({5, 5, 5});       // outside
    surface.points.push_back({0.2, 0.7, 0.1}); // a copy
    const TetMesh mesh = tetrahedralize(surface, 0.3);
    checkSolid(surface, mesh, 1);
    std::set<int> found(mesh.source.begin(), mesh.source.end());
    EXPECT_EQ(found.count(int(old)) + found.count(int(old) + 1), 2u);
    EXPECT_EQ(found.count(int(old) + 2) + found.count(int(old) + 4), 1u); // in the same place
    EXPECT_EQ(found.count(int(old) + 3), 0u);
}

// It was once a matter of luck which one stays. Corners of the surface could vanish.
TEST(Tetrahedralize, TheFirstOfPointsInTheSamePlaceStays)
{
    Mesh2D surface = fineBlock(0.3);
    const std::size_t old = surface.points.size();
    for (std::size_t k = 0; k < old; ++k) {
        const Point3 p = surface.points[k];
        surface.points.push_back({p.x + 1e-14, p.y, p.z});
    }
    const TetMesh mesh = tetrahedralize(surface, 0.3);
    checkSolid(surface, mesh, 1);
    for (std::size_t v = 0; v < old; ++v) EXPECT_EQ(mesh.source[v], int(v));
}

// On the way into the narrow gap beside such a point there were once new points one after the
// other, down to a millionth of h from each other.
TEST(Tetrahedralize, NewPointsKeepTheirDistance)
{
    const double h = 0.3;
    Random random(1);
    for (const double away : {1e-2, 1e-3, 1e-4, 1e-6})
        for (int k = 0; k < 12; ++k) {
            Mesh2D surface = fineBlock(h);
            const Point3 corner = random.oneOf(surface.points);
            const auto beside = [&](double x) { return x + away * (random.number(0, 1) - x); };
            surface.points.push_back({beside(corner.x), beside(corner.y), beside(corner.z)});
            const TetMesh mesh = tetrahedralize(surface, h);
            checkSolid(surface, mesh, 1);
            for (const auto& t : mesh.tets)
                for (const auto& [i, j] : detail::EDGE)
                    if (mesh.source[t[i]] == -1 || mesh.source[t[j]] == -1) {
                        EXPECT_GT(length(mesh.points[t[i]], mesh.points[t[j]]), 0.015 * h);
                    }
        }
}

/// The edge from corner i of facet f to the next one gets a point, at a share of its length.
Mesh2D splitEdge(Mesh2D surface, int f, int i, double share)
{
    const Facet of = surface.facets[f];
    const std::array corners{of.a, of.b, of.c};
    const int a = corners[i], b = corners[(i + 1) % 3], v = int(surface.points.size());
    surface.points.push_back(surface.points[a] + share * (surface.points[b] - surface.points[a]));
    const std::vector<Facet> old = std::exchange(surface.facets, {});
    for (const Facet& q : old) {
        const auto has = [&](int k) { return q.a == k || q.b == k || q.c == k; };
        const auto addWithout = [&](int k) {
            surface.facets.push_back(q);
            Facet& r = surface.facets.back();
            (r.a == k ? r.a : r.b == k ? r.b : r.c) = v;
        };
        if (has(a) && has(b))
            addWithout(a), addWithout(b);
        else
            surface.facets.push_back(q);
    }
    return surface;
}

// At some of these needles there were once angles 20 times smaller than at the others. A new point
// was only looked for around the middle of a bad tetrahedron, not close to the short edge.
TEST(Tetrahedralize, NeedlesOnTheSurface)
{
    for (const double h : {0.5, 0.3})
        for (const double share : {1e-2, 3e-3, 1e-3, 3e-4}) {
            const Mesh2D smooth = fineBlock(h);
            Random random(1);
            for (int k = 0; k < 20; ++k) {
                const int f = random.below(int(smooth.facets.size()));
                const Mesh2D surface = splitEdge(smooth, f, random.below(3), share);
                const TetMesh mesh = tetrahedralize(surface, h);
                checkSolid(surface, mesh, 1);
                EXPECT_GT(measure(mesh).minAngle, std::min(2.0, 350 * share));
            }
        }
}

// Swaps and new points once had to gain more in absolute terms than anything there can. So there
// were tetrahedra as flat as numbers allow.
TEST(Tetrahedralize, TinyRoundCornerOfALongBar)
{
    for (const auto& [m, r, least] :
         {std::tuple(4, 3e-4, 0.03), std::tuple(6, 1e-3, 0.05), std::tuple(12, 3e-3, 0.05)})
        for (const long seed : {0, 1, 2}) {
            SCOPED_TRACE(std::to_string(m) + " edges, " + std::to_string(seed));
            Random random(seed);
            const Mesh2D surface = turned(bar(roundedL(m, r), {0, 10}), random, 1e-9);
            const TetMesh mesh = tetrahedralize(surface, 0.2);
            checkSolid(surface, mesh, volumeOf(surface));
            EXPECT_GT(measure(mesh).minAngle, least);
        }
}

// Where the short section in the middle has its rounded edges, long needles end at points that are
// very close to each other. New points there once kept a distance that fits the needles, so there
// were none. What is the least here are the angles of the triangles at the ends.
TEST(Tetrahedralize, LongNeedlesEndInNarrowPlaces)
{
    for (const auto& [m, r, length] :
         {std::tuple(2, 3e-3, 20.0), std::tuple(3, 6e-3, 5.0), std::tuple(6, 1e-3, 20.0)})
        for (const long seed : {0, 1, 2}) {
            SCOPED_TRACE(std::to_string(m) + " edges, " + std::to_string(seed));
            Random random(seed);
            const Mesh2D surface =
                turned(bar(roundedSquare(m, r), {0, length, length + 0.1, 2 * length + 0.1}),
                       random, 1e-9);
            const TetMesh mesh = tetrahedralize(surface, 0.3);
            checkSolid(surface, mesh, volumeOf(surface));
            const double least = std::atan(r * (1 - std::cos(PI / 2 / m))) * 180 / PI;
            EXPECT_GT(measure(mesh).minAngle, 0.9 * least);
        }
}

// Along the long edges of these rings two triangles of the surface meet at nearly 180 degrees, and
// a tetrahedron that is alone behind such an edge is as flat as that. A new point only helps if its
// neighbours make way, too, but that was once tried only for angles of nearly 0. And if nothing
// helped the worst one, the last rounds did nothing at all. The smallest angles were half as large.
TEST(Tetrahedralize, NarrowTrianglesThatMeetAlmostFlat)
{
    for (const auto& [n, m, least] :
         {std::tuple(96, 8, 12.5), std::tuple(192, 8, 7.5), std::tuple(12, 48, 7.5)}) {
        SCOPED_TRACE(std::to_string(n) + " x " + std::to_string(m));
        const Mesh2D surface = torus(n, m);
        const TetMesh mesh = tetrahedralize(surface, 0.2);
        checkSolid(surface, mesh, volumeOf(surface));
        EXPECT_GT(measure(mesh).minAngle, least);
    }
}

// Swaps once only looked at the worst of the tetrahedra that they change. Quite often they made
// that one better, but all together worse.
TEST(Tetrahedralize, GoodOnAverage)
{
    const Mesh2D surface = fineBlock(0.08);
    const TetMesh mesh = tetrahedralize(surface, 0.08);
    checkSolid(surface, mesh, 1);
    EXPECT_GT(measure(mesh).meanAngle, 52.4);
    EXPECT_GT(measure(mesh).minAngle, 30);
}

// Nothing helps the hundreds of needles on this box. What was once tried for them made a lot more
// flat tetrahedra beside them. And points with more than 100 triangles around them stayed where
// they were, however close to a side.
TEST(Tetrahedralize, NeedlesDoNotSpoilTheRest)
{
    for (const auto& [n, share] : {std::pair(20, 0.3), std::pair(40, 0.455), std::pair(60, 0.59)}) {
        SCOPED_TRACE(n);
        const Mesh2D surface = stripBox(n);
        const TetMesh mesh = tetrahedralize(surface, 0.1);
        checkSolid(surface, mesh, 1);
        const SolidQuality quality = measure(mesh);
        EXPECT_LT(double(quality.below.at(20)), share * double(mesh.tets.size()));
        EXPECT_GT(quality.minAngle, 10.0 / n);
    }
}

// The sides of these pads are 288 needles with angles of 0.06 degrees. Hundreds of good tetrahedra
// beside them once became flat, so that some of them got from 0.05 to 0.1 degrees.
TEST(Tetrahedralize, StepsOfAlmostNoHeight)
{
    const std::size_t needles = 288;
    const Mesh2D surface = pads(3, 0.001);
    const TetMesh mesh = tetrahedralize(surface, 1);
    checkSolid(surface, mesh, volumeOf(surface));
    EXPECT_LT(measure(mesh).below.at(10), 2 * needles);
    std::size_t flat = 0;
    for (const auto& t : mesh.tets) {
        const auto angles = anglesOf(mesh, t);
        flat += *std::max_element(angles.begin(), angles.end()) > 170;
    }
    EXPECT_LT(flat, needles / 2);
}

// Nothing helps the tetrahedra at the sharp edge of a blade. The last rounds once tried only these,
// again and again, so what was bad in the solid beside it stayed as it was.
TEST(Tetrahedralize, HopelessPlacesDoNotKeepOthersFromGettingBetter)
{
    std::vector<double> levels;
    for (int k = 0; k <= 20; ++k) levels.push_back(0.5 * k);
    const Mesh2D blade = bar({{-3, 0, 0}, {-2, 0, 0}, {-2, 0.01, 0}}, levels);
    for (const auto& [solid, h] :
         {std::pair(torus(12, 48), 0.35), std::pair(prism(24, PI / 24), 0.5),
          std::pair(comb(8, 0.1, 0.1), 0.1), std::pair(plate(20, 20, 0.02), 0.1)}) {
        SCOPED_TRACE(solid.facets.size());
        const TetMesh alone = tetrahedralize(solid, h);
        Mesh2D surface = blade;
        add(surface, mapped(solid, [](Point3 p) { return Point3{p.x + 2, p.y, p.z}; }));
        TetMesh mesh = tetrahedralize(surface, h);
        checkSolid(surface, mesh, volumeOf(surface));
        const auto isBlade = [&](const auto& t) { return mesh.points[t[0]].x < 0; };
        mesh.tets.erase(std::remove_if(mesh.tets.begin(), mesh.tets.end(), isBlade),
                        mesh.tets.end());
        EXPECT_GT(measure(mesh).minAngle, 0.75 * measure(alone).minAngle);
    }
}

// The new points in these flat blocks had so little room that the shortest steps in the search for
// a better place were too long. So there were tetrahedra that were nearly as flat as numbers allow.
TEST(Tetrahedralize, LittleRoomForNewPoints)
{
    for (const double height : {1e-2, 1e-3, 1e-4, 1e-5}) {
        SCOPED_TRACE(height);
        double sum = 0;
        int count = 0;
        for (const int n : {3, 4, 6})
            for (const double twist : {0.02, 0.1}) {
                const Mesh2D surface = mapped(notchedBlock(n, 0.05, twist), [&](Point3 p) {
                    return Point3{p.x, p.y, height * p.z};
                });
                const TetMesh mesh = tetrahedralize(surface, 1);
                checkSolid(surface, mesh, volumeOf(surface));
                sum += std::log(measure(mesh).minAngle);
                ++count;
            }
        EXPECT_GT(std::exp(sum / count), 0.1 * height);
    }
}

TEST(Tetrahedralize, SameInputGivesTheSameMesh)
{
    const Mesh2D surface = splitLongEdges(prism(5, 0.3), 0.2);
    const TetMesh mesh = tetrahedralize(surface, 0.2);
    EXPECT_TRUE(isSame(mesh, tetrahedralize(surface, 0.2)));
}

// ---- Options ----

TEST(Tetrahedralize, ImprovementRounds)
{
    const Mesh2D surface = fineBlock(0.12);
    Options options;
    std::vector<double> angles;
    for (const int rounds : {0, 1, 4, 20}) {
        options.improvementRounds = rounds;
        const TetMesh mesh = tetrahedralize(surface, 0.12, options);
        checkSolid(surface, mesh, 1);
        angles.push_back(measure(mesh).minAngle);
    }
    EXPECT_LT(angles[0], angles[2]);
    EXPECT_GT(angles[1], 15);
    EXPECT_GT(angles[2], 25);
}

TEST(Tetrahedralize, AnyNumberOfImprovementRounds)
{
    const Mesh2D surface = fineBlock(0.4);
    Options options;
    options.improvementRounds = 0;
    const TetMesh rough = tetrahedralize(surface, 0.4, options);
    for (const int rounds : {std::numeric_limits<int>::min(), -1}) {
        options.improvementRounds = rounds;
        EXPECT_TRUE(isSame(rough, tetrahedralize(surface, 0.4, options)));
    }
    options.improvementRounds = std::numeric_limits<int>::max(); // must not take for ever
    TetMesh mesh;
    EXPECT_LT(secondsOf([&] { mesh = tetrahedralize(surface, 0.4, options); }), PATIENCE);
    checkSolid(surface, mesh, 1);
}

// ---- Several materials ----

/// Two halves of a block that is 2 long, with a wall between them.
Mesh2D twoHalves(const Facet& wallBetween, int left, int right)
{
    Mesh2D surface = with(block({0, 0, 0}, {1, 1, 1}), wall(1, left));
    Mesh2D other = with(block({1, 0, 0}, {2, 1, 1}), wall(1, right));
    // Both have a triangle in the same place. The one of the second half is left out.
    const auto isBetween = [](const Mesh2D& half, const Facet& f) {
        return half.points[f.a].x == 1 && half.points[f.b].x == 1 && half.points[f.c].x == 1;
    };
    other = thinned(other, [&](const Facet& f) { return !isBetween(other, f); });
    for (Facet& f : surface.facets)
        if (isBetween(surface, f)) {
            const Facet old = f;
            f = wallBetween;
            f.a = old.a;
            f.b = old.b;
            f.c = old.c;
        }
    add(surface, other);
    return surface;
}

TEST(SolidMaterials, WallBetweenTwo)
{
    const Mesh2D surface = splitLongEdges(twoHalves(wall(0, 3, 7), 3, 7), 0.2);
    const TetMesh mesh = tetrahedralize(surface, 0.2);
    checkSolid(mesh, 2);
    EXPECT_NEAR(volumes(mesh).at(3), 1, 1e-12);
    EXPECT_NEAR(volumes(mesh).at(7), 1, 1e-12);
    for (std::size_t t = 0; t < mesh.tets.size(); ++t)
        for (const int v : mesh.tets[t]) {
            if (mesh.matID[t] == 3) {
                EXPECT_LE(mesh.points[v].x, 1);
            } else {
                EXPECT_GE(mesh.points[v].x, 1);
            }
        }
}

TEST(SolidMaterials, OneFacetIsEnoughToNameThem)
{
    Mesh2D surface = fineBlock(0.5, {0, 0, 0}, {2, 1, 1});
    add(surface, with(sphere(2, 0.3, {0.7, 0.5, 0.5}), wall(0)));
    surface.facets.front().matBehind = 4;
    surface.facets.back().matBehind = 9;
    const TetMesh mesh = tetrahedralize(surface, 0.3);
    checkSolid(surface, mesh, 2);
    const double inner = volumeOf(sphere(2, 0.3));
    EXPECT_NEAR(volumes(mesh).at(9), inner, 1e-12);
    EXPECT_NEAR(volumes(mesh).at(4), 2 - inner, 1e-12);
}

TEST(SolidMaterials, WithoutNamesThereAreNone)
{
    Mesh2D surface = sphere(2);
    add(surface, with(sphere(1, 0.5), wall(0)));
    for (const int id : tetrahedralize(surface, 0.4).matID) EXPECT_EQ(id, 0);
}

// Each solid has its whole surface. The wall that two of them share is there twice, in opposite
// directions.
TEST(SolidMaterials, SolidsWithTheirWholeSurface)
{
    const auto mirrored = [](Point3 p) { return Point3{2 - p.x, p.y, p.z}; };
    Mesh2D surface = with(fineBlock(0.25), wall(1, 1));
    const std::size_t wallFacets = std::size_t(
        std::count_if(surface.facets.begin(), surface.facets.end(), [&](const Facet& f) {
            return std::min(
                       {surface.points[f.a].x, surface.points[f.b].x, surface.points[f.c].x}) == 1;
        }));
    // It makes no difference whether they are cut into small triangles one by one or together.
    add(surface, with(splitLongEdges(reversed(mapped(block(), mirrored)), 0.25), wall(1, 2)));
    Mesh2D together = with(block(), wall(1, 1));
    add(together, with(reversed(mapped(block(), mirrored)), wall(1, 2)));
    EXPECT_EQ(splitLongEdges(together, 0.25).facets.size(), surface.facets.size());
    checkSolid(tetrahedralize(splitLongEdges(together, 0.25), 0.25), 2);
    const TetMesh mesh = tetrahedralize(surface, 0.25);
    checkSolid(mesh, 2);
    EXPECT_NEAR(volumes(mesh).at(1), 1, 1e-12);
    EXPECT_NEAR(volumes(mesh).at(2), 1, 1e-12);
    const auto isWall = [](const Facet& f) { return f.side == 0; };
    const auto walls = std::count_if(mesh.facets.begin(), mesh.facets.end(), isWall);
    EXPECT_EQ(std::size_t(walls), wallFacets);
    EXPECT_EQ(mesh.facets.size() + std::size_t(walls), surface.facets.size());

    // If the triangles of the two walls are not the same, they cross.
    surface = block();
    add(surface, block({1, 0, 0}, {2, 1, 1}));
    expectError(ErrorCode::Crossing, "crosses or touches", [&] { tetrahedralize(surface, 1); });
}

TEST(SolidMaterials, NestedInclusions)
{
    // The radii are 1, 0.8, 0.6 and 0.4, with a cavity inside the last one.
    Mesh2D surface = with(sphere(3), wall(1, 1));
    add(surface, with(sphere(3, 0.8), wall(0, 2, 1)));
    add(surface, with(sphere(2, 0.6), wall(0, 1, 2))); // the first material again
    add(surface, with(reversed(sphere(2, 0.4)), wall(1, 1)));
    const TetMesh mesh = tetrahedralize(surface, 0.2);
    const double layer = volumeOf(sphere(3, 0.8)) - volumeOf(sphere(2, 0.6));
    checkSolid(surface, mesh, volumeOf(surface));
    EXPECT_NEAR(volumes(mesh).at(2), layer, 1e-12);
}

TEST(SolidMaterials, WallsThatEndInside)
{
    Mesh2D surface = with(fineBlock(0.25), wall(1, 5));
    Mesh2D sheet;
    sheet.points = {{0.3, 0.3, 0.4}, {0.7, 0.3, 0.5}, {0.7, 0.7, 0.6}, {0.3, 0.7, 0.5}};
    sheet.facets = {{0, 1, 2}, {0, 2, 3}};
    add(surface, with(splitLongEdges(sheet, 0.2), wall(0)));
    const std::size_t facets = surface.facets.size();
    const TetMesh mesh = tetrahedralize(surface, 0.2);
    checkSolid(surface, mesh, 1);
    EXPECT_EQ(mesh.facets.size(), facets);
    EXPECT_GT(measure(mesh).minAngle, 10);
    // They can also begin at the surface, and touch themselves.
    surface = with(block(), wall(1, 5));
    surface.points.push_back({0.5, 0.5, 0.5});
    surface.facets.push_back({0, 1, 8, 77, 0});
    surface.facets.push_back({4, 6, 8, 78, 0});
    checkSolid(surface, tetrahedralize(surface, 0.5), 1);
}

TEST(SolidMaterials, WallsOutside)
{
    // They have no part in the mesh, whether they are far away or touch the solid.
    for (const Interior rule : {Interior::Oriented, Interior::EvenOdd}) {
        Mesh2D surface = with(block(), wall(1, 5));
        surface.points.insert(surface.points.end(), {{3, 0, 0}, {4, 0, 0}, {3, 1, 0}, {2, 2, 1}});
        surface.facets.push_back({8, 9, 10, 77, 0});
        surface.facets.push_back({6, 8, 11, 78, 0});
        surface.facets.push_back({0, 6, 11, 79, 0}); // through the solid
        Options options;
        options.interior = rule;
        if (rule == Interior::EvenOdd)
            for (Facet& f : surface.facets) f.side = f.side != 0;
        expectError(ErrorCode::Crossing, "", [&] { tetrahedralize(surface, 1, options); });
        surface.facets.pop_back();
        const TetMesh mesh = tetrahedralize(surface, 1, options);
        EXPECT_EQ(mesh.facets.size(), 12u);
        for (const Facet& f : mesh.facets) EXPECT_LT(f.face, 77);
        surface.facets.resize(12);
        checkSolid(surface, mesh, 1);
    }
}

TEST(SolidMaterials, Contradictions)
{
    Mesh2D surface = sphere(1);
    surface.facets[3].matBehind = 1;
    surface.facets[8].matBehind = 2;
    try {
        tetrahedralize(surface, 1);
        ADD_FAILURE() << "nothing was thrown";
    } catch (const Error& e) {
        EXPECT_EQ(e.code(), ErrorCode::WrongMaterials);
        EXPECT_NE(std::string(e.what()).find("no facets separate material"), std::string::npos);
        EXPECT_EQ((std::set<int>(e.facets().begin(), e.facets().end())), (std::set<int>{3, 8}));
    }
    surface = sphere(1);
    surface.facets[5].matFront = 1;
    expectError(ErrorCode::WrongMaterials, "has material 1 on a side that is outside the solid",
                [&] { tetrahedralize(surface, 1); });
    // Two facets in the same place
    surface = with(sphere(1), wall(1, 1));
    Mesh2D copy = surface;
    for (Facet& f : copy.facets) f = {f.a, f.b, f.c, 0, 0, 2, 0};
    add(surface, copy);
    expectError(ErrorCode::WrongMaterials, "names material 2 instead of 1",
                [&] { tetrahedralize(surface, 1); });
}

// ---- Surfaces that are not closed, or wrong in another way ----

/// Runs this, which must fail with this code, a message that says this, and these facets.
template <class Run>
void expectErrorAt(ErrorCode code, const std::string& text, std::set<int> facets, const Run& run)
{
    expectError(code, text, run);
    try {
        run();
    } catch (const Error& e) {
        EXPECT_EQ((std::set<int>(e.facets().begin(), e.facets().end())), facets) << e.what();
    }
}

TEST(SolidErrors, OpenSurfaces)
{
    Mesh2D surface = block();
    surface.facets.pop_back();
    expectError(ErrorCode::OpenBoundary, "the surface is not closed",
                [&] { tetrahedralize(surface, 1); });
    surface = block();
    std::swap(surface.facets[4].b, surface.facets[4].c);
    expectError(ErrorCode::OpenBoundary, "the facets do not all face outwards",
                [&] { tetrahedralize(surface, 1); });
    // The message names what is missing in the numbers of the caller.
    surface = {{{9, 9, 9}, {0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}},
               {{1, 3, 2, 40}, {1, 2, 4, 41}, {2, 3, 4, 42}}};
    expectErrorAt(ErrorCode::OpenBoundary,
                  "at the edge from point 1 (0, 0, 0) to point 3 (0, 1, 0) of facet 0 (points 1, 3 "
                  "and 2, face 40)",
                  {0}, [&] { tetrahedralize(surface, 1); });
}

TEST(SolidErrors, Crossings)
{
    Mesh2D surface = sphere(2);
    add(surface, sphere(2, 1, {1.5, 0, 0}));
    try {
        tetrahedralize(surface, 0.5);
        ADD_FAILURE() << "nothing was thrown";
    } catch (const Error& e) {
        EXPECT_EQ(e.code(), ErrorCode::Crossing);
        EXPECT_NE(std::string(e.what()).find("more such pairs"), std::string::npos) << e.what();
        EXPECT_GT(e.facets().size(), 40u);
        EXPECT_EQ(e.facets().size() % 2, 0u);
        for (const int g : e.facets()) {
            const Facet& f = surface.facets.at(g);
            EXPECT_NEAR(surface.points[f.a].x, 0.75, 0.6); // where the spheres meet
        }
    }

    // A corner in the middle of a side of the other solid
    surface = block();
    add(surface, tetrahedron({1, 0.4, 0.3}, {2, 0, 0}, {2, 1, 0}, {2, 0, 1}));
    expectError(ErrorCode::Crossing, "crosses or touches", [&] { tetrahedralize(surface, 1); });
    surface = block();
    surface.points.push_back({1, 0.4, 0.3});
    expectErrorAt(ErrorCode::Crossing,
                  "point 8 (1, 0.4, 0.3) is on facet 6 (points 1, 2 and 6, face 3) but is not one "
                  "of its corners",
                  {6}, [&] { tetrahedralize(surface, 1); });
}

TEST(SolidErrors, SurfacesThatEncloseNothing)
{
    expectError(ErrorCode::InvalidInput, "the surface has no facets",
                [] { tetrahedralize(Mesh2D{}, 1); });
    expectError(ErrorCode::WrongLoops, "faces the wrong way",
                [] { tetrahedralize(reversed(block()), 1); });
    expectError(ErrorCode::WrongLoops, "do not enclose a solid",
                [] { tetrahedralize(with(block(), wall(0)), 1); });
    Mesh2D surface = sphere(1);
    add(surface, sphere(1, 0.5));
    expectError(ErrorCode::WrongLoops, "with side = 0 it would be an interface",
                [&] { tetrahedralize(surface, 1); });
    // The same solid twice
    surface = block();
    add(surface, block());
    expectError(ErrorCode::WrongLoops, "two solids overlap", [&] { tetrahedralize(surface, 1); });
    // Two triangles back to back, and flat ones
    surface = {{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, {{0, 1, 2}, {0, 2, 1}}};
    expectError(ErrorCode::WrongLoops, "do not enclose a solid",
                [&] { tetrahedralize(surface, 1); });
    surface = {{{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}, {{0, 1, 2}, {0, 2, 1}}};
    expectError(ErrorCode::WrongLoops, "do not enclose a solid",
                [&] { tetrahedralize(surface, 1); });
}

TEST(SolidErrors, SolidsOfAlmostNoSize)
{
    // Products of three such lengths are 0. Then nothing tells how many tetrahedra there will be,
    // and once there were millions.
    const auto sized = [](double size) {
        return mapped(sphere(1), [=](Point3 p) { return size * p; });
    };
    for (const double size : {1e-31, 1e-42, 1e-200})
        for (const SizeField& h : {SizeField(1), SizeField([](Point3) { return 1.0; })})
            expectError(ErrorCode::WrongLoops, "encloses no volume: it is a point",
                        [&] { tetrahedralize(sized(size), h); });
    for (const double size : {1e-29, 1e29}) {
        const TetMesh mesh = tetrahedralize(sized(size), 0.4 * size);
        EXPECT_LT(mesh.tets.size(), 500u);
        EXPECT_NEAR(volumeOf(mesh) / volumeOf(sized(size)), 1, 1e-12);
    }
}

TEST(SolidErrors, WrongNumbers)
{
    const auto fails = [](const std::string& text, const std::function<void(Mesh2D&)>& change) {
        Mesh2D surface = block();
        change(surface);
        expectError(ErrorCode::InvalidInput, text, [&] { tetrahedralize(surface, 1); });
        expectError(ErrorCode::InvalidInput, text, [&] { splitLongEdges(surface, 1); });
    };
    fails("facet 2 (points 4, 5 and 8, face 1) refers to a point that does not exist",
          [](Mesh2D& s) { s.facets[2].c = 8; });
    fails("refers to a point that does not exist", [](Mesh2D& s) { s.facets[2].a = -1; });
    fails("has a side that is not -1, 0 or 1", [](Mesh2D& s) { s.facets[7].side = 2; });
    for (const double x : {INF, -INF, std::nan(""), 1e31})
        fails("point 5", [&](Mesh2D& s) { s.points[5].y = x; });
    for (const double h : {0.0, -1.0, INF, std::nan(""), 1e31, 1e-31})
        expectError(ErrorCode::InvalidInput, "h must be between 1e-30 and 1e30",
                    [&] { tetrahedralize(block(), h); });
}

// ---- Facets without a direction ----

TEST(SolidEvenOdd, AnyDirections)
{
    Random random(1);
    // A solid in the cavity of another one
    Mesh2D surface = sphere(2, 1);
    add(surface, reversed(sphere(2, 0.7)));
    add(surface, sphere(1, 0.4));
    const double volume = volumeOf(surface);
    Mesh2D shuffled = surface;
    for (Facet& f : shuffled.facets) {
        if (random.oneIn(2)) std::swap(f.b, f.c);
        f.side = random.oneIn(2) ? 1 : -1;
    }
    Options options;
    options.interior = Interior::EvenOdd;
    const TetMesh mesh = tetrahedralize(shuffled, 0.4, options);
    checkSolid(mesh, volume); // the facets have a direction now
    for (const Facet& f : mesh.facets) EXPECT_EQ(f.side, 1);
    expectError(ErrorCode::OpenBoundary, "Interior::EvenOdd ignores directions",
                [&] { tetrahedralize(shuffled, 0.4); });
}

TEST(SolidEvenOdd, WallsAndMaterials)
{
    Options options;
    options.interior = Interior::EvenOdd;
    Mesh2D surface = with(reversed(sphere(2)), wall(-1, 0, 6)); // the solid is in front
    add(surface, with(sphere(1, 0.5), wall(0, 8, 6)));
    const TetMesh mesh = tetrahedralize(surface, 0.4, options);
    checkSolid(mesh, volumeOf(sphere(2)));
    EXPECT_NEAR(volumes(mesh).at(8), volumeOf(sphere(1, 0.5)), 1e-12);

    // Two solids with a common wall that both have
    surface = block();
    add(surface, reversed(mapped(block(), [](Point3 p) { return Point3{2 - p.x, p.y, p.z}; })));
    checkSolid(tetrahedralize(surface, 1, options), 2);

    surface = block();
    surface.facets.pop_back();
    expectError(ErrorCode::OpenBoundary, "the surface is not closed",
                [&] { tetrahedralize(surface, 1, options); });
}

// ---- h as a function ----

TEST(SolidSizes, FollowTheFunction)
{
    const auto h = [](Point3 p) { return 0.05 + 0.2 * p.x; };
    const Mesh2D surface = splitLongEdges(block(), h);
    const TetMesh mesh = tetrahedralize(surface, h);
    checkSolid(surface, mesh, 1);
    checkGrowth(mesh, 0.3);
    const SolidQuality q = measure(mesh);
    EXPECT_GT(q.minAngle, 20);
    EXPECT_GT(q.shareOfGoodEdges, 0.9);
    // Close to the surface they are a little smaller, because some of its edges are shorter than h.
    // When the shapes get better, vertices keep their sizes but move a little.
    double mean = 0, inside = 0;
    for (std::size_t v = 0; v < mesh.points.size(); ++v)
        if (mesh.source[v] == -1) {
            const double ratio = mesh.h[v] / h(mesh.points[v]);
            EXPECT_GT(ratio, 0.5);
            EXPECT_LT(ratio, 1.2);
            mean += ratio;
            ++inside;
        }
    EXPECT_GT(mean / inside, 0.75);
}

TEST(SolidSizes, SpotsInside)
{
    const Mesh2D surface = fineBlock(0.2);
    const Point3 spot{0.5, 0.4, 0.6};
    const SizeField h = [&](Point3 p) { return length(p, spot) < 0.1 ? 0.015 : 0.2; };
    const TetMesh mesh = tetrahedralize(surface, h);
    checkSolid(surface, mesh, 1);
    checkGrowth(mesh, 0.3);
    EXPECT_GT(measure(mesh).minAngle, 20);
    int inside = 0;
    for (std::size_t v = 0; v < mesh.points.size(); ++v) {
        const double away = length(mesh.points[v], spot);
        inside += away < 0.1;
        if (away < 0.095) {
            EXPECT_LT(mesh.h[v], 0.02);
        }
    }
    // As many as there are in a lattice of regular tetrahedra, about
    EXPECT_NEAR(inside, 4 * PI / 3 * std::pow(0.1 / 0.015, 3) * std::sqrt(2), 400);
}

// Beside a coarse surface no size was once small enough for this spot, and nothing looked for it
// where the front had no room for a point.
TEST(SolidSizes, SpotInACoarseSolid)
{
    const Point3 spot{0.4, 0.45, 0.6};
    const SizeField h = [&](Point3 p) { return length(p, spot) < 0.2 ? 0.05 : INF; };
    for (const Mesh2D& surface : {splitLongEdges(block(), h), fineBlock(0.5)}) {
        const TetMesh mesh = tetrahedralize(surface, h);
        checkSolid(surface, mesh, 1);
        EXPECT_GT(measure(mesh).minAngle, 12);
        double inside = 0, sum = 0;
        for (std::size_t v = 0; v < mesh.points.size(); ++v)
            if (length(mesh.points[v], spot) < 0.2) {
                sum += mesh.h[v];
                ++inside;
            }
        EXPECT_NEAR(sum / inside, 0.05, 0.005);
        EXPECT_NEAR(inside, 4 * PI / 3 * std::pow(0.2 / 0.05, 3) * std::sqrt(2), 100);
    }
}

TEST(SolidSizes, CoarseSurface)
{
    // Sizes once fell so slowly beside large triangles that this gave only 5,753.
    const Mesh2D surface = fineBlock(0.5);
    const TetMesh mesh = tetrahedralize(surface, 0.05);
    checkSolid(surface, mesh, 1);
    EXPECT_NEAR(double(mesh.tets.size()), 40000, 5000);
    EXPECT_GT(measure(mesh).minAngle, 12);
}

// The sizes were once larger only near the corners of large triangles. So the plate got 570,000
// small tetrahedra in the middle of them. Most were deleted again because they were too flat. That
// took 20 seconds. And the bar has nothing but needles along its sides.
TEST(SolidSizes, LargeTrianglesOnThinShapes)
{
    for (const auto& [x, y, z] :
         {std::array{110.0, 130.0, 4.0}, std::array{1000.0, 1.0, 1.0}, std::array{1e6, 1.0, 1.0}})
        for (const double h : {0.4, 0.001}) {
            const Mesh2D surface = block({0, 0, 0}, {x, y, z});
            const TetMesh mesh = tetrahedralize(surface, h);
            checkSolid(surface, mesh, x * y * z);
            EXPECT_LT(mesh.tets.size(), 50u);
        }
}

// Their size was once 0. So the tetrahedra around them became smaller and smaller, and the mesh
// could not tell the next h.
TEST(SolidSizes, PointsWithoutTriangles)
{
    Mesh2D surface = fineBlock(0.2);
    const std::size_t alone = tetrahedralize(surface, 0.2).tets.size();
    const Point3 p{0.5, 0.5, 0.5}, q{0.3, 0.6, 0.4};
    surface.points.push_back(p);
    surface.points.push_back(q);
    const auto f = [](Point3 x) { return 0.15 + 0.1 * x.x; };
    for (const bool isNumber : {true, false}) {
        const TetMesh mesh = tetrahedralize(surface, isNumber ? SizeField(0.2) : SizeField(f));
        EXPECT_NEAR(double(mesh.tets.size()), double(alone), 0.3 * double(alone));
        for (std::size_t v = 0; v < mesh.points.size(); ++v) {
            EXPECT_GT(mesh.h[v], 0);
            if (length(mesh.points[v], p) == 0 || length(mesh.points[v], q) == 0) {
                EXPECT_NEAR(mesh.h[v], isNumber ? 0.2 : f(mesh.points[v]), 1e-12);
            }
        }
        checkSolid(surface, tetrahedralize(surface, interpolate(mesh, mesh.h)), 1);
    }
}

// The larger sizes beside large triangles were once taken for a growth of h. Then this gave other
// tetrahedra than the number, and worse ones.
TEST(SolidSizes, FunctionThatIsTheSameEverywhere)
{
    for (const double coarse : {2.0, 0.5, 0.2}) {
        const Mesh2D surface = fineBlock(coarse);
        const TetMesh number = tetrahedralize(surface, 0.1),
                      function = tetrahedralize(surface, [](Point3) { return 0.1; });
        EXPECT_EQ(function.tets, number.tets);
        EXPECT_EQ(function.h, number.h);
    }
}

// The size function was once looked at all through the thin tetrahedra of the empty mesh. That took
// 33 seconds for this spot.
TEST(SolidSizes, TinySpotAtTheSurface)
{
    const SizeField h = [](Point3 p) { return length(p, {0.4, 0.37, 1}) < 0.04 ? 0.006 : 0.2; };
    TetMesh mesh;
    const Mesh2D surface = splitLongEdges(block(), h);
    EXPECT_LT(secondsOf([&] { mesh = tetrahedralize(surface, h); }), PATIENCE);
    checkSolid(surface, mesh, 1);
    checkGrowth(mesh, 0.3);
    EXPECT_LT(double(mesh.tets.size()), 50000);
}

TEST(SolidSizes, AreOnlyAskedInside)
{
    const Mesh2D surface = torus(24, 10);
    std::vector<Point3> asked;
    const SizeField h = [&](Point3 p) {
        asked.push_back(p);
        return 0.08 + 0.1 * std::abs(p.z);
    };
    const TetMesh mesh = tetrahedralize(surface, h);
    checkSolid(surface, mesh, volumeOf(surface));
    EXPECT_LT(double(asked.size()), 12 * double(mesh.tets.size()));
    for (std::size_t k = 0; k < asked.size(); k += 7)
        if (windingNumber(surface, asked[k]) < 0.01) {
            EXPECT_LT(distanceTo(surface, asked[k]), 1e-15); // a rounding error
        }
}

// It may be an expensive function. For a cube of 12 tetrahedra it was once called 17,000 times.
TEST(SolidSizes, AreNotAskedTooOften)
{
    for (const double size : {1.0, 0.4, 0.1}) {
        std::size_t calls = 0;
        const SizeField h = [&](Point3 p) {
            ++calls;
            return size * (1 + 0.5 * p.x);
        };
        const Mesh2D surface = splitLongEdges(block(), h);
        EXPECT_LT(calls, 8000 + 20 * surface.facets.size());
        calls = 0;
        const TetMesh mesh = tetrahedralize(surface, h);
        EXPECT_LT(calls, 8000 + 3 * mesh.tets.size());
    }
}

TEST(SolidSizes, GrowthLimit)
{
    const Mesh2D surface = fineBlock(0.25);
    SizeField h = [](Point3 p) { return p.x < 0.5 ? 0.06 : 0.25; };
    std::vector<std::size_t> counts;
    for (const double growth : {1.2, 1.4, 2.0, INF}) {
        h.maxGrowth = growth;
        const TetMesh mesh = tetrahedralize(surface, h);
        checkSolid(surface, mesh, 1);
        if (growth < 2) checkGrowth(mesh, growth - 1);
        counts.push_back(mesh.tets.size());
    }
    EXPECT_GT(counts[0], counts[1]);
    EXPECT_GT(counts[1], counts[2]);
    h.maxGrowth = 1;
    expectError(ErrorCode::InvalidInput, "maxGrowth", [&] { tetrahedralize(surface, h); });
}

TEST(SolidSizes, FarTooSmall)
{
    const auto fails = [](const std::string& text, const SizeField& h) {
        const double time = secondsOf([&] {
            expectError(ErrorCode::InvalidInput, text, [&] { tetrahedralize(fineBlock(0.2), h); });
        });
        EXPECT_LT(time, 0.5 * PATIENCE);
    };
    fails("h is too small: the mesh would have about", 1e-4);
    fails("h is too small: the mesh would have about", 1e-11);
    fails("h is too small for coordinates as large as these", 1e-30); // this once ran for ever
    fails("h is too small: the mesh would have about", [](Point3) { return 1e-4; });
    fails("h is too small: the mesh would have about",
          [](Point3 p) { return p.x < 0.5 ? 1e-6 : 0.2; });
    fails("tetrahedra", [](Point3 p) { return length(p, {0.5, 0.4, 0.6}) < 0.1 ? 1e-7 : 0.2; });
}

TEST(SolidSizes, WrongValues)
{
    const Mesh2D surface = fineBlock(0.3);
    for (const double value : {0.0, -1.0, std::nan("")}) {
        const SizeField h = [&](Point3 p) { return p.x > 0.6 && p.y > 0.4 ? value : 0.3; };
        expectError(ErrorCode::InvalidInput, "h", [&] { tetrahedralize(surface, h); });
        expectError(ErrorCode::InvalidInput, "h", [&] { splitLongEdges(surface, h); });
    }
    struct Mine {};
    EXPECT_THROW(tetrahedralize(surface, [](Point3) -> double { throw Mine{}; }), Mine);
}

// The sizes on the surface are only needed at the end. But nobody should wait for this error.
TEST(SolidSizes, WrongOnTheSurface)
{
    int calls = 0;
    const SizeField h = [&](Point3 p) {
        ++calls;
        return p.x + p.y + p.z > 0 ? 0.05 : 0; // it is only wrong in a corner
    };
    expectError(ErrorCode::InvalidInput, "h must be positive, but is 0 at (0, 0, 0)",
                [&] { tetrahedralize(fineBlock(0.1), h); });
    EXPECT_LT(calls, 1000);
}

// ---- Cutting the edges of a surface ----

TEST(SplitLongEdges, KeepsTheShapeAndWhatTheFacetsSay)
{
    Mesh2D surface = prism(5, 0.3);
    for (std::size_t k = 0; k < surface.facets.size(); ++k) {
        surface.facets[k].face = int(k);
        surface.facets[k].matBehind = 3;
    }
    surface.points.push_back({0, 0, 0.5}); // without facets
    const Mesh2D fine = splitLongEdges(surface, 0.1);
    for (std::size_t v = 0; v < surface.points.size(); ++v)
        EXPECT_EQ(length(fine.points.at(v), surface.points[v]), 0);
    EXPECT_NEAR(volumeOf(fine), volumeOf(surface), 1e-12);
    std::map<int, double> areas;
    for (const Facet& f : fine.facets) {
        const Point3 a = fine.points[f.a], b = fine.points[f.b], c = fine.points[f.c];
        EXPECT_LE(std::max({length(a, b), length(b, c), length(c, a)}), 0.15);
        EXPECT_EQ(f.matBehind, 3);
        areas[f.face] += 0.5 * detail::norm(detail::cross(b - a, c - a));
    }
    for (std::size_t k = 0; k < surface.facets.size(); ++k) {
        const Facet& f = surface.facets[k];
        const Point3 a = surface.points[f.a], b = surface.points[f.b], c = surface.points[f.c];
        EXPECT_NEAR(areas[int(k)], 0.5 * detail::norm(detail::cross(b - a, c - a)), 1e-12);
    }
    checkSolid(fine, tetrahedralize(fine, 0.1), volumeOf(surface));
}

/// The smallest angle of all facets, in degrees.
double smallestAngle(const Mesh2D& surface)
{
    double least = 180;
    for (const Facet& f : surface.facets) {
        const std::array<Point3, 3> p{surface.points[f.a], surface.points[f.b],
                                      surface.points[f.c]};
        for (int i = 0; i < 3; ++i) {
            const Point3 u = p[(i + 1) % 3] - p[i], v = p[(i + 2) % 3] - p[i];
            const double angle = std::atan2(detail::norm(detail::cross(u, v)), detail::dot(u, v));
            least = std::min(least, angle * 180 / PI);
        }
    }
    return least;
}

TEST(SplitLongEdges, GoodTriangles)
{
    for (const Mesh2D& surface : {block(), sphere(0), torus(9, 5)}) {
        const Mesh2D fine = splitLongEdges(surface, 0.05);
        double area = 0, edges = 0;
        for (const Facet& f : fine.facets) {
            const Point3 a = fine.points[f.a], b = fine.points[f.b], c = fine.points[f.c];
            area += 0.5 * detail::norm(detail::cross(b - a, c - a));
            edges += (length(a, b) + length(b, c) + length(c, a)) / double(3 * fine.facets.size());
        }
        EXPECT_NEAR(edges, 0.05, 0.004);
        EXPECT_GT(smallestAngle(fine), 0.5 * smallestAngle(surface));
        EXPECT_LT(double(fine.facets.size()), 1.25 * area / (0.433 * 0.05 * 0.05));
        checkSolid(fine, tetrahedralize(fine, 0.1), volumeOf(surface));
    }
}

TEST(SplitLongEdges, NumbersOfPieces)
{
    // Every way to cut the three sides into a few pieces
    for (const Point3 q : {Point3{0, 1, 0}, Point3{0.4, 0.02, 0}, Point3{0.9, 1e-7, 0}})
        for (int code = 0; code < 64; ++code) {
            const Point3 top{0.3, 0.3, 1};
            Mesh2D surface{{{0, 0, 0}, {1, 0, 0}, q, top}, {}};
            // The piece counts of the sides are up to the sizes at their middles.
            const std::array<Point3, 3> middle{0.5 * surface.points[0] + 0.5 * surface.points[1],
                                               0.5 * surface.points[1] + 0.5 * surface.points[2],
                                               0.5 * surface.points[2] + 0.5 * surface.points[0]};
            surface.facets = {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}};
            const Mesh2D fine = splitLongEdges(surface, [&](Point3 p) {
                double h = 2;
                for (int i = 0; i < 3; ++i)
                    h = std::min(h, 1.5 / (1 + (code >> (2 * i)) % 4) + length(p, middle[i]));
                return h;
            });
            EXPECT_NEAR(volumeOf(fine), volumeOf(surface), 1e-14);
            checkSolid(fine, tetrahedralize(fine, 1), volumeOf(surface)); // it must be closed
        }
}

TEST(SplitLongEdges, Needles)
{
    // There must not be many more triangles than the edges have pieces, however thin they are.
    for (const double thin : {1.0, 0.1, 1e-3, 1e-6, 1e-9}) {
        SCOPED_TRACE(thin);
        const Mesh2D surface = mapped(
            prism(7, 0.2), [&](Point3 p) { return Point3{10 * p.x, thin * p.y, thin * p.z}; });
        const double h = 0.25;
        const Mesh2D fine = splitLongEdges(surface, h);
        double area = 0, edges = 0;
        for (const Facet& f : surface.facets) {
            const Point3 a = surface.points[f.a], b = surface.points[f.b], c = surface.points[f.c];
            area += 0.5 * detail::norm(detail::cross(b - a, c - a));
            edges += 0.5 * (length(a, b) + length(b, c) + length(c, a));
        }
        EXPECT_LT(double(fine.facets.size()), 1.3 * area / (0.433 * h * h) + 2 * edges / h + 50);
        EXPECT_NEAR(volumeOf(fine) / volumeOf(surface), 1, 1e-6);
        checkSolid(tetrahedralize(fine, h), volumeOf(fine));
    }
}

TEST(SplitLongEdges, LeavesShortOnesAlone)
{
    const Mesh2D surface = sphere(2);
    const Mesh2D same = splitLongEdges(surface, 5);
    EXPECT_EQ(same.points.size(), surface.points.size());
    ASSERT_EQ(same.facets.size(), surface.facets.size());
    for (std::size_t k = 0; k < same.facets.size(); ++k) {
        EXPECT_EQ(same.facets[k].a, surface.facets[k].a);
        EXPECT_EQ(same.facets[k].b, surface.facets[k].b);
        EXPECT_EQ(same.facets[k].c, surface.facets[k].c);
    }
}

TEST(SplitLongEdges, FollowsTheFunction)
{
    const Point3 spot{0.3, 0.6, 1};
    const Mesh2D fine =
        splitLongEdges(block(), [&](Point3 p) { return length(p, spot) < 0.06 ? 0.01 : 0.3; });
    double least = 1;
    for (const Facet& f : fine.facets)
        for (const auto& [a, b] : {std::pair(f.a, f.b), std::pair(f.b, f.c), std::pair(f.c, f.a)}) {
            const double edge = length(fine.points[a], fine.points[b]);
            least = std::min(least, edge);
            const double away =
                std::min(length(fine.points[a], spot), length(fine.points[b], spot));
            EXPECT_LE(edge, 1.7 * std::min(0.3, 0.01 + 0.3 * std::max(0.0, away - 0.05)));
        }
    EXPECT_LT(least, 0.01);
    EXPECT_NEAR(volumeOf(fine), 1, 1e-12);
    EXPECT_LT(fine.facets.size(), 6000u);
}

TEST(SplitLongEdges, FarTooSmallSizes)
{
    expectError(ErrorCode::InvalidInput, "the mesh would have about 1.4e+13 triangles",
                [] { splitLongEdges(block(), 1e-6); });
    expectError(ErrorCode::InvalidInput, "triangles",
                [] { splitLongEdges(block(), [](Point3 p) { return p.x < 0.1 ? 1e-7 : 1; }); });
    Mesh2D far = block({1e6, 0, 0}, {1e6 + 1e-6, 1e-6, 1e-6});
    expectError(ErrorCode::InvalidInput, "h is too small for coordinates as large as these",
                [&] { splitLongEdges(far, 1e-8); });
    // Here the area is not the problem.
    const Mesh2D needle =
        mapped(block(), [](Point3 p) { return Point3{p.x, 1e-9 * p.y, 1e-9 * p.z}; });
    try {
        splitLongEdges(needle, 9e-8);
        ADD_FAILURE() << "nothing was thrown";
    } catch (const Error& e) {
        EXPECT_NE(std::string(e.what()).find("into more than 10 million pieces"), std::string::npos)
            << e.what();
        EXPECT_TRUE(e.edges().empty());
        EXPECT_TRUE(e.segments().empty());
        EXPECT_EQ(e.facets(), std::vector<int>{0});
    }
}

// ---- Surfaces as they come out of other programs ----

// The files of CAD programs have triangles whose corners are in one line. They fill the gap between
// one long edge on one side and several short ones on the other side.
TEST(SurfacesFromFiles, FlatTriangles)
{
    for (const int n : {1, 2, 7, 40})
        for (const int kind : {0, 1, 2}) {
            SCOPED_TRACE(std::to_string(n) + " points, kind " + std::to_string(kind));
            Random random(n);
            Mesh2D surface = block();
            const auto isInFront = [](const Facet& f) { return f.face == 2; };
            surface.facets.erase(
                std::remove_if(surface.facets.begin(), surface.facets.end(), isInFront),
                surface.facets.end());
            // The front uses the pieces of the edge below it, and the bottom the whole edge.
            std::vector<int> line{0};
            for (int k = 1; k <= n; ++k) {
                line.push_back(int(surface.points.size()));
                surface.points.push_back({double(k) / (n + 1), 0, 0});
            }
            line.push_back(1);
            for (std::size_t k = 0; k + 1 < line.size(); ++k)
                surface.facets.push_back({line[k], line[k + 1], 5, 2});
            surface.facets.push_back({0, 5, 4, 2});
            while (line.size() > 2) {
                const int k = kind == 0   ? 1
                              : kind == 1 ? int(line.size()) - 2
                                          : 1 + random.below(int(line.size()) - 2);
                surface.facets.push_back({line[k - 1], line[k + 1], line[k], 99});
                line.erase(line.begin() + k);
            }
            const TetMesh mesh = tetrahedralize(surface, 1);
            checkSolid(mesh, 1);
            for (const Facet& f : mesh.facets) EXPECT_NE(f.face, 99);
            EXPECT_EQ(int(mesh.facets.size()), 12 + 2 * n);
            EXPECT_NEAR(volumeOf(splitLongEdges(surface, 0.3)), 1, 1e-12);
        }
}

// In an STL file every triangle has its own three points, rounded to a few digits.
TEST(SurfacesFromFiles, TrianglesWithTheirOwnPoints)
{
    const Mesh2D surface = splitLongEdges(prism(6, 0), 0.3);
    Mesh2D soup;
    Random random(3);
    for (Facet f : surface.facets) {
        for (int* const v : {&f.a, &f.b, &f.c}) {
            Point3 p = surface.points[*v];
            for (double* const x : {&p.x, &p.y, &p.z}) *x += random.number(-1e-16, 1e-16);
            soup.points.push_back(p);
            *v = int(soup.points.size()) - 1;
        }
        soup.facets.push_back(f);
    }
    random.shuffle(soup.facets);
    const TetMesh mesh = tetrahedralize(soup, 0.3);
    checkSolid(mesh, volumeOf(surface));
    EXPECT_EQ(mesh.facets.size(), surface.facets.size());
    EXPECT_GT(measure(mesh).minAngle, 20);
}

// This is easy with some random numbers. Others would take minutes.
TEST(SurfacesFromFiles, NeedlesBelowALedge)
{
    constexpr double WIDTH = 0.0053;
    const double time = secondsOf([] {
        int count = 0;
        for (const double rise : {0.3, 0.9, 3.0})
            for (const double step : {1e-16, 0.0}) {
                SCOPED_TRACE(std::to_string(rise) + ", " + std::to_string(step));
                const Mesh2D box = block({-0.5, -0.5, -0.5}, {1.5, 0.5, 0.5});
                Mesh2D surface = box;
                add(surface, with(ledge(20, WIDTH, rise * WIDTH, WIDTH), wall(0)));
                Random random(++count);
                surface = turned(surface, random, step);
                Options options;
                options.improvementRounds = 0;
                const TetMesh mesh = tetrahedralize(surface, 1, options);
                checkSolid(surface, mesh, volumeOf({surface.points, box.facets}));
            }
    });
    EXPECT_LT(time, PATIENCE);
}

// These once took minutes, above all if the points of a plane are off by rounding.
TEST(SurfacesFromFiles, PlanesFullOfNeedles)
{
    Random random(7);
    const Mesh2D fan = prism(1000, 0), strips = stripBox(100);
    for (const Mesh2D& surface :
         {prism(300, 0), turned(fan, random, 0), turned(fan, random, 1e-6), strips,
          turned(strips, random, 0), turned(strips, random, 1e-5)}) {
        TetMesh mesh;
        EXPECT_LT(secondsOf([&] { mesh = tetrahedralize(surface, 0.5); }), PATIENCE);
        checkSolid(surface, mesh, volumeOf(surface));
        EXPECT_LT(mesh.points.size(), 2 * surface.points.size());
    }
}

// ---- Values at the points ----

TEST(InterpolateSolid, LinearFunctionsAreExact)
{
    const TetMesh mesh = tetrahedralize(sphere(2), 0.4);
    const auto f = [](Point3 p) { return 3 + p.x - 2 * p.y + 0.5 * p.z; };
    std::vector<double> values;
    for (const Point3& p : mesh.points) values.push_back(f(p));
    const Interpolation g = interpolate(mesh, values);
    Random random(1);
    for (int k = 0; k < 1000; ++k) {
        const auto x = [&] { return random.number(-0.5, 0.5); };
        const Point3 p{x(), x(), x()};
        EXPECT_NEAR(g(p), f(p), 1e-12);
    }
    for (std::size_t v = 0; v < mesh.points.size(); ++v)
        EXPECT_NEAR(g(mesh.points[v]), values[v], 1e-12);
    EXPECT_NEAR(g({0, 0, 50}), f({0, 0, 1}), 0.05); // outside: as at the closest place
    values.pop_back();
    expectError(ErrorCode::InvalidInput, "there are", [&] { interpolate(mesh, values); });
}

TEST(InterpolateSolid, AsTheNextH)
{
    // Three rounds of refinement towards a plane
    Mesh2D surface = fineBlock(0.25);
    TetMesh mesh = tetrahedralize(surface, 0.25);
    std::size_t last = mesh.tets.size();
    for (int round = 0; round < 3; ++round) {
        std::vector<double> sizes = mesh.h;
        for (std::size_t v = 0; v < sizes.size(); ++v)
            if (std::abs(mesh.points[v].z - 0.5) < 0.7 * sizes[v]) sizes[v] *= 0.5;
        const SizeField h = interpolate(mesh, sizes);
        surface = splitLongEdges(block(), h);
        mesh = tetrahedralize(surface, h);
        checkSolid(surface, mesh, 1);
        checkGrowth(mesh, 0.35);
        EXPECT_GT(measure(mesh).minAngle, 15);
        EXPECT_GT(mesh.tets.size(), last);
        last = mesh.tets.size();
    }
}

// If h does not change in a loop, the number of tetrahedra should not change either. It once grew
// in each round, because the edges that splitLongEdges makes are shorter than h.
TEST(InterpolateSolid, NothingChangesInALoop)
{
    const auto test = [](const Mesh2D& coarse, SizeField h) {
        std::size_t facets = 0, tets = 0;
        for (int round = 0; round < 5; ++round) {
            const Mesh2D surface = splitLongEdges(coarse, h);
            const TetMesh mesh = tetrahedralize(surface, h);
            if (round == 0) {
                facets = surface.facets.size();
                tets = mesh.tets.size();
            }
            EXPECT_NEAR(double(surface.facets.size()), double(facets), 0.02 * double(facets));
            EXPECT_NEAR(double(mesh.tets.size()), double(tets), 0.1 * double(tets));
            h = interpolate(mesh, mesh.h);
        }
    };
    test(block(), 0.15);
    test(block(), [](Point3 p) { return 0.1 + 0.2 * p.x; });
    test(sphere(2), 0.2);
    test(sphere(3), 0.5); // the triangles are smaller than h
}

TEST(InterpolateSolid, OldAndNewKindsOfMeshes)
{
    // Sizes of a solid for a surface, and of a surface for a solid
    const TetMesh solid = tetrahedralize(fineBlock(0.25), 0.25);
    std::vector<double> sizes;
    for (const Point3& p : solid.points) sizes.push_back(0.05 + 0.2 * p.x);
    const Mesh1D boundary = splitLongSegments(loops({box(0.1, 0.1, 0.9, 0.9)}, 1), 0.05);
    const TriMesh plane = triangulate(boundary, interpolate(solid, sizes));
    checkMesh(boundary, plane, 0.64, 1);
    EXPECT_GT(plane.triangles.size(), 100u);

    sizes.clear();
    for (const Point3& p : plane.points) sizes.push_back(0.05 + 0.2 * p.x);
    const Mesh2D surface = fineBlock(0.2);
    checkSolid(surface, tetrahedralize(surface, interpolate(plane, sizes)), 1);
}

TEST(Mesh2DFrom, TriMesh)
{
    const Mesh1D boundary = loops({box(0, 0, 1, 1)}, 0.5);
    TriMesh mesh = triangulate(boundary, 0.5);
    mesh.matID.assign(mesh.triangles.size(), 4);
    const Mesh2D surface = mesh;
    ASSERT_EQ(surface.facets.size(), mesh.triangles.size());
    EXPECT_EQ(surface.points.size(), mesh.points.size());
    for (std::size_t t = 0; t < mesh.triangles.size(); ++t) {
        const Facet& f = surface.facets[t];
        EXPECT_EQ((std::array<int, 3>{f.a, f.b, f.c}), mesh.triangles[t]);
        EXPECT_EQ(f.face, 4);
        EXPECT_EQ(f.side, 1);
    }
}

} // namespace
