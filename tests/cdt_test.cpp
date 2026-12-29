// The constrained Delaunay triangulation: docs/algorithm.md, sections 5 and 6.
#include "support.hpp"

#include <random>

using namespace adelaide;
using namespace adelaide::detail;

namespace {

std::vector<Segment> ring(int n)
{
    std::vector<Segment> segments;
    for (int k = 0; k < n; ++k) segments.push_back({k, (k + 1) % n});
    return segments;
}

double area(const Cdt& m)
{
    double sum = 0;
    for (const Triangle& t : m.T)
        sum += 0.5 * cross(m.P[t.v[1]] - m.P[t.v[0]], m.P[t.v[2]] - m.P[t.v[0]]);
    return sum;
}

/// Error::edges() of the error that these segments cause.
std::vector<int> edgesOf(ErrorCode code, const std::vector<Vec2>& points,
                         const std::vector<Segment>& segments)
{
    try {
        Cdt mesh(points, segments);
        mesh.carve(Interior::Oriented);
    } catch (const Error& e) {
        EXPECT_EQ(e.code(), code) << e.what();
        return e.edges();
    }
    ADD_FAILURE() << "nothing was thrown";
    return {};
}

TEST(Cdt, RandomPointsGiveADelaunayTriangulation)
{
    std::mt19937 random(3);
    std::uniform_real_distribution<double> u(0, 1);
    for (const int n : {1, 2, 3, 10, 1000}) {
        std::vector<Vec2> points;
        for (int k = 0; k < n; ++k) points.push_back({u(random), u(random)});
        if (n == 1) points.push_back({2, 2}); // a single point has no extent
        const Cdt mesh(points, {});
        EXPECT_EQ(defects(mesh), "");
        EXPECT_EQ(mesh.T.size(), 2 * points.size() + 1);
    }
}

TEST(Cdt, GridPointsAreCocircularAndCollinear)
{
    std::vector<Vec2> points;
    for (int i = 0; i < 20; ++i)
        for (int j = 0; j < 20; ++j) points.push_back({0.1 * i, 0.1 * j});
    const Cdt mesh(points, {});
    EXPECT_EQ(defects(mesh), "");
    EXPECT_EQ(mesh.T.size(), 2 * points.size() + 1);
}

TEST(Cdt, PointsInTheSamePlaceBecomeOneVertex)
{
    // Two squares that touch in (1, 1), each with its own copy of that point.
    Cdt mesh({{0, 0}, {1, 0}, {1, 1}, {0, 1}, {1, 1}, {2, 1}, {2, 2}, {1, 2}},
             {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {4, 5}, {5, 6}, {6, 7}, {7, 4}});
    EXPECT_EQ(defects(mesh), "");
    mesh.carve(Interior::Oriented);
    EXPECT_EQ(defects(mesh), "");
    EXPECT_EQ(mesh.T.size(), 4u);
    EXPECT_NE(mesh.v2t[2] == NONE, mesh.v2t[4] == NONE); // one of the two is in use
}

TEST(Cdt, PointsAlmostInTheSamePlaceBecomeOneVertex)
{
    // Rows of points that are much closer to each other than the tolerance. The edges of one row
    // run between the points of the others.
    std::vector<Vec2> points{{1, 1}};
    for (int row = 0; row < 4; ++row)
        for (int k = 0; k < 50; ++k) points.push_back({1e-5 * k, 1e-10 * row});
    const Cdt mesh(points, {}, 1e-9);
    EXPECT_EQ(defects(mesh), "");
    EXPECT_EQ(mesh.T.size(), 2 * 51u + 1);
}

TEST(Cdt, SegmentIsForcedThroughManyEdges)
{
    std::mt19937 random(4);
    std::uniform_real_distribution<double> u(0, 1);
    for (int run = 0; run < 50; ++run) {
        std::vector<Vec2> points{{0, 0.5}, {1, 0.5}};
        // Thin clouds around the segment make long, narrow triangles that all cross it.
        const double height = std::pow(10.0, -run % 5);
        for (int k = 0; k < 300; ++k)
            points.push_back({u(random), 0.5 + height * (u(random) - 0.5)});
        const Cdt mesh(points, {{0, 1}});
        ASSERT_EQ(defects(mesh), "");
        const Side e = mesh.findEdge(0, 1);
        ASSERT_NE(e.t, NONE);
        ASSERT_EQ(mesh.T[e.t].s[e.i], 0);
    }
}

TEST(Cdt, SegmentBesidePointsThatCutCorners)
{
    // Next to the second segment there is a point that has to take triangles away although it is
    // not in their circumcircles.
    std::vector<Vec2> points{{15, 0}, {1, 10}, {2, 5},  {0, 2},  {9, 7}, {0, 7},
                             {18, 3}, {12, 3}, {0, 10}, {13, 1}, {10, 6}};
    for (Vec2& p : points) p.y *= 1e-6;
    EXPECT_EQ(defects(Cdt(points, {{0, 2, 1}, {6, 8, 2}})), "");

    // Only the space beside a segment, whose ends are the first point and the last one.
    for (const std::vector<Vec2>& chain :
         {std::vector<Vec2>{{0, 0}, {9, 4}, {16, 6}, {17, 4}, {6, 1}, {13, 0}},
          {{0, 0}, {8, 6}, {7, 3}, {14, 6}, {15, 5}, {7, 1}, {10, 0}},
          {{0, 0}, {5, 9}, {3, 4}, {15, 4}, {13, 2}, {8, 1}, {12, 1}, {8, 0}}}) {
        const Cdt mesh(chain);
        EXPECT_EQ(defects(mesh), "");
        EXPECT_EQ(mesh.T.size(), chain.size() - 2);
    }
}

TEST(Cdt, SegmentThroughVerticesIsSplit)
{
    // The segment passes through the grid points (1, 1), (2, 2) and (3, 3).
    std::vector<Vec2> points;
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j) points.push_back({double(i), double(j)});
    const Cdt mesh(points, {{0, 24, 7, 1}});
    EXPECT_EQ(defects(mesh), "");
    ASSERT_EQ(mesh.S.size(), 4u);
    std::set<std::pair<int, int>> pieces;
    for (const Segment& s : mesh.S) {
        EXPECT_EQ(s.edge, 7);
        EXPECT_EQ(s.side, 1);
        EXPECT_NE(mesh.findEdge(s.a, s.b).t, NONE);
        pieces.insert({s.a, s.b});
    }
    EXPECT_EQ(pieces, (std::set<std::pair<int, int>>{{0, 6}, {6, 12}, {12, 18}, {18, 24}}));
}

TEST(Cdt, ToleranceForPointsBesideSegments)
{
    // The same grid, but the points are a little off the segment, on either side of it. The last
    // point is a little off the one before.
    std::vector<Vec2> points;
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j) points.push_back({i + 1e-9 * (j % 3 - 1), double(j)});
    points.push_back({4, 4 + 1e-9});
    const std::vector<Segment> segments{{0, 25, 7, 1}};
    const Cdt exact(points, segments), loose(points, segments, 1e-8);
    EXPECT_EQ(defects(exact), "");
    EXPECT_EQ(defects(loose), "");
    EXPECT_NE(exact.findEdge(0, 25).t, NONE);
    EXPECT_NE(exact.v2t[24], NONE);

    EXPECT_NE(loose.v2t[24] == NONE, loose.v2t[25] == NONE); // only one of them is there
    const int last = loose.v2t[24] == NONE ? 25 : 24;
    ASSERT_EQ(loose.S.size(), 4u);
    for (const auto& [a, b] : {std::pair(0, 6), {6, 12}, {12, 18}, {18, last}})
        EXPECT_NE(loose.findEdge(a, b).t, NONE) << a << "-" << b;
}

TEST(Cdt, CrossingSegmentsAreFound)
{
    const std::vector<Vec2> square{{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    const ErrorCode code = ErrorCode::Crossing;
    EXPECT_EQ(edgesOf(code, square, {{0, 2, 5}, {1, 3, 6}}), (std::vector<int>{5, 6}));
    EXPECT_EQ(edgesOf(code, square, {{0, 2, 5}, {1, 3, 5}}), (std::vector<int>{5, 5}));

    // All of them, not just the first: three lines cross a long one.
    EXPECT_EQ(edgesOf(code, {{0, 0}, {9, 0}, {1, 1}, {1, -1}, {4, 1}, {4, -1}, {7, 1}, {7, -1}},
                      {{0, 1, 1}, {2, 3, 2}, {4, 5, 3}, {6, 7, 4}}),
              (std::vector<int>{1, 2, 1, 3, 1, 4}));
}

TEST(Cdt, OverlappingSegmentsOfDifferentEdgesAreFound)
{
    const ErrorCode code = ErrorCode::Crossing;
    EXPECT_EQ(edgesOf(code, {{0, 0}, {1, 0}, {1, 1}}, {{0, 1, 3}, {1, 0, 4}}),
              (std::vector<int>{3, 4}));
    // (0,0)-(3,0) covers (1,0)-(2,0)
    EXPECT_EQ(edgesOf(code, {{0, 0}, {3, 0}, {1, 0}, {2, 0}, {1, 1}}, {{2, 3, 8}, {0, 1, 9}}),
              (std::vector<int>{8, 9}));
}

/// A square of 10 x 10 with layers of these materials, from below. Their sides, the edges 1, 2...,
/// start in the middle of the left side as one, and are parabolas that get apart from there.
struct Layers {
    static constexpr double HEIGHT = 1e-10; ///< of a layer at x = 1
    std::vector<Vec2> points{{0, 0}, {0, -5}, {10, -5}, {10, 5}, {0, 5}};
    std::vector<Segment> segments;

    explicit Layers(const std::vector<int>& materials)
    {
        const int below = materials.front(), above = materials.back();
        segments = {
            {0, 1, 0, 1, below}, {1, 2, 0, 1, below}, {3, 4, 0, 1, above}, {4, 0, 0, 1, above}};
        int corner = 2; // the last point at the right
        for (int k = 0; k < int(materials.size()); ++k) {
            const int mat = materials[k],
                      next = k + 1 < int(materials.size()) ? materials[k + 1] : 0;
            const bool isLast = k + 1 == int(materials.size());
            for (int x = 1; x <= 10 && !isLast; ++x) {
                const int from = x == 1 ? 0 : int(points.size()) - 1;
                points.push_back({double(x), k * HEIGHT * x * x});
                segments.push_back(
                    {from, int(points.size()) - 1, k + 1, (next != 0) - (mat != 0), next, mat});
            }
            const int end = isLast ? 3 : int(points.size()) - 1;
            if (mat != 0) segments.push_back({corner, end, 0, 1, mat});
            corner = end;
        }
    }
};

TEST(Cdt, LayersThinnerThanTheToleranceVanish)
{
    const double part = Layers::HEIGHT * 335; // of a layer, from x = 0 to 10
    for (const std::vector<int>& materials : {std::vector<int>{1, 2, 3},
                                              {1, 2, 1},
                                              {3, 1, 2, 1, 3},
                                              {1, 2, 3, 4, 5, 6},
                                              {1, 2, 1, 2}}) {
        SCOPED_TRACE(materials.size());
        const Layers layers(materials);
        std::map<int, double> expected;
        for (std::size_t k = 0; k < materials.size(); ++k)
            expected[materials[k]] += k == 0 || k + 1 == materials.size() ? 50 : part;
        for (const double tolerance : {0.0, 1e-12, 1e-10, 1e-9, 2e-9}) {
            SCOPED_TRACE(tolerance);
            Cdt mesh(layers.points, layers.segments, tolerance);
            EXPECT_EQ(defects(mesh), "");
            mesh.carve(Interior::Oriented);
            EXPECT_EQ(defects(mesh), "");
            std::map<int, double> found;
            for (const Triangle& t : mesh.T)
                found[t.mat] +=
                    0.5 * cross(mesh.P[t.v[1]] - mesh.P[t.v[0]], mesh.P[t.v[2]] - mesh.P[t.v[0]]);
            ASSERT_EQ(found.size(), expected.size());
            for (const auto& [mat, area] : expected) EXPECT_NEAR(found[mat], area, 0.2 * area);
        }
    }
}

TEST(Cdt, GapsThinnerThanTheTolerance)
{
    // It must be known that there is a gap between the regions. They could also overlap.
    const Layers layers({1, 0, 2});
    Cdt mesh(layers.points, layers.segments, 1e-9, true);
    EXPECT_EQ(defects(mesh), "");
    mesh.carve(Interior::Oriented);
    EXPECT_EQ(defects(mesh), "");
    EXPECT_LT(area(mesh), 100);
    EXPECT_NEAR(area(mesh), 100, 1e-6);
    EXPECT_THROW(Cdt(layers.points, layers.segments, 1e-9), Error);
}

TEST(Cdt, LayersThatVanishEverywhereAreFound)
{
    // Between two edges with the same ends there is a layer, but no triangle is left of it.
    const std::vector<Vec2> square{{0, 0}, {4, 0}, {4, 4}, {0, 4}};
    std::vector<Segment> segments;
    for (const Segment& s : ring(4)) segments.push_back({s.a, s.b, 5, 1});
    segments.push_back({0, 2, 1, 0, 2, 1}); // below the layer, which is made of material 2
    segments.push_back({0, 2, 2, 0, 3, 2}); // above it
    EXPECT_EQ(edgesOf(ErrorCode::Crossing, square, segments), (std::vector<int>{2, 1}));
    // The regions touch, but nothing is said about a layer between them.
    segments[4].matLeft = segments[5].matRight = 0;
    EXPECT_EQ(edgesOf(ErrorCode::Crossing, square, segments), (std::vector<int>{1, 2}));
}

TEST(Cdt, OneEdgeUsedInBothDirectionsBecomesASlit)
{
    // A square with a slit from the corner to the middle and back.
    Cdt mesh({{0, 0}, {2, 0}, {2, 2}, {0, 2}, {1, 1}},
             {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 4}, {4, 0}});
    mesh.carve(Interior::Oriented);
    EXPECT_EQ(defects(mesh), "");
    EXPECT_DOUBLE_EQ(area(mesh), 4);
    int sides = 0;
    for (const Triangle& t : mesh.T)
        for (const int s : t.s)
            if (s != NONE && mesh.S[s].side == 0) ++sides;
    EXPECT_EQ(sides, 2);
}

TEST(Cdt, CarveKeepsTheLeftOfTheLoops)
{
    // Square with a square hole: outer loop counter-clockwise, hole clockwise.
    const std::vector<Vec2> points{{0, 0}, {4, 0}, {4, 4}, {0, 4}, {1, 1}, {1, 3}, {3, 3}, {3, 1}};
    std::vector<Segment> segments = ring(4);
    for (const Segment& s : ring(4)) segments.push_back({s.a + 4, s.b + 4, 1});
    Cdt mesh(points, segments);
    mesh.carve(Interior::Oriented);
    EXPECT_EQ(defects(mesh), "");
    EXPECT_DOUBLE_EQ(area(mesh), 12);
    EXPECT_EQ(mesh.P.size(), points.size()); // the large triangle around everything is gone

    // The same hole given backwards, with side = -1.
    for (std::size_t s = 4; s < 8; ++s) segments[s] = {segments[s].b, segments[s].a, 1, -1};
    Cdt same(points, segments);
    same.carve(Interior::Oriented);
    EXPECT_DOUBLE_EQ(area(same), 12);
}

TEST(Cdt, CarveRejectsLoopsThatRunTheWrongWay)
{
    std::vector<Vec2> points{{0, 0}, {4, 0}, {4, 4}, {0, 4}, {1, 1}, {3, 1}, {3, 3}, {1, 3}};
    std::vector<Segment> segments = ring(4);
    // The inner loop runs counter-clockwise too.
    for (const Segment& s : ring(4)) segments.push_back({s.a + 4, s.b + 4, 1});
    EXPECT_EQ(edgesOf(ErrorCode::WrongLoops, points, segments), std::vector<int>{1});

    // A clockwise loop outside: the hole has left the domain.
    points = {{0, 0}, {1, 0}, {1, 1}, {0, 1}, {5, 5}, {5, 6}, {6, 6}, {6, 5}};
    EXPECT_EQ(edgesOf(ErrorCode::WrongLoops, points, segments), std::vector<int>{1});
}

TEST(Cdt, EvenOddIgnoresDirectionsAndFixesThem)
{
    // Square, hole, island in the hole; every segment has a random direction.
    std::vector<Vec2> points;
    std::vector<Segment> segments;
    std::mt19937 random(5);
    for (const double r : {3.0, 2.0, 1.0}) {
        const int first = int(points.size());
        for (const Vec2 p : {Vec2{-r, -r}, Vec2{r, -r}, Vec2{r, r}, Vec2{-r, r}})
            points.push_back(p);
        for (const Segment& s : ring(4))
            segments.push_back(random() % 2 ? Segment{first + s.a, first + s.b}
                                            : Segment{first + s.b, first + s.a});
    }
    Cdt mesh(points, segments);
    mesh.carve(Interior::EvenOdd);
    EXPECT_EQ(defects(mesh), "");
    EXPECT_DOUBLE_EQ(area(mesh), 36 - 16 + 4);
    for (const Triangle& t : mesh.T)
        for (int i = 0; i < 3; ++i)
            if (t.s[i] != NONE) {
                EXPECT_EQ(mesh.S[t.s[i]].a, t.v[next(i)]);
                EXPECT_EQ(mesh.S[t.s[i]].side, 1);
            }
}

TEST(Cdt, InsertRefusesAPointBehindASegment)
{
    // An L-shape. The inner corner hides the right arm from the upper one.
    Cdt mesh({{0, 0}, {4, 0}, {4, 1}, {1, 1}, {1, 4}, {0, 4}}, ring(6));
    mesh.carve(Interior::Oriented);
    int upper = NONE;
    for (int t = 0; t < int(mesh.T.size()); ++t)
        for (const int v : mesh.T[t].v)
            if (v == 4) upper = t;
    const std::vector<Vec2> before = mesh.P;
    EXPECT_EQ(mesh.insert({1.5, 2}, upper), NONE); // outside the domain, across segment 3-4
    EXPECT_EQ(mesh.insert({1, 2}, upper), NONE);   // exactly on it
    EXPECT_EQ(mesh.P.size(), before.size());
    EXPECT_EQ(defects(mesh), "");
    EXPECT_NE(mesh.insert({0.5, 2.5}, upper), NONE);
    EXPECT_EQ(defects(mesh), "");
    EXPECT_DOUBLE_EQ(area(mesh), 7);
}

TEST(Cdt, FindEdge)
{
    // A wheel of very many triangles. Looking at all of them each time would take minutes.
    constexpr int n = 200000;
    std::vector<Vec2> points;
    for (int k = 0; k < n; ++k)
        points.push_back({std::cos(2 * PI * k / n), std::sin(2 * PI * k / n)});
    points.push_back({0, 0});
    Cdt mesh(points, ring(n));
    mesh.carve(Interior::Oriented);
    const double seconds = secondsOf([&] {
        for (int k = 0; k < n; ++k)
            for (const auto& [a, b] : {std::pair{k, n}, {n, k}, {k, (k + 1) % n}}) {
                const Side e = mesh.findEdge(a, b);
                ASSERT_NE(e.t, NONE);
                const Triangle& t = mesh.T[e.t];
                ASSERT_EQ(std::minmax(t.v[next(e.i)], t.v[prev(e.i)]), std::minmax(a, b));
            }
        for (int k = 0; k < n; ++k) ASSERT_EQ(mesh.findEdge(k, (k + 2) % n).t, NONE);
    });
    EXPECT_LT(seconds, PATIENCE);
}

TEST(Cdt, RebuildAfterTheAxesWereScaled)
{
    // A square with two materials and a hole, one of the corners twice, and a point outside.
    std::vector<Vec2> points{{0, 0},     {1, 0}, {1, 1}, {0, 1},   {0.6, 0.6}, {0.8, 0.6},
                             {0.7, 0.8}, {0, 0}, {5, 5}, {0.5, 0}, {0.5, 1}};
    std::vector<Segment> segments{{0, 9, 1, 1, 1}, {9, 1, 1},    {1, 2, 2}, {2, 10, 3, 1, 2},
                                  {10, 3, 3},      {3, 0, 4},    {4, 6, 5}, {6, 5, 5},
                                  {5, 4, 5},       {9, 10, 6, 0}};
    std::mt19937 random(8);
    std::uniform_real_distribution<double> u(0.01, 0.99);
    for (int k = 0; k < 500; ++k) {
        const Vec2 x{u(random), u(random)};
        if (x.x < 0.59 || x.y < 0.59) points.push_back(x);
    }
    Cdt mesh(points, segments);
    mesh.carve(Interior::Oriented);
    const auto areas = [&] {
        std::map<int, double> sum;
        for (const Triangle& t : mesh.T)
            sum[t.mat] +=
                0.5 * cross(mesh.P[t.v[1]] - mesh.P[t.v[0]], mesh.P[t.v[2]] - mesh.P[t.v[0]]);
        return sum;
    };
    const Cdt before = mesh;
    const std::map<int, double> old = areas();
    ASSERT_EQ(old.size(), 2u);
    for (Vec2& x : mesh.P) x.y *= 256;
    EXPECT_EQ(defects(mesh).substr(0, 12), "not Delaunay");
    mesh.rebuild();

    EXPECT_EQ(defects(mesh), "");
    EXPECT_EQ(mesh.T.size(), before.T.size());
    for (const auto& [mat, area] : areas()) EXPECT_NEAR(area, 256 * old.at(mat), 1e-9);
    ASSERT_EQ(mesh.P.size(), points.size());
    for (int v = 0; v < int(points.size()); ++v)
        EXPECT_EQ(mesh.v2t[v] == NONE, before.v2t[v] == NONE) << v;
    std::multiset<int> lines, linesBefore;
    for (const Triangle& t : mesh.T) lines.insert(t.s.begin(), t.s.end());
    for (const Triangle& t : before.T) linesBefore.insert(t.s.begin(), t.s.end());
    EXPECT_EQ(lines, linesBefore);
}

TEST(Cdt, SortOnlyChangesTheNumbers)
{
    // Two squares, one of the corners twice, and many points in any order.
    std::vector<Vec2> points{{0, 0}, {1, 0}, {1, 1}, {0, 1}, {2, 0},
                             {3, 0}, {3, 1}, {2, 1}, {0, 0}};
    std::vector<Segment> segments = ring(4);
    for (const Segment& s : ring(4)) segments.push_back({s.a + 4, s.b + 4});
    const int first = int(points.size());
    std::mt19937 random(8);
    std::uniform_real_distribution<double> u(0.01, 0.99);
    for (int k = 0; k < 2000; ++k) points.push_back({u(random) + (k % 3 == 0 ? 2 : 0), u(random)});
    Cdt mesh(points, segments);
    mesh.carve(Interior::Oriented);
    const auto trianglesOf = [](const Cdt& m) { // each one starts at its lowest and leftmost corner
        std::set<std::array<std::pair<double, double>, 3>> all;
        for (const Triangle& t : m.T) {
            std::array<std::pair<double, double>, 3> c;
            for (int i = 0; i < 3; ++i) c[i] = {m.P[t.v[i]].y, m.P[t.v[i]].x};
            std::rotate(c.begin(), std::min_element(c.begin(), c.end()), c.end());
            all.insert(c);
        }
        return all;
    };
    const auto farApart = [](const Cdt& m) { // how many neighbours have very different numbers
        int count = 0;
        for (int t = 0; t < int(m.T.size()); ++t)
            for (const int n : m.T[t].n) count += n != NONE && std::abs(n - t) > 200;
        return count;
    };
    const Cdt before = mesh;
    const std::vector<int> old = mesh.sort(first);

    EXPECT_EQ(defects(mesh), "");
    EXPECT_EQ(trianglesOf(mesh), trianglesOf(before));
    EXPECT_GT(farApart(before), 1000);
    EXPECT_EQ(farApart(mesh), 0);
    ASSERT_EQ(old.size(), points.size());
    EXPECT_EQ(std::set<int>(old.begin(), old.end()).size(), points.size());
    for (int v = 0; v < int(old.size()); ++v) {
        if (v < first) {
            EXPECT_EQ(old[v], v);
        }
        EXPECT_EQ(mesh.P[v].x, points[old[v]].x);
        EXPECT_EQ(mesh.P[v].y, points[old[v]].y);
        EXPECT_EQ(mesh.v2t[v] == NONE, before.v2t[old[v]] == NONE);
    }
}

TEST(Cdt, RestoreDelaunayRepairsMovedVertices)
{
    std::vector<Vec2> points{{0, 0}, {10, 0}, {10, 10}, {0, 10}};
    std::mt19937 random(6);
    std::uniform_real_distribution<double> u(1, 9), move(-0.02, 0.02);
    for (int k = 0; k < 400; ++k) points.push_back({u(random), u(random)});
    Cdt mesh(points, ring(4));
    mesh.carve(Interior::Oriented);
    int moved = 0;
    for (std::size_t v = 4; v < mesh.P.size(); ++v) {
        const Vec2 old = mesh.P[v];
        mesh.P[v] = old + Vec2{move(random), move(random)};
        for (const Triangle& t : mesh.T) // undo what would turn a triangle over
            if (orient(mesh.P[t.v[0]], mesh.P[t.v[1]], mesh.P[t.v[2]]) <= 0) mesh.P[v] = old;
        moved += mesh.P[v].x != old.x;
    }
    ASSERT_GT(moved, 200);
    ASSERT_EQ(defects(mesh).substr(0, 12), "not Delaunay");
    mesh.restoreDelaunay();
    EXPECT_EQ(defects(mesh), "");
}

} // namespace
