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
        mesh.carve(Interior::Left);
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
    mesh.carve(Interior::Left);
    EXPECT_EQ(defects(mesh), "");
    EXPECT_EQ(mesh.T.size(), 4u);
    EXPECT_NE(mesh.v2t[2] == NONE, mesh.v2t[4] == NONE); // one of the two is in use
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
        EXPECT_EQ(s.w, 1);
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

TEST(Cdt, OneEdgeUsedInBothDirectionsBecomesASlit)
{
    // A square with a slit from the corner to the middle and back.
    Cdt mesh({{0, 0}, {2, 0}, {2, 2}, {0, 2}, {1, 1}},
             {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 4}, {4, 0}});
    mesh.carve(Interior::Left);
    EXPECT_EQ(defects(mesh), "");
    EXPECT_DOUBLE_EQ(area(mesh), 4);
    int sides = 0;
    for (const Triangle& t : mesh.T)
        for (const int s : t.s)
            if (s != NONE && mesh.S[s].w == 0) ++sides;
    EXPECT_EQ(sides, 2);
}

TEST(Cdt, CarveKeepsTheLeftOfTheLoops)
{
    // Square with a square hole: outer loop counter-clockwise, hole clockwise.
    const std::vector<Vec2> points{{0, 0}, {4, 0}, {4, 4}, {0, 4}, {1, 1}, {1, 3}, {3, 3}, {3, 1}};
    std::vector<Segment> segments = ring(4);
    for (const Segment& s : ring(4)) segments.push_back({s.a + 4, s.b + 4, 1});
    Cdt mesh(points, segments);
    mesh.carve(Interior::Left);
    EXPECT_EQ(defects(mesh), "");
    EXPECT_DOUBLE_EQ(area(mesh), 12);
    EXPECT_EQ(mesh.P.size(), points.size()); // the large triangle around everything is gone

    // The same hole given backwards, with w = -1.
    for (std::size_t s = 4; s < 8; ++s) segments[s] = {segments[s].b, segments[s].a, 1, -1};
    Cdt same(points, segments);
    same.carve(Interior::Left);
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
                EXPECT_EQ(mesh.S[t.s[i]].w, 1);
            }
}

TEST(Cdt, InsertRefusesAPointBehindASegment)
{
    // An L-shape. The inner corner hides the right arm from the upper one.
    Cdt mesh({{0, 0}, {4, 0}, {4, 1}, {1, 1}, {1, 4}, {0, 4}}, ring(6));
    mesh.carve(Interior::Left);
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

TEST(Cdt, LocateStopsAtSegments)
{
    // Two rooms with a wall between them.
    std::vector<Vec2> points{{0, 0}, {4, 0}, {10, 0}, {10, 10}, {6, 10}, {0, 10}};
    std::mt19937 random(8);
    std::uniform_real_distribution<double> u(0.1, 9.9);
    for (int k = 0; k < 100; ++k) points.push_back({u(random), u(random)});
    std::vector<Segment> segments = ring(6);
    segments.push_back({1, 4, 0, 0});
    Cdt mesh(points, segments);
    mesh.carve(Interior::Left);
    const auto isLeft = [&](Vec2 p) { return orient({4, 0}, {6, 10}, p) > 0; };
    for (int t = 0; t < int(mesh.T.size()); ++t) {
        const auto [a, b, c] = mesh.T[t].v;
        const bool from = isLeft(1.0 / 3 * (mesh.P[a] + mesh.P[b] + mesh.P[c]));
        const Vec2 x{u(random), u(random)};
        const int found = mesh.locate(x, t);
        ASSERT_EQ(found != NONE, from == isLeft(x));
        if (found == NONE) continue;
        for (int i = 0; i < 3; ++i) {
            const auto& v = mesh.T[found].v;
            ASSERT_GE(orient(mesh.P[v[next(i)]], mesh.P[v[prev(i)]], x), 0);
        }
    }
}

TEST(Cdt, RestoreDelaunayRepairsMovedVertices)
{
    std::vector<Vec2> points{{0, 0}, {10, 0}, {10, 10}, {0, 10}};
    std::mt19937 random(6);
    std::uniform_real_distribution<double> u(1, 9), move(-0.02, 0.02);
    for (int k = 0; k < 400; ++k) points.push_back({u(random), u(random)});
    Cdt mesh(points, ring(4));
    mesh.carve(Interior::Left);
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
