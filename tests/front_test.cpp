// The advancing front and the smoothing: docs/algorithm.md, sections 7 and 8.
#include "front.hpp"
#include "smooth.hpp"
#include "support.hpp"

#include <random>

using namespace adelaide;
using namespace adelaide::detail;

namespace {

/// Triangulates the boundary; the target edge length is 1.
Cdt start(const Mesh1D& boundary)
{
    std::vector<Vec2> points;
    for (const Point3& p : boundary.points) points.push_back({p.x, p.y});
    Cdt mesh(points, boundary.segments);
    mesh.carve(Interior::Left);
    return mesh;
}

Mesh1D plateWithHoles()
{
    Mesh1D m;
    addLoop(m, {{0, 0}, {14, 0}, {14, 5}, {8, 5}, {8, 12}, {0, 12}});
    addLoop(m, reversed(circle(4, 8, 2, 13)));
    addLoop(m, reversed(circle(11, 2.5, 1.2, 8)));
    addLoop(m, reversed(rectangle(2, 2, 5, 2.5)));
    return splitLongSegments(m, 1);
}

int count(const Cdt& mesh, const Front& front, State state)
{
    int n = 0;
    for (int t = 0; t < int(mesh.T.size()); ++t) n += front.state(t) == state;
    return n;
}

double shortestNewEdge(const Cdt& mesh, int first)
{
    double shortest = 1e300;
    for (const Triangle& t : mesh.T)
        for (int i = 0; i < 3; ++i) {
            const int a = t.v[next(i)], b = t.v[prev(i)];
            const Vec2 d = mesh.P[b] - mesh.P[a];
            if (a >= first || b >= first) shortest = std::min(shortest, std::sqrt(dot(d, d)));
        }
    return shortest;
}

TEST(Front, EveryStepLeavesAValidTriangulation)
{
    Cdt mesh = start(plateWithHoles());
    const int first = int(mesh.P.size());
    Front front(mesh, 1);
    int steps = 0;
    do {
        ASSERT_EQ(defects(mesh), "") << "after step " << steps;
        ++steps;
        ASSERT_LT(steps, 10000);
    } while (front.step());
    EXPECT_GT(int(mesh.P.size()), first + 50);
    EXPECT_EQ(count(mesh, front, State::Open), 0);
    EXPECT_EQ(count(mesh, front, State::Frozen), 0); // there is room everywhere in this shape
    for (int t = 0; t < int(mesh.T.size()); ++t)
        for (int i = 0; i < 3; ++i) EXPECT_FALSE(front.isFront(t, i));
}

TEST(Front, NewPointsKeepTheirDistance)
{
    // docs/algorithm.md, 7.4: every edge at a new vertex is at least R_LIM long, and no new
    // vertex comes into the circle that has a segment as its diameter.
    Cdt mesh = start(plateWithHoles());
    const int first = int(mesh.P.size());
    Front(mesh, 1).run();
    EXPECT_GE(shortestNewEdge(mesh, first), R_LIM * (1 - 1e-12));
    for (const Triangle& t : mesh.T)
        for (int i = 0; i < 3; ++i)
            if (t.s[i] != NONE && t.v[i] >= first) {
                const Vec2 o = mesh.P[t.v[i]];
                EXPECT_GE(dot(mesh.P[t.v[next(i)]] - o, mesh.P[t.v[prev(i)]] - o), -1e-12);
            }
}

TEST(Front, AngleBoundHoldsBeforeSmoothing)
{
    // 7.4: the angles of a finished triangle are at least asin(shortest edge / sqrt(2)).
    Cdt mesh = start(plateWithHoles());
    Front front(mesh, 1);
    front.run();
    for (int t = 0; t < int(mesh.T.size()); ++t) {
        ASSERT_EQ(front.state(t), State::Done);
        double length2[3], shortest = 1e300;
        for (int i = 0; i < 3; ++i) {
            const Vec2 d = mesh.P[mesh.T[t].v[prev(i)]] - mesh.P[mesh.T[t].v[next(i)]];
            length2[i] = dot(d, d);
            shortest = std::min(shortest, std::sqrt(length2[i]));
        }
        for (int i = 0; i < 3; ++i) {
            const double b = length2[next(i)], c = length2[prev(i)];
            const double angle = std::acos((b + c - length2[i]) / (2 * std::sqrt(b * c)));
            ASSERT_GE(angle, std::asin(shortest / std::sqrt(2)) - 1e-9);
        }
    }
}

TEST(Front, SizeDependsOnThePosition)
{
    // The boundary is fine enough everywhere.
    const auto h = [](Vec2 p) { return 1 + 0.2 * p.x; };
    Cdt mesh = start(plateWithHoles());
    Front front(mesh, h);
    front.run();
    EXPECT_EQ(defects(mesh), "");
    Cdt uniform = start(plateWithHoles());
    Front(uniform, 1).run();
    EXPECT_LT(mesh.T.size(), uniform.T.size() / 2);
    for (int t = 0; t < int(mesh.T.size()); ++t) {
        ASSERT_EQ(front.state(t), State::Done);
        const auto [v, w, z] = mesh.T[t].v;
        const Vec2 a = mesh.P[v], b = mesh.P[w], c = mesh.P[z];
        const double lengths = std::sqrt(dot(b - a, b - a) * dot(c - b, c - b) * dot(a - c, a - c));
        const double radius = lengths / (2 * cross(b - a, c - a));
        ASSERT_LE(radius, R_LIM * (h(a) + h(b) + h(c)) / 3 * (1 + 1e-8));
    }
}

TEST(Front, NarrowStripIsFrozen)
{
    // Height 0.1, with the points of the upper side shifted by half a segment: every triangle is
    // too large, and there is no room for a point.
    Mesh1D m;
    std::vector<Point3> points;
    for (int k = 0; k <= 10; ++k) points.push_back({double(k), 0});
    for (int k = 10; k >= 0; --k) points.push_back({k + 0.5, 0.1});
    addLoop(m, points);
    Cdt mesh = start(m);
    const int first = int(mesh.P.size());
    Front front(mesh, 1);
    front.run();
    EXPECT_EQ(int(mesh.P.size()), first);
    EXPECT_EQ(count(mesh, front, State::Open), 0);
    EXPECT_GT(count(mesh, front, State::Frozen), 15);
    EXPECT_EQ(defects(mesh), "");
}

TEST(Front, NothingToDoForASingleSmallTriangle)
{
    Mesh1D m;
    addLoop(m, {{0, 0}, {1, 0}, {0.5, 0.8}});
    Cdt mesh = start(m);
    Front front(mesh, 1);
    EXPECT_EQ(front.state(0), State::Done);
    EXPECT_FALSE(front.step());
}

TEST(Front, SegmentsLongerThanTheTargetAreSafe)
{
    // Outside the promise of section 7.4, but it must end with a valid mesh.
    Mesh1D m;
    addLoop(m, rectangle(0, 0, 40, 30));
    Cdt mesh = start(m);
    Front front(mesh, 1);
    front.run();
    EXPECT_EQ(defects(mesh), "");
    EXPECT_EQ(count(mesh, front, State::Open), 0);
    EXPECT_GT(count(mesh, front, State::Done), 1500);
}

TEST(Smooth, ImprovesTheMeshAndKeepsItValid)
{
    Cdt mesh = start(plateWithHoles());
    const int first = int(mesh.P.size());
    Front(mesh, 1).run();
    const auto statistics = [&mesh] {
        double sum = 0, worst = 1;
        for (const Triangle& t : mesh.T) {
            const double q = quality(mesh.P[t.v[0]], mesh.P[t.v[1]], mesh.P[t.v[2]]);
            sum += q;
            worst = std::min(worst, q);
        }
        return std::make_pair(sum / double(mesh.T.size()), worst);
    };
    const auto before = statistics();
    const std::vector<Vec2> old = mesh.P;
    smooth(mesh, first, 3);
    const auto after = statistics();
    EXPECT_EQ(defects(mesh), "");
    EXPECT_GT(after.first, before.first);
    EXPECT_GE(after.second, before.second);
    EXPECT_GT(after.first, 0.95);
    for (int v = 0; v < first; ++v)
        EXPECT_TRUE(mesh.P[v].x == old[v].x && mesh.P[v].y == old[v].y) << "vertex " << v;
}

TEST(Smooth, QualityMeasure)
{
    EXPECT_NEAR(quality({0, 0}, {1, 0}, {0.5, std::sqrt(0.75)}), 1, 1e-15);
    EXPECT_NEAR(quality({0, 0}, {0.5, std::sqrt(0.75)}, {1, 0}), -1, 1e-15);
    EXPECT_EQ(quality({0, 0}, {1, 0}, {2, 0}), 0);
}

} // namespace
