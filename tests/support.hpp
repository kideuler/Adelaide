// Shapes and checks shared by the tests.
#pragma once

#include "adelaide/adelaide.hpp"
#include "cdt.hpp"
#include "stop.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <ctime>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace adelaide {

constexpr double PI = 3.14159265358979323846;

inline double length(Point3 a, Point3 b) { return std::hypot(b.x - a.x, b.y - a.y, b.z - a.z); }

// ---- Shapes ----

/// Joins the points to a closed loop.
inline void addLoop(Mesh1D& mesh, const std::vector<Point3>& points, int edge = 0)
{
    const int first = int(mesh.points.size()), n = int(points.size());
    mesh.points.insert(mesh.points.end(), points.begin(), points.end());
    for (int k = 0; k < n; ++k) mesh.segments.push_back({first + k, first + (k + 1) % n, edge});
}

inline std::vector<Point3> reversed(std::vector<Point3> points)
{
    std::reverse(points.begin(), points.end());
    return points;
}

inline std::vector<Point3> box(double x0, double y0, double x1, double y1)
{
    return {{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}};
}

/// n points on a circle, counter-clockwise.
inline std::vector<Point3> circle(double x, double y, double r, int n, double phase = 0)
{
    std::vector<Point3> points;
    for (int k = 0; k < n; ++k)
        points.push_back(
            {x + r * std::cos(phase + 2 * PI * k / n), y + r * std::sin(phase + 2 * PI * k / n)});
    return points;
}

inline double polygonArea(int n, double r) { return 0.5 * n * r * r * std::sin(2 * PI / n); }

/// Joins the points by a line inside the domain, with these materials on either side.
inline void addInterface(Mesh1D& mesh, const std::vector<Point3>& points, int matLeft, int matRight,
                         bool closed = false, int edge = 1)
{
    const int first = int(mesh.points.size()), n = int(points.size());
    mesh.points.insert(mesh.points.end(), points.begin(), points.end());
    for (int k = 0; k + 1 < n + closed; ++k)
        mesh.segments.push_back({first + k, first + (k + 1) % n, edge, 0, matLeft, matRight});
}

/// Closed loops whose long sides are cut into pieces of at most h.
inline Mesh1D loops(const std::vector<std::vector<Point3>>& all, double h)
{
    Mesh1D mesh;
    for (const auto& points : all) addLoop(mesh, points);
    return splitLongSegments(mesh, h);
}

/// Puts a shape into a slanted plane, in which every coordinate gets rounded.
inline Point3 tilt(Point3 p) { return {0.6 * p.x + 0.48 * p.y, 0.8 * p.y, 0.8 * p.x - 0.36 * p.y}; }
constexpr Point3 TILTED{-0.64, 0.6, 0.48}; ///< its normal

inline Mesh1D tilt(Mesh1D mesh)
{
    for (Point3& p : mesh.points) p = tilt(p);
    return mesh;
}

// ---- Checks on the result ----

struct Quality {
    double minAngle = 180, meanEdge = 0; // degrees; in the unit of the mesh
};

inline Quality measure(const TriMesh& mesh)
{
    Quality q;
    for (const auto& t : mesh.triangles)
        for (int i = 0; i < 3; ++i) {
            const Point3 o = mesh.points[t[i]], a = mesh.points[t[(i + 1) % 3]],
                         b = mesh.points[t[(i + 2) % 3]];
            const double A = length(o, a), B = length(o, b), C = length(a, b);
            q.minAngle = std::min(
                q.minAngle,
                std::acos(std::clamp((A * A + B * B - C * C) / (2 * A * B), -1.0, 1.0)) * 180 / PI);
            q.meanEdge += C / (3 * double(mesh.triangles.size()));
        }
    return q;
}

/// The area that each material covers.
inline std::map<int, double> areas(const TriMesh& mesh)
{
    std::map<int, double> sum;
    for (std::size_t t = 0; t < mesh.triangles.size(); ++t) {
        const auto [i, j, k] = mesh.triangles[t];
        const Point3 a = mesh.points[i], b = mesh.points[j], c = mesh.points[k];
        const Point3 u{b.x - a.x, b.y - a.y, b.z - a.z}, v{c.x - a.x, c.y - a.y, c.z - a.z};
        sum[mesh.matID.at(t)] +=
            0.5 * std::hypot(u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x);
    }
    return sum;
}

inline double areaOf(const TriMesh& mesh)
{
    double sum = 0;
    for (const auto& [mat, area] : areas(mesh)) sum += area;
    return sum;
}

/// Whether the meshes are the same up to the last bit.
inline bool isSame(const TriMesh& a, const TriMesh& b)
{
    const auto isEqual = [](Point3 p, Point3 q) { return p.x == q.x && p.y == q.y && p.z == q.z; };
    return a.triangles == b.triangles &&
           std::equal(a.points.begin(), a.points.end(), b.points.begin(), b.points.end(), isEqual);
}

/// Several threads that do this at the same time must all get the same mesh as one.
template <class Run>
void checkThreads(const Run& run)
{
    const auto expected = run();
    std::array<decltype(run()), 4> meshes;
    std::vector<std::thread> threads;
    for (auto& mesh : meshes) threads.emplace_back([&run, &mesh] { mesh = run(); });
    for (std::thread& t : threads) t.join();
    for (const auto& mesh : meshes) EXPECT_TRUE(isSame(mesh, expected));
}

/// Runs this, which must fail with this code and a message that says this, too.
template <class Run>
void expectError(ErrorCode code, const std::string& text, const Run& run)
{
    SCOPED_TRACE(text);
    try {
        run();
        ADD_FAILURE() << "nothing was thrown";
    } catch (const Error& e) {
        EXPECT_EQ(e.code(), code) << e.what();
        EXPECT_NE(std::string(e.what()).find(text), std::string::npos) << e.what();
    }
}

/// Runs this again and again, and stops it at another check each time. That must always be the end,
/// with this error and no other. A run that nobody stops must have the same mesh as ever.
template <class Run>
void checkStops(const Run& run)
{
    const auto expected = run();
    int checks = 0, last = 0; // so far, and the one at which to stop
    const std::function<bool()> shouldStop = [&] { return ++checks == last; };
    const auto runWithChecks = [&] {
        checks = 0;
        const detail::StopGuard guard(shouldStop, std::chrono::milliseconds(0));
        return run();
    };
    EXPECT_TRUE(isSame(runWithChecks(), expected));
    const int all = checks;
    EXPECT_GT(all, 100);
    for (last = 1; last <= all; last += 1 + last / 10) {
        try {
            runWithChecks();
            ADD_FAILURE() << "check " << last << " of " << all << " did not stop the run";
        } catch (const Error& e) {
            EXPECT_EQ(e.code(), ErrorCode::Stopped);
            EXPECT_STREQ(e.what(), "stopped, because shouldStop returned true");
        }
    }
}

/// Checks that the edges of an error are those of its segments, which are some of these.
inline void checkSegments(const Error& e, const std::vector<Segment>& segments)
{
    ASSERT_EQ(e.segments().size(), e.edges().size()) << e.what();
    for (std::size_t k = 0; k < e.segments().size(); ++k)
        EXPECT_EQ(segments.at(e.segments()[k]).edge, e.edges()[k]) << e.what();
}

/// The CPU time in seconds that this takes.
template <class Run>
double secondsOf(const Run& run)
{
    const std::clock_t start = std::clock();
    run();
    return double(std::clock() - start) / CLOCKS_PER_SEC;
}

/// The limit in seconds for shapes that once took minutes. They take about one second at most, but
/// debug builds and sanitizers are much slower.
#if defined(NDEBUG) && !defined(__SANITIZE_ADDRESS__) && !defined(__SANITIZE_THREAD__)
constexpr double PATIENCE = 10;
#else
constexpr double PATIENCE = 200;
#endif

/// From now on, only so many allocations succeed, or all of them if this is negative.
extern std::atomic<long> allocationsLeft; // in memory.cpp

constexpr int ANY = 1 << 30;

/// Everything that must hold for any mesh. `euler` is V - E + T: 1 per part, minus 1 per hole.
inline void checkMesh(const TriMesh& mesh, double area, int euler, Point3 normal = {0, 0, 1})
{
    SCOPED_TRACE("checkMesh");
    ASSERT_FALSE(mesh.triangles.empty());

    // Triangles face the normal and add up to the domain.
    std::map<std::pair<int, int>, int> triangleAt; // the one on the left of each directed edge
    std::set<int> used;
    double sum = 0;
    for (std::size_t k = 0; k < mesh.triangles.size(); ++k) {
        const std::array<int, 3>& t = mesh.triangles[k];
        const Point3 a = mesh.points.at(t[0]), b = mesh.points.at(t[1]), c = mesh.points.at(t[2]);
        const Point3 u{b.x - a.x, b.y - a.y, b.z - a.z}, v{c.x - a.x, c.y - a.y, c.z - a.z};
        const double signedArea =
            0.5 * ((u.y * v.z - u.z * v.y) * normal.x + (u.z * v.x - u.x * v.z) * normal.y +
                   (u.x * v.y - u.y * v.x) * normal.z);
        ASSERT_GT(signedArea, 0);
        sum += signedArea;
        for (int i = 0; i < 3; ++i) {
            used.insert(t[i]);
            ASSERT_TRUE(triangleAt.emplace(std::pair(t[i], t[(i + 1) % 3]), int(k)).second)
                << "edge " << t[i] << "-" << t[(i + 1) % 3] << " is used twice";
        }
    }
    EXPECT_NEAR(sum, area, 1e-9 * area);
    EXPECT_EQ(used.size(), mesh.points.size()) << "there are unused points";

    // Every edge has two triangles, or one if it is on the boundary, and then it is a segment.
    // Only at a segment can the material change.
    ASSERT_EQ(mesh.matID.size(), mesh.triangles.size());
    std::map<std::pair<int, int>, int> segments; // -> |side|
    for (const Segment& s : mesh.segments)
        ASSERT_TRUE(segments.emplace(std::minmax(s.a, s.b), std::abs(s.side)).second);
    int edges = 0;
    for (const auto& [e, t] : triangleAt) {
        const auto other = triangleAt.find({e.second, e.first});
        const auto s = segments.find(std::minmax(e.first, e.second));
        if (e.first < e.second || other == triangleAt.end()) ++edges;
        if (other == triangleAt.end()) {
            ASSERT_TRUE(s != segments.end() && s->second == 1) << "the boundary has a gap";
        } else if (s == segments.end()) {
            ASSERT_EQ(mesh.matID[t], mesh.matID[other->second]) << "an interface has a gap";
        }
    }
    for (const Segment& s : mesh.segments) {
        const auto left = triangleAt.find({s.a, s.b}), right = triangleAt.find({s.b, s.a});
        const bool isLeft = left != triangleAt.end(), isRight = right != triangleAt.end();
        ASSERT_EQ(isLeft, s.side >= 0) << "segment " << s.a << "-" << s.b;
        ASSERT_EQ(isRight, s.side <= 0) << "segment " << s.a << "-" << s.b;
        ASSERT_EQ(s.matLeft, isLeft ? mesh.matID[left->second] : 0);
        ASSERT_EQ(s.matRight, isRight ? mesh.matID[right->second] : 0);
    }
    if (euler != ANY) {
        EXPECT_EQ(int(mesh.points.size()) - edges + int(mesh.triangles.size()), euler);
    }
}

/// The points of the 1D mesh come first in the result, in their old order and untouched.
inline void checkSource(const Mesh1D& boundary, const TriMesh& mesh)
{
    SCOPED_TRACE("checkSource");
    ASSERT_EQ(mesh.source.size(), mesh.points.size());
    for (std::size_t v = 0; v < mesh.points.size(); ++v) {
        const int k = mesh.source[v];
        if (v > 0) {
            ASSERT_TRUE(k == -1 || (mesh.source[v - 1] != -1 && mesh.source[v - 1] < k));
        }
        if (k == -1) continue;
        const Point3 p = mesh.points[v], q = boundary.points.at(k);
        ASSERT_TRUE(p.x == q.x && p.y == q.y && p.z == q.z) << "point " << k << " has moved";
    }
}

inline void checkMesh(const Mesh1D& boundary, const TriMesh& mesh, double area, int euler,
                      Point3 normal = {0, 0, 1})
{
    checkSource(boundary, mesh);
    checkMesh(mesh, area, euler, normal);
}

/// Every segment of the 1D mesh is an edge of the mesh, with the materials that it names on
/// either side. Not for a 1D mesh in which a point lies on a segment: that one is split.
inline void checkConformity(const Mesh1D& boundary, const TriMesh& mesh)
{
    SCOPED_TRACE("checkConformity");
    const auto key = [](Point3 p) { return std::array<double, 3>{p.x, p.y, p.z}; };
    std::map<std::array<double, 3>, int> pointAt;
    for (std::size_t v = 0; v < mesh.points.size(); ++v)
        ASSERT_TRUE(pointAt.emplace(key(mesh.points[v]), int(v)).second);
    std::map<std::pair<int, int>, int> matAt; // on the left of each directed edge
    for (std::size_t t = 0; t < mesh.triangles.size(); ++t)
        for (int i = 0; i < 3; ++i)
            matAt[{mesh.triangles[t][i], mesh.triangles[t][(i + 1) % 3]}] = mesh.matID.at(t);

    for (const Segment& s : boundary.segments) {
        const auto a = pointAt.find(key(boundary.points[s.a]));
        const auto b = pointAt.find(key(boundary.points[s.b]));
        ASSERT_TRUE(a != pointAt.end() && b != pointAt.end()) << "a point is missing";
        const auto left = matAt.find({a->second, b->second});
        const auto right = matAt.find({b->second, a->second});
        ASSERT_TRUE(left != matAt.end() || right != matAt.end()) << "a segment is not an edge";
        if (s.side >= 0) {
            ASSERT_NE(left, matAt.end());
        }
        if (s.side <= 0) {
            ASSERT_NE(right, matAt.end());
        }
        if (s.matLeft != 0) {
            ASSERT_EQ(left->second, s.matLeft);
        }
        if (s.matRight != 0) {
            ASSERT_EQ(right->second, s.matRight);
        }
    }
}

/// mesh.h must not grow with more than this slope, times `tolerance`.
inline void checkGrowth(const TriMesh& mesh, double slope, double tolerance = 1)
{
    SCOPED_TRACE("checkGrowth");
    ASSERT_EQ(mesh.h.size(), mesh.points.size());
    for (const auto& t : mesh.triangles)
        for (int i = 0; i < 3; ++i) {
            const int a = t[i], b = t[(i + 1) % 3];
            const double edge = length(mesh.points[a], mesh.points[b]);
            const double least = std::min(mesh.h[a], mesh.h[b]);
            // The nearest place that was looked at may be one step farther away.
            EXPECT_LE(std::max(mesh.h[a], mesh.h[b]),
                      tolerance * (1.1 * least + slope * (edge + least)));
        }
}

/// The edges must be about as long as mesh.h, and that must not grow with more than this slope.
inline void checkSizes(const TriMesh& mesh, double slope)
{
    checkGrowth(mesh, slope);
    SCOPED_TRACE("checkSizes");
    double sum = 0;
    for (const auto& t : mesh.triangles)
        for (int i = 0; i < 3; ++i) {
            const int a = t[i], b = t[(i + 1) % 3];
            const double edge = length(mesh.points[a], mesh.points[b]);
            const double least = std::min(mesh.h[a], mesh.h[b]);
            const double most = std::max(mesh.h[a], mesh.h[b]);
            EXPECT_GT(edge, 0.4 * most);
            EXPECT_LT(edge, 1.7 * least + 0.5 * slope * edge);
            sum += edge / (0.5 * (least + most));
        }
    EXPECT_NEAR(sum / (3 * double(mesh.triangles.size())), 0.96, 0.05);
    EXPECT_GT(measure(mesh).minAngle, 25);
}

// ---- Checks on the triangulation behind it ----

namespace detail {

/// What is wrong with a triangulation, or nothing.
inline std::string defects(const Cdt& m)
{
    for (int t = 0; t < int(m.T.size()); ++t) {
        const Triangle& tri = m.T[t];
        const Vec2 p = m.P[tri.v[0]], q = m.P[tri.v[1]], r = m.P[tri.v[2]];
        const std::string here = " at triangle " + std::to_string(t);
        if (orient(p, q, r) <= 0) return "flat or turned over" + here;
        for (int i = 0; i < 3; ++i) {
            const int a = tri.v[next(i)], b = tri.v[prev(i)], u = tri.n[i], s = tri.s[i];
            if (s != NONE && std::minmax(m.S[s].a, m.S[s].b) != std::minmax(a, b))
                return "wrong segment" + here;
            if (u == NONE) continue;
            const Triangle& other = m.T[u];
            int back = -1;
            for (int j = 0; j < 3; ++j)
                if (other.v[next(j)] == b && other.v[prev(j)] == a) back = j;
            if (back < 0 || other.n[back] != t) return "neighbours disagree" + here;
            if (other.s[back] != s) return "segment on one side only" + here;
            if (s == NONE && other.mat != tri.mat) return "material without an end" + here;
            if (s == NONE && incircle(p, q, r, m.P[other.v[back]]) > 0)
                return "not Delaunay" + here;
        }
    }
    for (int v = 0; v < int(m.P.size()); ++v) {
        if (m.v2t[v] == NONE) continue;
        const auto& c = m.T.at(m.v2t[v]).v;
        if (std::find(c.begin(), c.end(), v) == c.end())
            return "wrong v2t of vertex " + std::to_string(v);
    }
    return "";
}

} // namespace detail
} // namespace adelaide
