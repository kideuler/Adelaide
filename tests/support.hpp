// Shapes and checks shared by the tests.
#pragma once

#include "adelaide/adelaide.hpp"
#include "cdt.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <string>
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

inline std::vector<Point3> rectangle(double x0, double y0, double x1, double y1)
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

/// Closed loops whose long sides are cut into pieces of at most h.
inline Mesh1D loops(const std::vector<std::vector<Point3>>& all, double h)
{
    Mesh1D mesh;
    for (const auto& points : all) addLoop(mesh, points);
    return splitLongSegments(mesh, h);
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

/// Everything that must hold for any mesh. `euler` is V - E + T: 1 per part, minus 1 per hole.
inline void checkMesh(const TriMesh& mesh, double area, int euler, Point3 normal = {0, 0, 1})
{
    SCOPED_TRACE("checkMesh");
    ASSERT_FALSE(mesh.triangles.empty());

    // Triangles face the normal and add up to the domain.
    std::map<std::pair<int, int>, int> directed;
    std::set<int> used;
    double sum = 0;
    for (const auto& t : mesh.triangles) {
        const Point3 a = mesh.points.at(t[0]), b = mesh.points.at(t[1]), c = mesh.points.at(t[2]);
        const Point3 u{b.x - a.x, b.y - a.y, b.z - a.z}, v{c.x - a.x, c.y - a.y, c.z - a.z};
        const double signedArea =
            0.5 * ((u.y * v.z - u.z * v.y) * normal.x + (u.z * v.x - u.x * v.z) * normal.y +
                   (u.x * v.y - u.y * v.x) * normal.z);
        ASSERT_GT(signedArea, 0);
        sum += signedArea;
        for (int i = 0; i < 3; ++i) {
            used.insert(t[i]);
            ++directed[{t[i], t[(i + 1) % 3]}];
        }
    }
    EXPECT_NEAR(sum, area, 1e-9 * area);
    EXPECT_EQ(used.size(), mesh.points.size()) << "there are unused points";

    // Every edge has two triangles, or one if it is on the boundary, and then it is a segment.
    std::map<std::pair<int, int>, int> segments; // -> |w|
    for (const Segment& s : mesh.segments)
        ASSERT_TRUE(segments.emplace(std::minmax(s.a, s.b), std::abs(s.w)).second);
    int edges = 0;
    for (const auto& [e, count] : directed) {
        ASSERT_EQ(count, 1) << "edge " << e.first << "-" << e.second << " is used twice";
        const bool twoSided = directed.count({e.second, e.first}) > 0;
        if (e.first < e.second || !twoSided) ++edges;
        if (!twoSided) {
            const auto s = segments.find(std::minmax(e.first, e.second));
            ASSERT_TRUE(s != segments.end() && s->second == 1) << "the boundary has a gap";
        }
    }
    for (const Segment& s : mesh.segments) {
        const int sides = int(directed.count({s.a, s.b}) + directed.count({s.b, s.a}));
        ASSERT_EQ(sides, s.w == 0 ? 2 : 1) << "segment " << s.a << "-" << s.b;
        if (s.w != 0) {
            ASSERT_EQ(directed.count({s.a, s.b}), s.w == 1 ? 1u : 0u) << "wrong side";
        }
    }
    EXPECT_EQ(int(mesh.points.size()) - edges + int(mesh.triangles.size()), euler);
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
