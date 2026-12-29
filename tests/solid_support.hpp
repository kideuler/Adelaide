// Shapes and checks for the tests with tetrahedra.
#pragma once

#include "index.hpp"
#include "point3.hpp"
#include "predicates3.hpp"
#include "random_support.hpp"
#include "support.hpp"
#include "tets.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace adelaide {

// ---- Shapes ----

using detail::operator+;
using detail::operator-;
using detail::operator*;
using detail::NONE;

/// Adds a surface. The points of the two are not joined.
inline void add(Mesh2D& surface, const Mesh2D& other)
{
    const int first = int(surface.points.size());
    surface.points.insert(surface.points.end(), other.points.begin(), other.points.end());
    for (Facet f : other.facets) {
        f.a += first;
        f.b += first;
        f.c += first;
        surface.facets.push_back(f);
    }
}

inline Mesh2D reversed(Mesh2D surface)
{
    for (Facet& f : surface.facets) {
        std::swap(f.b, f.c);
        std::swap(f.matBehind, f.matFront);
    }
    return surface;
}

template <class Function>
Mesh2D mapped(Mesh2D surface, const Function& f)
{
    for (Point3& p : surface.points) p = f(p);
    return surface;
}

/// The surface between a polygon in the plane z = 0, which consists of counter-clockwise triangles,
/// and a copy of it above.
inline Mesh2D extruded(const std::vector<Point3>& points,
                       const std::vector<std::array<int, 3>>& triangles, double height)
{
    Mesh2D surface;
    const int n = int(points.size());
    for (const double z : {0.0, height})
        for (const Point3 p : points) surface.points.push_back({p.x, p.y, z});
    std::set<std::array<int, 2>> edges;
    for (const auto& [a, b, c] : triangles) {
        surface.facets.push_back({a, c, b, 0});
        surface.facets.push_back({n + a, n + b, n + c, 1});
        edges.insert({{a, b}, {b, c}, {c, a}});
    }
    for (const auto& [a, b] : edges) {
        if (edges.count({b, a}) > 0) continue;
        surface.facets.push_back({a, b, n + a, 2});
        surface.facets.push_back({b, n + b, n + a, 2});
    }
    return surface;
}

/// The surface of a bar with copies of a polygon in the planes with these values of z, the lowest
/// first. The polygon is counter-clockwise, and its first corner sees all others.
inline Mesh2D bar(const std::vector<Point3>& polygon, const std::vector<double>& levels)
{
    Mesh2D surface;
    const int n = int(polygon.size()), top = n * (int(levels.size()) - 1);
    for (const double z : levels)
        for (const Point3 p : polygon) surface.points.push_back({p.x, p.y, z});
    for (int k = 1; k + 1 < n; ++k) {
        surface.facets.push_back({0, k + 1, k});
        surface.facets.push_back({top, top + k, top + k + 1});
    }
    for (int first = 0; first < top; first += n)
        for (int k = 0; k < n; ++k) {
            const int a = first + k, b = first + (k + 1) % n;
            surface.facets.push_back({a, b, a + n});
            surface.facets.push_back({b, b + n, a + n});
        }
    return surface;
}

/// A square with m edges around each corner, on a circle with the radius r.
inline std::vector<Point3> roundedSquare(int m, double r)
{
    std::vector<Point3> polygon;
    for (int corner = 0; corner < 4; ++corner)
        for (int k = 0; k <= m; ++k) {
            const double angle = PI / 2 * (corner + double(k) / m);
            const double x = corner % 3 == 0 ? 1 - r : r, y = corner < 2 ? 1 - r : r;
            polygon.push_back({x + r * std::cos(angle), y + r * std::sin(angle), 0});
        }
    return polygon;
}

/// An L with m edges around its inner corner, on a circle with the radius r.
inline std::vector<Point3> roundedL(int m, double r)
{
    std::vector<Point3> polygon{{0, 0, 0}, {1, 0, 0}, {1, 0.5, 0}};
    for (int k = 0; k <= m; ++k) {
        const double angle = PI / 2 * (3 - double(k) / m), middle = 0.5 + r;
        polygon.push_back({middle + r * std::cos(angle), middle + r * std::sin(angle), 0});
    }
    polygon.insert(polygon.end(), {{0.5, 1, 0}, {0, 1, 0}});
    return polygon;
}

/// Two bars of the length 1 side by side, joined at one end. Only the outer edges of each have
/// points in between, so most triangles above and below are needles around the ends of the inner
/// edges. One bar is bent down and the other one up, with this slope.
inline Mesh2D fork(int n, double width, double gap, double height, double slope)
{
    const double across = 2 * width + gap;
    std::vector<Point3> points{{-width, 0, 0}, {-width, across, 0}};
    std::vector<std::array<int, 3>> triangles;
    std::array<int, 2> outer{}, inner{}; // the points where the bars are joined
    for (const std::size_t k : {0, 1}) {
        const auto y = [&](double part) { return k == 0 ? part : across - part; };
        const int first = int(points.size()), a = first + n + 1, b = a + 1;
        for (int i = 0; i <= n; ++i) points.push_back({double(i) / n, y(0), 0});
        points.push_back({0, y(width), 0});
        points.push_back({1, y(width), 0});
        const auto add = [&](int p, int q, int r) {
            triangles.push_back(k == 0 ? std::array{p, q, r} : std::array{p, r, q});
        };
        for (int i = 0; i < n; ++i) add(first + i, first + i + 1, i < n / 2 ? a : b);
        add(first + n / 2, b, a);
        outer[k] = first;
        inner[k] = a;
    }
    triangles.insert(triangles.end(), {{0, outer[0], inner[0]},
                                       {0, inner[0], inner[1]},
                                       {0, inner[1], outer[1]},
                                       {0, outer[1], 1}});
    return mapped(extruded(points, triangles, height), [&](Point3 p) {
        const double up = std::max(p.x, 0.0) * (2 * p.y > across ? slope : -slope);
        return Point3{p.x, p.y, p.z + up};
    });
}

/// A bar of the length 1 with n teeth on one side. Below and above, needles go from one corner on
/// the other side to all of the teeth.
inline Mesh2D comb(int n, double width, double height)
{
    std::vector<Point3> points{{0, 0, 0}, {1, 0, 0}};
    std::vector<std::array<int, 3>> triangles;
    for (int k = 0; k < n; ++k) {
        const int first = int(points.size());
        const double left = (k + 0.3) / n, right = (k + 0.7) / n;
        points.insert(
            points.end(),
            {{left, width, 0}, {right, width, 0}, {right, 2 * width, 0}, {left, 2 * width, 0}});
        if (k > 0) triangles.push_back({0, first, first - 3});
        triangles.insert(
            triangles.end(),
            {{0, first + 1, first}, {first, first + 1, first + 2}, {first, first + 2, first + 3}});
    }
    triangles.push_back({0, 1, int(points.size()) - 3});
    return extruded(points, triangles, height);
}

/// What is around a chamfer above a row of n contacts: a slanted plane with teeth like those of
/// `comb`, a wall above its long edge, and a roof on that with many points close to the needles.
/// This is not closed.
inline Mesh2D ledge(int n, double width, double rise, double depth)
{
    constexpr int PARTS = 4; // of the far edge of each piece of the roof
    const Point3 down = width / std::sqrt(5.0) * Point3{0, -1, -2};
    Mesh2D surface;
    std::vector<Point3>& points = surface.points;
    const auto add = [&](int a, int b, int c) { surface.facets.push_back({a, b, c, 0}); };
    points = {{0, 0, 0}, {1, 0, 0}, {0, 0, 2 * rise}, {1, 0, rise}};
    int foot = 1, edge = 3; // the last points of the row before
    for (int k = n - 1; k >= 0; --k) {
        const Point3 left{(k + 0.3) / n, 0, 0}, right{(k + 0.7) / n, 0, 0}, up{0, 0, rise};
        const int a = int(points.size()), top = a + 4, roof = a + 6;
        points.insert(points.end(), {left + down, right + down, left + 2.0 * down,
                                     right + 2.0 * down, left + up, right + up});
        for (int i = 0; i <= PARTS; ++i)
            points.push_back({left.x + i * (right.x - left.x) / PARTS, depth, rise});
        add(0, a + 1, foot);
        add(0, a, a + 1);
        add(a, a + 3, a + 1);
        add(a, a + 2, a + 3);
        add(0, edge, top + 1);
        add(0, top + 1, top);
        add(top, top + 1, roof + PARTS);
        for (int i = 0; i < PARTS; ++i) add(top, roof + i + 1, roof + i);
        foot = a;
        edge = top;
    }
    add(0, 1, 3);
    add(0, edge, 2);
    return surface;
}

/// A box with n points along each edge of its two ends, whose triangles are strips from one side to
/// the other, and a fan at the first and at the last of them.
inline Mesh2D stripBox(int n)
{
    Mesh2D surface;
    for (const double z : {0, 1})
        for (int k = 0; k < 4 * n; ++k) {
            const double part = double(k % n) / n;
            const std::array<Point3, 4> on{
                {{part, 0, z}, {1, part, z}, {1 - part, 1, z}, {0, 1 - part, z}}};
            surface.points.push_back(on[std::size_t(k / n)]);
        }
    std::vector<std::array<int, 3>> end{{1, 3 * n - 1, 3 * n}, {n - 1, n, 2 * n + 1}};
    for (int k = 0; k < n; ++k) {
        end.push_back({1, 3 * n + k, (3 * n + k + 1) % (4 * n)});
        end.push_back({2 * n + 1, n + k, n + k + 1});
    }
    for (int k = 2; k < n; ++k) {
        end.push_back({k - 1, k, 3 * n - k});
        end.push_back({k - 1, 3 * n - k, 3 * n - k + 1});
    }
    for (const auto& [a, b, c] : end) {
        surface.facets.push_back({a, c, b, 0});
        surface.facets.push_back({4 * n + a, 4 * n + b, 4 * n + c, 1});
    }
    for (int k = 0; k < 4 * n; ++k) {
        const int next = (k + 1) % (4 * n);
        surface.facets.push_back({k, next, 4 * n + k, 2});
        surface.facets.push_back({next, 4 * n + next, 4 * n + k, 2});
    }
    return surface;
}

/// A block of cubes with k x k pads on top, each 4 cubes wide and long. The pads rise by almost
/// nothing, so their sides are strips of needles.
inline Mesh2D pads(int k, double rise)
{
    const int n = 5 * k + 1, top = 4;
    Mesh2D surface;
    std::map<std::array<int, 3>, int> numbers;
    const auto at = [&](int x, int y, int z) {
        const auto [entry, isNew] = numbers.insert({{x, y, z}, int(surface.points.size())});
        if (isNew) surface.points.push_back({double(x), double(y), z > top ? top + rise : z});
        return entry->second;
    };
    const auto side = [&](int x, int y, int toX, int toY, int z) {
        const int a = at(x, y, z), b = at(toX, toY, z), c = at(toX, toY, z + 1);
        surface.facets.push_back({a, b, c});
        surface.facets.push_back({a, c, at(x, y, z + 1)});
    };
    const auto cover = [&](int x, int y, int z) {
        const int a = at(x, y, z), b = at(x + 1, y + 1, z);
        int c = at(x + 1, y, z), d = at(x, y + 1, z);
        if (z == 0) std::swap(c, d); // seen from below
        surface.facets.push_back({a, c, b});
        surface.facets.push_back({a, b, d});
    };
    const auto isPad = [](int x, int y) { return x % 5 > 0 && y % 5 > 0; };
    for (int x = 0; x < n; ++x)
        for (int y = 0; y < n; ++y) {
            cover(x, y, 0);
            cover(x, y, isPad(x, y) ? top + 1 : top);
            if (!isPad(x, y)) continue;
            if (!isPad(x, y - 1)) side(x, y, x + 1, y, top);
            if (!isPad(x + 1, y)) side(x + 1, y, x + 1, y + 1, top);
            if (!isPad(x, y + 1)) side(x + 1, y + 1, x, y + 1, top);
            if (!isPad(x - 1, y)) side(x, y + 1, x, y, top);
        }
    for (int i = 0; i < n; ++i)
        for (int z = 0; z < top; ++z) {
            side(i, 0, i + 1, 0, z);
            side(n, i, n, i + 1, z);
            side(i + 1, n, i, n, z);
            side(0, i + 1, 0, i, z);
        }
    return surface;
}

/// Turned by two angles.
inline Point3 turned(Point3 p, double f, double g)
{
    const Point3 q{std::cos(f) * p.x - std::sin(f) * p.y, std::sin(f) * p.x + std::cos(f) * p.y,
                   p.z};
    return {q.x, std::cos(g) * q.y - std::sin(g) * q.z, std::sin(g) * q.y + std::cos(g) * q.z};
}

/// Turned by any angles, and then rounded to multiples of `step`, or to floats if this is 0.
inline Mesh2D turned(const Mesh2D& surface, Random& random, double step)
{
    const double f = random.number(0, 2 * PI), g = random.number(0, 2 * PI);
    const auto rounded = [&](double x) {
        return step > 0 ? step * std::round(x / step) : double(float(x));
    };
    return mapped(surface, [&](Point3 p) {
        const Point3 q = turned(p, f, g);
        return Point3{rounded(q.x), rounded(q.y), rounded(q.z)};
    });
}

/// All facets are like this one, apart from their corners.
inline Mesh2D with(Mesh2D surface, const Facet& like)
{
    for (Facet& f : surface.facets) {
        const auto [a, b, c] = std::array{f.a, f.b, f.c};
        f = like;
        f.a = a;
        f.b = b;
        f.c = c;
    }
    return surface;
}

/// A facet without corners, for `with`.
inline Facet wall(int side, int matBehind = 0, int matFront = 0)
{
    return {0, 0, 0, 0, side, matBehind, matFront};
}

/// Twelve triangles. Facet::face is 0 below, 1 above, and 2 to 5 for the sides.
inline Mesh2D block(Point3 low = {0, 0, 0}, Point3 high = {1, 1, 1})
{
    Mesh2D surface;
    for (const double z : {low.z, high.z})
        for (const Point3 p : box(low.x, low.y, high.x, high.y))
            surface.points.push_back({p.x, p.y, z});
    constexpr int SIDES[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4},
                                 {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}};
    for (int k = 0; k < 6; ++k) {
        const auto& [a, b, c, d] = SIDES[k];
        surface.facets.push_back({a, b, c, k});
        surface.facets.push_back({a, c, d, k});
    }
    return surface;
}

inline Mesh2D tetrahedron(Point3 a, Point3 b, Point3 c, Point3 d)
{
    if (detail::orient(a, b, c, d) < 0) std::swap(a, b);
    return {{a, b, c, d}, {{0, 2, 1, 0}, {0, 1, 3, 1}, {1, 2, 3, 2}, {2, 0, 3, 3}}};
}

/// The surface between two copies of a polygon in the plane z = 0 and above it. The upper one is
/// turned clockwise by this angle, so that every triangle of the sides leans inwards if that is
/// positive, and outwards if it is negative.
inline Mesh2D prism(int n, double angle, double height = 1)
{
    Mesh2D surface;
    for (const double z : {0.0, height})
        for (const Point3 p : circle(0, 0, 1, n, z == 0 ? 0 : -angle))
            surface.points.push_back({p.x, p.y, z});
    for (int k = 1; k + 1 < n; ++k) {
        surface.facets.push_back({0, k + 1, k, 0});
        surface.facets.push_back({n, n + k, n + k + 1, 1});
    }
    for (int i = 0; i < n; ++i) {
        const int j = (i + 1) % n;
        surface.facets.push_back({i, j, n + i, 2});
        surface.facets.push_back({j, n + j, n + i, 2});
    }
    return surface;
}

/// A sphere of 20 * 4^level triangles.
inline Mesh2D sphere(int level, double r = 1, Point3 middle = {})
{
    const double g = (1 + std::sqrt(5.0)) / 2;
    Mesh2D surface;
    std::vector<Point3>& points = surface.points;
    points = {{-1, g, 0},  {1, g, 0},  {-1, -g, 0}, {1, -g, 0}, {0, -1, g},  {0, 1, g},
              {0, -1, -g}, {0, 1, -g}, {g, 0, -1},  {g, 0, 1},  {-g, 0, -1}, {-g, 0, 1}};
    std::vector<std::array<int, 3>> triangles{
        {0, 11, 5},  {0, 5, 1},  {0, 1, 7},  {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
        {11, 10, 2}, {10, 7, 6}, {7, 1, 8},  {3, 9, 4},  {3, 4, 2},   {3, 2, 6}, {3, 6, 8},
        {3, 8, 9},   {4, 9, 5},  {2, 4, 11}, {6, 2, 10}, {8, 6, 7},   {9, 8, 1}};
    for (Point3& p : points) p = 1 / detail::norm(p) * p;
    for (int k = 0; k < level; ++k) {
        std::map<std::pair<int, int>, int> middles;
        const auto between = [&](int a, int b) {
            const auto [it, isNew] = middles.emplace(std::minmax(a, b), int(points.size()));
            if (isNew) {
                const Point3 p = points[a] + points[b];
                points.push_back(1 / detail::norm(p) * p);
            }
            return it->second;
        };
        std::vector<std::array<int, 3>> finer;
        for (const auto& [a, b, c] : triangles) {
            const int x = between(a, b), y = between(b, c), z = between(c, a);
            finer.insert(finer.end(), {{a, x, z}, {b, y, x}, {c, z, y}, {x, y, z}});
        }
        triangles = std::move(finer);
    }
    for (Point3& p : points) p = middle + r * p;
    for (const auto& [a, b, c] : triangles) surface.facets.push_back({a, b, c});
    return surface;
}

/// n * m quadrilaterals around a ring, each of them cut in two.
inline Mesh2D torus(int n, int m, double R = 1, double r = 0.35)
{
    Mesh2D surface;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j) {
            const double u = 2 * PI * i / n, v = 2 * PI * j / m, away = R + r * std::cos(v);
            surface.points.push_back({away * std::cos(u), away * std::sin(u), r * std::sin(v)});
        }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j) {
            const int a = i * m + j, b = (i + 1) % n * m + j;
            const int c = (i + 1) % n * m + (j + 1) % m, d = i * m + (j + 1) % m;
            surface.facets.push_back({a, b, c});
            surface.facets.push_back({a, c, d});
        }
    return surface;
}

/// A plate of 1 x 1 with n x n squares below and m x m above, each of them cut in two.
inline Mesh2D plate(int n, int m, double thickness)
{
    Mesh2D surface;
    const auto below = [n](int i, int j) { return i * (n + 1) + j; };
    const auto above = [n, m](int i, int j) { return (n + 1) * (n + 1) + i * (m + 1) + j; };
    for (const auto& [k, z] : {std::pair(n, 0.0), std::pair(m, thickness)})
        for (int i = 0; i <= k; ++i)
            for (int j = 0; j <= k; ++j)
                surface.points.push_back({double(i) / k, double(j) / k, z});
    const auto squares = [&](int k, const auto& at, bool isUp) {
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < k; ++j) {
                std::array<int, 4> v{at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)};
                if (!isUp) std::swap(v[1], v[3]);
                const int first = (i + j) % 2;
                surface.facets.push_back({v[first], v[first + 1], v[first + 2], isUp});
                surface.facets.push_back({v[first], v[first + 2], v[(first + 3) % 4], isUp});
            }
    };
    squares(n, below, false);
    squares(m, above, true);
    // Counter-clockwise around it, the two rows of points at a side in step with each other
    const auto side = [&](const auto& low, const auto& high) {
        for (int i = 0, j = 0; i < n || j < m;)
            if (j == m || (i < n && (2 * i + 1) * m <= (2 * j + 1) * n)) {
                surface.facets.push_back({low(i), low(i + 1), high(j), 2});
                ++i;
            } else {
                surface.facets.push_back({low(i), high(j + 1), high(j), 2});
                ++j;
            }
    };
    side([&](int k) { return below(k, 0); }, [&](int k) { return above(k, 0); });
    side([&](int k) { return below(n, k); }, [&](int k) { return above(m, k); });
    side([&](int k) { return below(n - k, n); }, [&](int k) { return above(m - k, m); });
    side([&](int k) { return below(0, n - k); }, [&](int k) { return above(0, m - k); });
    return surface;
}

/// A thin plate with up to k x k squares on each side, more or less bent, and turned.
inline Mesh2D anySheet(Random& random, int k)
{
    const auto number = [&] { return 1 + random.below(random.oneIn(2) ? k : 4); };
    const int n = number(), m = number(), least = std::min(n, m);
    const double thickness = random.size(1e-9, 0.1);
    Mesh2D surface = plate(n, m, thickness);
    if (random.oneIn(2))
        for (Point3& p : surface.points)
            for (double* const x : {&p.x, &p.y})
                if (std::min({p.x, p.y, 1 - p.x, 1 - p.y}) > 0)
                    *x += random.number(-0.2, 0.2) / (p.z == 0 ? n : m);
    // The large squares of one side must not get through the other one.
    const double bend = random.oneIn(3) ? 0 : std::min(0.5, thickness * least * least),
                 a = random.number(-bend, bend), b = random.number(-bend, bend),
                 c = random.number(-bend, bend);
    const double turn = random.oneIn(2) ? 0 : random.number(0, 2 * PI);
    return mapped(std::move(surface), [&](Point3 p) {
        p.z += 0.5 * (a * p.x * p.x + b * p.x * p.y + c * p.y * p.y);
        p = {std::cos(turn) * p.x - std::sin(turn) * p.y,
             std::sin(turn) * p.x + std::cos(turn) * p.y, p.z};
        return Point3{p.x, std::cos(turn) * p.y - std::sin(turn) * p.z,
                      std::sin(turn) * p.y + std::cos(turn) * p.z};
    });
}

/// A block with n notches from above, and n from below at a right angle to them, whose tips miss
/// each other by `gap`. With a twist these tips are lines on two saddles, else in two planes.
inline Mesh2D notchedBlock(int n, double gap, double twist = 0)
{
    const double side = n + 1, top = 1 + std::abs(twist) * side * side / 4, w = 0.1;
    Mesh2D surface;
    std::map<std::array<double, 3>, int> index;
    for (const bool isAbove : {true, false}) {
        // The lower half is the upper one turned around, with the twist in the other direction.
        const auto add =
            [&](std::initializer_list<Point3> polygon) { // a fan around its first corner
                std::vector<int> v;
                for (Point3 p : polygon) {
                    if (!isAbove) p = {p.y, p.x, -p.z};
                    const auto [it, isNew] =
                        index.emplace(std::array{p.x, p.y, p.z}, int(index.size()));
                    if (isNew) surface.points.push_back(p);
                    v.push_back(it->second);
                }
                for (std::size_t k = 2; k < v.size(); ++k)
                    surface.facets.push_back({v[0], v[k - 1], v[k]});
            };
        const auto tip = [&](int k, double y) {
            const double t = isAbove ? twist : -twist;
            return Point3{double(k), y, t * (k - side / 2) * (y - side / 2) + gap / 2};
        };
        const auto left = [&](int k) { return k == 0 ? 0 : k + w; };         // the ends of the
        const auto right = [&](int k) { return k == n ? side : k + 1 - w; }; // k-th strip above
        for (int k = 0; k <= n; ++k) {
            add({{left(k), 0, top},
                 {right(k), 0, top},
                 {right(k), side, top},
                 {left(k), side, top}});
            if (k < n) {
                const Point3 a = tip(k + 1, 0), b = tip(k + 1, side);
                add({a, b, {right(k), side, top}, {right(k), 0, top}});
                add({b, a, {left(k + 1), 0, top}, {left(k + 1), side, top}});
            }
        }
        for (const double y : {0.0, side}) {
            const auto wall = [&](Point3 a, Point3 b, Point3 c) {
                if (y == 0)
                    add({a, b, c});
                else
                    add({a, c, b});
            };
            const Point3 a{0, y, -top}, b{side, y, -top};
            for (int k = 0; k <= n; ++k) {
                const Point3 from = k == 0 ? a : tip(k, y), to = k == n ? b : tip(k + 1, y);
                wall(from, to, {right(k), y, top});
                wall(from, {right(k), y, top}, {left(k), y, top});
                if (k > 0) wall(a, to, from);
            }
        }
    }
    return surface;
}

/// Some solids that share walls: groups of tetrahedra of a random mesh, stretched and sheared. The
/// materials are 1, 2, ... and all facets name them.
inline Mesh2D cells(Random& random, int points, int materials)
{
    const bool isGrid = random.oneIn(3); // then many points are in one plane or line
    const double side = isGrid ? 4 : 1;
    std::set<std::array<double, 3>> seen;
    std::vector<Point3> places;
    for (int k = 0; k < points; ++k) {
        const auto x = [&] { return isGrid ? double(random.below(5)) : random.number(0, 1); };
        const Point3 p{x(), x(), x()};
        if (seen.insert({p.x, p.y, p.z}).second) places.push_back(p);
    }
    const detail::Tets mesh = detail::delaunay(places, std::uint64_t(random.below(1000)));

    // A tetrahedron has the material of the seed that is closest to it, or any.
    std::vector<std::pair<Point3, int>> seeds;
    for (int k = 0; k < 3 * materials; ++k) {
        const auto x = [&] { return random.number(0, side); };
        seeds.push_back({{x(), x(), x()}, random.below(materials + 1)});
    }
    const bool isNoisy = random.oneIn(2);
    std::vector<int> mat(mesh.T.size(), 0); // 0: outside
    for (int t = 0; t < int(mesh.T.size()); ++t) {
        if (!mesh.isUsed(t)) continue;
        Point3 middle;
        bool isInBox = false;
        for (const int v : mesh.T[t].v) {
            middle = middle + 0.25 * mesh.at(v);
            isInBox |= mesh.V[v].kind == detail::Kind::Box;
        }
        if (isInBox) continue;
        const auto isCloser = [&](const auto& a, const auto& b) {
            return length(a.first, middle) < length(b.first, middle);
        };
        mat[t] = isNoisy && random.oneIn(4)
                     ? random.below(materials + 1)
                     : std::min_element(seeds.begin(), seeds.end(), isCloser)->second;
    }

    Mesh2D surface;
    std::vector<int> index(mesh.V.size(), NONE);
    for (int t = 0; t < int(mesh.T.size()); ++t) {
        if (!mesh.isUsed(t)) continue;
        for (int i = 0; i < 4; ++i) {
            const detail::Link link = mesh.T[t].n[i];
            if (link.isEnd() || link.tet() < t || mat[t] == mat[link.tet()]) continue;
            std::array<int, 3> f = mesh.T[t].face(i);
            for (int& v : f) {
                if (index[v] == NONE) {
                    index[v] = int(surface.points.size());
                    surface.points.push_back(mesh.at(v));
                }
                v = index[v];
            }
            const int behind = mat[link.tet()], front = mat[t];
            surface.facets.push_back({f[0], f[1], f[2], int(surface.facets.size()),
                                      (behind > 0) - (front > 0), behind, front});
        }
    }
    const double sx = random.oneIn(2) ? 1 : random.size(1, 100),
                 sy = random.oneIn(2) ? 1 : random.size(1, 100),
                 xy = random.oneIn(2) ? 0 : random.number(-2, 2),
                 yz = random.oneIn(2) ? 0 : random.number(-2, 2);
    return mapped(std::move(surface),
                  [&](Point3 p) { return Point3{sx * p.x + xy * p.y, sy * p.y + yz * p.z, p.z}; });
}

/// Without some of the facets, and without the points that nothing needs any more.
inline Mesh2D thinned(const Mesh2D& surface, const std::function<bool(const Facet&)>& keep)
{
    Mesh2D rest;
    std::vector<int> index(surface.points.size(), NONE);
    for (Facet f : surface.facets) {
        if (!keep(f)) continue;
        for (int* const v : {&f.a, &f.b, &f.c}) {
            if (index[*v] == NONE) {
                index[*v] = int(rest.points.size());
                rest.points.push_back(surface.points[*v]);
            }
            *v = index[*v];
        }
        rest.facets.push_back(f);
    }
    return rest;
}

// ---- What the shapes contain ----

/// From a point to the closest place on the surface.
inline double distanceTo(const Mesh2D& surface, Point3 p)
{
    double least = std::numeric_limits<double>::infinity();
    for (const Facet& f : surface.facets) {
        const std::array<Point3, 3> v{surface.points[f.a], surface.points[f.b],
                                      surface.points[f.c]};
        const Point3 n = detail::cross(v[1] - v[0], v[2] - v[0]);
        bool isAbove = true;
        for (int i = 0; i < 3; ++i) {
            const Point3 a = v[i], along = v[(i + 1) % 3] - a;
            const double part = detail::dot(p - a, along) / detail::dot(along, along);
            least = std::min(least, length(p, a + std::clamp(part, 0.0, 1.0) * along));
            isAbove = isAbove && detail::dot(detail::cross(n, along), p - a) >= 0;
        }
        if (isAbove) least = std::min(least, std::abs(detail::dot(n, p - v[0])) / detail::norm(n));
    }
    return least;
}

/// How often the surface goes around a point: 1 inside of a solid, 0 outside.
inline double windingNumber(const Mesh2D& surface, Point3 p)
{
    double sum = 0;
    for (const Facet& f : surface.facets) {
        const Point3 a = surface.points[f.a] - p, b = surface.points[f.b] - p,
                     c = surface.points[f.c] - p;
        const double la = detail::norm(a), lb = detail::norm(b), lc = detail::norm(c);
        sum += f.side * std::atan2(detail::dot(a, detail::cross(b, c)),
                                   la * lb * lc + detail::dot(a, b) * lc + detail::dot(b, c) * la +
                                       detail::dot(c, a) * lb);
    }
    return sum / (2 * PI);
}

/// The volume behind the facets with this material, minus that in front of them. With 0, the volume
/// of everything.
inline double volumeOf(const Mesh2D& surface, int mat = 0)
{
    double sum = 0;
    const Point3 start = surface.points.at(surface.facets.at(0).a); // for less rounding
    for (const Facet& f : surface.facets) {
        const int side = mat == 0 ? f.side : (f.matBehind == mat) - (f.matFront == mat);
        const Point3 a = surface.points.at(f.a) - start, b = surface.points.at(f.b) - start,
                     c = surface.points.at(f.c) - start;
        sum += side * detail::dot(a, detail::cross(b, c)) / 6;
    }
    return sum;
}

/// The volume that each material fills.
inline std::map<int, double> volumes(const TetMesh& mesh)
{
    std::map<int, double> sum;
    for (std::size_t t = 0; t < mesh.tets.size(); ++t) {
        const auto [a, b, c, d] = mesh.tets[t];
        const Point3 p = mesh.points[d];
        sum[mesh.matID.at(t)] +=
            detail::dot(mesh.points[a] - p, detail::cross(mesh.points[c] - p, mesh.points[b] - p)) /
            6;
    }
    return sum;
}

inline double volumeOf(const TetMesh& mesh)
{
    double sum = 0;
    for (const auto& [mat, volume] : volumes(mesh)) sum += volume;
    return sum;
}

/// The corners of face i of a tetrahedron. Seen from outside they run counter-clockwise.
inline std::array<int, 3> outerFace(const std::array<int, 4>& t, int i)
{
    const auto& f = detail::FACE[i];
    return {t[f[0]], t[f[2]], t[f[1]]};
}

/// The angles between the faces of a tetrahedron, in degrees.
inline std::array<double, 6> anglesOf(const TetMesh& mesh, const std::array<int, 4>& t)
{
    std::array<Point3, 4> n;
    for (int i = 0; i < 4; ++i) {
        const auto [a, b, c] = outerFace(t, i);
        n[i] = detail::cross(mesh.points[b] - mesh.points[a], mesh.points[c] - mesh.points[a]);
        n[i] = 1 / detail::norm(n[i]) * n[i];
    }
    std::array<double, 6> angles;
    for (int e = 0; e < 6; ++e) {
        const Point3 a = n[detail::EDGE[e][0]], b = n[detail::EDGE[e][1]];
        angles[e] = std::atan2(detail::norm(detail::cross(a, b)), -detail::dot(a, b)) * 180 / PI;
    }
    return angles;
}

struct SolidQuality {
    double minAngle = 180;            ///< between two faces of a tetrahedron, in degrees
    double meanAngle = 0;             ///< of the smallest angle of each tetrahedron
    double meanEdge = 0;              ///< of the edges that have no end on the surface
    double shareOfGoodEdges = 0;      ///< how many of these are 0.7 to 1.4 h long
    std::map<int, std::size_t> below; ///< for 10, 20 and 30: tetrahedra with a smaller angle
};

inline SolidQuality measure(const TetMesh& mesh)
{
    SolidQuality q;
    std::set<std::array<int, 2>> edges;
    for (const auto& t : mesh.tets) {
        const auto angles = anglesOf(mesh, t);
        const double least = *std::min_element(angles.begin(), angles.end());
        q.minAngle = std::min(q.minAngle, least);
        q.meanAngle += least / double(mesh.tets.size());
        for (const int limit : {10, 20, 30}) q.below[limit] += least < limit;
        for (const auto& [i, j] : detail::EDGE)
            if (mesh.source[t[i]] == -1 && mesh.source[t[j]] == -1)
                edges.insert(detail::sorted(t[i], t[j]));
    }
    for (const auto& [a, b] : edges) {
        const double edge = length(mesh.points[a], mesh.points[b]);
        const double h = 0.5 * (mesh.h[a] + mesh.h[b]);
        q.meanEdge += edge / double(edges.size());
        q.shareOfGoodEdges += (edge > 0.7 * h && edge < 1.4 * h) / double(edges.size());
    }
    return q;
}

// ---- Checks on the result ----

/// The corners in increasing order, and whether that is an even permutation of them.
inline std::pair<std::array<int, 3>, bool> keyOf(std::array<int, 3> f)
{
    bool isEven = true;
    for (const auto& [i, j] : {std::pair(0, 1), std::pair(1, 2), std::pair(0, 1)})
        if (f[i] > f[j]) {
            std::swap(f[i], f[j]);
            isEven = !isEven;
        }
    return {f, isEven};
}

/// Everything that must hold for any mesh of tetrahedra.
inline void checkSolid(const TetMesh& mesh, double volume)
{
    SCOPED_TRACE("checkSolid");
    ASSERT_FALSE(mesh.tets.empty());
    ASSERT_EQ(mesh.matID.size(), mesh.tets.size());
    ASSERT_EQ(mesh.h.size(), mesh.points.size());
    ASSERT_EQ(mesh.source.size(), mesh.points.size());

    // No tetrahedron is flat or turned over, and each face has one on either side, or one if it is
    // on the surface.
    struct Use {
        int behind = NONE, front = NONE; // tetrahedra, seen from the corners in increasing order
    };
    std::map<std::array<int, 3>, Use> faces;
    std::vector<bool> isUsed(mesh.points.size(), false);
    for (int t = 0; t < int(mesh.tets.size()); ++t) {
        const auto& [a, b, c, d] = mesh.tets[t];
        ASSERT_GT(detail::orient(mesh.points.at(a), mesh.points.at(b), mesh.points.at(c),
                                 mesh.points.at(d)),
                  0);
        for (const int v : mesh.tets[t]) isUsed[v] = true;
        for (int i = 0; i < 4; ++i) {
            const auto [key, isEven] = keyOf(outerFace(mesh.tets[t], i));
            int& side = isEven ? faces[key].behind : faces[key].front;
            ASSERT_EQ(side, NONE) << "two tetrahedra are on the same side of a face";
            side = t;
        }
    }
    EXPECT_NEAR(volumeOf(mesh) / volume, 1, 1e-9);
    EXPECT_EQ(std::count(isUsed.begin(), isUsed.end(), false), 0) << "there are unused points";

    // The facets are where the mesh ends and where the material changes, and tell what is there.
    for (const Facet& f : mesh.facets) {
        const auto [key, isEven] = keyOf({f.a, f.b, f.c});
        const auto face = faces.find(key);
        ASSERT_NE(face, faces.end()) << "a facet is not in the mesh, or twice in the list";
        const int behind = isEven ? face->second.behind : face->second.front;
        const int front = isEven ? face->second.front : face->second.behind;
        ASSERT_EQ(behind != NONE, f.side >= 0);
        ASSERT_EQ(front != NONE, f.side <= 0);
        ASSERT_EQ(f.matBehind, behind == NONE ? 0 : mesh.matID[behind]);
        ASSERT_EQ(f.matFront, front == NONE ? 0 : mesh.matID[front]);
        faces.erase(face);
    }
    for (const auto& [key, use] : faces) {
        ASSERT_TRUE(use.behind != NONE && use.front != NONE) << "the surface has a gap";
        ASSERT_EQ(mesh.matID[use.behind], mesh.matID[use.front]) << "an interface has a gap";
    }
}

/// The surface is a part of the mesh: its points come first, in their old order and untouched, and
/// all of its facets are there with the materials that they name. Not for surfaces with copies of
/// points or facets, or with flat ones.
inline void checkSource(const Mesh2D& surface, const TetMesh& mesh)
{
    SCOPED_TRACE("checkSource");
    ASSERT_EQ(mesh.source.size(), mesh.points.size());
    std::vector<int> index(surface.points.size(), NONE);
    for (std::size_t v = 0; v < mesh.points.size(); ++v) {
        const int k = mesh.source[v];
        if (v > 0) {
            ASSERT_TRUE(k == -1 || (mesh.source[v - 1] != -1 && mesh.source[v - 1] < k));
        }
        if (k == -1) continue;
        const Point3 p = mesh.points[v], q = surface.points.at(k);
        ASSERT_TRUE(p.x == q.x && p.y == q.y && p.z == q.z) << "point " << k << " has moved";
        index[k] = int(v);
    }
    std::map<std::array<int, 3>, std::pair<const Facet*, bool>> facets;
    for (const Facet& f : mesh.facets) {
        const auto [key, isEven] = keyOf({f.a, f.b, f.c});
        ASSERT_TRUE(facets.emplace(key, std::pair(&f, isEven)).second);
    }
    ASSERT_EQ(facets.size(), surface.facets.size());
    for (const Facet& given : surface.facets) {
        const auto [key, isEven] = keyOf({index[given.a], index[given.b], index[given.c]});
        const auto found = facets.find(key);
        ASSERT_NE(found, facets.end()) << "a facet is missing";
        const auto& [f, isAlike] = found->second;
        EXPECT_EQ(f->face, given.face);
        const bool isSameWay = isAlike == isEven;
        for (const auto& [mat, there] :
             {std::pair(given.matBehind, isSameWay ? f->matBehind : f->matFront),
              std::pair(given.matFront, isSameWay ? f->matFront : f->matBehind)})
            if (mat != 0) {
                ASSERT_EQ(there, mat);
            }
    }
}

inline void checkSolid(const Mesh2D& surface, const TetMesh& mesh, double volume)
{
    checkSource(surface, mesh);
    checkSolid(mesh, volume);
}

/// mesh.h must not grow much faster than this, apart from what the surface dictates.
inline void checkGrowth(const TetMesh& mesh, double slope, double exceptions = 0.01)
{
    SCOPED_TRACE("checkGrowth");
    std::size_t steep = 0, all = 0;
    for (const auto& t : mesh.tets)
        for (const auto& [i, j] : detail::EDGE) {
            const int a = t[i], b = t[j];
            if (mesh.source[a] != -1 || mesh.source[b] != -1) continue;
            const double edge = length(mesh.points[a], mesh.points[b]);
            ++all;
            steep += std::max(mesh.h[a], mesh.h[b]) >
                     1.3 * std::min(mesh.h[a], mesh.h[b]) + slope * edge;
        }
    EXPECT_LE(double(steep), exceptions * double(all) + 15);
}

/// Whether the meshes are the same up to the last bit.
inline bool isSame(const TetMesh& a, const TetMesh& b)
{
    const auto isEqual = [](Point3 p, Point3 q) { return p.x == q.x && p.y == q.y && p.z == q.z; };
    return a.tets == b.tets && a.matID == b.matID &&
           std::equal(a.points.begin(), a.points.end(), b.points.begin(), b.points.end(), isEqual);
}

// ---- Checks on the mesh behind it ----

namespace detail {

/// What is wrong with the connections of a mesh, or nothing. It fills the box around everything.
inline std::string defects(const Tets& m)
{
    std::size_t count = 0;
    int ends = 0;
    double volume = 0;
    for (int t = 0; t < int(m.T.size()); ++t) {
        const Tet& tet = m.T[t];
        const std::string here = " at tetrahedron " + std::to_string(t);
        if (!m.isUsed(t)) {
            if (tet.v != Tets::Corners{NONE, NONE, NONE, NONE})
                return "vertices, but unused" + here;
            continue;
        }
        ++count;
        const auto& [a, b, c, d] = tet.v;
        if (!(m.orient(a, b, c, d) > 0)) return "flat or turned over" + here;
        volume += dot(m.at(b) - m.at(a), cross(m.at(c) - m.at(a), m.at(d) - m.at(a))) / 6;
        for (int i = 0; i < 4; ++i) {
            if (m.V[tet.v[i]].tet == NONE) return "unused vertex" + here;
            const Link link = tet.n[i];
            if (link.isEnd()) {
                ++ends;
                continue;
            }
            const Tet& other = m.T[link.tet()];
            const Link back = other.n[link.face()];
            if (!m.isUsed(link.tet()) || back.tet() != t || back.face() != i)
                return "neighbours disagree" + here;
            if (sorted(tet.face(i)) != sorted(other.face(link.face()))) return "wrong face" + here;
            if (back.isLocked() != link.isLocked()) return "lock on one side only" + here;
        }
    }
    if (count != m.count()) return "wrong number of tetrahedra";
    if (ends != 12) return "the box around it is not whole";
    Point3 low{HUGE_LENGTH, 0, 0}, high{-HUGE_LENGTH, 0, 0};
    for (std::size_t v = 0; v < m.V.size(); ++v) {
        const Vertex& vertex = m.V[v];
        if (vertex.tet != NONE && !(m.isUsed(vertex.tet) && m.T[vertex.tet].has(int(v))))
            return "wrong tetrahedron of vertex " + std::to_string(v);
        if (vertex.kind != Kind::Box) continue;
        if (vertex.p.x + vertex.p.y + vertex.p.z < low.x + low.y + low.z) low = vertex.p;
        if (vertex.p.x + vertex.p.y + vertex.p.z > high.x + high.y + high.z) high = vertex.p;
    }
    const double all = (high.x - low.x) * (high.y - low.y) * (high.z - low.z);
    if (!(std::abs(volume - all) < 1e-9 * all)) return "it does not fill the box";
    return "";
}

} // namespace detail
} // namespace adelaide
