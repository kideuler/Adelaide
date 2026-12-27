#include "crossings.hpp"
#include "boxtree.hpp"
#include "index.hpp"
#include "predicates.hpp"
#include "predicates3.hpp"

#include <algorithm>
#include <cmath>

namespace adelaide::detail {
namespace {

using Triangle3 = std::array<Point3, 3>;

int signOf(double x) { return (x > 0) - (x < 0); }
int sideOf(const Triangle3& t, Point3 p) { return signOf(orient(t[0], t[1], t[2], p)); }

/// A point that is not in the plane of this triangle.
Point3 besidePlane(const Triangle3& t)
{
    const double step = 1 + std::max({std::abs(t[0].x), std::abs(t[0].y), std::abs(t[0].z)});
    for (const Point3& d : {Point3{step, 0, 0}, Point3{0, step, 0}})
        if (sideOf(t, t[0] + d) != 0) return t[0] + d;
    return t[0] + Point3{0, 0, step};
}

/// The range of coordinates in which both segments are is not empty.
bool shareRange(Point3 a, Point3 b, Point3 c, Point3 d)
{
    for (double Point3::*const x : {&Point3::x, &Point3::y, &Point3::z})
        if (std::max(std::min(a.*x, b.*x), std::min(c.*x, d.*x)) >
            std::min(std::max(a.*x, b.*x), std::max(c.*x, d.*x)))
            return false;
    return true;
}

/// Whether the segment pq and a triangle have a point in common. Its ends are on these sides of the
/// plane of the triangle.
bool meets(Point3 p, Point3 q, int sideOfP, int sideOfQ, const Triangle3& t)
{
    if (sideOfP * sideOfQ > 0) return false;
    const auto& [x, y, z] = t;
    if (sideOfP != 0 || sideOfQ != 0) { // the segment meets the plane in one point
        const int a = signOf(orient(p, q, x, y)), b = signOf(orient(p, q, y, z)),
                  c = signOf(orient(p, q, z, x));
        return !(std::max({a, b, c}) > 0 && std::min({a, b, c}) < 0);
    }
    // All five points are in one plane. Seen from a point beside it, what is on the left?
    const Point3 eye = besidePlane(t);
    const int up = sideOf(t, eye);
    const auto left = [&](Point3 a, Point3 b, Point3 c) {
        return up * signOf(orient(a, b, c, eye));
    };
    for (int i = 0; i < 3; ++i) {
        const Point3 a = t[i], b = t[(i + 1) % 3];
        const int s = left(p, q, a), u = left(p, q, b), v = left(a, b, p), w = left(a, b, q);
        if (s * u > 0 || v * w > 0) continue;
        if (s != 0 || u != 0 || v != 0 || w != 0 || shareRange(p, q, a, b)) return true;
    }
    return left(x, y, p) >= 0 && left(y, z, p) >= 0 && left(z, x, p) >= 0;
}

/// Whether two triangles meet anywhere else than in the corners or the edge that they share.
bool doCross(const std::vector<Point3>& points, std::array<int, 3> s, std::array<int, 3> t)
{
    // First those that they share, in the same order. This does not change how they turn.
    int shared = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) shared += s[i] == t[j];
    const auto has = [](const std::array<int, 3>& k, int v) {
        return k[0] == v || k[1] == v || k[2] == v;
    };
    if (shared == 3) return true;
    if (shared == 2) {
        while (has(t, s[2])) std::rotate(s.begin(), s.begin() + 1, s.end());
        while (has(s, t[2])) std::rotate(t.begin(), t.begin() + 1, t.end());
        const Triangle3 S{points[s[0]], points[s[1]], points[s[2]]};
        const Point3 other = points[t[2]];
        if (sideOf(S, other) != 0) return false; // in two planes
        const Point3 eye = besidePlane(S);
        return signOf(orient(S[0], S[1], S[2], eye)) == signOf(orient(S[0], S[1], other, eye));
    }
    if (shared == 1) {
        while (!has(t, s[0])) std::rotate(s.begin(), s.begin() + 1, s.end());
        while (t[0] != s[0]) std::rotate(t.begin(), t.begin() + 1, t.end());
    }
    const Triangle3 S{points[s[0]], points[s[1]], points[s[2]]},
        T{points[t[0]], points[t[1]], points[t[2]]};
    std::array<int, 3> ofT{}, ofS{}; // the sides of the corners
    for (int i = shared; i < 3; ++i) ofT[i] = sideOf(S, T[i]);
    if (shared == 0 ? std::abs(ofT[0] + ofT[1] + ofT[2]) == 3 : ofT[1] * ofT[2] > 0) return false;
    for (int i = shared; i < 3; ++i) ofS[i] = sideOf(T, S[i]);
    if (shared == 0 ? std::abs(ofS[0] + ofS[1] + ofS[2]) == 3 : ofS[1] * ofS[2] > 0) return false;
    // If only a corner is in common, only the edges opposite to it can meet the other triangle.
    for (int i = shared == 1 ? 1 : 0; i < (shared == 1 ? 2 : 3); ++i) {
        const int j = (i + 1) % 3;
        if (meets(T[i], T[j], ofT[i], ofT[j], S) || meets(S[i], S[j], ofS[i], ofS[j], T))
            return true;
    }
    return false;
}

} // namespace

bool isFlat(Point3 a, Point3 b, Point3 c)
{
    return orient(Vec2{a.x, a.y}, Vec2{b.x, b.y}, Vec2{c.x, c.y}) == 0 &&
           orient(Vec2{a.y, a.z}, Vec2{b.y, b.z}, Vec2{c.y, c.z}) == 0 &&
           orient(Vec2{a.z, a.x}, Vec2{b.z, b.x}, Vec2{c.z, c.x}) == 0;
}

namespace {

/// The direction from a to b. The length of the result is 1.
Point3 direction(Point3 a, Point3 b)
{
    const Point3 d = b - a;
    const double most = std::max({std::abs(d.x), std::abs(d.y), std::abs(d.z)});
    const Point3 e{d.x / most, d.y / most, d.z / most}; // else tiny numbers would become 0
    return 1 / norm(e) * e;
}

/// If more triangles than this have a corner in common, not all pairs of them are looked at.
constexpr int MANY = 50;

Box boxAround(Point3 a, Point3 b, Point3 c)
{
    return {{std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}), std::min({a.z, b.z, c.z})},
            {std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}), std::max({a.z, b.z, c.z})}};
}

} // namespace

std::vector<std::array<int, 2>> findCrossings(const std::vector<Point3>& points,
                                              const std::vector<std::array<int, 3>>& triangles,
                                              std::size_t most)
{
    std::vector<std::array<int, 2>> found;
    /// Looks at all pairs of these triangles whose boxes touch.
    const auto look = [&](std::vector<int>& order, const auto& boxOf, const auto& isSkipped) {
        const BoxTree tree(order, boxOf);
        for (int k = 0; k < int(order.size()) && found.size() < most; ++k) {
            const Box box = boxOf(order[k]);
            tree.findTouching(box, [&](int l) {
                if (l <= k || !box.touches(boxOf(order[l])) || isSkipped(order[k], order[l]))
                    return;
                if (doCross(points, triangles[order[k]], triangles[order[l]]))
                    found.push_back(sorted(order[k], order[l]));
            });
        }
    };

    // Where many triangles have a corner in common, the boxes of all of them touch.
    std::vector<int> number(points.size(), 0);
    for (const auto& t : triangles)
        for (const int v : t) ++number[v];
    const auto isCrowded = [&](int v) { return number[v] > MANY; };
    const auto boxOf = [&](int k) {
        const auto& [a, b, c] = triangles[k];
        return boxAround(points[a], points[b], points[c]);
    };
    std::vector<int> all(triangles.size());
    for (std::size_t k = 0; k < all.size(); ++k) all[k] = int(k);
    look(all, boxOf, [&](int k, int l) {
        const auto& t = triangles[l];
        for (const int v : triangles[k])
            if (isCrowded(v) && (v == t[0] || v == t[1] || v == t[2])) return true;
        return false;
    });

    // Those have a look at the directions instead: if two such triangles meet anywhere else, they
    // are in the same direction from the common corner.
    std::vector<std::vector<int>> crowds;
    std::vector<int> crowdOf(points.size(), NONE);
    for (int k = 0; k < int(triangles.size()); ++k)
        for (const int v : triangles[k]) {
            if (!isCrowded(v)) continue;
            if (crowdOf[v] == NONE) {
                crowdOf[v] = int(crowds.size());
                crowds.emplace_back();
            }
            crowds[crowdOf[v]].push_back(k);
        }
    for (std::size_t v = 0; v < points.size(); ++v) {
        if (crowdOf[v] == NONE) continue;
        const auto directions = [&, v = int(v)](int k) {
            const auto& t = triangles[k];
            const int i = t[0] == v ? 0 : t[1] == v ? 1 : 2;
            const Point3 a = direction(points[v], points[t[(i + 1) % 3]]),
                         b = direction(points[v], points[t[(i + 2) % 3]]);
            // All directions between a and b are this close to the line between them.
            const double bulge = 1 - 0.5 * norm(a + b) + 1e-12;
            Box box = boxAround(a, b, b);
            const Point3 d{bulge, bulge, bulge};
            return Box{box.low - d, box.high + d};
        };
        // Triangles with two such corners in common are looked at only once.
        look(crowds[crowdOf[v]], directions, [&](int k, int l) {
            const auto& t = triangles[l];
            for (const int w : triangles[k])
                if (w < int(v) && isCrowded(w) && (w == t[0] || w == t[1] || w == t[2]))
                    return true;
            return false;
        });
    }
    return found;
}

std::array<int, 2> findPointOnTriangle(const std::vector<Point3>& points,
                                       const std::vector<std::array<int, 3>>& triangles)
{
    std::vector<bool> isUsed(points.size(), false);
    for (const auto& t : triangles)
        for (const int v : t) isUsed[v] = true;
    std::vector<int> alone;
    for (std::size_t v = 0; v < points.size(); ++v)
        if (!isUsed[v]) alone.push_back(int(v));
    const BoxTree tree(alone, [&](int v) { return Box{points[v], points[v]}; });
    std::array<int, 2> found{NONE, NONE};
    for (std::size_t k = 0; k < triangles.size() && found[0] == NONE; ++k) {
        const auto& [a, b, c] = triangles[k];
        const Triangle3 t{points[a], points[b], points[c]};
        tree.findTouching(boxAround(t[0], t[1], t[2]), [&](int i) {
            const Point3 p = points[alone[i]];
            if (sideOf(t, p) == 0 && meets(p, p, 0, 0, t)) found = {alone[i], int(k)};
        });
    }
    return found;
}

} // namespace adelaide::detail
