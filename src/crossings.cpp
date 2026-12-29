#include "crossings.hpp"
#include "boxtree.hpp"
#include "index.hpp"
#include "predicates.hpp"
#include "predicates3.hpp"
#include "stop.hpp"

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

Box boxAround(Point3 a, Point3 b, Point3 c)
{
    return {{std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}), std::min({a.z, b.z, c.z})},
            {std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}), std::max({a.z, b.z, c.z})}};
}

Box widened(Box box, double by)
{
    const Point3 d{by, by, by};
    return {box.low - d, box.high + d};
}

/// The box around both.
Box joined(const Box& a, const Box& b)
{
    return {
        {std::min(a.low.x, b.low.x), std::min(a.low.y, b.low.y), std::min(a.low.z, b.low.z)},
        {std::max(a.high.x, b.high.x), std::max(a.high.y, b.high.y), std::max(a.high.z, b.high.z)}};
}

double areaOf(const Box& box)
{
    const Point3 d = box.high - box.low;
    return d.x * d.y + d.y * d.z + d.z * d.x;
}

/// A part of a triangle.
struct Piece {
    Box box;
    int triangle;
};

/// The box around a long thin triangle is large and almost empty, unless the triangle is parallel
/// to an axis. So such triangles are cut across, into as many pieces as make sense and about `most`
/// at most.
void addPieces(int k, const Triangle3& t, int most, std::vector<Piece>& pieces)
{
    const Box box = boxAround(t[0], t[1], t[2]);
    const Point3 n = cross(t[1] - t[0], t[2] - t[0]);
    const double wanted = 0.5 * areaOf(box) / (std::abs(n.x) + std::abs(n.y) + std::abs(n.z));
    if (!(wanted > 2)) {
        pieces.push_back({box, k});
        return;
    }
    int i = 0;
    for (int j = 1; j < 3; ++j)
        if (norm(t[(j + 1) % 3] - t[j]) > norm(t[(i + 1) % 3] - t[i])) i = j;
    // The longest edge is ab, and `foot` is the point on it that is beside c.
    const Point3 a = t[i], b = t[(i + 1) % 3], c = t[(i + 2) % 3], ab = b - a;
    const double at = std::clamp(dot(c - a, ab) / dot(ab, ab), 0.0, 1.0);
    const Point3 foot = a + at * ab, p = box.low, q = box.high;
    const double error = 1e-15 * std::max({std::abs(p.x), std::abs(p.y), std::abs(p.z),
                                           std::abs(q.x), std::abs(q.y), std::abs(q.z)});
    const auto cut = [&](Point3 end, double count) {
        const int all = 1 + int(count);
        Point3 u = foot, v = c;
        for (int j = 1; j <= all; ++j) {
            const double s = double(j) / all;
            const Point3 x = foot + s * (end - foot), y = c + s * (end - c);
            pieces.push_back({widened(joined(boxAround(u, v, x), boxAround(v, x, y)), error), k});
            u = x;
            v = y;
        }
    };
    cut(a, at * std::min(wanted, double(most)));
    cut(b, (1 - at) * std::min(wanted, double(most)));
}

/// The largest number of pieces for each of so many triangles.
int mostPieces(std::size_t triangles)
{
    return int(std::clamp(1e6 / double(triangles + 1), 4.0, 32.0));
}

/// Pieces that are close to a place.
class Pieces {
public:
    explicit Pieces(std::vector<Piece> pieces)
        : pieces_(std::move(pieces)), tree_(pieces_, [](const Piece& piece) { return piece.box; })
    {}
    /// Calls visit(k) for each triangle k with a piece whose box touches this one.
    template <class Visit>
    void findTouching(const Box& box, const Visit& visit) const
    {
        tree_.findTouching(box, [&](int i) {
            if (box.touches(pieces_[i].box)) visit(pieces_[i].triangle);
        });
    }

private:
    std::vector<Piece> pieces_;
    BoxTree tree_;
};

/// If more triangles than this have a corner in common, they are a crowd, and the corner is its
/// hub. The boxes of all of them touch there. So not all pairs of them are looked at.
constexpr int MANY = 50;

} // namespace

std::vector<std::array<int, 2>> findCrossings(const std::vector<Point3>& points,
                                              const std::vector<std::array<int, 3>>& triangles,
                                              std::size_t most)
{
    std::vector<int> number(points.size(), 0);
    for (const auto& t : triangles)
        for (const int v : t) ++number[v];
    const auto isHub = [&](int v) { return number[v] > MANY; };
    const auto has = [&](int k, int v) {
        const auto& t = triangles[k];
        return t[0] == v || t[1] == v || t[2] == v;
    };

    std::vector<std::array<int, 2>> found;
    std::vector<int> seen(triangles.size(), 0); // so that each pair is looked at once
    int clock = 0;
    /// Looks at triangles k and l, unless they have a hub in common that comes before this one.
    const auto look = [&](int k, int l, int firstHub) {
        if (l <= k || seen[l] == clock || found.size() >= most) return;
        seen[l] = clock;
        for (const int v : triangles[k])
            if (v < firstHub && isHub(v) && has(l, v)) return;
        if (doCross(points, triangles[k], triangles[l])) found.push_back({k, l});
    };

    // First those that have no hub in common. Each crowd has a tree of its own, and so have the
    // triangles without a hub.
    struct Crowd {
        int hub;
        std::vector<int> members;
        std::vector<Piece> pieces; // of those that have no larger crowd
    };
    std::vector<Crowd> crowds{{NONE, {}, {}}};
    std::vector<int> crowdAt(points.size(), 0);
    const int parts = mostPieces(triangles.size());
    const auto cut = [&](int k, std::vector<Piece>& pieces) {
        const auto& [a, b, c] = triangles[k];
        addPieces(k, {points[a], points[b], points[c]}, parts, pieces);
    };
    for (int k = 0; k < int(triangles.size()); ++k) {
        int largest = 0;
        for (const int v : triangles[k]) {
            if (!isHub(v)) continue;
            if (crowdAt[v] == 0) {
                crowdAt[v] = int(crowds.size());
                crowds.push_back({v, {}, {}});
            }
            crowds[crowdAt[v]].members.push_back(k);
            if (largest == 0 || number[v] > number[crowds[largest].hub]) largest = crowdAt[v];
        }
        cut(k, crowds[largest].pieces);
    }
    std::vector<Pieces> trees;
    std::vector<Piece> all; // the boxes around the crowds
    for (int i = 0; i < int(crowds.size()); ++i) {
        std::vector<Piece>& pieces = crowds[i].pieces;
        if (!pieces.empty()) {
            Box box = pieces[0].box;
            for (const Piece& piece : pieces) box = joined(box, piece.box);
            all.push_back({box, i});
        }
        trees.emplace_back(std::move(pieces));
    }
    const Pieces around(std::move(all));
    std::vector<Piece> own;
    for (int k = 0; k < int(triangles.size()) && found.size() < most; ++k) {
        checkStop();
        own.clear();
        cut(k, own);
        ++clock;
        for (const Piece& piece : own)
            around.findTouching(piece.box, [&](int i) {
                if (i > 0 && has(k, crowds[i].hub)) return;
                trees[i].findTouching(piece.box, [&](int l) { look(k, l, int(points.size())); });
            });
    }

    // In each crowd look at the directions instead: if two such triangles meet anywhere else, they
    // are in the same direction from the hub.
    for (std::size_t i = 1; i < crowds.size(); ++i) {
        const int hub = crowds[i].hub;
        std::vector<Piece> arcs;
        for (const int k : crowds[i].members) {
            const auto& t = triangles[k];
            const int j = t[0] == hub ? 0 : t[1] == hub ? 1 : 2;
            const Point3 a = direction(points[hub], points[t[(j + 1) % 3]]),
                         b = direction(points[hub], points[t[(j + 2) % 3]]);
            // All directions between a and b are this close to the line between them.
            const double bulge = 1 - 0.5 * norm(a + b) + 1e-12;
            arcs.push_back({widened(boxAround(a, b, b), bulge), k});
        }
        const Pieces tree(arcs);
        for (const Piece& arc : arcs) {
            checkStop();
            ++clock;
            tree.findTouching(arc.box, [&](int l) { look(arc.triangle, l, hub); });
        }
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
    if (alone.empty()) return {NONE, NONE};
    const BoxTree tree(alone, [&](int v) { return Box{points[v], points[v]}; });
    const int parts = mostPieces(triangles.size());
    std::vector<Piece> pieces;
    std::array<int, 2> found{NONE, NONE};
    for (std::size_t k = 0; k < triangles.size() && found[0] == NONE; ++k) {
        checkStop();
        const auto& [a, b, c] = triangles[k];
        const Triangle3 t{points[a], points[b], points[c]};
        pieces.clear();
        addPieces(int(k), t, parts, pieces);
        for (const Piece& piece : pieces)
            tree.findTouching(piece.box, [&](int i) {
                const Point3 p = points[alone[i]];
                if (sideOf(t, p) == 0 && meets(p, p, 0, 0, t)) found = {alone[i], int(k)};
            });
    }
    return found;
}

} // namespace adelaide::detail
