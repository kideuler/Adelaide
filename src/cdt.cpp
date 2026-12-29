#include "cdt.hpp"
#include "stop.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <utility>

namespace adelaide::detail {
namespace {

/// After so many crossings it is time to give up.
constexpr std::size_t MANY_CROSSINGS = 1000;

double distance(Vec2 a, Vec2 b) { return std::sqrt(dot(b - a, b - a)); }

/// The same segment in the direction from a, which is one of its ends.
Segment startingAt(int a, const Segment& s)
{
    return s.a == a ? s : Segment{s.b, s.a, s.edge, -s.side, s.matRight, s.matLeft};
}

/// Position of cell (x, y) along a Hilbert curve through a 2^16 x 2^16 grid.
std::uint32_t hilbertIndex(std::uint32_t x, std::uint32_t y)
{
    std::uint32_t d = 0;
    for (std::uint32_t half = 1u << 15; half > 0; half >>= 1) {
        const std::uint32_t right = (x & half) != 0, upper = (y & half) != 0;
        d += half * half * ((3 * right) ^ upper);
        if (!upper) {
            if (right) {
                x = 0xffff - x;
                y = 0xffff - y;
            }
            std::swap(x, y);
        }
    }
    return d;
}

/// A box around some points.
struct Bounds {
    Vec2 low, high;

    explicit Bounds(Vec2 p) : low(p), high(p) {}
    void add(Vec2 p)
    {
        low = {std::min(low.x, p.x), std::min(low.y, p.y)};
        high = {std::max(high.x, p.x), std::max(high.y, p.y)};
    }
    double size() const { return std::max(high.x - low.x, high.y - low.y); }
};

using Item = std::pair<std::uint32_t, int>; // a cell of a grid, and the number of a point in it

/// Sorts points along a Hilbert curve. Those in the same cell of the grid are sorted along a finer
/// curve of their own, so clusters of any size do no harm.
void sortAlongCurve(const std::vector<Vec2>& points, Item* first, Item* last)
{
    if (last - first < 2) return;
    checkStop();
    Bounds box(points[first->second]);
    for (const Item* item = first; item != last; ++item) box.add(points[item->second]);
    if (!(box.size() > 0)) return;
    const double cells = 0xffff / box.size();
    for (Item* item = first; item != last; ++item) {
        const Vec2 cell = cells * (points[item->second] - box.low);
        item->first = hilbertIndex(std::uint32_t(cell.x), std::uint32_t(cell.y));
    }
    std::sort(first, last);
    for (Item* end = first; first != last; first = end) {
        while (end != last && end->first == first->first) ++end;
        sortAlongCurve(points, first, end);
    }
}

/// The order in which to insert points: random rounds of doubling size, each sorted along a
/// Hilbert curve. Following a smooth boundary instead can take quadratic time.
std::vector<int> insertionOrder(const std::vector<Vec2>& points)
{
    constexpr int LAST = 31; // half of the points are in this round, a quarter in the one before...
    std::vector<std::vector<Item>> rounds(LAST + 1);
    for (std::size_t k = 0; k < points.size(); ++k) {
        std::uint64_t z = (k + 1) * 0x9e3779b97f4a7c15u; // splitmix64: the same on every platform
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9u;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebu;
        z ^= z >> 31;
        int round = LAST;
        for (; (z & 1) && round > 0; z >>= 1) --round;
        rounds[round].emplace_back(0, int(k));
    }
    std::vector<int> order;
    order.reserve(points.size());
    for (std::vector<Item>& round : rounds) {
        sortAlongCurve(points, round.data(), round.data() + round.size());
        for (const Item& item : round) order.push_back(item.second);
    }
    return order;
}

} // namespace

Cdt::Cdt(std::vector<Vec2> points, std::vector<Segment> segments, double tolerance,
         bool zeroIsOutside)
    : P(std::move(points)), S(std::move(segments)), given(S.size()), tolerance_(tolerance),
      zeroIsOutside_(zeroIsOutside)
{
    std::iota(given.begin(), given.end(), 0);
    Bounds box(P.at(0));
    for (const Vec2& p : P) box.add(p);
    const std::vector<int> order = insertionOrder(P);

    const int n = int(P.size());
    const Vec2 c = 0.5 * (box.low + box.high);
    const double D = 20 * box.size();
    P.push_back({c.x - D, c.y - D});
    P.push_back({c.x + D, c.y - D});
    P.push_back({c.x, c.y + D});
    v2t.assign(P.size(), NONE);
    v2t[n] = v2t[n + 1] = v2t[n + 2] = 0;
    T.push_back({{n, n + 1, n + 2}});

    std::vector<int> vertexOf(n); // k, or an earlier point in the same place
    int last = 0;
    for (const int k : order) {
        checkStop();
        const int t = locate(P[k], last);
        vertexOf[k] = k;
        const auto compare = [&](int v) {
            if (v < n && distance(P[v], P[k]) <= tolerance_) vertexOf[k] = v;
        };
        for (const int v : T[t].v) compare(v);
        if (vertexOf[k] == k) {
            dig(P[k], t); // the closest vertex would be a neighbour, so it is at the rim
            for (const RimEdge& e : rim_) compare(e.a);
        }
        if (vertexOf[k] == k) plant(k, 0);
        last = v2t[vertexOf[k]];
    }

    for (Segment& s : S) {
        s.a = vertexOf[s.a];
        s.b = vertexOf[s.b];
    }
    // Many segments are edges already. The others follow in random order: one by one through a
    // stack of thin layers, for example, can take quadratic time.
    std::vector<int> rest;
    for (int s = 0; s < int(S.size()); ++s) {
        checkStop(s);
        if (!setIfEdge(s)) rest.push_back(s);
    }
    std::minstd_rand random;
    for (std::size_t k = rest.size(); k > 1; --k) std::swap(rest[k - 1], rest[random() % k]);
    for (std::size_t k = 0; k < rest.size() && crossings_.size() < MANY_CROSSINGS; ++k) {
        checkStop();
        while (!recover(rest[k])) rest.push_back(int(S.size()) - 1); // it was split
    }
    joinLayers();
    if (!crossings_.empty()) reportCrossings();
}

// This is the method of Shewchuk and Brown, with a repair of its own for points that cut a corner.
Cdt::Cdt(std::vector<Vec2> chain)
    : P(std::move(chain)), v2t(P.size(), 0), tolerance_(0), zeroIsOutside_(false)
{
    // Take the points out of the chain in random order, until one is left between the ends. But
    // never take one that is closer to the line than both of its neighbours at that time: the
    // triangles at the chain would wind around it.
    const int last = int(P.size()) - 1;
    std::vector<int> order(last - 1), before(last + 1), after(last + 1);
    std::iota(order.begin(), order.end(), 1);
    std::iota(before.begin(), before.end(), -1);
    std::iota(after.begin(), after.end(), 1);
    const auto isCloser = [&](int i, int j) { return turn(P[0], P[last], P[j], P[i]) < 0; };
    std::minstd_rand random;
    for (std::size_t count = order.size(); count > 1; --count) {
        std::size_t k;
        do k = random() % count;
        while (isCloser(order[k], before[order[k]]) && isCloser(order[k], after[order[k]]));
        const int i = order[k];
        after[before[i]] = after[i];
        before[after[i]] = before[i];
        std::swap(order[k], order[count - 1]);
    }

    // Put them back the other way round.
    T.reserve(last + 1);
    T.push_back({{order[0], 0, last}});
    std::vector<Edge> stack;
    for (std::size_t k = 1; k < order.size(); ++k) {
        checkStop();
        const int i = order[k], a = before[i], b = after[i];
        const Side e = findEdge(a, b); // it is at the end of the mesh
        if (orient(P[i], P[a], P[b]) >= 0) {
            v2t[i] = int(T.size());
            T[e.t].n[e.i] = v2t[i];
            T[e.t].s[e.i] = NONE;
            T.push_back({{i, a, b}, {e.t, NONE, NONE}});
            stack.push_back(edge(v2t[i], 0));
            flipEdges(stack, [this](int t, int side) { return !isDelaunay(t, side); });
        } else {
            // The point is inside, and the corner in front of it has to go.
            dig(P[i], locate(P[i], e.t, a));
            plant(i, 0);
            for (const int end : {a, b}) {
                S.push_back({i, end});
                given.push_back(NONE);
                recover(int(S.size()) - 1);
            }
            remove(findEdge(a, b).t);
        }
    }
}

Side Cdt::across(Side e) const
{
    const int u = T[e.t].n[e.i], b = T[e.t].v[prev(e.i)]; // the edge starts at b there
    return {u, prev(T[u].indexOf(b))};
}

double Cdt::inCircumcircle(int t, Vec2 x) const
{
    const Triangle& tri = T[t];
    return incircle(P[tri.v[0]], P[tri.v[1]], P[tri.v[2]], x);
}

int Cdt::insert(Vec2 x, int seed)
{
    if (!dig(x, seed)) return NONE;
    const int id = int(P.size());
    P.push_back(x);
    v2t.push_back(NONE);
    plant(id, T[seed].mat);
    return id;
}

int Cdt::insert(Vec2 x, int t, const std::function<bool(int)>& isInTheWay,
                const std::function<bool(int, int, int)>& isTooClose)
{
    mark_.resize(T.size(), 0);
    ++stamp_;
    const auto isIn = [this](int u) { return u != NONE && mark_[u] == stamp_; };

    // x sees all of the rim, always: so a triangle can only be added if x sees its two other edges.
    // Neither may be at the rim already, or the vertex between them would be lost.
    cavity_.assign(1, t);
    mark_[t] = stamp_;
    for (std::size_t k = 0; k < cavity_.size(); ++k)
        for (int i = 0; i < 3; ++i) {
            const Triangle& tri = T[cavity_[k]];
            const int u = tri.n[i];
            if (u == NONE || tri.s[i] != NONE || isIn(u)) continue;
            const Side other = across({cavity_[k], i});
            if (isIn(T[u].n[next(other.i)]) || isIn(T[u].n[prev(other.i)])) continue;
            const Vec2 a = P[tri.v[next(i)]], b = P[tri.v[prev(i)]], c = P[T[u].v[other.i]];
            if (orient(a, c, x) <= 0 || orient(c, b, x) <= 0) continue;
            if (orient(a, b, x) > 0 && !isInTheWay(u)) continue; // else x is on the edge
            mark_[u] = stamp_;
            cavity_.push_back(u);
        }

    rim_.clear();
    for (const int k : cavity_)
        for (int i = 0; i < 3; ++i) {
            const Triangle& tri = T[k];
            if (tri.s[i] == NONE && isIn(tri.n[i])) continue;
            const int a = tri.v[next(i)], b = tri.v[prev(i)];
            if (orient(P[a], P[b], x) <= 0 || isTooClose(a, b, tri.s[i])) return NONE;
            rim_.push_back({a, b, tri.n[i], tri.s[i]});
        }
    const int id = int(P.size());
    P.push_back(x);
    v2t.push_back(NONE);
    plant(id, T[t].mat);
    return id;
}

/// Finds the triangles that make way for a new vertex at x, and the rim of their cavity. Returns
/// false if a segment hides x. This is the method of Bowyer and Watson. The new vertex sees the
/// whole rim: the test of its edges proves it.
bool Cdt::dig(Vec2 x, int seed)
{
    mark_.resize(T.size(), 0);
    ++stamp_;

    cavity_.assign(1, seed);
    rim_.clear();
    mark_[seed] = stamp_;
    for (std::size_t k = 0; k < cavity_.size(); ++k) {
        checkStop(k);
        const Triangle& t = T[cavity_[k]];
        for (int i = 0; i < 3; ++i) {
            const int u = t.n[i];
            if (t.s[i] == NONE && u != NONE) { // never cross a segment
                if (mark_[u] == stamp_) continue;
                if (inCircumcircle(u, x) > 0) {
                    mark_[u] = stamp_;
                    cavity_.push_back(u);
                    continue;
                }
            }
            const int a = t.v[next(i)], b = t.v[prev(i)];
            if (orient(P[a], P[b], x) <= 0) return false;
            rim_.push_back({a, b, u, t.s[i]});
        }
    }
    return true;
}

/// Fills the cavity with the triangles around vertex `id`. They are of this material, like all
/// that were there: there was no segment between them.
void Cdt::plant(int id, int mat)
{
    from_.resize(P.size());
    // The rim has two edges more than the cavity had triangles: reuse those and add two.
    cavity_.push_back(int(T.size()));
    cavity_.push_back(int(T.size()) + 1);
    T.resize(T.size() + 2);
    for (std::size_t k = 0; k < rim_.size(); ++k) {
        const auto [a, b, u, s] = rim_[k];
        const int t = cavity_[k];
        T[t] = {{a, b, id}, {NONE, NONE, u}, {NONE, NONE, s}, mat};
        if (u != NONE) T[u].n[prev(T[u].indexOf(b))] = t;
        from_[a] = v2t[a] = t;
    }
    for (const int t : cavity_) {
        const int r = from_[T[t].v[1]];
        T[t].n[0] = r;
        T[r].n[1] = t;
    }
    v2t[id] = cavity_[0];
}

// Walks from t to the triangle that x is in. In a Delaunay triangulation this cannot run in
// circles.
int Cdt::locate(Vec2 x, int t) const
{
    for (int i = 0; i < 3; ++i) {
        const Triangle& tri = T[t];
        if (orient(P[tri.v[next(i)]], P[tri.v[prev(i)]], x) < 0) {
            t = tri.n[i];
            i = -1;
        }
    }
    return t;
}

/// The same if x can be seen from vertex a. t is the first triangle there, clockwise, and x is not
/// behind it.
int Cdt::locate(Vec2 x, int t, int a) const
{
    int k = T[t].indexOf(a);
    while (orient(P[a], P[T[t].v[next(k)]], x) < 0) {
        t = T[t].n[prev(k)];
        k = T[t].indexOf(a);
    }
    for (Side e{t, k}; orient(P[T[e.t].v[next(e.i)]], P[T[e.t].v[prev(e.i)]], x) < 0; t = e.t) {
        e = across(e);
        e.i = orient(P[a], x, P[T[e.t].v[e.i]]) > 0 ? next(e.i) : prev(e.i);
    }
    return t;
}

std::vector<int> Cdt::sort(int first)
{
    // From one triangle to its neighbours, and from there to theirs, always the oldest one first.
    std::vector<int> order, number(T.size(), NONE);
    const auto add = [&](int t) {
        if (t == NONE || number[t] != NONE) return;
        number[t] = int(order.size());
        order.push_back(t);
    };
    int start = 0;
    for (std::size_t k = 0; k < T.size(); ++k) {
        checkStop();
        while (k == order.size()) add(start++);
        for (const int t : T[order[k]].n) add(t);
    }

    // Vertices follow the first triangle that has them.
    std::vector<int> old(first), index(P.size(), NONE);
    for (int v = 0; v < first; ++v) old[v] = index[v] = v;
    std::vector<Triangle> sorted;
    sorted.reserve(T.size());
    for (const int t : order) {
        Triangle tri = T[t];
        for (int& v : tri.v) {
            if (index[v] == NONE) {
                index[v] = int(old.size());
                old.push_back(v);
            }
            v = index[v];
            v2t[v] = int(sorted.size());
        }
        for (int& u : tri.n)
            if (u != NONE) u = number[u];
        sorted.push_back(tri);
    }
    T = std::move(sorted);
    std::vector<Vec2> places;
    places.reserve(old.size());
    for (const int v : old) places.push_back(P[v]);
    P = std::move(places);
    return old;
}

Side Cdt::findEdge(int a, int b) const
{
    // Go around both of them, a triangle at a time, first counter-clockwise, then clockwise if
    // there is an end to that.
    struct Turn {
        int center, other, t;
        bool ccw = true;
    };
    std::array<Turn, 2> turns{{{a, b, v2t[a]}, {b, a, v2t[b]}}};
    for (;;)
        for (Turn& turn : turns) {
            const Triangle& tri = T[turn.t];
            const int k = tri.indexOf(turn.center);
            if (tri.v[next(k)] == turn.other) return {turn.t, prev(k)};
            if (tri.v[prev(k)] == turn.other) return {turn.t, next(k)};
            turn.t = tri.n[turn.ccw ? next(k) : prev(k)];
            if (turn.t == v2t[turn.center] || (turn.t == NONE && !turn.ccw)) return {};
            if (turn.t == NONE) turn = {turn.center, turn.other, v2t[turn.center], false};
        }
}

/// Whether there are more triangles around a than around b, or a is at the end of the mesh. Does
/// not take longer if there are very many around one of them.
bool Cdt::isBusier(int a, int b) const
{
    for (int t = v2t[a], u = v2t[b];;) {
        u = T[u].n[next(T[u].indexOf(b))];
        if (u == v2t[b]) return true;
        if (u == NONE) return false;
        t = T[t].n[next(T[t].indexOf(a))];
        if (t == v2t[a]) return false;
        if (t == NONE) return true;
    }
}

void Cdt::setSegment(Side e, int s)
{
    const Side other = across(e);
    T[e.t].s[e.i] = T[other.t].s[other.i] = s;
}

/// Segment s joins the same points as segment `old`.
void Cdt::mergeSegments(int old, int s)
{
    Segment& into = S[old];
    const Segment from = startingAt(into.a, S[s]);
    into.side += from.side;
    const auto merge = [&](int& mat, int other) {
        if (mat != 0 && other != 0 && mat != other)
            fail(ErrorCode::WrongMaterials,
                 name(old) + " has both material " + std::to_string(mat) + " and " +
                     std::to_string(other) + " on one side",
                 {old, s});
        if (mat == 0) mat = other;
    };
    merge(into.matLeft, from.matLeft);
    merge(into.matRight, from.matRight);
}

/// Whether m is on the straight line from a to b. `side` is twice the area of the three.
bool Cdt::isOn(int m, int a, int b, double side) const
{
    if (side == 0) return dot(P[m] - P[a], P[b] - P[a]) > 0; // it cannot be beyond b
    const double length = distance(P[a], P[b]);
    return std::abs(side) <= tolerance_ * length && distance(P[a], P[m]) < length &&
           distance(P[m], P[b]) < length; // so the parts are shorter: that has an end
}

/// Edge e joins the ends of segment s. Returns the vertex next to it that is on the segment too,
/// or NONE.
int Cdt::vertexOn(int s, Side e) const
{
    const int a = S[s].a, b = S[s].b;
    if (tolerance_ > 0)
        for (const Side side : {e, across(e)})
            if (const int m = T[side.t].v[side.i]; isOn(m, a, b, orient(P[a], P[b], P[m])))
                return m;
    return NONE;
}

/// Returns false if there is no edge where segment s is to be, or a vertex is on the segment.
bool Cdt::setIfEdge(int s)
{
    const int a = S[s].a, b = S[s].b;
    if (a == b) return true;
    const Side e = findEdge(a, b);
    if (e.t == NONE || vertexOn(s, e) != NONE) return false;
    const int old = T[e.t].s[e.i];
    if (old == NONE) {
        setSegment(e, s);
    } else if (S[old].edge == S[s].edge && !zeroIsOutside_) { // a line that is used twice
        mergeSegments(old, s);
    } else {
        covered_.emplace_back(old, s);
    }
    return true;
}

/// Segments are in one place where the layer between them is thinner than the tolerance, as in the
/// tips of a crescent. They become one that has on either side what is beyond the layers. But if
/// nothing is known to be between them, then two regions touch without a common edge, and that is
/// a mistake.
void Cdt::joinLayers()
{
    std::map<int, std::vector<int>> places; // the segments that are there, one or more
    for (const std::pair<int, int>& pair : covered_) {
        const int first = pair.first, s = pair.second;
        std::vector<int>& there = places[first];
        if (there.empty()) there.push_back(first);
        const auto isTwin = [&](int other) {
            return S[other].edge == S[s].edge && !zeroIsOutside_;
        };
        const auto twin = std::find_if(there.begin(), there.end(), isTwin);
        if (twin == there.end())
            there.push_back(s);
        else
            mergeSegments(*twin, s);
    }
    covered_.clear();

    struct Sides {
        std::vector<int> left, right; // segments on the left and on the right of a material
    };
    for (const auto& [first, there] : places) {
        Segment joined{S[first].a, S[first].b, S[first].edge, 0};
        std::map<int, Sides> materials;
        for (const int s : there) {
            const Segment turned = startingAt(joined.a, S[s]);
            joined.side += turned.side;
            materials[turned.matRight].left.push_back(s);
            materials[turned.matLeft].right.push_back(s);
        }
        if (!zeroIsOutside_) materials.erase(0); // it can be anything
        std::set<int> besideLayers;
        for (const auto& [mat, sides] : materials) {
            const auto& [left, right] = sides;
            if (left.size() < right.size()) joined.matLeft = mat;
            if (left.size() > right.size()) joined.matRight = mat;
            if (left.empty() || right.empty() || (left.size() == 1 && left == right)) continue;
            besideLayers.insert(left.begin(), left.end());
            besideLayers.insert(right.begin(), right.end());
            layers_.push_back({first, mat, {left[0], right[0]}});
        }
        for (const int s : there)
            if (s != first && besideLayers.count(s) + besideLayers.count(first) < 2)
                crossings_.emplace_back(first, s);
        S[first] = joined;
    }
}

// The triangles that the segment crosses make way for others on either side of it. If it crosses
// others that are there already, that is noted, and it is left out. If there is a vertex on the
// segment, it becomes the part up to there, the other part is added to S, and the result is false:
// try again.
bool Cdt::recover(int s)
{
    if (setIfEdge(s)) return true;
    int a = S[s].a, b = S[s].b;
    if (isBusier(a, b)) std::swap(a, b);

    const auto splitAt = [&](int m) {
        S.push_back(S[s]);
        given.push_back(given[s]);
        if (S[s].a == a)
            S[s].b = S.back().a = m;
        else
            S[s].a = S.back().b = m;
        return false;
    };

    // Go from a to b. The segment leaves triangle e.t through edge e.i. On either side of it is a
    // chain of vertices.
    Side e{v2t[a], 0};
    for (;; e.t = T[e.t].n[next(e.i)]) {
        e.i = T[e.t].indexOf(a);
        const int p = T[e.t].v[next(e.i)], q = T[e.t].v[prev(e.i)];
        if (p == b) return splitAt(vertexOn(s, {e.t, prev(e.i)}));
        if (q == b) return splitAt(vertexOn(s, {e.t, next(e.i)}));
        const double toP = orient(P[a], P[b], P[p]), toQ = orient(P[a], P[b], P[q]);
        if (isOn(p, a, b, toP)) return splitAt(p);
        if (isOn(q, a, b, toQ)) return splitAt(q);
        if (toP < 0 && toQ > 0) break;
    }
    Chain left{{a}, {}}, right{{a}, {}};
    left.add(T[e.t], prev(e.i), next(e.i));
    right.add(T[e.t], next(e.i), prev(e.i));
    std::vector<int> crossed;
    bool isFree = true;
    for (;;) {
        crossed.push_back(e.t);
        if (const int other = T[e.t].s[e.i]; other != NONE) {
            crossings_.emplace_back(other, s);
            isFree = false;
        }
        e = across(e);
        const int r = T[e.t].v[e.i];
        const double side = r == b ? 0 : orient(P[a], P[b], P[r]);
        if (r != b && isOn(r, a, b, side)) return splitAt(r);
        if (side >= 0) left.add(T[e.t], e.i, prev(e.i));
        if (side <= 0) right.add(T[e.t], e.i, next(e.i));
        if (r == b) break;
        e.i = side > 0 ? next(e.i) : prev(e.i);
    }
    if (!isFree) return true;
    crossed.push_back(e.t);
    std::reverse(right.v.begin(), right.v.end());
    std::reverse(right.beyond.begin(), right.beyond.end());
    fill(crossed, {left, right}, s);
    return true;
}

/// Puts other triangles into the space of those that segment s crosses.
void Cdt::fill(const std::vector<int>& crossed, const std::array<Chain, 2>& chains, int s)
{
    mark_.resize(T.size(), 0);
    ++stamp_;
    for (const int t : crossed) mark_[t] = stamp_;

    const int* slot = crossed.data(); // there are as many as before
    std::vector<Side> middle, inner;
    for (const Chain& chain : chains) {
        std::vector<Vec2> points(chain.v.size());
        std::transform(chain.v.begin(), chain.v.end(), points.begin(), [&](int v) { return P[v]; });
        const std::vector<Triangle> filling = std::move(Cdt(std::move(points)).T);
        for (std::size_t k = 0; k < filling.size(); ++k) {
            const Triangle& from = filling[k];
            Triangle& t = T[slot[k]];
            t = {{chain.v[from.v[0]], chain.v[from.v[1]], chain.v[from.v[2]]}};
            for (int i = 0; i < 3; ++i) {
                v2t[t.v[i]] = slot[k];
                const int a = from.v[next(i)], b = from.v[prev(i)];
                if (from.n[i] != NONE) {
                    t.n[i] = slot[from.n[i]];
                } else if (a < b) { // from the first vertex of the chain to the last one
                    middle.push_back({slot[k], i});
                } else {
                    const auto [u, wall] = chain.beyond[b];
                    t.n[i] = u;
                    t.s[i] = wall;
                    if (u != NONE && mark_[u] == stamp_)
                        inner.push_back({slot[k], i});
                    else if (u != NONE)
                        T[u].n[prev(T[u].indexOf(t.v[prev(i)]))] = slot[k];
                }
            }
        }
        slot += filling.size();
    }

    // The two sides meet at the segment. Where the segment went around the end of an edge, both
    // sides of that edge are new.
    const auto ends = [&](Side e) {
        const Triangle& t = T[e.t];
        return std::minmax({t.v[next(e.i)], t.v[prev(e.i)]});
    };
    std::sort(inner.begin(), inner.end(), [&](Side e, Side f) { return ends(e) < ends(f); });
    inner.insert(inner.end(), middle.begin(), middle.end());
    for (std::size_t k = 0; k < inner.size(); k += 2) {
        T[inner[k].t].n[inner[k].i] = inner[k + 1].t;
        T[inner[k + 1].t].n[inner[k + 1].i] = inner[k].t;
    }
    setSegment(middle[0], s);
}

/// Takes a triangle away. The last one gets its number.
void Cdt::remove(int t)
{
    for (int i = 0; i < 3; ++i) {
        if (T[t].n[i] == NONE) continue;
        const Side other = across({t, i});
        T[other.t].n[other.i] = NONE;
        v2t[T[t].v[next(i)]] = v2t[T[t].v[prev(i)]] = other.t;
    }
    const int last = int(T.size()) - 1;
    T[t] = T[last];
    T.pop_back();
    if (t == last) return;
    for (const int u : T[t].n)
        if (u != NONE) std::replace(T[u].n.begin(), T[u].n.end(), last, t);
    for (const int v : T[t].v)
        if (v2t[v] == last) v2t[v] = t;
}

// t = (a, b, c) and its neighbour u = (d, c, b) become t = (a, b, d) and u = (a, d, c).
void Cdt::flip(int t, int i)
{
    const Triangle old = T[t];
    const int u = old.n[i];
    const Triangle opp = T[u];
    const int a = old.v[i], b = old.v[next(i)], c = old.v[prev(i)];
    const int j = opp.indexOf(c); // d, c, b
    const int d = opp.v[prev(j)];

    const int bd = opp.n[j], dc = opp.n[next(j)];       // the neighbours beyond b-d and d-c
    const int ab = old.n[prev(i)], ca = old.n[next(i)]; // the neighbours beyond a-b and c-a
    T[t] = {{a, b, d}, {bd, u, ab}, {opp.s[j], NONE, old.s[prev(i)]}, old.mat};
    T[u] = {{a, d, c}, {dc, ca, t}, {opp.s[next(j)], old.s[next(i)], NONE}, old.mat};
    if (bd != NONE) std::replace(T[bd].n.begin(), T[bd].n.end(), u, t);
    if (ca != NONE) std::replace(T[ca].n.begin(), T[ca].n.end(), t, u);
    v2t[a] = v2t[b] = v2t[d] = t;
    v2t[c] = u;
}

/// Whether the vertex on the other side of edge i is not inside the circumcircle of t.
bool Cdt::isDelaunay(int t, int i) const
{
    const Side other = across({t, i});
    return inCircumcircle(t, P[T[other.t].v[other.i]]) <= 0;
}

// An entry that no longer matches its triangle can be skipped: the flip that changed the
// triangle has pushed the edge again.
template <class ShouldFlip>
void Cdt::flipEdges(std::vector<Edge>& stack, const ShouldFlip& shouldFlip,
                    std::vector<int>* changed)
{
    while (!stack.empty()) {
        checkStop();
        const auto [t, i, p, q] = stack.back();
        stack.pop_back();
        const Triangle& tri = T[t];
        if (tri.v[next(i)] != p || tri.v[prev(i)] != q) continue;
        if (tri.s[i] != NONE || tri.n[i] == NONE || !shouldFlip(t, i)) continue;
        const int u = tri.n[i];
        flip(t, i);
        stack.push_back(edge(t, 0));
        stack.push_back(edge(t, 2));
        stack.push_back(edge(u, 0));
        stack.push_back(edge(u, 1));
        if (changed) changed->insert(changed->end(), {t, u});
    }
}

template <class ShouldFlip>
void Cdt::flipAllEdges(const ShouldFlip& shouldFlip)
{
    std::vector<Edge> stack;
    for (int t = 0; t < int(T.size()); ++t)
        for (int i = 0; i < 3; ++i)
            if (T[t].n[i] > t) { // once per edge
                stack.push_back(edge(t, i));
                flipEdges(stack, shouldFlip);
            }
}

void Cdt::restoreDelaunay()
{
    flipAllEdges([this](int t, int i) { return !isDelaunay(t, i); });
}

void Cdt::flipAll(const Test& shouldFlip) { flipAllEdges(shouldFlip); }

void Cdt::flipCreated(const Test& shouldFlip)
{
    std::vector<Edge> stack;
    for (const int t : cavity_)
        for (int i = 0; i < 3; ++i) stack.push_back(edge(t, i));
    flipEdges(stack, shouldFlip, &cavity_);
    std::sort(cavity_.begin(), cavity_.end());
    cavity_.erase(std::unique(cavity_.begin(), cavity_.end()), cavity_.end());
}

void Cdt::carve(Interior rule)
{
    // Winding number of every triangle, from the outside in.
    constexpr int UNSEEN = -1;
    const int super = int(P.size()) - 3;
    std::vector<int> wind(T.size(), UNSEEN);
    std::vector<int> stack{v2t[super]};
    wind[v2t[super]] = 0;
    while (!stack.empty()) {
        checkStop();
        const int t = stack.back();
        stack.pop_back();
        for (int i = 0; i < 3; ++i) {
            const int u = T[t].n[i], s = T[t].s[i];
            if (u == NONE || wind[u] != UNSEEN) continue;
            wind[u] = wind[t];
            if (s != NONE) {
                if (rule == Interior::EvenOdd)
                    wind[u] ^= S[s].side & 1;
                else
                    wind[u] += S[s].a == T[t].v[next(i)] ? -S[s].side : S[s].side;
            }
            if (wind[u] != 0 && wind[u] != 1)
                fail(ErrorCode::WrongLoops,
                     "the loops do not enclose a domain: " + name(s) +
                         (wind[u] < 0 ? " runs the wrong way or lies outside the others"
                                      : " runs the same way as a loop around it (with side = 0 it "
                                        "would be an interface)"),
                     {s});
            stack.push_back(u);
        }
    }

    spreadMaterials(wind);
    requireLayers(wind);

    std::vector<int> kept(T.size(), NONE); // new index of each triangle
    int count = 0;
    for (std::size_t t = 0; t < T.size(); ++t)
        if (wind[t] == 1) kept[t] = count++;
    if (count == 0) throw Error(ErrorCode::WrongLoops, "the segments do not enclose a domain");
    std::fill(v2t.begin(), v2t.end(), NONE);
    for (std::size_t old = 0; old < T.size(); ++old) {
        const int t = kept[old];
        if (t == NONE) continue;
        Triangle tri = T[old];
        for (int i = 0; i < 3; ++i) {
            if (tri.n[i] != NONE) tri.n[i] = kept[tri.n[i]];
            v2t[tri.v[i]] = t;
            if (tri.s[i] == NONE) continue;
            Segment& s = S[tri.s[i]];
            if (rule == Interior::EvenOdd) { // now the direction is known
                if (s.side & 1)
                    s = {tri.v[next(i)], tri.v[prev(i)], s.edge, 1};
                else
                    s.side = 0;
            }
            (s.a == tri.v[next(i)] ? s.matLeft : s.matRight) = tri.mat;
        }
        T[t] = tri;
    }
    T.resize(count);
    P.resize(super);
    v2t.resize(super);
}

void Cdt::rebuild()
{
    std::vector<int> vertices, segments; // those in use
    std::vector<int> number(P.size());
    std::vector<bool> isUsed(S.size(), false);
    for (const Triangle& t : T)
        for (const int s : t.s)
            if (s != NONE) isUsed[s] = true;
    std::vector<Vec2> points;
    for (int v = 0; v < int(P.size()); ++v) {
        if (v2t[v] == NONE) continue;
        number[v] = int(vertices.size());
        vertices.push_back(v);
        points.push_back(P[v]);
    }
    std::vector<Segment> lines;
    for (int s = 0; s < int(S.size()); ++s) {
        if (!isUsed[s]) continue;
        segments.push_back(s);
        lines.push_back(S[s]);
        lines.back().a = number[S[s].a];
        lines.back().b = number[S[s].b];
    }

    Cdt fresh(std::move(points), std::move(lines));
    fresh.carve(Interior::Oriented);
    T = std::move(fresh.T);
    for (Triangle& t : T)
        for (int i = 0; i < 3; ++i) {
            t.v[i] = vertices[t.v[i]];
            if (t.s[i] != NONE) t.s[i] = segments[t.s[i]];
        }
    for (std::size_t k = 0; k < vertices.size(); ++k) v2t[vertices[k]] = fresh.v2t[k];
}

/// Every region between the segments is made of the material that they name.
void Cdt::spreadMaterials(const std::vector<int>& wind)
{
    std::vector<bool> seen(T.size(), false);
    std::vector<int> region;
    for (int first = 0; first < int(T.size()); ++first) {
        if (seen[first]) continue;
        seen[first] = true;
        region.assign(1, first);
        int mat = 0, source = NONE; // and a segment that names it
        for (std::size_t k = 0; k < region.size(); ++k) {
            checkStop(k);
            const Triangle& t = T[region[k]];
            for (int i = 0; i < 3; ++i) {
                const int u = t.n[i], s = t.s[i];
                if (s == NONE) {
                    if (u != NONE && !seen[u]) {
                        seen[u] = true;
                        region.push_back(u);
                    }
                    continue;
                }
                const int named = S[s].a == t.v[next(i)] ? S[s].matLeft : S[s].matRight;
                if (named == 0 || named == mat) continue;
                if (wind[first] == 0)
                    fail(ErrorCode::WrongMaterials,
                         name(s) + " has material " + std::to_string(named) +
                             " on a side that is outside the domain",
                         {s});
                if (mat != 0)
                    fail(ErrorCode::WrongMaterials,
                         "no segments separate material " + std::to_string(mat) + " at " +
                             name(source) + " from material " + std::to_string(named) + " at " +
                             name(s),
                         {source, s});
                mat = named;
                source = s;
            }
        }
        for (const int t : region) T[t].mat = mat;
    }
}

/// A layer can be too thin to see in some places, but not everywhere: from each of them there must
/// be a way to its triangles that leads only along others.
void Cdt::requireLayers(const std::vector<int>& wind) const
{
    const auto isAt = [&](int v, int mat) {
        int t = v2t[v];
        do {
            if (T[t].mat == mat && (wind[t] == 1) == (mat != 0)) return true;
            t = T[t].n[next(T[t].indexOf(v))];
        } while (t != v2t[v]);
        return false;
    };
    std::map<std::pair<int, int>, std::vector<int>> at; // the layers at each vertex, by material
    std::vector<int> found;
    std::vector<bool> isFound(layers_.size(), false);
    for (int k = 0; k < int(layers_.size()); ++k) {
        const auto& [s, mat, sides] = layers_[k];
        for (const int v : {S[s].a, S[s].b}) at[{v, mat}].push_back(k);
        isFound[k] = isAt(S[s].a, mat) || isAt(S[s].b, mat);
        if (isFound[k]) found.push_back(k);
    }
    for (std::size_t i = 0; i < found.size(); ++i) {
        const auto [s, mat, sides] = layers_[found[i]];
        for (const int v : {S[s].a, S[s].b})
            for (const int k : at[{v, mat}]) {
                if (!isFound[k]) found.push_back(k);
                isFound[k] = true;
            }
    }
    const auto lost = std::find(isFound.begin(), isFound.end(), false) - isFound.begin();
    if (lost == std::ptrdiff_t(layers_.size())) return;
    const auto [s, mat, sides] = layers_[lost];
    const int other = sides[S[sides[0]].edge == S[s].edge];
    fail(ErrorCode::Crossing,
         name(s) + " covers another one of edge " + std::to_string(S[other].edge) +
             ": there is nothing left of " +
             (mat != 0 ? "material " + std::to_string(mat) : "the gap") + " between them",
         {sides[0], sides[1]});
}

std::string Cdt::name(int s) const
{
    return "segment " + std::to_string(S[s].a) + "-" + std::to_string(S[s].b) + " (edge " +
           std::to_string(S[s].edge) + ")";
}

/// Throws an error that is about these segments.
void Cdt::fail(ErrorCode code, const std::string& what, std::vector<int> segments) const
{
    std::vector<int> edges;
    for (int& s : segments) {
        edges.push_back(S[s].edge);
        s = given[s];
    }
    throw Error(code, what, std::move(edges), std::move(segments));
}

/// Whether the inner parts of two segments have a point in common, or they cover each other.
bool Cdt::doCross(int s, int t) const
{
    const Vec2 a = P[S[s].a], b = P[S[s].b], c = P[S[t].a], d = P[S[t].b];
    const auto areOpposite = [](double x, double y) {
        return (x < 0 && y > 0) || (x > 0 && y < 0);
    };
    if (std::minmax(S[s].a, S[s].b) == std::minmax(S[t].a, S[t].b)) return S[s].edge != S[t].edge;
    return areOpposite(orient(a, b, c), orient(a, b, d)) &&
           areOpposite(orient(c, d, a), orient(c, d, b));
}

/// Throws an error with all pairs of segments that cross.
void Cdt::reportCrossings()
{
    std::vector<int> leftOut;
    for (const auto& [other, s] : crossings_) leftOut.push_back(s);
    std::sort(leftOut.begin(), leftOut.end());
    leftOut.erase(std::unique(leftOut.begin(), leftOut.end()), leftOut.end());
    // They can also cross some that came later, and each other.
    for (const int s : leftOut) recover(s);
    joinLayers();
    const std::size_t enough = crossings_.size() + MANY_CROSSINGS;
    for (auto s = leftOut.begin(); s != leftOut.end(); ++s)
        for (auto t = leftOut.begin(); t != s && crossings_.size() < enough; ++t)
            if (doCross(*s, *t)) crossings_.emplace_back(*s, *t);

    for (auto& [s1, s2] : crossings_)
        if (s2 < s1) std::swap(s1, s2);
    std::sort(crossings_.begin(), crossings_.end());
    crossings_.erase(std::unique(crossings_.begin(), crossings_.end()), crossings_.end());

    std::vector<int> segments;
    for (const auto& [s1, s2] : crossings_) {
        segments.push_back(s1);
        segments.push_back(s2);
    }
    const auto [first, second] = crossings_[0];
    std::string what = name(first) + " crosses " + name(second);
    if (std::minmax(S[first].a, S[first].b) == std::minmax(S[second].a, S[second].b))
        what = name(first) + " covers " + name(second) +
               " (a side that two regions share must have the same edge number in both)";
    if (crossings_.size() > 1)
        what += "; there are " + std::to_string(crossings_.size() - 1) + " more such pairs";
    if (crossings_.size() >= MANY_CROSSINGS) what += ", or even more";
    fail(ErrorCode::Crossing, what, std::move(segments));
}

} // namespace adelaide::detail
