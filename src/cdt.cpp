#include "cdt.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <random>
#include <string>
#include <utility>

namespace adelaide::detail {
namespace {

double distance(Vec2 a, Vec2 b) { return std::sqrt(dot(b - a, b - a)); }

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

/// The order in which to insert points: random rounds of doubling size, each sorted along a
/// Hilbert curve. Following a smooth boundary instead can take quadratic time.
std::vector<int> insertionOrder(const std::vector<Vec2>& points, Vec2 corner, double size)
{
    struct Item {
        int round;
        std::uint32_t place;
        int k;
    };
    std::vector<Item> items;
    items.reserve(points.size());
    const double cells = size > 0 ? 0xffff / size : 0;
    for (std::size_t k = 0; k < points.size(); ++k) {
        std::uint64_t z = (k + 1) * 0x9e3779b97f4a7c15u; // splitmix64: the same on every platform
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9u;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebu;
        z ^= z >> 31;
        int round = 0; // half of the points stay in round 0, a quarter in round -1, ...
        for (; (z & 1) && round > -64; z >>= 1) --round;
        const Vec2 cell = cells * (points[k] - corner);
        const std::uint32_t place = hilbertIndex(std::uint32_t(cell.x), std::uint32_t(cell.y));
        items.push_back({round, place, int(k)});
    }
    std::sort(items.begin(), items.end(), [](const Item& a, const Item& b) {
        if (a.round != b.round) return a.round < b.round;
        if (a.place != b.place) return a.place < b.place;
        return a.k < b.k;
    });

    std::vector<int> order;
    order.reserve(items.size());
    for (const Item& item : items) order.push_back(item.k);
    return order;
}

} // namespace

Cdt::Cdt(std::vector<Vec2> points, std::vector<Segment> segments, double tolerance)
    : P(std::move(points)), S(std::move(segments)), tolerance_(tolerance)
{
    Vec2 lo = P.at(0), hi = lo;
    for (const Vec2& p : P) {
        lo = {std::min(lo.x, p.x), std::min(lo.y, p.y)};
        hi = {std::max(hi.x, p.x), std::max(hi.y, p.y)};
    }
    const double size = std::max(hi.x - lo.x, hi.y - lo.y);
    const std::vector<int> order = insertionOrder(P, lo, size);

    const int n = int(P.size());
    const Vec2 c = 0.5 * (lo + hi);
    const double D = 20 * size;
    P.push_back({c.x - D, c.y - D});
    P.push_back({c.x + D, c.y - D});
    P.push_back({c.x, c.y + D});
    v2t.assign(P.size(), NONE);
    v2t[n] = v2t[n + 1] = v2t[n + 2] = 0;
    T.push_back({{n, n + 1, n + 2}});

    std::vector<int> vertexOf(n); // k, or an earlier point in the same place
    int last = 0;
    for (const int k : order) {
        const int t = locate(P[k], last);
        vertexOf[k] = k;
        for (const int v : T[t].v)
            if (distance(P[v], P[k]) <= tolerance_) vertexOf[k] = v;
        if (vertexOf[k] == k) insert(P[k], t, k);
        last = v2t[vertexOf[k]];
    }

    for (Segment& s : S) {
        s.a = vertexOf[s.a];
        s.b = vertexOf[s.b];
    }
    for (int s = 0; s < int(S.size()); ++s) recover(s); // S grows when a segment is split
    if (!crossings_.empty()) reportCrossings();
}

int Cdt::apex(Side e) const
{
    const Triangle& u = T[T[e.t].n[e.i]];
    const int b = T[e.t].v[prev(e.i)]; // the edge runs b -> a in u, so the apex comes before b
    return u.v[prev(int(std::find(u.v.begin(), u.v.end(), b) - u.v.begin()))];
}

double Cdt::inCircumcircle(int t, Vec2 x) const
{
    const Triangle& tri = T[t];
    return incircle(P[tri.v[0]], P[tri.v[1]], P[tri.v[2]], x);
}

// Bowyer-Watson. The new vertex sees the whole boundary of the cavity: the last test proves it.
int Cdt::insert(Vec2 x, int seed, int id)
{
    mark_.resize(T.size() + 2, 0);
    from_.resize(P.size() + 1);
    ++stamp_;

    cavity_.assign(1, seed);
    rim_.clear();
    mark_[seed] = stamp_;
    for (std::size_t k = 0; k < cavity_.size(); ++k) {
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
            rim_.push_back({t.v[next(i)], t.v[prev(i)], u, t.s[i]});
        }
    }
    for (const RimEdge& e : rim_)
        if (orient(P[e.a], P[e.b], x) <= 0) return NONE;

    if (id == NONE) {
        id = int(P.size());
        P.push_back(x);
        v2t.push_back(NONE);
    }

    const int mat = T[seed].mat; // of the whole cavity: there is no segment in it
    // The rim has two edges more than the cavity had triangles: reuse those and add two.
    cavity_.push_back(int(T.size()));
    cavity_.push_back(int(T.size()) + 1);
    T.resize(T.size() + 2);
    for (std::size_t k = 0; k < rim_.size(); ++k) {
        const auto [a, b, u, s] = rim_[k];
        const int t = cavity_[k];
        T[t] = {{a, b, id}, {NONE, NONE, u}, {NONE, NONE, s}, mat};
        if (u != NONE)
            for (int i = 0; i < 3; ++i)
                if (T[u].v[next(i)] == b && T[u].v[prev(i)] == a) T[u].n[i] = t;
        from_[a] = v2t[a] = t;
    }
    for (const int t : cavity_) {
        const int r = from_[T[t].v[1]];
        T[t].n[0] = r;
        T[r].n[1] = t;
    }
    v2t[id] = cavity_[0];
    return id;
}

// Walks towards x. In a Delaunay triangulation this cannot run in circles.
int Cdt::locate(Vec2 x, int t) const
{
    for (int i = 0; i < 3; ++i) {
        const Triangle& tri = T[t];
        if (orient(P[tri.v[next(i)]], P[tri.v[prev(i)]], x) < 0) {
            if (tri.s[i] != NONE) return NONE;
            t = tri.n[i];
            i = -1;
        }
    }
    return t;
}

Side Cdt::findEdge(int a, int b) const
{
    // Turn around a, first counter-clockwise, then clockwise if there is an end to that.
    for (const bool ccw : {true, false}) {
        int t = v2t[a];
        do {
            const Triangle& tri = T[t];
            const int k = int(std::find(tri.v.begin(), tri.v.end(), a) - tri.v.begin());
            if (tri.v[next(k)] == b) return {t, prev(k)};
            if (tri.v[prev(k)] == b) return {t, next(k)};
            t = tri.n[ccw ? next(k) : prev(k)];
        } while (t != v2t[a] && t != NONE);
        if (t != NONE) break;
    }
    return {};
}

void Cdt::setSegment(Side e, int s)
{
    const int u = T[e.t].n[e.i];
    const int b = T[e.t].v[prev(e.i)];
    T[e.t].s[e.i] = s;
    for (int i = 0; i < 3; ++i)
        if (T[u].v[next(i)] == b && T[u].n[i] == e.t) T[u].s[i] = s;
}

/// Segment s joins the same points as segment `old`.
void Cdt::mergeSegments(int old, int s)
{
    Segment& into = S[old];
    const Segment& from = S[s];
    const bool same = into.a == from.a; // the same direction
    into.w += same ? from.w : -from.w;
    const auto merge = [&](int& mat, int other) {
        if (mat != 0 && other != 0 && mat != other)
            throw Error(ErrorCode::WrongMaterials,
                        name(old) + " has both material " + std::to_string(mat) + " and " +
                            std::to_string(other) + " on one side",
                        {into.edge});
        if (mat == 0) mat = other;
    };
    merge(into.matLeft, same ? from.matLeft : from.matRight);
    merge(into.matRight, same ? from.matRight : from.matLeft);
}

// Sloan's method: flip the edges that cross the segment until none is left. A segment that crosses
// an earlier one is noted and left out.
void Cdt::recover(int s)
{
    const int a = S[s].a, b = S[s].b;
    if (a == b) return;

    if (const Side e = findEdge(a, b); e.t != NONE) {
        const int old = T[e.t].s[e.i];
        if (old == NONE) {
            setSegment(e, s);
        } else if (S[old].edge == S[s].edge) { // an edge that is used twice, such as a slit
            mergeSegments(old, s);
        } else {
            crossings_.emplace_back(old, s);
        }
        return;
    }

    const double length = distance(P[a], P[b]);
    const auto isOnSegment = [&](int m, double side) { // side: twice the area of (a, b, m)
        if (side == 0) return dot(P[m] - P[a], P[b] - P[a]) > 0; // it cannot be beyond b
        return std::abs(side) <= tolerance_ * length && distance(P[a], P[m]) < length &&
               distance(P[m], P[b]) < length; // so the parts are shorter: that has an end
    };
    const auto split = [&](int m) {
        S.push_back(S[s]);
        S.back().a = m;
        S[s].b = m;
        recover(s);
    };

    // The triangle at a through which the segment leaves: p on its right, q on its left.
    int t = v2t[a], p, q;
    for (;;) {
        const Triangle& tri = T[t];
        const int k = int(std::find(tri.v.begin(), tri.v.end(), a) - tri.v.begin());
        p = tri.v[next(k)];
        q = tri.v[prev(k)];
        const double right = orient(P[a], P[b], P[p]), left = orient(P[a], P[b], P[q]);
        if (isOnSegment(p, right)) return split(p);
        if (isOnSegment(q, left)) return split(q);
        if (right < 0 && left > 0) break;
        t = tri.n[next(k)];
    }

    std::deque<std::pair<int, int>> crossed;
    for (;;) {
        const Triangle& tri = T[t];
        int i = 0;
        while (tri.v[next(i)] != p || tri.v[prev(i)] != q) ++i;
        if (tri.s[i] != NONE) {
            crossings_.emplace_back(tri.s[i], s);
            return;
        }
        crossed.emplace_back(p, q);
        const int r = apex({t, i});
        t = tri.n[i];
        if (r == b) break;
        const double side = orient(P[a], P[b], P[r]);
        if (isOnSegment(r, side)) return split(r);
        (side > 0 ? q : p) = r;
    }

    // Some crossing edge can always be removed for good after flips next to one convex corner of
    // the strip. The random choice makes sure that those get their turn: without it, nothing
    // rules out that flips from one crossing edge to another undo each other for ever.
    std::minstd_rand random;
    std::vector<std::pair<int, int>> fresh;
    while (!crossed.empty()) {
        const auto [x, y] = crossed.front();
        crossed.pop_front();
        const Side e = findEdge(x, y);
        const Triangle& tri = T[e.t];
        const int r = tri.v[e.i], d = apex(e);
        const bool convex = orient(P[r], P[tri.v[next(e.i)]], P[d]) > 0 &&
                            orient(P[r], P[d], P[tri.v[prev(e.i)]]) > 0;
        const bool staysCrossed = r != a && r != b && d != a && d != b &&
                                  (orient(P[a], P[b], P[r]) > 0) != (orient(P[a], P[b], P[d]) > 0);
        if (!convex || (staysCrossed && random() % 4 == 0)) {
            crossed.emplace_back(x, y);
            continue;
        }
        flip(e.t, e.i);
        if (staysCrossed)
            crossed.emplace_back(r, d);
        else
            fresh.emplace_back(r, d);
    }
    setSegment(findEdge(a, b), s);

    std::vector<Edge> stack;
    for (const auto& [x, y] : fresh) {
        const Side e = findEdge(x, y);
        stack.push_back(edge(e.t, e.i));
    }
    lawson(stack);
}

// t = (a, b, c) and its neighbour u = (d, c, b) become t = (a, b, d) and u = (a, d, c).
void Cdt::flip(int t, int i)
{
    const Triangle old = T[t];
    const int u = old.n[i];
    const Triangle opp = T[u];
    const int a = old.v[i], b = old.v[next(i)], c = old.v[prev(i)];
    const int j = int(std::find(opp.v.begin(), opp.v.end(), c) - opp.v.begin()); // d, c, b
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

// An entry that no longer matches its triangle can be skipped: the flip that changed the
// triangle has pushed the edge again.
void Cdt::lawson(std::vector<Edge>& stack)
{
    while (!stack.empty()) {
        const auto [t, i, p, q] = stack.back();
        stack.pop_back();
        const Triangle& tri = T[t];
        if (tri.v[next(i)] != p || tri.v[prev(i)] != q) continue;
        if (tri.s[i] != NONE || tri.n[i] == NONE) continue;
        if (inCircumcircle(t, P[apex({t, i})]) <= 0) continue;
        const int u = tri.n[i];
        flip(t, i);
        stack.push_back(edge(t, 0));
        stack.push_back(edge(t, 2));
        stack.push_back(edge(u, 0));
        stack.push_back(edge(u, 1));
    }
}

void Cdt::restoreDelaunay()
{
    std::vector<Edge> stack;
    for (int t = 0; t < int(T.size()); ++t)
        for (int i = 0; i < 3; ++i)
            if (T[t].n[i] > t) { // once per edge
                stack.push_back(edge(t, i));
                lawson(stack);
            }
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
        const int t = stack.back();
        stack.pop_back();
        for (int i = 0; i < 3; ++i) {
            const int u = T[t].n[i], s = T[t].s[i];
            if (u == NONE || wind[u] != UNSEEN) continue;
            wind[u] = wind[t];
            if (s != NONE) {
                if (rule == Interior::EvenOdd)
                    wind[u] ^= S[s].w & 1;
                else
                    wind[u] += S[s].a == T[t].v[next(i)] ? -S[s].w : S[s].w;
            }
            if (wind[u] != 0 && wind[u] != 1)
                throw Error(ErrorCode::WrongLoops,
                            "the loops do not enclose a domain: " + name(s) +
                                (wind[u] < 0 ? " runs the wrong way or lies outside the others"
                                             : " runs the same way as a loop around it (with w = 0 "
                                               "it would be an interface)"),
                            {S[s].edge});
            stack.push_back(u);
        }
    }

    spreadMaterials(wind);

    std::vector<int> kept(T.size(), NONE); // new index of each triangle
    int count = 0;
    for (std::size_t t = 0; t < T.size(); ++t)
        if (wind[t] == 1) kept[t] = count++;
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
                if (s.w & 1)
                    s = {tri.v[next(i)], tri.v[prev(i)], s.edge, 1};
                else
                    s.w = 0;
            }
            (s.a == tri.v[next(i)] ? s.matLeft : s.matRight) = tri.mat;
        }
        T[t] = tri;
    }
    T.resize(count);
    P.resize(super);
    v2t.resize(super);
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
                    throw Error(ErrorCode::WrongMaterials,
                                name(s) + " has material " + std::to_string(named) +
                                    " on a side that is outside the domain",
                                {S[s].edge});
                if (mat != 0)
                    throw Error(ErrorCode::WrongMaterials,
                                "no segments separate material " + std::to_string(mat) + " at " +
                                    name(source) + " from material " + std::to_string(named) +
                                    " at " + name(s),
                                {S[source].edge, S[s].edge});
                mat = named;
                source = s;
            }
        }
        for (const int t : region) T[t].mat = mat;
    }
}

std::string Cdt::name(int s) const
{
    return "segment " + std::to_string(S[s].a) + "-" + std::to_string(S[s].b) + " (edge " +
           std::to_string(S[s].edge) + ")";
}

void Cdt::reportCrossings() const
{
    std::vector<int> edges;
    for (const auto& [s1, s2] : crossings_) {
        edges.push_back(S[s1].edge);
        edges.push_back(S[s2].edge);
    }
    const auto [first, second] = crossings_[0];
    std::string what = name(first) + " crosses " + name(second);
    if (std::minmax(S[first].a, S[first].b) == std::minmax(S[second].a, S[second].b))
        what = name(first) + " covers " + name(second) +
               " (a side that two regions share must have the same edge number in both)";
    if (crossings_.size() > 1)
        what += "; there are " + std::to_string(crossings_.size() - 1) + " more such pairs";
    throw Error(ErrorCode::Crossing, what, std::move(edges));
}

} // namespace adelaide::detail
