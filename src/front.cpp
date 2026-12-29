#include "front.hpp"
#include "stop.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace adelaide::detail {

Front::Front(Cdt& mesh, std::function<double(Vec2)> h)
    : mesh_(mesh), h_(std::move(h)), state_(mesh.T.size()), radius_(mesh.T.size())
{
    for (std::size_t v = 0; v < mesh_.P.size(); ++v)
        size_.push_back(mesh_.v2t[v] == NONE ? 0 : h_(mesh_.P[v])); // maybe outside
    for (int t = 0; t < int(mesh_.T.size()); ++t) classify(t);
    for (int t = 0; t < int(mesh_.T.size()); ++t) enqueueIfFront(t);
}

void Front::classify(int t)
{
    const Triangle& tri = mesh_.T[t];
    const Vec2 a = mesh_.P[tri.v[0]], b = mesh_.P[tri.v[1]], c = mesh_.P[tri.v[2]];
    const Vec2 ab = b - a, bc = c - b, ca = a - c;
    const double radius =
        std::sqrt(dot(ab, ab) * dot(bc, bc) * dot(ca, ca)) / (2 * std::abs(cross(ab, bc)));
    radius_[t] = radius / ((size_[tri.v[0]] + size_[tri.v[1]] + size_[tri.v[2]]) / 3);
    state_[t] = radius_[t] <= R_LIM * (1 + 1e-9) ? State::Done : State::Open;
}

bool Front::isFront(int t, int i) const
{
    const Triangle& tri = mesh_.T[t];
    return state_[t] == State::Open &&
           (tri.s[i] != NONE || tri.n[i] == NONE || state_[tri.n[i]] != State::Open);
}

void Front::enqueueIfFront(int t)
{
    if (isFront(t, 0) || isFront(t, 1) || isFront(t, 2)) queue_.emplace(radius_[t], t);
}

/// Triangle t is finished, so the front has reached its neighbours.
void Front::wake(int t)
{
    for (int i = 0; i < 3; ++i) {
        const int u = mesh_.T[t].n[i];
        if (mesh_.T[t].s[i] == NONE && u != NONE && state_[u] == State::Open)
            queue_.emplace(radius_[u], u);
    }
}

void Front::findWalls()
{
    if (!walls_.empty()) return;
    for (const Segment& s : mesh_.S) walls_.emplace_back(s.a, s.b);
    tree_ = StripTree(walls_, [&](const std::pair<int, int>& wall) {
        return Strip{mesh_.P[wall.first], mesh_.P[wall.second]};
    });
}

bool Front::isNearSegment(Vec2 x, double limit, double spacing)
{
    findWalls();
    // Nothing hides the segment that is closest to x. So the ends of that are not closer than the
    // vertices that x can see: if one is hidden, there is another vertex on the way to it. If the
    // segment is closer than the limit, it must be long.
    const double shortest = 1.999 * std::sqrt(std::max(0.0, spacing * spacing - limit * limit));
    const auto isNear = [&](int k) {
        return distance(x, mesh_.P[walls_[k].first], mesh_.P[walls_[k].second]) < limit;
    };
    return tree_.anyNear({x, x, limit}, isNear, shortest);
}

bool Front::sees(int t, int i, Vec2 x)
{
    const std::vector<Vec2>& P = mesh_.P;
    const int a = mesh_.T[t].v[next(i)], b = mesh_.T[t].v[prev(i)];
    const Vec2 middle = 0.5 * (P[a] + P[b]);
    // Mostly x is one or two triangles away.
    for (int k = 0; k < 50; ++k) {
        const Triangle& tri = mesh_.T[t];
        i = orient(middle, x, P[tri.v[i]]) > 0 ? next(i) : prev(i); // the way out
        if (orient(P[tri.v[next(i)]], P[tri.v[prev(i)]], x) > 0) return true;
        if (tri.s[i] != NONE) return false;
        const Side other = mesh_.across({t, i});
        t = other.t;
        i = other.i;
    }
    // But next to a very fine boundary there can be thousands on the way.
    findWalls();
    return !tree_.anyNear({middle, x}, [&](int k) {
        const auto [c, d] = walls_[k];
        if (std::minmax(c, d) == std::minmax(a, b)) return false; // the line only starts there
        return (orient(middle, x, P[c]) > 0) != (orient(middle, x, P[d]) > 0) &&
               (orient(P[c], P[d], middle) > 0) != (orient(P[c], P[d], x) > 0);
    });
}

/// Adds the apex of a good triangle on edge i of t, but not farther away than the circumcentre.
/// Returns NONE if there is no room for it, or if the vertex of t is already the natural apex: then
/// the circumcentre is behind the edge.
int Front::insertAt(int t, int i)
{
    const Triangle& tri = mesh_.T[t];
    const int start = tri.v[next(i)], end = tri.v[prev(i)];
    const Vec2 a = mesh_.P[start], b = mesh_.P[end], o = mesh_.P[tri.v[i]];
    const Vec2 ab = b - a;
    const double l = std::sqrt(dot(ab, ab));
    const double q = 0.5 * l * dot(a - o, b - o) / cross(a - o, b - o); // midpoint to circumcentre
    if (!(q > 0)) return NONE;
    const Vec2 middle = 0.5 * (a + b), normal = 1 / l * Vec2{-ab.y, ab.x};
    const auto height = [&](double h) { // of a triangle on this edge whose other sides are h long
        return std::min(std::sqrt(std::max(h * h - l * l / 4, h * h / 2)), q);
    };
    // The h of those sides is the mean of that on the edge and that at the apex, which is not
    // known until it is placed. One guess is enough.
    const double onEdge = 0.5 * (size_[start] + size_[end]);
    const Vec2 guess = middle + height(onEdge) * normal;
    if (!sees(t, i, guess)) return NONE;
    const double h = 0.5 * (onEdge + h_(guess));
    const Vec2 x = middle + height(h) * normal;
    if (h > onEdge && !sees(t, i, x)) return NONE; // it is farther away
    // What x can see is not inside the circumcircle. That is so far beyond the middle of the edge:
    const double beyond = l * l / 4 / (q + std::sqrt(q * q + l * l / 4));
    if (isNearSegment(x, CLEARANCE * h, height(h) + beyond)) return NONE;
    return mesh_.insert(x, t);
}

/// Adds a point in front of an edge of t: the shortest front edge that allows it.
int Front::advance(int t)
{
    constexpr double SKIP = std::numeric_limits<double>::infinity();
    const Triangle tri = mesh_.T[t];
    std::array<double, 3> length2;
    for (int i = 0; i < 3; ++i) {
        const Vec2 ab = mesh_.P[tri.v[prev(i)]] - mesh_.P[tri.v[next(i)]];
        length2[i] = isFront(t, i) ? dot(ab, ab) : SKIP;
    }
    for (;;) {
        const int i = int(std::min_element(length2.begin(), length2.end()) - length2.begin());
        if (length2[i] == SKIP) return NONE;
        length2[i] = SKIP;
        if (const int v = insertAt(t, i); v != NONE) return v;
    }
}

bool Front::step()
{
    checkStop();
    int t = NONE;
    while (t == NONE) {
        if (queue_.empty()) return false;
        const auto [radius, candidate] = queue_.top();
        queue_.pop();
        // A slot that now holds another triangle is recognised by its radius.
        if (radius == radius_[candidate] &&
            (isFront(candidate, 0) || isFront(candidate, 1) || isFront(candidate, 2)))
            t = candidate;
    }

    const int v = advance(t);
    if (v == NONE) {
        state_[t] = State::Frozen;
        wake(t);
        return true;
    }
    size_.push_back(h_(mesh_.P[v]));
    state_.resize(mesh_.T.size());
    radius_.resize(mesh_.T.size());
    for (const int u : mesh_.created()) classify(u);
    for (const int u : mesh_.created()) {
        enqueueIfFront(u);
        if (state_[u] == State::Done) wake(u);
    }
    return true;
}

} // namespace adelaide::detail
