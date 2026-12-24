#include "front.hpp"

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

/// The apex of a good triangle on edge i, not farther than the circumcentre. Returns false if
/// the circumcentre is behind the edge: then the vertex of t is already the natural apex.
bool Front::idealPoint(int t, int i, Vec2& x) const
{
    const Triangle& tri = mesh_.T[t];
    const int start = tri.v[next(i)], end = tri.v[prev(i)];
    const Vec2 a = mesh_.P[start], b = mesh_.P[end], o = mesh_.P[tri.v[i]];
    const Vec2 ab = b - a;
    const double l = std::sqrt(dot(ab, ab));
    const double q = 0.5 * l * dot(a - o, b - o) / cross(a - o, b - o); // midpoint to circumcentre
    if (!(q > 0)) return false;
    const Vec2 middle = 0.5 * (a + b), normal = 1 / l * Vec2{-ab.y, ab.x};
    const auto height = [&](double h) { // of a triangle on this edge whose other sides are h long
        return std::min(std::sqrt(std::max(h * h - l * l / 4, h * h / 2)), q);
    };
    // The h of those sides is the mean of that on the edge and that at the apex, which is not
    // known until it is placed.
    const double onEdge = 0.5 * (size_[start] + size_[end]);
    const Vec2 guess = middle + height(onEdge) * normal;
    const double atApex = mesh_.locate(guess, t) == NONE ? onEdge : h_(guess); // maybe outside
    x = middle + height(0.5 * (onEdge + atApex)) * normal;
    return true;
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
        if (Vec2 x; idealPoint(t, i, x))
            if (const int v = mesh_.insert(x, t); v != NONE) return v;
    }
}

bool Front::step()
{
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
