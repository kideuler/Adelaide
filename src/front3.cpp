#include "front3.hpp"

#include <algorithm>
#include <cmath>

namespace adelaide::detail {
namespace {

// All of them times h
constexpr double APART = 0.7;       // points may not be closer to each other
constexpr double ABOVE_WALL = 0.35; // and not closer to a locked face
constexpr double FINISHED = 0.8; // the largest radius of the sphere around a finished tetrahedron
constexpr double TOO_LONG = 1.5; // for an edge

/// Where to put points above a triangle, so that they are just as far from all three corners.
struct Foot {
    Point3 p, up;
    double square; // of the distance to the corners

    Foot(Point3 a, Point3 b, Point3 c)
    {
        const Point3 u = b - a, v = c - a, n = cross(u, v);
        const double uu = dot(u, u), vv = dot(v, v), uv = dot(u, v), nn = dot(n, n);
        // The middle of the circle through the corners is a + s u + t v.
        double s = vv * (uu - uv) / (2 * nn), t = uu * (vv - uv) / (2 * nn), part = 1;
        // If it is outside the triangle, only as far as the side in this direction.
        for (const double weight : {1 - s - t, s, t})
            if (weight < 0) part = std::min(part, 1 / (1 - 3 * weight));
        s = 1.0 / 3 + part * (s - 1.0 / 3);
        t = 1.0 / 3 + part * (t - 1.0 / 3);
        const Point3 toFoot = s * u + t * v;
        p = a + toFoot;
        up = 1 / std::sqrt(nn) * n;
        square =
            (dot(toFoot, toFoot) + dot(toFoot - u, toFoot - u) + dot(toFoot - v, toFoot - v)) / 3;
    }

    /// The point at this distance from the corners. Above a triangle that is too large for it, a
    /// little higher.
    Point3 at(double distance) const
    {
        const double longer = std::max(distance * distance, 1.32 * square);
        return p + std::sqrt(longer - square) * up;
    }
};

bool isFinite(Point3 p) { return norm(p) < 10 * HUGE_LENGTH; }

/// The middle of the sphere through four points. Not finite if they are in one plane.
Point3 sphereCenter(Point3 a, Point3 b, Point3 c, Point3 d)
{
    const Point3 u = b - a, v = c - a, w = d - a, vw = cross(v, w);
    const Point3 sum = dot(u, u) * vw + dot(v, v) * cross(w, u) + dot(w, w) * cross(u, v);
    return a + 1 / (2 * dot(u, vw)) * sum;
}

} // namespace

Front3::Front3(Tets& mesh, const std::vector<Region3>& regions, const Sizes& sizes,
               std::vector<double>& h)
    : mesh_(mesh), regions_(regions), sizes_(sizes), h_(h)
{}

bool Front3::run(double most) { return advance(most) && fillLarge(most); }

/// Whether the sphere through the corners is small enough.
bool Front3::isFinished(int t) const
{
    const auto& [i, j, k, l] = mesh_.T[t].v;
    const Point3 a = mesh_.at(i), u = mesh_.at(j) - a, v = mesh_.at(k) - a, w = mesh_.at(l) - a;
    const Point3 vw = cross(v, w);
    const Point3 sum = dot(u, u) * vw + dot(v, v) * cross(w, u) + dot(w, w) * cross(u, v);
    const double most = FINISHED * 0.25 * (h_[i] + h_[j] + h_[k] + h_[l]);
    return norm(sum) <= most * 2 * dot(u, vw);
}

void Front3::noteCreated()
{
    if (isDone_.size() < mesh_.T.size()) {
        isDone_.resize(mesh_.T.size());
        born_.resize(mesh_.T.size(), 0);
    }
    for (const int t : mesh_.created()) {
        isDone_[t] = isFinished(t);
        born_[t] = layer_;
        created_.push_back(t);
    }
}

/// Adds the faces of a tetrahedron on which the next layer can build.
void Front3::open(int t, std::vector<Side>& front) const
{
    const Tet& tet = mesh_.T[t];
    for (int i = 0; i < 4; ++i)
        if (tet.n[i].isLocked() || isDone_[tet.n[i].tet()]) front.push_back({t, i});
}

/// Puts vertex v into the mesh if that leaves enough space between it and all others.
bool Front3::insert(int v, int home, double h)
{
    const Point3 p = mesh_.at(v);
    const double least = APART * APART * h * h;
    const auto isApart = [&](int t, int i) { // from face i of tetrahedron t
        const Tets::Face f = mesh_.T[t].face(i);
        for (const int w : f) {
            const Point3 d = mesh_.at(w) - p;
            if (!(dot(d, d) >= least)) return false;
        }
        if (!mesh_.T[t].n[i].isLocked()) return true;
        const Point3 a = mesh_.at(f[0]), n = cross(mesh_.at(f[1]) - a, mesh_.at(f[2]) - a);
        return dot(n, p - a) >= ABOVE_WALL * h * norm(n);
    };
    // This already rules out most places that are bad.
    for (int i = 0; i < 4; ++i)
        if (!isApart(home, i)) return false;
    Tets::Rules rules;
    rules.apart = APART * h;
    if (!mesh_.dig(v, home, rules)) return false;
    for (const auto& [t, i] : mesh_.rim())
        if (!isApart(t, i)) return false;
    mesh_.fill(v);
    h_.resize(mesh_.V.size());
    h_[v] = h;
    noteCreated();
    return true;
}

/// Tries to add the best fourth corner for a face.
bool Front3::buildOn(const Side& side)
{
    const Tet& tet = mesh_.T[side.t];
    const Tets::Face f = tet.face(side.i);
    const int apex = tet.v[side.i];
    const Foot foot(mesh_.at(f[0]), mesh_.at(f[1]), mesh_.at(f[2]));
    const double below = (h_[f[0]] + h_[f[1]] + h_[f[2]]) / 3;
    const Point3 p = foot.at(below);
    if (!isFinite(p)) return false;
    // Often there is another point already, too close for any size that there can be at p.
    const double toApex = norm(mesh_.at(apex) - p);
    if (toApex < APART * (h_[apex] - sizes_.fall() * toApex)) return false;

    const int v = mesh_.addVertex(p, Kind::Volume);
    int home = mesh_.locate(v, side.t, true);
    if (home != NONE) {
        double h = sizes_(p);
        for (int k = 0; k < 2 && home != NONE; ++k) {
            const Point3 q = foot.at(0.5 * (below + h));
            const double shift = norm(q - mesh_.at(v));
            mesh_.move(v, q);
            home = mesh_.locate(v, home, true);
            if (shift < 0.1 * h) break;
            if (home != NONE) h = sizes_(q);
        }
        if (home != NONE && insert(v, home, h)) return true;
    }
    mesh_.popVertex();
    return false;
}

bool Front3::tryPoint(Point3 p, int near)
{
    if (!isFinite(p)) return false;
    const int v = mesh_.addVertex(p, Kind::Volume);
    const int home = mesh_.locate(v, near, true);
    if (home != NONE && insert(v, home, sizes_(p))) return true;
    mesh_.popVertex();
    return false;
}

/// Every layer builds on the faces between tetrahedra that are finished and others that are not. If
/// there is no room above any face of one, it counts as finished for the next layer.
bool Front3::advance(double most)
{
    isDone_.assign(mesh_.T.size(), true);
    born_.assign(mesh_.T.size(), 0);
    for (int t = 0; t < int(mesh_.T.size()); ++t)
        if (mesh_.isUsed(t) && isInside(t)) isDone_[t] = isFinished(t);
    std::vector<Side> front;
    for (int t = 0; t < int(mesh_.T.size()); ++t)
        if (!isDone_[t]) open(t, front);

    std::vector<int> blocked;
    std::vector<bool> isListed;
    while (!front.empty()) {
        ++layer_;
        created_.clear();
        blocked.clear();
        for (const Side& side : front) {
            // It may be another one with the same number in the meantime.
            if (!mesh_.isUsed(side.t) || born_[side.t] == layer_ || isDone_[side.t]) continue;
            if (!buildOn(side)) blocked.push_back(side.t);
            if (double(mesh_.count()) > most) return false;
        }
        std::vector<int> changed;
        isListed.assign(mesh_.T.size(), false);
        for (const int t : blocked)
            if (mesh_.isUsed(t) && born_[t] != layer_ && !isDone_[t]) {
                isDone_[t] = true;
                changed.push_back(t);
                isListed[t] = true;
            }
        for (const int t : created_)
            if (mesh_.isUsed(t) && !isListed[t]) {
                changed.push_back(t);
                isListed[t] = true;
            }
        front.clear();
        for (const int t : changed) {
            if (!isDone_[t]) {
                open(t, front);
                continue;
            }
            for (const Link link : mesh_.T[t].n)
                if (!link.isLocked() && !isDone_[link.tet()] && !isListed[link.tet()])
                    front.push_back({link.tet(), link.face()});
        }
    }
    return true;
}

/// Where fronts have met, some edges can still be too long. Adds a point in the middle of the
/// sphere, or of the edge.
bool Front3::fillLarge(double most)
{
    created_.clear();
    for (int t = 0; t < int(mesh_.T.size()); ++t)
        if (mesh_.isUsed(t) && isInside(t)) created_.push_back(t);
    for (std::size_t k = 0; k < created_.size(); ++k) { // it grows
        const int t = created_[k];
        if (!mesh_.isUsed(t)) continue;
        const auto& v = mesh_.T[t].v;
        double longest = 0;
        Point3 middle;
        for (const auto& [i, j] : EDGE) {
            const Point3 p = mesh_.at(v[i]), q = mesh_.at(v[j]);
            const double length = norm(q - p) / (0.5 * (h_[v[i]] + h_[v[j]]));
            if (length <= longest) continue;
            longest = length;
            middle = 0.5 * (p + q);
        }
        if (longest <= TOO_LONG) continue;
        const Point3 center =
            sphereCenter(mesh_.at(v[0]), mesh_.at(v[1]), mesh_.at(v[2]), mesh_.at(v[3]));
        if (!tryPoint(center, t)) tryPoint(middle, t);
        if (double(mesh_.count()) > most) return false;
    }
    return true;
}

} // namespace adelaide::detail
