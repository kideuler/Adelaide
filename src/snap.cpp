// Takes helpers out of the mesh again, or finds places for them that doubles can hold
// (docs/algorithm.md, section 12).
#include "recover.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <set>
#include <utility>

namespace adelaide::detail {
namespace {

/// A step that brings a point to this height above every plane, if there is one.
bool climb(const std::vector<Height>& planes, double height, Point3& step)
{
    step = {};
    for (int round = 0; round < 60; ++round) {
        bool hasMoved = false;
        for (const Height& plane : planes) {
            const double missing = height - plane.height - dot(plane.normal, step);
            if (!(missing > 0)) continue;
            step = step + 1.5 * missing / dot(plane.normal, plane.normal) * plane.normal;
            hasMoved = true;
        }
        if (!hasMoved) return true;
    }
    return false;
}

std::vector<int> cornersOf(const std::vector<Tets::Face>& faces)
{
    std::vector<int> corners;
    for (const Tets::Face& f : faces) corners.insert(corners.end(), f.begin(), f.end());
    std::sort(corners.begin(), corners.end());
    corners.erase(std::unique(corners.begin(), corners.end()), corners.end());
    return corners;
}

/// Three of these directions, chosen so that there is as much as possible between them.
std::array<Point3, 3> widest(const std::vector<Point3>& ways)
{
    std::array<Point3, 3> frame;
    const auto choose = [&](int i, const auto& size) {
        for (const Point3 d : ways)
            if (size(d) > size(frame[i])) frame[i] = d;
    };
    choose(0, [](Point3 d) { return norm(d); });
    choose(1, [&](Point3 d) { return norm(cross(frame[0], d)); });
    choose(2, [&](Point3 d) { return std::abs(dot(cross(frame[0], frame[1]), d)); });
    return frame;
}

} // namespace

/// Moves a vertex as far away as possible from all faces of a shell around it. If its position is
/// exact, any position with doubles is better, however close it is to a face. If there is none, it
/// gets an exact one with few digits, but farther away than now. Returns whether it has doubles.
bool Recovery::place(const std::vector<Tets::Face>& faces, int v)
{
    if (limits_.placeFails > 0 && mesh_.dice.below(100) < limits_.placeFails) return false;
    const ExactPoint start = mesh_.exact(v);
    const Point3 near = mesh_.at(v);
    // Heights are compared to the width of the shell in the same direction, and steps are made of
    // three ways to its corners. So it does not matter if everything is flat.
    std::vector<Point3> ways;
    for (const int w : cornersOf(faces)) ways.push_back(difference(start, mesh_.exact(w)));
    const std::array<Point3, 3> frame = widest(ways);
    std::vector<Height> planes;
    double lowest = 1, narrowest = std::numeric_limits<double>::infinity();
    for (const Tets::Face& f : faces) {
        const auto [normal, height] =
            heightAbove(mesh_.exact(f[0]), mesh_.exact(f[1]), mesh_.exact(f[2]), start);
        double width = 0;
        for (const Point3 d : ways) width = std::max(width, height + dot(normal, d));
        if (!(width > 0)) return !mesh_.V[v].isExact;
        planes.push_back(
            {1 / width *
                 Point3{dot(normal, frame[0]), dot(normal, frame[1]), dot(normal, frame[2])},
             height / width});
        lowest = std::min(lowest, height / width);
        narrowest = std::min(narrowest, width);
    }
    const double now = std::max(lowest, 0.0);
    const double least = mesh_.V[v].isExact ? 1e-19 * norm(near) / narrowest : 1.5 * now;
    ExactPoint best = start;
    bool hasBetter = false;
    for (double height = 1; height > least || (!hasBetter && height > std::max(1.5 * now, 1e-60));
         height *= 0.5) {
        Point3 step;
        if (!climb(planes, height, step)) continue;
        const ExactPoint p = start + (step.x * frame[0] + step.y * frame[1] + step.z * frame[2]);
        mesh_.move(v, rounded(p));
        if (seesAll(mesh_, faces, v)) return true;
        if (hasBetter || !(height > 1.5 * now)) continue;
        const ExactPoint q = shortened(p, height * narrowest / 16);
        mesh_.move(v, q);
        if (!seesAll(mesh_, faces, v)) continue;
        best = q;
        hasBetter = true;
    }
    mesh_.move(v, best);
    return !mesh_.V[v].isExact;
}

/// The way from a point to any place in one of the tetrahedra around it. In a flat solid hardly any
/// other direction stays inside.
Point3 Recovery::somewhere(const std::vector<int>& star, const ExactPoint& from)
{
    Point3 way;
    double total = 0;
    for (const int v : mesh_.T[star[std::size_t(mesh_.dice.below(int(star.size())))]].v) {
        const double part = mesh_.dice.between(0, 1);
        way = way + part * difference(from, mesh_.exact(v));
        total += part;
    }
    return 1 / total * way;
}

/// Replaces a helper by one farther away from the surface or from other flat places. All tetrahedra
/// between there and here make way, also flat ones that lie on the surface. Nothing but that has to
/// be in sight.
bool Recovery::replant(int v)
{
    const ExactPoint start = mesh_.exact(v);
    const std::vector<int> star = mesh_.star(v);
    std::vector<Height> walls;
    double reach = 0;
    for (const int t : star) {
        const Tet& tet = mesh_.T[t];
        for (const int w : tet.v)
            if (w != v) reach = std::max(reach, mesh_.distance(v, w));
        const auto [a, b, c] = tet.face(tet.indexOf(v));
        if (tet.n[tet.indexOf(v)].isLocked())
            walls.push_back(heightAbove(mesh_.exact(a), mesh_.exact(b), mesh_.exact(c), start));
    }
    const int fresh = mesh_.addVertex(start, Kind::Helper);
    const auto isSeen = [&](const Tets::Face& f) { return mesh_.orient(f, fresh) > 0; };
    const Point3 near = mesh_.at(v);
    const double least = 1e-17 * norm(near);
    for (int k = walls.empty() ? 1 : 0; k < 30; ++k) {
        // First away from these, then towards any place around
        const Point3 way = k == 0 ? Point3{} : 1 / reach * somewhere(star, start);
        for (double height = reach; height > least; height *= 0.4) {
            Point3 step = height * way;
            if (k == 0 && !climb(walls, height, step)) continue;
            mesh_.move(fresh, near + step);
            if (!mesh_.clear(star, isSeen, 1000)) continue;
            mesh_.fill(fresh);
            helpers_.push_back(fresh);
            return true;
        }
    }
    mesh_.popVertex();
    return false;
}

/// The helpers that are still in the mesh.
std::vector<int> Recovery::helpers()
{
    helpers_.erase(std::remove_if(helpers_.begin(), helpers_.end(),
                                  [&](int v) { return mesh_.V[v].tet == NONE; }),
                   helpers_.end());
    return helpers_;
}

/// Deletes a vertex in the volume, if one of its neighbours can see all that is around it, and if
/// the shapes that this makes are not all too bad.
bool Recovery::refill(int v, double least)
{
    shellOf(mesh_, v, shell_);
    for (const int t : shell_.tets) least = std::min(least, fullness(mesh_, mesh_.T[t].v));
    least = std::nextafter(least, -1.0); // as good as that is good enough
    const Corner corner = bestCorner(mesh_, shell_.faces, fullness, least);
    if (corner.v == NONE) return false;
    joinTo(corner.v, shell_.faces, fresh_);
    return mesh_.replace(shell_.tets, fresh_);
}

/// Deletes the helpers that are not needed any more.
void Recovery::sweep()
{
    for (bool hasHelped = true; hasHelped;) {
        hasHelped = false;
        tried_.resize(mesh_.V.size(), -1);
        for (const int v : helpers()) {
            if (tried_[v] >= mesh_.touched[v]) continue; // nothing has changed there
            if (refill(v, 1e-9))
                hasHelped = true;
            else
                tried_[v] = mesh_.clock;
        }
    }
}

/// Deletes helpers, and moves the others with exact positions away from the surface at once. If
/// they stay close to it, whatever comes later gets even closer.
void Recovery::makeRoom()
{
    sweep();
    if (!mesh_.hasExact()) return;
    placed_.resize(mesh_.V.size(), -1);
    for (const int v : helpers()) {
        if (!mesh_.V[v].isExact || placed_[v] >= mesh_.touched[v]) continue;
        shellOf(mesh_, v, shell_);
        place(shell_.faces, v);
        mesh_.noteMove(v, shell_.faces);
        placed_[v] = mesh_.clock;
    }
}

namespace {

constexpr double NEVER = std::numeric_limits<double>::infinity();
const auto none = [](int, int) { return 0.0; };
const auto sum = [](double x, double y) { return x + y; };

} // namespace

/// Deletes a vertex in the volume by swapping its edges away, until a neighbour sees all that is
/// around it.
bool Recovery::peel(int v)
{
    for (int round = 0; round < 60; ++round) {
        if (refill(v, 0)) return true;
        std::vector<int> around = cornersOf(shell_.faces);
        mesh_.dice.shuffle(around);
        bool hasHelped = false;
        for (const int w : around) {
            const auto isFlat = [&](const Tets::Corners& c) { return fullness(mesh_, c) < 1e-9; };
            const auto triangle = [&](int x, int y, int z) {
                if (side(x, y, z, w) <= 0 || side(x, z, y, v) <= 0) return NEVER;
                return double(isFlat({x, y, z, w}) + isFlat({x, z, y, v}));
            };
            if (!removeEdge(mesh_, v, w, mesh_.findEdge(v, w), NEVER, triangle, none, sum))
                continue;
            hasHelped = true;
            break;
        }
        if (!hasHelped) return false;
    }
    return false;
}

/// Replaces a flat tetrahedron if there are fewer of them after that.
bool Recovery::swapFlat(int t)
{
    const auto isFlat = [&](const Tets::Corners& c) { return fullness(mesh_, c) < 1e-3; };
    const Tets::Corners c = mesh_.T[t].v;
    for (const auto& [i, j] : EDGE) {
        const int a = c[i], b = c[j];
        mesh_.ring(a, b, t, ring_, LARGEST_RING);
        int now = 0;
        for (const int u : ring_.tets) now += isFlat(mesh_.T[u].v);
        const auto triangle = [&](int x, int y, int z) {
            if (side(x, y, z, b) <= 0 || side(x, z, y, a) <= 0) return NEVER;
            return double(isFlat({x, y, z, b}) + isFlat({x, z, y, a}));
        };
        if (removeEdge(mesh_, a, b, t, now, triangle, none, sum)) return true;
    }
    for (int i = 0; i < 4; ++i) {
        const FaceSwap swap(mesh_, t, i);
        if (!swap.isPossible()) continue;
        int then = 0;
        for (const Tets::Corners& k : swap.fresh) then += isFlat(k);
        if (then < 1 + isFlat(mesh_.T[swap.old[1]].v) && mesh_.replace(swap.old, swap.fresh))
            return true;
    }
    return false;
}

/// The vertices that are at most so many edges away from these.
std::vector<int> Recovery::around(std::vector<int> vertices, int edges) const
{
    std::set<int> known(vertices.begin(), vertices.end());
    std::size_t next = 0;
    for (int k = 0; k < edges; ++k)
        for (const std::size_t end = vertices.size(); next < end; ++next)
            for (const int t : mesh_.star(vertices[next]))
                for (const int w : mesh_.T[t].v)
                    if (known.insert(w).second) vertices.push_back(w);
    return vertices;
}

/// Swaps flat tetrahedra at some vertices away: first where the worst gets better, then where only
/// their number gets smaller.
void Recovery::unflatten(const std::vector<int>& vertices)
{
    const auto run = [&](const auto& isBad, const auto& repair) {
        for (int round = 0; round < 4; ++round) {
            int repaired = 0;
            const std::vector<Tet>& T = mesh_.T;
            std::vector<int> tets;
            for (const int v : vertices)
                if (mesh_.V[v].tet != NONE)
                    for (const int t : mesh_.star(v)) tets.push_back(t);
            std::sort(tets.begin(), tets.end());
            tets.erase(std::unique(tets.begin(), tets.end()), tets.end());
            std::vector<std::pair<double, int>> bad;
            for (const int t : tets)
                if (const double q = quality(mesh_, T[t].v); isBad(q, t)) bad.emplace_back(q, t);
            std::sort(bad.begin(), bad.end());
            for (const auto& [q, t] : bad)
                if (mesh_.isUsed(t) && isBad(quality(mesh_, T[t].v), t)) repaired += repair(t);
            if (repaired == 0) return;
        }
    };
    run([](double q, int) { return q < 0.01; }, [&](int t) { return swapBad(mesh_, t); });
    run([&](double, int t) { return fullness(mesh_, mesh_.T[t].v) < 1e-3; },
        [&](int t) { return swapFlat(t); });
}

/// Adds up to two helpers beside what is around a vertex, so that the next attempt finds something
/// else there.
void Recovery::shake(int v)
{
    shellOf(mesh_, v, shell_);
    std::vector<Tets::Face> faces = shell_.faces;
    mesh_.dice.shuffle(faces);
    int added = 0;
    for (const Tets::Face& f : faces) {
        if (added == 2) return;
        const int t = mesh_.findEdge(f[0], f[1]) == NONE ? NONE : mesh_.findFace(f[0], f[1], f[2]);
        if (t == NONE) continue;
        int i = 0;
        while (mesh_.T[t].v[i] == f[0] || mesh_.T[t].v[i] == f[1] || mesh_.T[t].v[i] == f[2]) ++i;
        const Link link = mesh_.T[t].n[i];
        if (link.isLocked()) continue;
        const bool isInside = mesh_.T[t].v[i] == v;
        const int beyond = isInside ? link.tet() : t;
        const int top = isInside ? mesh_.T[beyond].v[link.face()] : mesh_.T[t].v[i];
        const Point3 middle = 1.0 / 3 * (mesh_.at(f[0]) + mesh_.at(f[1]) + mesh_.at(f[2]));
        const double part = mesh_.dice.between(0.15, 0.5);
        added += putHelper(middle + part * (mesh_.at(top) - middle), beyond);
    }
}

/// Gives every vertex a position with doubles.
void Recovery::snap()
{
    if (!mesh_.hasExact()) return;
    for (int round = 0; round < 40; ++round) {
        std::vector<int> left;
        for (const int v : helpers())
            if (mesh_.V[v].isExact) left.push_back(v);
        if (left.empty()) return;
        count.snapRounds = round + 1;
        if (round > 0) {
            // The direct way has failed, so loosen the mesh around them first.
            const std::vector<int> close = around(left, 2 + round / 4);
            unflatten(close);
            for (int k = 0; k < 2; ++k)
                for (const int v : close) {
                    if (mesh_.V[v].kind != Kind::Helper || mesh_.V[v].tet == NONE) continue;
                    shellOf(mesh_, v, shell_);
                    place(shell_.faces, v);
                    mesh_.noteMove(v, shell_.faces);
                }
        }
        mesh_.dice.shuffle(left);
        for (const int v : left) {
            if (mesh_.V[v].tet == NONE || !mesh_.V[v].isExact) continue; // solved in the meantime
            shellOf(mesh_, v, shell_);
            if (place(shell_.faces, v) || peel(v) || replant(v)) continue;
            if (round > 0) shake(v);
        }
        if (round % 4 == 3) sweep();
    }
    for (const int v : helpers())
        if (mesh_.V[v].isExact) throw Stuck("there is no room for a point beside the surface");
}

} // namespace adelaide::detail
