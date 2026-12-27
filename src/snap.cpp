// Takes helpers out of the mesh again, or finds places for them that doubles can hold
// (docs/algorithm.md, section 12).
#include "recover.hpp"

#include <algorithm>
#include <cmath>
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
            step = step + 1.5 * missing * plane.normal;
            hasMoved = true;
        }
        if (!hasMoved) return true;
    }
    return false;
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
    std::vector<Height> planes;
    double lowest = std::numeric_limits<double>::infinity(), reach = 0;
    for (const Tets::Face& f : faces) {
        planes.push_back(
            heightAbove(mesh_.exact(f[0]), mesh_.exact(f[1]), mesh_.exact(f[2]), start));
        lowest = std::min(lowest, planes.back().height);
        for (const int w : f) reach = std::max(reach, mesh_.distance(v, w));
    }
    const double now = std::max(lowest, 0.0);
    const double least = mesh_.V[v].isExact ? 1e-19 * norm(near) : 1.5 * now;
    ExactPoint best = start;
    bool hasBetter = false;
    for (double height = reach;
         height > least || (!hasBetter && height > std::max(1.5 * now, 1e-60 * reach));
         height *= 0.5) {
        Point3 step;
        if (!climb(planes, height, step)) continue;
        const ExactPoint p = start + step;
        mesh_.move(v, rounded(p));
        if (seesAll(mesh_, faces, v)) return true;
        if (hasBetter || !(height > 1.5 * now)) continue;
        const ExactPoint q = shortened(p, height / 16);
        mesh_.move(v, q);
        if (!seesAll(mesh_, faces, v)) continue;
        best = q;
        hasBetter = true;
    }
    mesh_.move(v, best);
    return !mesh_.V[v].isExact;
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
    for (const int v : helpers()) {
        if (!mesh_.V[v].isExact) continue;
        shellOf(mesh_, v, shell_);
        place(shell_.faces, v);
        mesh_.noteMove(v, shell_.faces);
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
        std::vector<int> around;
        for (const Tets::Face& f : shell_.faces) around.insert(around.end(), f.begin(), f.end());
        std::sort(around.begin(), around.end());
        around.erase(std::unique(around.begin(), around.end()), around.end());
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

/// Swaps flat tetrahedra away: first where the worst gets better, then where only their number
/// gets smaller.
void Recovery::unflatten()
{
    const auto run = [&](const auto& isBad, const auto& repair) {
        for (int round = 0; round < 4; ++round) {
            int repaired = 0;
            const std::vector<Tet>& T = mesh_.T;
            std::vector<std::pair<double, int>> bad;
            for (int t = 0; t < int(T.size()); ++t)
                if (mesh_.isUsed(t))
                    if (const double q = quality(mesh_, T[t].v); isBad(q, t))
                        bad.emplace_back(q, t);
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
            // The direct way has failed, so loosen the mesh first.
            unflatten();
            for (int k = 0; k < 2; ++k)
                for (const int v : helpers()) {
                    shellOf(mesh_, v, shell_);
                    place(shell_.faces, v);
                    mesh_.noteMove(v, shell_.faces);
                }
        }
        mesh_.dice.shuffle(left);
        for (const int v : left) {
            if (mesh_.V[v].tet == NONE || !mesh_.V[v].isExact) continue; // solved in the meantime
            shellOf(mesh_, v, shell_);
            if (place(shell_.faces, v) || peel(v)) continue;
            if (round > 0) shake(v);
        }
        if (round % 4 == 3) sweep();
    }
    for (const int v : helpers())
        if (mesh_.V[v].isExact) throw Stuck("there is no room for a point beside the surface");
}

} // namespace adelaide::detail
