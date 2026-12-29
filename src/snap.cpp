// Takes helpers out of the mesh again, or finds places for them that doubles can hold
// (docs/algorithm.md, section 12).
#include "program.hpp"
#include "recover.hpp"
#include "stop.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <set>
#include <utility>

namespace adelaide::detail {
namespace {

/// A plane beside a point.
struct Wall {
    Point3 normal; ///< points to the side with the point
    double height; ///< of the point above it
    double unit;   ///< for the comparison of heights
};

/// A step to a better place between some walls.
struct Climb {
    Point3 step;
    double height; ///< above the lowest wall after it, in the unit of that
};
Climb climbed(const std::vector<Wall>& walls, Point3 step)
{
    Climb result{step, std::numeric_limits<double>::infinity()};
    for (const auto& [normal, height, unit] : walls)
        result.height = std::min(result.height, (height + dot(normal, step)) / unit);
    return result;
}

/// The step to the place where the height above the lowest wall is as large as possible, each
/// measured in its unit. It is a sum of the three `ways`, each at most `range` times.
Climb climb(const std::vector<Wall>& walls, const std::array<Point3, 3>& ways, double range)
{
    // With x[3] as this height: height + normal · step >= x[3] · unit
    std::vector<HalfSpace<4>> spaces;
    double most = 0;
    for (const auto& [normal, height, unit] : walls) {
        HalfSpace<4> h{{0, 0, 0, unit}, height};
        double size = std::abs(height);
        for (std::size_t i = 0; i < 3; ++i) {
            h.a[i] = -dot(normal, ways[i]);
            size = std::max(size, std::abs(h.a[i]));
        }
        most = std::max(most, size / unit);
        spaces.push_back(h);
    }
    for (auto& [a, b] : spaces) {
        a[3] *= most;
        const double size = std::max({std::abs(a[0]), std::abs(a[1]), std::abs(a[2]), a[3]});
        for (double& x : a) x /= size;
        b /= size;
    }
    const auto x = farthest<4>(spaces, spaces.size(), {0, 0, 0, 1}, {-range, -range, -range, -1},
                               {range, range, range, 1});
    return climbed(walls, x[0] * ways[0] + x[1] * ways[1] + x[2] * ways[2]);
}

/// The same, but if two walls are close to each other, the place is away from all others, too: it
/// is in the middle of those that are farthest from one wall each.
Climb climbToMiddle(const std::vector<Wall>& walls, const std::array<Point3, 3>& ways, double range)
{
    const Climb first = climb(walls, ways, range);
    if (!(first.height > 0)) return first;
    std::vector<HalfSpace<3>> spaces;
    for (const auto& [normal, height, unit] : walls) {
        HalfSpace<3> h{{}, height - 0.3 * first.height * unit};
        double size = 1e-300;
        for (std::size_t i = 0; i < 3; ++i) {
            h.a[i] = -dot(normal, ways[i]);
            size = std::max(size, std::abs(h.a[i]));
        }
        for (double& x : h.a) x /= size;
        h.b /= size;
        spaces.push_back(h);
    }
    Point3 sum = first.step;
    const std::size_t number = std::min<std::size_t>(walls.size(), 12);
    for (std::size_t k = 0; k < number; ++k) {
        const auto& [a, b, c] = spaces[k].a;
        const auto x = farthest<3>(spaces, spaces.size(), {-a, -b, -c}, {-range, -range, -range},
                                   {range, range, range});
        sum = sum + x[0] * ways[0] + x[1] * ways[1] + x[2] * ways[2];
    }
    const Climb middle = climbed(walls, 1.0 / double(number + 1) * sum);
    return middle.height > 0 ? middle : first;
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

/// The height of a vertex above a face, and the normal of that. This starts with the rounded
/// positions, which are good enough unless the height is very small.
Height Recovery::heightOver(const Tets::Face& f, int v) const
{
    const auto [normal, volume, error] =
        estimate(mesh_.at(f[0]), mesh_.at(f[1]), mesh_.at(f[2]), mesh_.at(v));
    const double size = norm(normal);
    if (std::abs(volume) > 1e6 * error && size > 1e-150) return {1 / size * normal, volume / size};
    return heightAbove(mesh_.exact(f[0]), mesh_.exact(f[1]), mesh_.exact(f[2]), mesh_.exact(v));
}

/// Moves a vertex as far away as possible from all faces of a shell around it. If its position is
/// exact, any position with doubles is better, however close it is to a face. If there is none, it
/// gets an exact one with few digits, but farther away than now. Returns whether it has doubles.
bool Recovery::place(const std::vector<Tets::Face>& faces, int v)
{
    if (limits_.placeFails > 0 && mesh_.dice.below(100) < limits_.placeFails) return false;
    const ExactPoint start = mesh_.exact(v);
    const bool wasExact = mesh_.V[v].isExact;
    std::vector<Point3> ways;
    for (const int w : cornersOf(faces))
        ways.push_back(wasExact || mesh_.V[w].isExact ? difference(start, mesh_.exact(w))
                                                      : mesh_.at(w) - mesh_.at(v));
    const std::array<Point3, 3> frame = widest(ways);
    std::vector<Tets::Face> order = faces;
    mesh_.dice.shuffle(order);
    // The heights are compared to the width of the shell in the same direction. So it does not
    // matter if everything is flat.
    std::vector<Wall> walls;
    double now = std::numeric_limits<double>::infinity(), narrowest = now;
    for (const Tets::Face& f : order) {
        const auto [normal, height] = heightOver(f, v);
        double width = 0;
        for (const Point3 d : ways) width = std::max(width, height + dot(normal, d));
        if (!(width > 0)) return !wasExact;
        walls.push_back({normal, height, width});
        now = std::min(now, height / width);
        narrowest = std::min(narrowest, width);
    }
    const auto isFine = [&](const auto& p) {
        mesh_.move(v, p);
        return seesAll(mesh_, faces, v);
    };
    const auto update = [&] {
        for (std::size_t k = 0; k < order.size(); ++k)
            walls[k].height = heightOver(order[k], v).height;
    };

    // The first step can be off by rounding errors, and there may be less room than that. The next
    // ones are a lot smaller, so they correct it.
    ExactPoint p = start, best = start;
    for (double range = 1; range > 1e-30; range *= 1e-8) {
        const auto [step, height] = climbToMiddle(walls, frame, range);
        const bool isWorthIt = height > 1.5 * std::max(now, 0.0);
        if (!wasExact && !isWorthIt) break;
        p = p + step;
        if (isFine(rounded(p))) return true;
        if (wasExact && isWorthIt && isFine(shortened(p, height * narrowest / 16))) {
            best = mesh_.exact(v);
            break;
        }
        mesh_.move(v, p);
        update();
    }
    mesh_.move(v, best);
    if (!wasExact) return true;

    // The place with the most room for the rounding of its coordinates
    update();
    const Point3 near = mesh_.at(v);
    for (Wall& wall : walls)
        wall.unit = 0x1p-53 * (std::abs(wall.normal.x * near.x) + std::abs(wall.normal.y * near.y) +
                               std::abs(wall.normal.z * near.z)) +
                    1e-300;
    p = best;
    for (double range = 1; range > 1e-20; range *= 1e-8) {
        p = p + climb(walls, frame, range).step;
        if (isFine(rounded(p))) return true;
        mesh_.move(v, p);
        update();
    }
    mesh_.move(v, best);
    return false;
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
    std::vector<Wall> walls;
    double reach = 0;
    for (const int t : star) {
        const Tet& tet = mesh_.T[t];
        for (const int w : tet.v)
            if (w != v) reach = std::max(reach, mesh_.distance(v, w));
        if (!tet.n[tet.indexOf(v)].isLocked()) continue;
        const auto [normal, height] = heightOver(tet.face(tet.indexOf(v)), v);
        walls.push_back({normal, height, 1});
    }
    const int fresh = mesh_.addVertex(start, Kind::Helper);
    const auto isSeen = [&](const Tets::Face& f) { return mesh_.orient(f, fresh) > 0; };
    const Point3 near = mesh_.at(v);
    const double least = 1e-17 * norm(near);
    for (int k = walls.empty() ? 1 : 0; k < 30; ++k) {
        // First away from these, then towards any place around
        const Point3 way = k == 0 ? Point3{} : 1 / reach * somewhere(star, start);
        for (double size = reach; size > least; size *= 0.4) {
            checkStop();
            const Point3 step =
                k > 0 ? size * way
                      : climb(walls, {Point3{size, 0, 0}, {0, size, 0}, {0, 0, size}}, 1).step;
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
    const auto isFlat = [&](const Tets::Corners& c) { return mesh_.isFlat(c); };
    return !(mesh_.isCareful && std::any_of(fresh_.begin(), fresh_.end(), isFlat)) &&
           mesh_.replace(shell_.tets, fresh_);
}

/// Deletes a vertex if it is a helper that is not needed any more.
bool Recovery::dismiss(int v)
{
    if (mesh_.V[v].kind != Kind::Helper) return false;
    tried_.resize(mesh_.V.size(), -1);
    if (tried_[v] >= mesh_.touched[v]) return false; // nothing has changed there
    if (refill(v, 1e-9)) return true;
    // Beside a fan of needles there can be thousands of faces around it, and one of them changes
    // again and again. That is worth another try only from time to time.
    tried_[v] = mesh_.clock + int(shell_.faces.size() / 200);
    return false;
}

/// Does this with all of them.
void Recovery::sweep()
{
    for (bool hasHelped = true; hasHelped;) {
        hasHelped = false;
        for (const int v : helpers()) hasHelped |= dismiss(v);
    }
}

/// Deletes helpers, and moves the others with exact positions away from the surface at once. If
/// they stay close to it, whatever comes later gets even closer.
void Recovery::makeRoom()
{
    sweep();
    if (!mesh_.hasExact()) return;
    for (const int v : helpers()) {
        placed_.resize(mesh_.V.size());
        if (!mesh_.V[v].isExact || placed_[v].at >= mesh_.touched[v]) continue;
        shellOf(mesh_, v, shell_);
        const ExactPoint before = mesh_.exact(v);
        const bool hasPlace = place(shell_.faces, v);
        if (!(mesh_.exact(v) == before)) mesh_.noteMove(v, shell_.faces);
        placed_[v].at = mesh_.clock;
        // Where an edge with hundreds of points gets rid of them one by one, the same helper is
        // beside all of them. Everything else takes long there, so it is tried from time to time.
        const double number = double(shell_.faces.size()), last = placed_[v].faces;
        if (hasPlace || (number > 0.8 * last && number < 1.25 * last)) continue;
        placed_[v].faces = number;
        if (!peel(v)) replant(v);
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
