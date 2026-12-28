// Planes of the surface with many triangles: how to change only the edges in such a plane, and
// which planes have points that are off by rounding (docs/algorithm.md, section 12).
#include "program.hpp"
#include "recover.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <utility>

namespace adelaide::detail {

// ---- Rough planes ----

/// Calls visit(h, e) for all facets h that have an edge e in common with facet g.
template <class Visit>
void Recovery::visitBeside(int g, const Visit& visit) const
{
    for (const int e : edgesOf_[g])
        for (int i = firstAt_[e]; i < firstAt_[e + 1]; ++i)
            if (facetsAt_[i] != g) visit(facetsAt_[i], e);
}

Point3 Recovery::normalOf(int g) const
{
    const auto [a, b, c] = facets_[g];
    return cross(mesh_.at(b) - mesh_.at(a), mesh_.at(c) - mesh_.at(a));
}

/// Finds the plane of a patch: its normal is the sum of those of the facets.
void Recovery::fit(Patch& patch) const
{
    Point3 up = normalOf(patch.facets[0]);
    double area = 0;
    for (const int g : patch.facets) {
        const Point3 n = normalOf(g);
        if (g != patch.facets[0]) up = dot(up, n) < 0 ? up - n : up + n; // they can be turned
        area += norm(n);
    }
    up = 1 / norm(up) * up;
    const Tets::Face& first = facets_[patch.facets[0]];
    const Point3 origin = mesh_.at(first[0]);
    double low = 0, high = 0, length = 0;
    for (const int g : patch.facets)
        for (const int v : facets_[g]) {
            const Point3 q = mesh_.at(v) - origin;
            low = std::min(low, dot(up, q));
            high = std::max(high, dot(up, q));
            length = std::max(length, norm(q));
        }
    patch.plane = {first, origin + 0.5 * (low + high) * up, up, high - low};
    patch.area = 0.5 * area;
    patch.length = length;
    patch.width = area / length;
}

/// Collects the facets in the same plane as this one, which are connected to it, with angles up to
/// `limit` between them. They get the number of the first one.
Recovery::Patch Recovery::grow(int first, double limit, std::vector<int>& patchOf) const
{
    Patch patch;
    const auto add = [&](int g) {
        patchOf[g] = first;
        patch.facets.push_back(g);
    };
    add(first);
    // Thin triangles can be turned by the same errors a lot more than others.
    Point3 up = normalOf(first);
    double most = 0; // how far the corners are off
    for (std::size_t k = 0; k < patch.facets.size(); ++k)
        visitBeside(patch.facets[k], [&, g = patch.facets[k]](int h, int e) {
            if (patchOf[h] != NONE) return;
            const auto [a, b] = edges_[e].ends;
            const Point3 A = mesh_.at(a), along = mesh_.at(b) - A;
            const auto toCorner = [&, others = a + b](int f) {
                return mesh_.at(facets_[f][0] + facets_[f][1] + facets_[f][2] - others) - A;
            };
            const Point3 there = cross(along, toCorner(h)), here = cross(along, toCorner(g)),
                         turn = cross(there, here), n = normalOf(h);
            if (dot(there, here) >= 0) return; // folded back
            const double off = std::abs(dot(up, toCorner(h))) / norm(up);
            const double angle = off <= 2 * most ? 0.1 : limit;
            if (dot(turn, turn) > angle * angle * dot(there, there) * dot(here, here)) return;
            most = std::max(most, off);
            up = dot(up, n) < 0 ? up - n : up + n;
            add(h);
        });
    fit(patch);
    return patch;
}

/// Whether the points of a patch are off by more than what single precision makes of a plane. Parts
/// of such a plane can also be closer to other planes, because the same rounding lifts all of their
/// points.
bool Recovery::isBent(const Patch& patch) { return patch.plane.thickness > 1e-5 * patch.length; }

/// Divides these facets into patches, and adds those that are plane apart from rounding. If a patch
/// goes on where the surface bends a little, large parts of it can be a lot closer to a plane.
void Recovery::addPatches(const std::vector<int>& facets, int round, std::vector<int>& patchOf,
                          std::vector<Patch>& patches) const
{
    constexpr std::array<double, 4> LIMITS{0.01, 1e-4, 1e-6, 1e-8};
    constexpr std::size_t MANY = 10; // smaller parts are everywhere on round surfaces
    for (const int first : facets) {
        if (patchOf[first] != NONE) continue;
        Patch patch = grow(first, LIMITS[round], patchOf);
        const std::size_t size = patch.facets.size();
        if (isBent(patch) && size >= MANY && round + 1 < int(LIMITS.size())) {
            const auto start = std::ptrdiff_t(patches.size());
            for (const int g : patch.facets) patchOf[g] = NONE;
            addPatches(patch.facets, round + 1, patchOf, patches);
            const auto isCloser = [&](const Patch& part) {
                return part.plane.thickness < 0.1 * patch.plane.thickness &&
                       part.area > 0.25 * patch.area;
            };
            if (!isRough(patch) || std::any_of(patches.begin() + start, patches.end(), isCloser))
                continue;
            patches.erase(patches.begin() + start, patches.end());
            for (const int g : patch.facets) patchOf[g] = first;
        }
        if (isRough(patch) && (round == 0 || size >= MANY)) patches.push_back(std::move(patch));
    }
}

/// Whether the points of a patch are off just a little.
bool Recovery::isRough(const Patch& patch)
{
    return patch.facets.size() > 1 && patch.plane.thickness > 0 &&
           patch.plane.thickness < 1e-3 * patch.length;
}

/// Whether most edges in a patch are missing.
bool Recovery::isHidden(const Patch& patch, const std::vector<int>& patchOf) const
{
    int all = 0, missing = 0; // each counted twice
    for (const int g : patch.facets)
        visitBeside(g, [&](int h, int e) {
            if (patchOf[h] != patchOf[g]) return;
            ++all;
            missing += !edges_[e].isDone;
        });
    return missing >= 20 && missing >= 0.4 * all;
}

/// Turns and moves a plane a little, so that the farthest of some points is as close to it as
/// possible.
void Recovery::adjust(Tets::Plane& plane, const std::vector<int>& points) const
{
    const Point3 m = plane.middle, n = plane.normal;
    const Point3 axis = std::abs(n.x) < 0.6 ? Point3{1, 0, 0} : Point3{0, 1, 0};
    const Point3 across = 1 / norm(cross(n, axis)) * cross(n, axis), along = cross(across, n);
    double far = 0, off = 0;
    for (const int v : points) {
        const Point3 way = mesh_.at(v) - m;
        far = std::max(far, norm(way));
        off = std::max(off, std::abs(dot(n, way)));
    }
    if (!(off > 0)) return;
    // The height of a point is |z - x[0] · x - x[1] · y - x[2]| then. x[3] is the largest one.
    std::vector<HalfSpace<4>> spaces;
    for (const int v : points) {
        const Point3 way = mesh_.at(v) - m;
        const double x = dot(across, way) / far, y = dot(along, way) / far, z = dot(n, way) / off;
        spaces.push_back({{-x, -y, -1, -1}, -z});
        spaces.push_back({{x, y, 1, -1}, z});
    }
    Dice(1).shuffle(spaces);
    const auto best =
        farthest<4>(spaces, spaces.size(), {0, 0, 0, -1}, {-4, -4, -2, 0}, {4, 4, 2, 1});
    const Point3 up = n - off / far * (best[0] * across + best[1] * along);
    plane.normal = 1 / norm(up) * up;
    plane.middle = m + best[2] * off * n;
}

/// The plane of a patch, and all points that are not farther off than `off`. That can be more than
/// the corners of the patch, because the plane goes on.
Tets::Plane Recovery::planeOf(const Patch& patch, double off, const Cloud& cloud,
                              std::vector<int>& points) const
{
    Tets::Plane plane = patch.plane;
    const auto collect = [&](double slope) {
        const Point3 m = plane.middle, n = plane.normal;
        double low = 0, high = 0;
        points.clear();
        const auto fits = [&](const Box& box) {
            const Point3 half = 0.5 * (box.high - box.low), way = box.low + half - m;
            const double size =
                std::abs(n.x) * half.x + std::abs(n.y) * half.y + std::abs(n.z) * half.z;
            return std::abs(dot(n, way)) - size <= off + slope * (norm(way) + norm(half));
        };
        cloud.tree.find(fits, [&](int k) {
            const Point3 way = mesh_.at(cloud.points[k]) - m;
            const double height = dot(n, way);
            if (!(std::abs(height) <= off + slope * norm(way))) return;
            points.push_back(cloud.points[k]);
            low = std::min(low, height);
            high = std::max(high, height);
        });
        std::sort(points.begin(), points.end());
        plane.middle = m + 0.5 * (low + high) * n;
        plane.thickness = std::max(patch.plane.thickness, high - low);
    };
    // Far away from a small patch, its plane is not that exact. But points there tell it better.
    collect(off / patch.length);
    adjust(plane, points);
    collect(0);
    const auto isIn = [&](int v) { return std::binary_search(points.begin(), points.end(), v); };
    const bool isFine = std::all_of(patch.facets.begin(), patch.facets.end(), [&](int g) {
        return std::all_of(facets_[g].begin(), facets_[g].end(), isIn);
    });
    if (isFine) return plane;
    plane = patch.plane;
    collect(0);
    return plane;
}

/// Looks for planes of the surface with points that are off by rounding, like those of a turned
/// solid. The first mesh fills them with flat tetrahedra. In most planes these are of use, because
/// each holds both diagonals of a quadrilateral. But if there are many long and thin triangles,
/// nearly all edges are hidden behind them. Only if there is such a plane, this returns it and all
/// others.
Tets::RoughPlanes Recovery::findRoughPlanes() const
{
    std::vector<int> patchOf(facets_.size(), NONE), all(facets_.size());
    std::iota(all.begin(), all.end(), 0);
    std::vector<Patch> patches;
    addPatches(all, 0, patchOf, patches);
    Tets::RoughPlanes rough;
    if (std::none_of(patches.begin(), patches.end(),
                     [&](const Patch& patch) { return isHidden(patch, patchOf); }))
        return rough;

    double roughest = 0, noise = 0;
    for (Patch& patch : patches) {
        // Some triangles are so thin that their normals mean nothing. Now it is known better how
        // far the points are off.
        const int first = patch.facets[0];
        const auto isNear = [&](int v) {
            return std::abs(dot(patch.plane.normal, mesh_.at(v) - patch.plane.middle)) <=
                   2 * patch.plane.thickness;
        };
        for (std::size_t k = 0; k < patch.facets.size(); ++k)
            visitBeside(patch.facets[k], [&](int h, int) {
                if (patchOf[h] == first ||
                    !std::all_of(facets_[h].begin(), facets_[h].end(), isNear))
                    return;
                patchOf[h] = first;
                patch.facets.push_back(h);
            });
        fit(patch);
        roughest = std::max(roughest, patch.plane.thickness);
        if (!isBent(patch)) noise = std::max(noise, patch.plane.thickness);
    }
    // The large ones first, because many of the others are in the same planes.
    std::stable_sort(patches.begin(), patches.end(),
                     [](const Patch& p, const Patch& q) { return p.area > q.area; });
    Cloud cloud;
    for (int v = 0; v < int(mesh_.V.size()); ++v)
        if (mesh_.V[v].kind == Kind::Given) cloud.points.push_back(v);
    cloud.tree = {cloud.points, [&](int v) { return Box{mesh_.at(v), mesh_.at(v)}; }};
    rough.at.resize(mesh_.V.size());
    const auto isKnown = [&](const Patch& patch) {
        const std::vector<int>& planes = rough.at[facets_[patch.facets[0]][0]];
        return std::any_of(planes.begin(), planes.end(), [&](int k) {
            const auto isIn = [&](int v) {
                return std::find(rough.at[v].begin(), rough.at[v].end(), k) != rough.at[v].end();
            };
            return std::all_of(patch.facets.begin(), patch.facets.end(), [&](int g) {
                return std::all_of(facets_[g].begin(), facets_[g].end(), isIn);
            });
        });
    };
    // Rounding is the same everywhere, but the few points of a small patch can be off by less.
    std::vector<int> points;
    for (const Patch& patch : patches) {
        // Some are too narrow to have a direction.
        if (roughest > 0.01 * patch.width || isKnown(patch)) continue;
        const int k = int(rough.planes.size());
        const double off = std::max(2 * patch.plane.thickness, noise);
        rough.planes.push_back(planeOf(patch, off, cloud, points));
        for (const int v : points) rough.at[v].push_back(k);
    }
    return rough;
}

// ---- Flips ----

/// Finds what is around the edge xy between two corners there, on the side from which the way from
/// x to y has z on the left. Returns false if the edge or a corner is not there.
bool Recovery::arcAround(int x, int y, int z, int w, Arc& arc)
{
    arc = {};
    const int t = mesh_.findEdge(x, y);
    if (t == NONE) return false;
    mesh_.ring(x, y, t, ring_);
    const std::vector<int>& v = ring_.v;
    if (!ring_.isClosed || std::find(v.begin(), v.end(), w) == v.end()) return false;
    for (auto k = std::size_t(std::find(v.begin(), v.end(), z) - v.begin()); k < v.size();) {
        arc.tets.push_back(ring_.tets[k]);
        k = (k + 1) % v.size();
        if (v[k] == w) return true;
        arc.corners.push_back(v[k]);
    }
    return false;
}

/// Finds a vertex above a plane that sees a quadrilateral in it: the one around the edge xy, with
/// the corner z on the left and w on the right. All tetrahedra at xy that are above the plane must
/// have this vertex, so mostly it is a new helper. Returns NONE if that is not possible.
int Recovery::apexOver(const Tets::Plane& floor, int x, int y, int z, int w)
{
    // Helpers that are closer to a rough plane, compared to its thickness, get in the way later.
    constexpr double AWAY = 300;
    Arc arc;
    if (!arcAround(x, y, z, w, arc)) return NONE;
    if (arc.corners.size() == 1 && !mesh_.isFlat({x, w, z, arc.corners[0]}) &&
        !mesh_.isFlat({w, y, z, arc.corners[0]}))
        return arc.corners[0];

    // Beside the middle of xy a helper sees all faces around these tetrahedra. With care, some may
    // be flat for it. Then what is behind these must make way, too. After that it moves to the best
    // place.
    const Point3 middle = 0.5 * (mesh_.at(x) + mesh_.at(y));
    const Point3 up = norm(mesh_.at(y) - mesh_.at(x)) * floor.normal;
    const int p = mesh_.addVertex(middle, Kind::Helper);
    Tets::Rules rules;
    rules.floor = &floor;
    std::vector<Tets::Face> faces;
    for (double height = 1; height > 1e-15; height *= 0.3) {
        mesh_.move(p, middle + height * up);
        faces = {{x, w, z}, {w, y, z}};
        rules.force = arc.tets;
        if (!seesAll(mesh_, faces, p) || !mesh_.spread(p, rules.force, &floor) ||
            (!mesh_.isCareful && rules.force.size() > arc.tets.size()))
            continue;
        for (const auto& [t, i] : mesh_.rim()) faces.push_back(mesh_.T[t].face(i));
        place(faces, p);
        if (dot(floor.normal, mesh_.at(p) - floor.middle) < AWAY * floor.thickness ||
            !mesh_.dig(p, rules.force[0], rules))
            break;
        mesh_.fill(p);
        helpers_.push_back(p);
        return p;
    }
    mesh_.popVertex();
    return NONE;
}

/// Puts the edge zw in a plane into the mesh in place of xy. These are the diagonals of a convex
/// quadrilateral of two triangles, with z on the left of the way from x to y. The rest of the plane
/// stays as it is. New helpers only if `mayHelp`. Returns whether that was possible.
bool Recovery::flip(const Tets::Plane& plane, int x, int y, int z, int w, bool mayHelp)
{
    constexpr double NEVER = std::numeric_limits<double>::infinity();
    if (mesh_.lockedEdges[sorted(x, y)] != NONE) return false;
    Arc above;
    const auto side = [&](int v) {
        if (v == z || v == w) return 0;
        const auto end = above.corners.end();
        return std::find(above.corners.begin(), end, v) != end ? 1 : -1;
    };
    const auto triangle = [&](int p, int q, int s) {
        return mesh_.isFlat({p, q, s, y}) || mesh_.isFlat({p, s, q, x}) ? NEVER : 0;
    };
    // Without an edge from above to below, zw must be one of the new ones.
    const auto diagonal = [&](int p, int q) { return side(p) * side(q) < 0 ? NEVER : 0; };
    const auto sum = [](double p, double q) { return p + q; };
    for (bool hasGone = true; hasGone;) {
        if (!arcAround(x, y, z, w, above)) return false;
        if (removeEdge(mesh_, x, y, above.tets[0], 1, triangle, diagonal, sum)) return true;
        // Earlier helpers that are not needed any more can be in the way.
        const std::vector<int> around = ring_.v;
        hasGone = std::any_of(around.begin(), around.end(), [&](int v) { return dismiss(v); });
    }
    if (!mayHelp) return false;
    const int up = apexOver(plane, x, y, z, w);
    const int down = up == NONE ? NONE : apexOver(plane.flipped(), x, y, w, z);
    if (down == NONE) return false;
    mesh_.ring(x, y, mesh_.findEdge(x, y), ring_);
    fresh_ = {{x, w, z, up}, {w, y, z, up}, {x, z, w, down}, {z, y, w, down}};
    return mesh_.replace(ring_.tets, fresh_);
}

/// The edges that are between a and b in a plane, in their order, each with its ends on the right
/// and on the left. `eye` is high above the plane. Seen from there, exact signs tell how its points
/// are arranged, even if they are a little off. Returns none if the plane is not covered with
/// triangles of the mesh there, or if a point is on the way.
std::vector<std::array<int, 2>> Recovery::barsBetween(const Tets::Plane& plane, int eye, int a,
                                                      int b)
{
    std::vector<std::array<int, 2>> bars;
    std::array<int, 2> bar{NONE, NONE};
    for (const int t : mesh_.star(a))
        for (const auto& f :
             {mesh_.T[t].face(0), mesh_.T[t].face(1), mesh_.T[t].face(2), mesh_.T[t].face(3)}) {
            if (std::any_of(f.begin(), f.end(), [&](int v) { return mesh_.side(plane, v) != 0; }))
                continue;
            for (int i = 0; i < 3; ++i) {
                if (f[i] != a) continue;
                int x = f[(i + 1) % 3], y = f[(i + 2) % 3];
                if (side(a, x, y, eye) < 0) std::swap(x, y);
                if (side(a, b, x, eye) < 0 && side(a, b, y, eye) > 0) bar = {x, y};
            }
        }
    while (bar[0] != NONE) {
        bars.push_back(bar);
        // The corner of the next triangle
        const auto [x, y] = bar;
        mesh_.ring(x, y, mesh_.findEdge(x, y), ring_);
        int next = NONE;
        const std::size_t n = ring_.v.size();
        for (std::size_t k = 0; k < n; ++k)
            if (mesh_.side(plane, ring_.v[k]) == 0 && side(x, y, ring_.v[k], eye) < 0) {
                if (next != NONE) return {}; // something flat
                next = ring_.v[k];
            }
        if (next == b) return bars;
        const int s = next == NONE ? 0 : side(a, b, next, eye);
        if (s == 0 || bars.size() > mesh_.V.size()) return {};
        bar[s > 0] = next;
    }
    return {};
}

/// Flips everything away that is between a and b in a plane, one edge after the other. Returns
/// whether the edge ab is in the mesh then.
bool Recovery::flipAway(const Tets::Plane& plane, int a, int b, bool mayHelp)
{
    int eye = NONE;
    double highest = 0;
    for (int v = mesh_.box; v < mesh_.box + 8; ++v) {
        const Point3 way = mesh_.at(v) - plane.middle;
        const double height = dot(plane.normal, way) / norm(way);
        if (!(height > highest) || mesh_.side(plane, v) <= 0) continue;
        highest = height;
        eye = v;
    }
    if (eye == NONE) return false;
    // From the end with fewer tetrahedra
    for (std::size_t most = 100; mesh_.star(a, most).size() >= most; most *= 2) std::swap(a, b);
    std::vector<std::array<int, 2>> bars = barsBetween(plane, eye, a, b);
    if (bars.empty()) return false;

    const auto height = [&](int p, int q, int v) { // of v on the left of the line pq
        const Point3 P = mesh_.at(p), along = mesh_.at(q) - P;
        return dot(plane.normal, cross(along, mesh_.at(v) - P)) / norm(along);
    };
    // Some corner beside the way always sticks out into it: the line between the two next to it is
    // shorter. And one of the edges at such a corner can always be flipped. So this cuts one corner
    // off after the other, until nothing is left between a and b.
    struct Flip {
        double height;
        int bar;
        std::array<int, 2> ends, sides; // of the new edge
    };
    std::vector<Flip> flips;
    std::vector<int> hopeless; // corners that cannot be cut off for now
    int attempts = 16; // after so many failures it has never worked, and there can be thousands
    while (!bars.empty()) {
        const int n = int(bars.size());
        int first = 0, last = NONE, side = 0;
        double most = 0;
        for (const int s : {0, 1})
            for (int i = 0, k; i < n; i = k + 1) {
                for (k = i; k + 1 < n && bars[k + 1][s] == bars[i][s];) ++k;
                const double h =
                    height(i > 0 ? bars[i - 1][s] : a, k + 1 < n ? bars[k + 1][s] : b, bars[i][s]) *
                    (s == 1 ? 1 : -1);
                if (!(h > most) ||
                    std::find(hopeless.begin(), hopeless.end(), bars[i][s]) != hopeless.end())
                    continue;
                most = h;
                first = i;
                last = k;
                side = s;
            }
        if (last == NONE) return false;
        const int v = bars[first][side], sign = side == 1 ? 1 : -1;
        flips.clear();
        for (int k = first; k <= last; ++k) {
            // The two triangles there have one more corner each: an end of the edge before it, and
            // one of the edge after it.
            Flip f{0, k, {a, b}, {NONE, NONE}};
            for (const int i : {0, 1}) {
                const int m = i == 0 ? k - 1 : k + 1;
                if (m < 0 || m >= n) continue;
                f.sides[i] = bars[m][0] == bars[k][0];
                f.ends[i] = bars[m][f.sides[i]];
            }
            const auto [z, w] = f.ends;
            const int o = bars[k][1 - side];
            if (this->side(z, w, v, eye) != sign || this->side(z, w, o, eye) != -sign ||
                mesh_.isStraight(z, w, v) || mesh_.isStraight(z, w, o))
                continue;
            f.height = std::min(sign * height(z, w, v), -sign * height(z, w, o));
            flips.push_back(f);
        }
        std::stable_sort(flips.begin(), flips.end(),
                         [](const Flip& f, const Flip& g) { return f.height > g.height; });
        const auto done = std::find_if(flips.begin(), flips.end(), [&](const Flip& f) {
            return flip(plane, bars[f.bar][0], bars[f.bar][1], f.ends[0], f.ends[1], mayHelp);
        });
        if (done == flips.end()) {
            if (--attempts == 0) return false;
            hopeless.push_back(v);
        } else if (done->sides[0] + done->sides[1] == 1) { // the new edge is in the way, too
            bars[done->bar][done->sides[0]] = done->ends[0];
            bars[done->bar][done->sides[1]] = done->ends[1];
        } else {
            bars.erase(bars.begin() + done->bar);
            hopeless.clear();
        }
    }
    return mesh_.findEdge(a, b) != NONE;
}

} // namespace adelaide::detail
