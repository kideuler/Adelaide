#include "improve.hpp"
#include "stop.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace adelaide::detail {
namespace {

constexpr double INFINITE = std::numeric_limits<double>::infinity();

constexpr double squared(double x) { return x * x; }

constexpr double GOOD = squared(0.573576436351046); // the quality with an angle of 35 degrees

constexpr double FLAT = squared(1e-3);

constexpr double BAD = squared(0.173648177666930); // with an angle of 10 degrees

constexpr double POOR = squared(0.087155742747658); // with an angle of 5 degrees

constexpr double TINY = squared(0.017452406437284); // with an angle of 1 degree

constexpr double SWAP = squared(0.7); // swaps can make those better that are below this

/// How much a tetrahedron counts: about 1 / sine of its smallest angle. If two of them have an
/// angle of 10 degrees, that is as bad as one with 5. The entries of a stiffness matrix grow like
/// that, too. Far below 1 degree it hardly grows any more: long needles on the surface stay bad
/// whatever happens, and dozens of good ones would become flat, so that one of these gets from 0.05
/// to 0.1 degrees. Only those that are as good as flat count more and more again.
double badness(double quality) { return 1 / std::sqrt(quality + TINY) + 0.01 / std::sqrt(quality); }

/// What a tetrahedron counts if another one gets better at its expense. It does not matter how good
/// those are that are good enough.
double harm(double quality) { return quality < GOOD ? badness(quality) - badness(GOOD) : 0; }

constexpr int MOST_ROUNDS = 100; // after 20 or 30 hardly anything gets better
constexpr int LOCAL_ROUNDS = 8;  // around bad ones
constexpr int LAST_ROUNDS = 16;  // for the worst ones
/// So often one can fail to get better before it is given up.
constexpr int mostFailures(double quality) { return quality < squared(0.25) ? 12 : 3; }

/// So many get better in each of the last rounds. There are not more, because the others around
/// them pay for it, and only a few if the worst one is poor.
constexpr std::size_t WORST = 30, VERY_WORST = 10;

/// If more faces are around a point, the time that a bad shape there takes is not worth it. It is
/// in the last rounds.
constexpr std::size_t MANY_FACES = 100, MOST_FACES = 1000;

/// The share of h that a vertex keeps as its distance to all others. Without it, where a point of
/// the input nearly touches a wall, one after the other would end up on the way into the gap
/// between the two, closer and closer to each other. With 0.1 some flat tetrahedra in narrow places
/// of coarse solids could not be repaired.
constexpr double APART = 0.05;

/// Whether no corner of these faces is so close to p.
bool hasNoneWithin(double distance, const Tets& mesh, const std::vector<Tets::Face>& faces,
                   Point3 p)
{
    return std::none_of(faces.begin(), faces.end(), [&](const Tets::Face& f) {
        return std::any_of(f.begin(), f.end(),
                           [&](int w) { return norm(mesh.at(w) - p) < distance; });
    });
}

/// A random step in any direction.
Point3 stepOf(Dice& dice, double length)
{
    const auto along = [&] { return length * dice.between(-1, 1); };
    const double x = along(), y = along(), z = along();
    return {x, y, z};
}

} // namespace

void Umbrella::add(Point3 a, Point3 b, Point3 c)
{
    const int k = count_++ % LANES;
    if (k == 0) blocks_.emplace_back();
    Block& f = blocks_.back();
    // The other places in the block must have a face too. It does not matter which one.
    for (int i = k; i < LANES; ++i) {
        f.ax[i] = a.x, f.ay[i] = a.y, f.az[i] = a.z;
        f.bx[i] = b.x, f.by[i] = b.y, f.bz[i] = b.z;
        f.cx[i] = c.x, f.cy[i] = c.y, f.cz[i] = c.z;
        const Point3 n = cross(b - a, c - a);
        f.nx[i] = n.x, f.ny[i] = n.y, f.nz[i] = n.z;
        const double square = 1 / dot(n, n);
        f.ab[i] = square * dot(b - a, b - a);
        f.bc[i] = square * dot(c - b, c - b);
        f.ca[i] = square * dot(a - c, a - c);
    }
}

/// The same as `quality` in swaps.hpp, but in a way that lets compilers use vector instructions.
void Umbrella::measure(const Block& f, Point3 p, double* qualities)
{
    const double px = p.x, py = p.y, pz = p.z;
    double result[LANES];
    for (int k = 0; k < LANES; ++k) {
        const double ux = f.ax[k] - px, uy = f.ay[k] - py, uz = f.az[k] - pz;
        const double vx = f.bx[k] - px, vy = f.by[k] - py, vz = f.bz[k] - pz;
        const double wx = f.cx[k] - px, wy = f.cy[k] - py, wz = f.cz[k] - pz;
        const double nx = f.nx[k], ny = f.ny[k], nz = f.nz[k];
        // The normals of the faces opposite a, b and c
        const double ax = wy * vz - wz * vy, ay = wz * vx - wx * vz, az = wx * vy - wy * vx;
        const double bx = uy * wz - uz * wy, by = uz * wx - ux * wz, bz = ux * wy - uy * wx;
        const double cx = vy * uz - vz * uy, cy = vz * ux - vx * uz, cz = vx * uy - vy * ux;
        const double aa = ax * ax + ay * ay + az * az, bb = bx * bx + by * by + bz * bz,
                     cc = cx * cx + cy * cy + cz * cz;
        const double toA = ux * ux + uy * uy + uz * uz, toB = vx * vx + vy * vy + vz * vz,
                     toC = wx * wx + wy * wy + wz * wz;
        const double ab = ax * bx + ay * by + az * bz, ac = ax * cx + ay * cy + az * cz,
                     bc = bx * cx + by * cy + bz * cz, an = ax * nx + ay * ny + az * nz,
                     bn = bx * nx + by * ny + bz * nz, cn = cx * nx + cy * ny + cz * nz;
        // Half of it counts if the angle is blunt.
        const double s1 = toC * cc * (0.75 - std::copysign(0.25, ab)),
                     s2 = toB * bb * (0.75 - std::copysign(0.25, ac)),
                     s3 = toA * aa * (0.75 - std::copysign(0.25, bc)),
                     s4 = f.bc[k] * (bb * cc) * (0.75 - std::copysign(0.25, an)),
                     s5 = f.ca[k] * (aa * cc) * (0.75 - std::copysign(0.25, bn)),
                     s6 = f.ab[k] * (aa * bb) * (0.75 - std::copysign(0.25, cn));
        double least = s1 < s2 ? s1 : s2;
        least = least < s3 ? least : s3;
        least = least < s4 ? least : s4;
        least = least < s5 ? least : s5;
        least = least < s6 ? least : s6;
        const double volume = -(ux * nx + uy * ny + uz * nz);
        result[k] = (0.5 + std::copysign(0.5, volume)) * (volume * volume * least / (aa * bb * cc));
    }
    for (int k = 0; k < LANES; ++k) qualities[k] = result[k];
}

double Umbrella::cost(Point3 p, Goal goal, double least, double limit, double most) const
{
    double sum = 0, worst = 0, all = 0;
    for (std::size_t i = 0; i < blocks_.size(); ++i) {
        double q[LANES];
        measure(blocks_[i], p, q);
        const int count = std::min(LANES, count_ - int(i) * LANES);
        for (int k = 0; k < count; ++k) {
            if (!(q[k] >= least)) return INFINITE; // or it is not a number
            if (goal == Goal::Sum) sum += badness(q[k]);
            worst = std::max(worst, 1 / q[k]);
            if (most < INFINITE) all += harm(q[k]);
        }
        if (!((goal == Goal::Sum ? sum : worst) < limit) || all > most) return INFINITE;
    }
    return goal == Goal::Sum ? sum : worst;
}

double Umbrella::cost(const std::vector<double>& qualities, Goal goal)
{
    double sum = 0, worst = 0;
    for (const double q : qualities) {
        sum += badness(q);
        worst = std::max(worst, 1 / q);
    }
    return goal == Goal::Sum ? sum : worst;
}

Improver::Improver(Tets& mesh, const std::vector<Region3>& regions, std::vector<double>& h)
    : mesh_(mesh), regions_(regions), h_(h), mostFaces_(MANY_FACES)
{
    std::vector<double> sizes;
    for (const int v : mesh_.tidy()) sizes.push_back(h[v]);
    h.swap(sizes);
    quality_.assign(mesh_.T.size(), 1);
    tried_.assign(mesh_.T.size(), {NONE, NONE});
    failures_.assign(mesh_.T.size(), {});
    smoothed_.assign(mesh_.V.size(), NONE);
    for (int t = 0; t < int(mesh_.T.size()); ++t) {
        checkStop(t);
        if (mesh_.isUsed(t) && isInside(t)) quality_[t] = quality(mesh_, mesh_.T[t].v);
    }
}

void Improver::noteCreated()
{
    quality_.resize(mesh_.T.size());
    tried_.resize(mesh_.T.size());
    failures_.resize(mesh_.T.size());
    for (const int t : mesh_.created()) {
        quality_[t] = quality(mesh_, mesh_.T[t].v);
        tried_[t] = {NONE, NONE};
        failures_[t] = {};
    }
}

std::vector<int> Improver::worstFirst(double limit) const
{
    std::vector<std::pair<double, int>> bad;
    for (int t = 0; t < int(mesh_.T.size()); ++t)
        if (quality_[t] < limit && mesh_.isUsed(t) && isInside(t)) bad.emplace_back(quality_[t], t);
    std::sort(bad.begin(), bad.end());
    std::vector<int> order;
    for (const auto& [q, t] : bad) order.push_back(t);
    return order;
}

/// Whether nothing around a tetrahedron has changed since then.
bool Improver::isUnchanged(int t, int clock) const
{
    const auto& v = mesh_.T[t].v;
    return std::all_of(v.begin(), v.end(), [&](int k) { return mesh_.touched[k] <= clock; });
}

/// Looks for a better place for a vertex.
bool Improver::smooth(int v, int tries, Goal goal)
{
    if (goal == Goal::Worst &&
        (mesh_.touched[v] <= smoothed_[v] || hasMoreFacesThan(mostFaces_, v)))
        return false;
    shellOf(mesh_, v, shell_);
    const std::vector<Tets::Face>& F = shell_.faces;
    const Point3 start = mesh_.at(v);
    // The worst ones come first, because most places are bad for these.
    order_.clear();
    for (std::size_t k = 0; k < F.size(); ++k) order_.push_back({quality_[shell_.tets[k]], int(k)});
    std::sort(order_.begin(), order_.end());
    double nearest = INFINITE;
    for (const Tets::Face& f : F)
        for (const int w : f) nearest = std::min(nearest, norm(mesh_.at(w) - start));
    const double unit = 1 / nearest;
    const auto local = [&](int w) { return unit * (mesh_.at(w) - start); };

    umbrella_.clear();
    values_.clear();
    Point3 centers, middles;
    double volume = 0;
    for (const auto& [q, k] : order_) {
        const Point3 a = local(F[k][0]), b = local(F[k][1]), c = local(F[k][2]);
        umbrella_.add(a, b, c);
        values_.push_back(q);
        // The middle of the sphere through these and the vertex, times the volume between them
        const Point3 bc = cross(b, c);
        const double det = -dot(a, bc);
        centers =
            centers - 0.5 * (dot(a, a) * bc + dot(b, b) * cross(c, a) + dot(c, c) * cross(a, b));
        volume += det;
        middles = middles + a + b + c;
    }
    const double first = Umbrella::cost(values_, goal);
    const double least = goal == Goal::Sum ? std::min(order_[0].first, GOOD) : 0;
    double most = goal == Goal::Sum || isAtAnyPrice_ ? INFINITE : 0;
    for (const double q : values_) most += harm(q);
    Point3 best;
    double low = first;
    const double apart = std::min(APART * h_[v], nearest);
    const auto test = [&](Point3 p) {
        const double x = umbrella_.cost(p, goal, least, low, most);
        if (!(x < low) || !hasNoneWithin(apart, mesh_, F, start + nearest * p)) return false;
        low = x;
        best = p;
        return true;
    };
    const std::array<Point3, 2> shifts{1 / volume * centers,
                                       1.0 / (3 * double(F.size())) * middles};
    for (const double part : {1.0, 0.5})
        for (const Point3& shift : shifts) test(part * shift);
    // If one is as good as flat, all places where none is flat can be very close to each other.
    const bool isFlat = goal == Goal::Worst && order_[0].first < FLAT;
    const double shrink = isFlat ? 0.7 : 0.85, shortest = isFlat ? 1e-10 : 0.005;
    double step = 0.4;
    for (int k = 0; k < tries && step > shortest; ++k)
        step *= test(best + stepOf(mesh_.dice, step)) ? 1.3 : shrink;
    if (goal == Goal::Worst) smoothed_[v] = mesh_.clock; // it changes if this helps
    if (!(low < 0.999999 * first)) return false;
    mesh_.move(v, start + nearest * best);
    if (seesAll(mesh_, F, v)) {
        mesh_.noteMove(v, F);
        for (const int t : shell_.tets) quality_[t] = quality(mesh_, mesh_.T[t].v);
        return true;
    }
    mesh_.move(v, start);
    return false;
}

/// Changes connections around tetrahedron t, so that those that are involved get better: all of
/// them together, but none gets bad for that, or the worst one. That must be t: if another one is
/// worse, it looks after this itself.
bool Improver::swap(int t, Goal goal)
{
    const bool isSum = goal == Goal::Sum;
    if (isUnchanged(t, tried_[t][isSum])) return false;
    const Tet& tet = mesh_.T[t];
    const Tets::Corners c = tet.v;
    // If it is flat, any angle is a lot better, however small it is.
    const double own = quality_[t], better = std::min(own + 1e-6, 2 * own);
    const double least = isSum ? std::min(better, GOOD) : better;
    const auto cost = [&](const Tets::Corners& k) {
        const double q = quality(mesh_, k);
        return !(q > least) ? INFINITE : isSum ? badness(q) : 1 / q;
    };
    const auto join = [&](double x, double y) { return isSum ? x + y : std::max(x, y); };
    const auto limitOf = [&](const std::vector<int>& old) {
        if (!isSum) return 1 / least;
        double sum = 0;
        for (const int u : old) sum += badness(quality_[u]);
        return 0.9999 * sum;
    };
    std::array<bool, 4> isOpen; // whether what is behind face i can take part
    for (int i = 0; i < 4; ++i) isOpen[i] = !tet.n[i].isLocked() && quality_[tet.n[i].tet()] >= own;
    for (const auto& [i, j] : EDGE) {
        if (!isOpen[REST[i][j][0]] || !isOpen[REST[i][j][1]]) continue;
        const int a = c[i], b = c[j];
        mesh_.ring(a, b, t, ring_, LARGEST_RING);
        if (!ring_.isClosed || ring_.isLocked) continue;
        const auto isBetter = [&](int u) { return quality_[u] >= own; };
        if (!std::all_of(ring_.tets.begin(), ring_.tets.end(), isBetter)) continue;
        const auto triangle = [&](int p, int q, int s) {
            const double x = cost({p, q, s, b});
            return x < INFINITE ? join(x, cost({p, s, q, a})) : x;
        };
        const auto none = [](int, int) { return 0.0; };
        if (!fillRing(mesh_, ring_, a, b, limitOf(ring_.tets), triangle, none, join)) continue;
        noteCreated();
        return true;
    }
    for (int i = 0; i < 4; ++i) {
        if (!isOpen[i]) continue;
        const FaceSwap swap(mesh_, t, i);
        double then = 0;
        for (const Tets::Corners& k : swap.fresh) then = join(then, cost(k));
        if (!(then < limitOf(swap.old)) || !mesh_.replace(swap.old, swap.fresh)) continue;
        noteCreated();
        return true;
    }
    tried_[t][isSum] = mesh_.clock;
    return false;
}

bool Improver::hasMoreFacesThan(std::size_t most, int v) const
{
    return mesh_.star(v, most + 1).size() > most;
}

bool Improver::deleteVertex(int v, double slack)
{
    if (hasMoreFacesThan(MANY_FACES, v)) return false;
    shellOf(mesh_, v, shell_);
    double now = 1;
    for (const int t : shell_.tets) now = std::min(now, quality_[t]);
    const double least = std::max(0.0, std::sqrt(now) - slack);
    const Corner corner = bestCorner(mesh_, shell_.faces, quality, least * least);
    if (corner.v == NONE) return false;
    joinTo(corner.v, shell_.faces, fresh_);
    if (!mesh_.replace(shell_.tets, fresh_)) return false;
    noteCreated();
    return true;
}

/// Where to put a vertex into tetrahedron t if its shortest edge belongs to a needle of the
/// surface: only if it is close to this edge, the angles at the needle are not tiny.
std::optional<Point3> Improver::besideNeedle(int t, Point3 middle, double h)
{
    const auto& c = mesh_.T[t].v;
    int a = NONE, b = NONE;
    double length = INFINITE;
    for (const auto& [i, j] : EDGE) {
        const double x = norm(mesh_.at(c[i]) - mesh_.at(c[j]));
        if (x < length) length = x, a = c[i], b = c[j];
    }
    const Point3 start = 0.5 * (mesh_.at(a) + mesh_.at(b));
    const double away = 2 * std::max(APART * h, length), whole = norm(middle - start);
    if (!(away < 0.5 * whole)) return {};
    mesh_.ring(a, b, t, ring_, LARGEST_RING);
    if (!ring_.isLocked) return {}; // not on the surface
    return start + away / whole * (middle - start);
}

/// Puts a vertex into the middle of a tetrahedron, and then to the best place near it.
bool Improver::addVertex(int t)
{
    const auto middleOf = [&](int u) {
        const auto& c = mesh_.T[u].v;
        return 0.25 * (mesh_.at(c[0]) + mesh_.at(c[1]) + mesh_.at(c[2]) + mesh_.at(c[3]));
    };
    const auto& c = mesh_.T[t].v;
    const double h = 0.25 * (h_[c[0]] + h_[c[1]] + h_[c[2]] + h_[c[3]]);
    const Point3 middle = middleOf(t);
    const int v = mesh_.addVertex(middle, Kind::Volume);
    const auto finish = [&] {
        noteCreated();
        h_.resize(mesh_.V.size());
        smoothed_.resize(mesh_.V.size(), NONE);
        h_[v] = h;
        return true;
    };
    if (mesh_.dig(v, t, {{}, mostFaces_})) {
        if (settle(v, h)) return finish();
        if (const std::optional<Point3> place = besideNeedle(t, middle, h)) {
            mesh_.move(v, *place);
            if (mesh_.dig(v, t, {{}, mostFaces_}) && settle(v, h)) return finish();
        }
    }
    if (quality_[t] < FLAT || isAtAnyPrice_) {
        // Its middle is on the surface, or so close to it that a vertex there makes no sense.
        for (const Link link : mesh_.T[t].n) {
            if (link.isLocked()) continue;
            mesh_.move(v, middleOf(link.tet()));
            if (mesh_.dig(v, link.tet(), {{t}, mostFaces_}) && settle(v, h)) return finish();
        }
        // Now everything makes way that is not well in sight of the vertex. Perhaps there are
        // several flat ones on top of each other, or t is all there is behind an edge of the
        // surface.
        Point3 normal;
        double reach = 0;
        for (int i = 0; i < 4; ++i) {
            const auto [x, y, z] = mesh_.T[t].face(i);
            const Point3 a = mesh_.at(x), n = cross(mesh_.at(y) - a, mesh_.at(z) - a);
            if (norm(n) > norm(normal)) normal = n;
            reach = std::max(reach, norm(a - middle));
        }
        normal = 1 / norm(normal) * normal;
        const auto makeRoom = [&](double least) {
            const auto canJoin = [&](const Tets::Face& f) {
                return quality(mesh_.at(f[0]), mesh_.at(f[1]), mesh_.at(f[2]), mesh_.at(v)) > least;
            };
            for (double height = 0.5 * reach; height > 1e-4 * reach; height *= 0.4)
                for (const double side : {height, -height}) {
                    mesh_.move(v, middle + side * normal);
                    if (mesh_.clear({t}, canJoin, mostFaces_) && settle(v, h)) return true;
                }
            return false;
        };
        const double much = std::max(FLAT, 4 * quality_[t]),
                     little = std::max(FLAT, 1.2 * quality_[t]);
        if (makeRoom(much) || (little < much && makeRoom(little))) return finish();
    }
    mesh_.popVertex();
    return false;
}

/// Moves a new vertex to the best place in the cavity that has been made for it, and fills that if
/// this is worth it. h is the size there.
bool Improver::settle(int v, double h)
{
    const Point3 start = mesh_.at(v);
    std::vector<Tets::Face> faces;
    for (const auto& [u, i] : mesh_.rim()) faces.push_back(mesh_.T[u].face(i));
    double now = 1, most = isAtAnyPrice_ ? INFINITE : 0, nearest = INFINITE;
    for (const int u : mesh_.cavity()) {
        now = std::min(now, quality_[u]);
        most += harm(quality_[u]);
    }
    for (const Tets::Face& f : faces)
        for (const int w : f) nearest = std::min(nearest, norm(mesh_.at(w) - start));
    // Between small triangles of the surface there may be no place with the usual distance.
    double apart = APART * h;
    if (now < FLAT)
        for (const auto& [u, i] : mesh_.rim()) {
            if (!mesh_.T[u].n[i].isLocked()) continue;
            const auto [a, b, c] = mesh_.T[u].face(i);
            for (const auto& [p, q] : {std::array{a, b}, {b, c}, {c, a}})
                apart = std::min(apart, 0.3 * norm(mesh_.at(q) - mesh_.at(p)));
        }
    const double unit = 1 / nearest;
    const auto local = [&](int w) { return unit * (mesh_.at(w) - start); };
    umbrella_.clear();
    for (const Tets::Face& f : faces) umbrella_.add(local(f[0]), local(f[1]), local(f[2]));
    Point3 best;
    double low = umbrella_.cost(best, Goal::Worst, 0, INFINITE, INFINITE), step = 0.85;
    for (int k = 0; k < 60 && step > 0.005; ++k) {
        const Point3 p = best + stepOf(mesh_.dice, step);
        const double x = umbrella_.cost(p, Goal::Worst, 0, low, INFINITE);
        const bool isBetter = x < low && hasNoneWithin(apart, mesh_, faces, start + nearest * p);
        step *= isBetter ? 1.2 : 0.88;
        if (!isBetter) continue;
        low = x;
        best = p;
    }
    mesh_.move(v, start + nearest * best);
    // In a thin solid there would soon be many more, but hardly better ones.
    const bool isWorthIt = 1 / low > 1.1 * now && 1 / low > std::min(1e-3, 10 * now) &&
                           umbrella_.cost(best, Goal::Worst, 0, INFINITE, most) < INFINITE;
    if (!isWorthIt || !seesAll(mesh_, faces, v)) return false;
    if (!hasNoneWithin(apart, mesh_, faces, mesh_.at(v))) return false;
    mesh_.fill(v);
    return true;
}

double Improver::nearest(int v)
{
    double least = 1e300;
    for (const int t : mesh_.star(v))
        for (const int w : mesh_.T[t].v)
            if (w != v) least = std::min(least, norm(mesh_.at(w) - mesh_.at(v)));
    return least;
}

/// The vertices of these tetrahedra and of their neighbors that can move.
std::vector<int> Improver::verticesAround(const std::vector<int>& tets) const
{
    std::vector<int> vertices;
    const auto add = [&](int t) {
        for (const int v : mesh_.T[t].v)
            if (mesh_.V[v].isMovable()) vertices.push_back(v);
    };
    for (const int t : tets) {
        if (!mesh_.isUsed(t)) continue;
        add(t);
        for (const Link link : mesh_.T[t].n)
            if (!link.isLocked()) add(link.tet());
    }
    std::sort(vertices.begin(), vertices.end());
    vertices.erase(std::unique(vertices.begin(), vertices.end()), vertices.end());
    return vertices;
}

/// Swaps wherever that helps.
void Improver::swapAll()
{
    for (int k = 0; k < 4; ++k) {
        int count = 0;
        for (int t = 0; t < int(mesh_.T.size()); ++t)
            if (quality_[t] < SWAP && mesh_.isUsed(t) && isInside(t)) count += swap(t, Goal::Sum);
        if (count < 5) return;
    }
}

/// Makes the shapes around these vertices better, all together.
void Improver::relax(const std::vector<int>& vertices)
{
    for (const int v : vertices) smooth(v, 6, Goal::Sum);
    for (const int v : vertices) {
        const std::vector<int> around = mesh_.star(v);
        for (const int t : around)
            if (quality_[t] < SWAP && mesh_.isUsed(t)) swap(t, Goal::Sum);
    }
}

/// If a solid is thin compared to the triangles of its surface, or if these are thin, many are bad
/// and stay so.
bool Improver::areTooMany(const std::vector<int>& bad) const
{
    return bad.size() > std::max<std::size_t>(1000, mesh_.count() / 20);
}

/// Whether nothing has helped a tetrahedron for too often, or the last time if everything around it
/// is still the same.
bool Improver::isHopeless(int t) const
{
    const Failures failed = failures_[t];
    return failed.count >= mostFailures(quality_[t]) || isUnchanged(t, failed.clock);
}

/// Tries everything that could make some bad tetrahedra better, until something has helped `most`
/// of them. The worst ones come first.
void Improver::repair(const std::vector<int>& bad, bool canAdd, std::size_t most)
{
    const double limit = areTooMany(bad) ? BAD : GOOD; // for what is worth another vertex
    std::size_t helped = 0;
    for (const int t : bad) {
        if (helped == most) return;
        if (!mesh_.isUsed(t) || quality_[t] >= GOOD || isHopeless(t)) continue;
        const int before = mesh_.clock;
        repair(t, canAdd && quality_[t] < limit);
        helped += mesh_.clock > before;
    }
}

void Improver::repair(int t, bool canAdd)
{
    std::vector<int> free;
    for (const int v : mesh_.T[t].v)
        if (mesh_.V[v].isMovable()) free.push_back(v);
    for (const int v : free)
        if (smooth(v, 60, Goal::Worst) && quality_[t] >= GOOD) return;
    if (swap(t, Goal::Worst)) return;
    for (const int v : free)
        if (deleteVertex(v, 0)) return;
    if (canAdd && addVertex(t)) return;
    if (canAdd) failures_[t] = {failures_[t].count + 1, mesh_.clock};
}

void Improver::run(int rounds)
{
    std::vector<int> bad;
    for (int round = 0; round < std::min(rounds, MOST_ROUNDS); ++round) {
        for (int v = 0; v < int(mesh_.V.size()); ++v)
            if (mesh_.V[v].isMovable()) smooth(v, 6, Goal::Sum);
        swapAll();
        if (round < 3)
            for (int v = 0; v < int(mesh_.V.size()); ++v)
                if (mesh_.V[v].isMovable() && nearest(v) < 0.6 * h_[v]) deleteVertex(v, 0.05);
        bad = worstFirst(GOOD);
        repair(bad, round > 0, bad.size());
    }
    // From here on only the places around bad ones matter.
    for (int round = 0; round < LOCAL_ROUNDS && !bad.empty(); ++round) {
        const double before = double(bad.size());
        bad = worstFirst(GOOD);
        const bool isLast = areTooMany(bad) && double(bad.size()) > 0.95 * before;
        relax(verticesAround(bad));
        if (isLast) break;
        repair(bad, true, bad.size());
    }
    mostFaces_ = MOST_FACES;
    repairWorst();
}

/// Repairs the worst ones several times, except for the hopeless ones: those with angles below 1
/// degree, and those whose angles are less than twice the smallest one. The others around them pay
/// any price for it, but they get better again after each round.
void Improver::repairWorst()
{
    isAtAnyPrice_ = true;
    failures_.assign(failures_.size(), {});
    smoothed_.assign(smoothed_.size(), NONE);
    tried_.assign(tried_.size(), {NONE, NONE});
    for (int round = 0; round < LAST_ROUNDS; ++round) {
        std::vector<int> bad = worstFirst(GOOD);
        bad.erase(std::remove_if(bad.begin(), bad.end(), [&](int t) { return isHopeless(t); }),
                  bad.end());
        if (bad.empty()) return;
        const double worst = quality_[bad[0]];
        const auto countBelow = [&](double limit) {
            const auto isWorse = [&](int t) { return quality_[t] < limit; };
            return std::size_t(std::partition_point(bad.begin(), bad.end(), isWorse) - bad.begin());
        };
        const std::size_t most = worst < POOR ? VERY_WORST : WORST;
        // With more than all rounds can repair, the smallest angle would not grow much: there are
        // too many needles on the surface.
        if (worst < TINY && countBelow(4 * worst) > LAST_ROUNDS * most) return;
        // Nothing helps many of them, and the others must get their turn, too.
        bad.resize(std::min(4 * most, countBelow(std::max(TINY, 4 * worst))));
        const int before = mesh_.clock;
        repair(bad, true, most);
        std::vector<int> changed;
        for (int v = 0; v < int(mesh_.V.size()); ++v)
            if (mesh_.touched[v] > before && mesh_.V[v].isMovable()) changed.push_back(v);
        for (int k = 0; k < 2; ++k) relax(changed);
    }
}

} // namespace adelaide::detail
