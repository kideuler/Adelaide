#include "sheet.hpp"
#include "stop.hpp"
#include "striptree.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>

namespace adelaide::detail {
namespace {

/// How close a new point may come to other points and to segments, in units of h.
constexpr double SPACING = 0.6, MARGIN = 1.0 / 3;

/// How long a ring around a tip must be at least for a new point in it, in units of h.
constexpr double RING = 2.5;

double length2(Point3 a) { return dot(a, a); }

/// Turns a flat mesh into one that has the right lengths near a place.
struct Flattening {
    double a, b, c; // the matrix (a b; 0 c)

    explicit Flattening(Metric m)
    {
        const double tiny = 1e-30 * (m.E + m.G); // at a pole one of the two is 0
        a = std::sqrt(m.E + tiny);
        b = m.F / a;
        c = std::sqrt(std::max(m.G - b * b, 1e-14 * m.G) + tiny);
    }
    Vec2 operator()(Vec2 d) const { return {a * d.x + b * d.y, c * d.y}; }
};

/// How far p is from the straight line between a and b.
double distance(Point3 p, Point3 a, Point3 b)
{
    const Point3 ab = b - a;
    const double along = length2(ab) > 0 ? dot(p - a, ab) / length2(ab) : 0;
    return norm(p - a - std::clamp(along, 0.0, 1.0) * ab);
}

/// The circumradius of a triangle with these sides.
double circumradius(Vec2 ab, Vec2 bc, Vec2 ca)
{
    return std::sqrt(dot(ab, ab) * dot(bc, bc) * dot(ca, ca)) / (2 * std::abs(cross(ab, bc)));
}
double circumradius(Point3 ab, Point3 bc, Point3 ca)
{
    return norm(ab) * norm(bc) * norm(ca) / (2 * norm(cross(ab, bc)));
}

/// The step in the flat mesh that goes along with d on a surface with these derivatives. What is
/// at right angles to the surface is left out.
Vec2 stepAlong(Point3 du, Point3 dv, Point3 d)
{
    const Metric m(du, dv);
    const double det = m.E * m.G - m.F * m.F, x = dot(d, du), y = dot(d, dv);
    return {(m.G * x - m.F * y) / det, (m.E * y - m.F * x) / det};
}

bool isFinite(Vec2 x) { return std::isfinite(x.x) && std::isfinite(x.y); }

} // namespace

Spot::Spot(const SurfacePoint& s) : p(s.p), du(s.du), dv(s.dv), metric(s.du, s.dv)
{
    const Point3 n = cross(du, dv);
    const double length = norm(n);
    if (length > 1e-12 * (metric.E + metric.G)) normal = 1 / length * n;
}

double quality(const Spot& a, const Spot& b, const Spot& c)
{
    if (isSamePlace(a, b) || isSamePlace(b, c) || isSamePlace(c, a)) return -1;
    constexpr double SQRT12 = 3.46410161513775458705;
    const Point3 ab = b.p - a.p, bc = c.p - b.p, ca = a.p - c.p, n = cross(ab, bc),
                 normal = a.normal + b.normal + c.normal;
    const double length = norm(normal), area2 = length > 0 ? dot(n, normal) / length : norm(n);
    return SQRT12 * area2 / (length2(ab) + length2(bc) + length2(ca));
}

bool SurfaceMesh::isPoleAt(int t, int i) const
{
    const int s = flat.T[t].s[i];
    return s != NONE && isAtPole[s];
}

int SurfaceMesh::poleSideOf(int t) const
{
    for (int i = 0; i < 3; ++i)
        if (isPoleAt(t, i)) return i;
    return NONE;
}

std::array<Point3, 3> SurfaceMesh::cornersOf(int t) const
{
    const auto& [a, b, c] = flat.T[t].v;
    return {spots[a].p, spots[b].p, spots[c].p};
}

void Room::stopAt(Vec2 line, double area2)
{
    if (line.y > 0) right = std::min(right, area2 / line.y);
    if (line.y < 0) left = std::min(left, area2 / -line.y);
    if (line.x > 0) down = std::min(down, area2 / line.x);
    if (line.x < 0) up = std::min(up, area2 / -line.x);
}

void Surroundings::add(const std::array<Vec2, 3>& corners)
{
    std::array<Vec2, 3> way;
    std::array<double, 3> area2; // of x with each side
    for (int i = 0; i < 3; ++i) way[i] = corners[i] - x_;
    for (int i = 0; i < 3; ++i) area2[i] = cross(way[next(i)], way[prev(i)]);
    const double sign = area2[0] + area2[1] + area2[2] < 0 ? -1 : 1; // clockwise?
    Room room;
    for (int i = 0; i < 3; ++i) {
        const Vec2 b = way[next(i)], c = way[prev(i)];
        room.stopAt(sign * (c - b), std::max(sign * area2[i], 0.0));
        if (const double longer = std::max(norm(b), norm(c));
            std::abs(area2[i]) > height_ * longer) {
            height_ = std::abs(area2[i]) / longer;
            b_ = b;
            c_ = c;
        }
    }
    room_ = {std::max(room_.left, room.left), std::max(room_.right, room.right),
             std::max(room_.down, room.down), std::max(room_.up, room.up)};
}

Spot Surroundings::look(const Shape& shape) const
{
    // Steps along the axes tell more about the surface: often it does not change at all in one of
    // these directions, or almost, and these are the directions of poles. But if x is at a corner,
    // there may be no room for them.
    const Vec2 b = room_.alongX(), c = room_.alongY();
    if (std::min(norm(b), norm(c)) > 0.01 * height_) return Spot(shape(x_, 0.5 * b, 0.5 * c));
    return Spot(shape(x_, 0.5 * b_, 0.5 * c_));
}

Spot look(const Shape& shape, Vec2 x, const std::array<Vec2, 3>& corners)
{
    Surroundings around(x);
    around.add(corners);
    return around.look(shape);
}

double Tip::lengthOf(const std::vector<Ring>& rings, double distance)
{
    if (rings.empty()) return 0;
    const auto isCloser = [](const Ring& ring, double d) { return ring.distance < d; };
    const auto next = std::lower_bound(rings.begin(), rings.end(), distance, isCloser);
    if (next == rings.end()) {
        // Farther away, it goes on growing with the same power of the distance: with the first one
        // around a cone, with the second one around a cusp.
        const Ring& last = rings.back();
        const auto before =
            std::lower_bound(rings.begin(), rings.end(), last.distance / 1.5, isCloser);
        double power = 1;
        if (before != rings.begin())
            power = std::log(last.length / before[-1].length) /
                    std::log(last.distance / before[-1].distance);
        if (!(power >= 0 && power < 3)) power = 1;
        return last.length * std::pow(distance / last.distance, power);
    }
    const Ring last = next == rings.begin() ? Ring{0, 0} : *(next - 1);
    return last.length + (distance - last.distance) / (next->distance - last.distance) *
                             (next->length - last.length);
}

Sheet::Sheet(SurfaceMesh& mesh, const Shape& shape, std::function<double(Point3)> h,
             std::vector<Tip> tips)
    : all_(mesh), mesh_(mesh.flat), spots_(mesh.spots), shape_(shape), h_(std::move(h)),
      tips_(std::move(tips)), state_(mesh.flat.T.size()), radius_(mesh.flat.T.size()),
      before_(mesh.flat.T.size())
{
    std::map<int, int> last; // the last vertex in each place
    for (int v = 0; v < int(spots_.size()); ++v) {
        copy_.push_back(v);
        if (spots_[v].place == NONE || spots_[v].isPole) continue;
        const auto found = last.emplace(spots_[v].place, v).first;
        std::swap(copy_[v], copy_[found->second]);
        found->second = v;
    }
    flipAll(false);
    if (std::all_of(mesh.isAtPole.begin(), mesh.isAtPole.end(), [](bool is) { return is; })) seed();
    state_.resize(mesh_.T.size());
    radius_.resize(mesh_.T.size());
    for (int t = 0; t < int(mesh_.T.size()); ++t) classify(t);
    for (int t = 0; t < int(mesh_.T.size()); ++t) enqueueIfFront(t);
}

std::array<Vec2, 3> Sheet::cornersOf(int t) const
{
    const auto& [a, b, c] = mesh_.T[t].v;
    return {mesh_.P[a], mesh_.P[b], mesh_.P[c]};
}

// ---- Triangles ----

/// 1 / quality of the triangle between three vertices. The lengths are those in the plane that
/// touches the surface there, about.
double Sheet::badness(int a, int b, int c) const
{
    // Rounding errors can bend a line at a pole a little, so that a triangle fits in there.
    if (isSamePlace(spots_[a], spots_[b]) && isSamePlace(spots_[b], spots_[c]))
        return std::numeric_limits<double>::infinity();
    constexpr double SQRT48 = 6.92820323027550917411;
    const Metric m = 1.0 / 3 * (spots_[a].metric + spots_[b].metric + spots_[c].metric);
    const Vec2 ab = mesh_.P[b] - mesh_.P[a], bc = mesh_.P[c] - mesh_.P[b],
               ca = mesh_.P[a] - mesh_.P[c];
    const double sum = m.of(ab) + m.of(bc) + m.of(ca);
    const double area = 0.5 * cross(ab, bc) * std::sqrt(std::max(m.E * m.G - m.F * m.F, 0.0));
    return sum / (SQRT48 * std::max(area, 1e-12 * sum));
}

/// Whether the quadrilateral a, b, d, c is better divided from a to d than from b to c. In the
/// plane that is so if the triangles are not Delaunay. Each flip lowers the sum over all triangles,
/// so there is an end to it.
bool Sheet::isBetterDiagonal(int a, int b, int c, int d) const
{
    return badness(a, b, d) + badness(a, d, c) < (1 - 1e-9) * (badness(a, b, c) + badness(d, c, b));
}

/// The same for the worse one of the two triangles, which are looked at as they are in space.
/// isAtPole tells which sides are at a pole: a-b, b-d, d-c and c-a.
bool Sheet::isWorstBetterDiagonal(int a, int b, int c, int d, std::array<bool, 4> isAtPole) const
{
    const Spot &p = spots_[a], &q = spots_[b], &r = spots_[c], &s = spots_[d];
    if (isSamePlace(p, s)) return false;
    // A triangle with a side at a pole is as good as any other.
    const auto [atPQ, atQS, atSR, atRP] = isAtPole;
    const auto worse = [](double x, double y) { return std::min(x, y); };
    return worse(atPQ || atQS ? 1 : quality(p, q, s), atSR || atRP ? 1 : quality(p, s, r)) >
           worse(atPQ || atRP ? 1 : quality(p, q, r), atQS || atSR ? 1 : quality(s, r, q)) + 1e-9;
}

/// Whether other vertices in the places of a and b have an edge, on the other side of a seam. In
/// space, one from a to b would be the same. In the flat mesh one that goes around may be needed
/// for some time, even if it has a segment for a twin.
bool Sheet::haveTwin(int a, int b, bool inSpace) const
{
    const auto next = [this](int v) { return v < int(copy_.size()) ? copy_[v] : v; };
    int v = a, w = b;
    do {
        do {
            if (v != a || w != b)
                if (const Side e = mesh_.findEdge(v, w);
                    e.t != NONE && (inSpace || mesh_.T[e.t].s[e.i] == NONE))
                    return true;
            w = next(w);
        } while (w != b);
        v = next(v);
    } while (v != a);
    return false;
}

/// Whether the two triangles at edge i of t become better if the other diagonal divides them.
bool Sheet::isBetterFlipped(int t, int i, bool inSpace) const
{
    const Side other = mesh_.across({t, i});
    const Triangle &tri = mesh_.T[t], &tri2 = mesh_.T[other.t];
    const int a = tri.v[i], b = tri.v[next(i)], c = tri.v[prev(i)], d = tri2.v[other.i];
    const std::vector<Vec2>& P = mesh_.P;
    if (orient(P[a], P[b], P[d]) <= 0 || orient(P[a], P[d], P[c]) <= 0) return false;
    const bool isBetter =
        inSpace ? isWorstBetterDiagonal(
                      a, b, c, d,
                      {all_.isPoleAt(t, prev(i)), all_.isPoleAt(other.t, next(other.i)),
                       all_.isPoleAt(other.t, prev(other.i)), all_.isPoleAt(t, next(i))})
                : isBetterDiagonal(a, b, c, d);
    return isBetter && !haveTwin(a, d, inSpace);
}

/// Flips edges as long as triangles become better.
void Sheet::flipAll(bool inSpace)
{
    const auto isBetter = [=](int t, int i) { return isBetterFlipped(t, i, inSpace); };
    for (int round = 0; round < 10; ++round) {
        checkStop();
        mesh_.flipAll(isBetter);
        bool isDone = true;
        for (int t = 0; t < int(mesh_.T.size()); ++t)
            if (const int side = all_.poleSideOf(t); side != NONE && flipFan(t, side, inSpace))
                isDone = false;
        if (isDone) return;
    }
}

/// In space, a fan of triangles with sides at a pole is one edge from their apex to the pole. This
/// flips it if that makes the two triangles beside it better: a single flip in the flat mesh would
/// not change anything there. t must be the first triangle of the fan, and its side is at the pole.
bool Sheet::flipFan(int t, int side, bool inSpace)
{
    const std::vector<Triangle>& T = mesh_.T;
    const std::vector<Vec2>& P = mesh_.P;
    // The vertices around the apex: one before the fan, those at the pole, and one after it.
    const int apex = T[t].v[side];
    Side before{t, prev(side)};
    if (T[t].s[before.i] != NONE || T[t].n[before.i] == NONE) return false;
    before = mesh_.across(before);
    if (all_.poleSideOf(before.t) != NONE) return false; // t is not the first one
    const int first = T[before.t].v[before.i];
    std::vector<int> fan{T[t].v[next(side)]};
    while (all_.isPoleAt(t, side)) {
        fan.push_back(T[t].v[prev(side)]);
        if (T[t].s[next(side)] != NONE || T[t].n[next(side)] == NONE) return false;
        t = T[t].n[next(side)];
        side = T[t].indexOf(apex);
    }
    const int last = T[t].v[prev(side)];
    if (all_.poleSideOf(t) != NONE || !(orient(P[apex], P[first], P[last]) > 0)) return false;

    // One of those at the pole becomes the end of the edges from both sides.
    int middle = NONE;
    double least = std::numeric_limits<double>::infinity();
    for (int k = 0; k < int(fan.size()); ++k) {
        bool isValid = orient(P[first], P[fan[k]], P[last]) > 0;
        for (int i = 0; i + 1 < int(fan.size()) && isValid; ++i)
            isValid = orient(P[i < k ? first : last], P[fan[i]], P[fan[i + 1]]) > 0;
        if (const double bad = badness(first, fan[k], last); isValid && bad < least) {
            middle = k;
            least = bad;
        }
    }
    if (middle == NONE) return false;
    if (inSpace ? !isWorstBetterDiagonal(last, apex, fan[middle], first, {})
                : !isBetterDiagonal(last, apex, fan[middle], first))
        return false;
    if (haveTwin(first, last, inSpace)) return false;
    for (int k = 0; k < middle; ++k) mesh_.flip(mesh_.findEdge(apex, fan[k]));
    for (int k = int(fan.size()) - 1; k >= middle; --k) mesh_.flip(mesh_.findEdge(apex, fan[k]));
    return true;
}

/// The circumradius of triangle t. The one in space is too small if the triangle is large compared
/// to the bends of the surface, or if two of its corners are in one place.
double Sheet::radiusOf(int t) const
{
    const auto& [a, b, c] = mesh_.T[t].v;
    const Spot &p = spots_[a], &q = spots_[b], &r = spots_[c];
    if (isSamePlace(p, q) && isSamePlace(q, r)) return std::numeric_limits<double>::infinity();
    if (all_.poleSideOf(t) != NONE) return 0;
    const Flattening flat(1.0 / 3 * (p.metric + q.metric + r.metric));
    const Vec2 x = mesh_.P[a], y = mesh_.P[b], z = mesh_.P[c];
    const double flattened = circumradius(flat(y - x), flat(z - y), flat(x - z));
    if (isSamePlace(p, q) || isSamePlace(q, r) || isSamePlace(r, p)) return flattened;
    return std::max(flattened, circumradius(q.p - p.p, r.p - q.p, p.p - r.p));
}

// ---- The front ----

void Sheet::classify(int t)
{
    const auto& [a, b, c] = mesh_.T[t].v;
    radius_[t] = radiusOf(t) / ((spots_[a].h + spots_[b].h + spots_[c].h) / 3);
    state_[t] = radius_[t] <= R_LIM * (1 + 1e-9) ? State::Done : State::Open;
}

bool Sheet::isFront(int t, int i) const
{
    const Triangle& tri = mesh_.T[t];
    if (state_[t] != State::Open) return false;
    if (tri.s[i] == NONE) return tri.n[i] == NONE || state_[tri.n[i]] != State::Open;
    return !all_.isPoleAt(t, i); // there it is only a point
}

void Sheet::enqueueIfFront(int t)
{
    if (isFront(t, 0) || isFront(t, 1) || isFront(t, 2)) queue_.emplace(radius_[t], t);
}

/// Triangle t is finished, so the front has reached its neighbours.
void Sheet::wake(int t)
{
    for (int i = 0; i < 3; ++i) {
        const int u = mesh_.T[t].n[i];
        if (mesh_.T[t].s[i] == NONE && u != NONE && state_[u] == State::Open)
            queue_.emplace(radius_[u], u);
    }
}

/// The triangle that x is in. NONE if a segment is between x and the middle of edge i of t, or if
/// x is not on the same side of that edge as t.
int Sheet::find(int t, int i, Vec2 x) const
{
    const std::vector<Vec2>& P = mesh_.P;
    Vec2 middle;
    for (;;) {
        const Triangle& tri = mesh_.T[t];
        const Vec2 a = P[tri.v[next(i)]], b = P[tri.v[prev(i)]];
        middle = 0.5 * (a + b);
        if (orient(a, b, x) > 0) break;
        // Triangles at a pole have no area in space. So those behind the edge do not count.
        if (tri.s[i] != NONE || tri.n[i] == NONE) return NONE;
        const Side other = mesh_.across({t, i});
        const int pole = all_.poleSideOf(other.t);
        if (pole == NONE || pole == other.i) return NONE;
        t = other.t;
        i = 3 - pole - other.i;
    }
    for (;;) {
        const Triangle& tri = mesh_.T[t];
        i = orient(middle, x, P[tri.v[i]]) > 0 ? next(i) : prev(i); // the way out
        if (orient(P[tri.v[next(i)]], P[tri.v[prev(i)]], x) > 0) return t;
        if (tri.s[i] != NONE) return NONE;
        const Side other = mesh_.across({t, i});
        t = other.t;
        i = other.i;
        ++steps_;
    }
}

/// Finds a place for the apex of a good triangle on edge i of t, but not farther away than the
/// circumcentre. There is none if a segment hides it, or if the vertex of t is already the natural
/// apex.
std::optional<Sheet::Candidate> Sheet::idealPoint(int t, int i) const
{
    const Triangle& tri = mesh_.T[t];
    const int start = tri.v[next(i)], end = tri.v[prev(i)];
    const Spot &a = spots_[start], &b = spots_[end];
    const Vec2 pa = mesh_.P[start], pb = mesh_.P[end], po = mesh_.P[tri.v[i]];
    const Point3 side = b.p - a.p;
    Candidate c;
    if (isSamePlace(a, b)) { // The edge leaves a place and comes back to it, so it has to go.
        c.x = 0.5 * (pa + pb) + 0.01 * (po - 0.5 * (pa + pb));
        c.t = t;
        c.spot = look(shape_, c.x, cornersOf(t));
        c.spot.h = h_(c.spot.p);
        return c;
    }

    // What the surface is like at the edge, and the way from there to the middle of the side. A
    // pole tells nothing about the surface.
    Vec2 from = 0.5 * (pa + pb);
    Point3 du = 0.5 * (a.du + b.du), dv = 0.5 * (a.dv + b.dv), normal = a.normal + b.normal, way;
    Metric metric = 0.5 * (a.metric + b.metric);
    if (a.isPole && b.isPole) {
        const Spot m = look(shape_, from, cornersOf(t));
        du = m.du, dv = m.dv, normal = m.normal, metric = m.metric;
        way = 0.5 * (a.p + b.p) - m.p;
    } else if (a.isPole || b.isPole) {
        const Spot& other = a.isPole ? b : a;
        from = a.isPole ? pb : pa;
        du = other.du, dv = other.dv, normal = other.normal;
        way = (a.isPole ? -0.5 : 0.5) * side;
    }

    const Flattening flat(metric);
    const Vec2 ab = flat(pb - pa), oa = flat(pa - po), ob = flat(pb - po);
    double q = 0.5 * norm(ab) * dot(oa, ob) / cross(oa, ob); // from the middle to the circumcentre
    // The surface can be stretched quite differently beyond the edge. In space the triangle looks
    // too small if it is large compared to the bends.
    const Point3 toA = a.p - spots_[tri.v[i]].p, toB = b.p - spots_[tri.v[i]].p;
    if (const double area2 = norm(cross(toA, toB)); area2 > 0)
        q = std::max(q, 0.5 * norm(side) * dot(toA, toB) / area2);
    if (!(q > 0)) return {};
    const double l2 = length2(side);
    const auto height = [&](double h) { // of a triangle on this edge whose other sides are h long
        return std::min(std::sqrt(std::max(h * h - l2 / 4, h * h / 2)), q);
    };
    // The h of those sides is the mean of that on the edge and that at the apex, which is not
    // known until it is placed. One guess is enough.
    const double onEdge = 0.5 * (a.h + b.h);
    const Point3 up = cross(normal, side);
    const Vec2 step = stepAlong(du, dv, way + height(onEdge) / norm(up) * up);
    if (!isFinite(step)) return {};

    const auto isAhead = [&](const Spot& s) { // and not behind the edge or on the back of a sheet
        const Point3 ahead = s.p - 0.5 * (a.p + b.p);
        return dot(ahead, up) > 0.5 * norm(ahead) * norm(up) && dot(s.normal, normal) > 0;
    };

    // That is only exact near the edge. The step is too long if the surface is stretched more over
    // there. If it cannot be improved, it has to do.
    std::optional<Candidate> guess;
    for (double part = 1; part > 0.1; part *= 0.5) {
        c.x = from + part * step;
        c.t = find(t, i, c.x);
        if (c.t == NONE) continue;
        c.spot = look(shape_, c.x, cornersOf(c.t));
        c.spot.h = h_(c.spot.p);
        if (part == 1) guess = c;
        const double h = 0.5 * (onEdge + c.spot.h), high = height(h);
        if (correct(c, a.p, b.p, std::sqrt(high * high + l2 / 4), h, t, i) && isAhead(c.spot)) {
            c.spot.h = h_(c.spot.p);
            return c;
        }
    }
    return guess;
}

/// Moves the candidate until its distance to a and to b has this length. That is Newton's method:
/// one step takes one more look at the surface. The candidate is for edge i of t.
bool Sheet::correct(Candidate& c, Point3 a, Point3 b, double length, double h, int t, int i) const
{
    for (int k = 0;; ++k) {
        const Point3 da = c.spot.p - a, db = c.spot.p - b;
        const Vec2 error{length2(da) - length * length, length2(db) - length * length};
        if (std::max(std::abs(error.x), std::abs(error.y)) <= 2e-3 * h * h) return true;
        if (k == 6) return false;
        const Vec2 rowA{2 * dot(da, c.spot.du), 2 * dot(da, c.spot.dv)},
            rowB{2 * dot(db, c.spot.du), 2 * dot(db, c.spot.dv)};
        Vec2 step = 1 / cross(rowA, rowB) *
                    Vec2{error.y * rowA.y - error.x * rowB.y, error.x * rowB.x - error.y * rowA.x};
        const double size = std::sqrt(c.spot.metric.of(step));
        if (!isFinite(step) || !std::isfinite(size)) return false;
        if (size > 0.4 * h) step = 0.4 * h / size * step;
        c.x = c.x + step;
        c.t = find(t, i, c.x);
        if (c.t == NONE) return false;
        c.spot = look(shape_, c.x, cornersOf(c.t));
    }
}

/// Adds a point. Returns NONE if there is no room for it.
int Sheet::insert(const Candidate& c)
{
    if (norm(c.spot.normal) == 0) return NONE;
    for (const Tip& tip : tips_)
        if (tip.around(c.spot.p) < RING * c.spot.h) return NONE;
    // For what is in its way, the lengths at the new point are the right ones.
    const Flattening flat(c.spot.metric);
    const auto seen = [&](int v) { return flat(mesh_.P[v] - c.x); };
    const auto isInTheWay = [&](int u) {
        const auto& v = mesh_.T[u].v;
        return incircle(seen(v[0]), seen(v[1]), seen(v[2]), {0, 0}) > 0;
    };
    const double h = c.spot.h;
    const auto isTooClose = [&](int v, int w, int s) {
        return norm(spots_[v].p - c.spot.p) < SPACING * h ||
               (s != NONE && !all_.isAtPole[s] &&
                distance(c.spot.p, spots_[v].p, spots_[w].p) < MARGIN * h);
    };
    const int v = mesh_.insert(c.x, c.t, isInTheWay, isTooClose);
    if (v == NONE) return NONE;
    spots_.push_back(c.spot);
    mesh_.flipCreated([this](int u, int k) { return isBetterFlipped(u, k, false); });
    return v;
}

/// Gives the front something to start from if the whole boundary is at poles: a point far from
/// them, and if each triangle around it has a side at a pole, one beside it.
void Sheet::seed()
{
    const auto candidateAt = [&](int t, Vec2 x) {
        Candidate c{x, t, look(shape_, x, cornersOf(t))};
        c.spot.h = h_(c.spot.p);
        return c;
    };
    std::map<int, Point3> poles;
    for (const Spot& s : spots_)
        if (s.isPole) poles[s.place] = s.p;
    std::optional<Candidate> best;
    double farthest = 0;
    for (int t = 0; t < int(mesh_.T.size()); ++t) {
        const auto [a, b, c] = cornersOf(t);
        for (const auto& [u, v] :
             {std::pair{0.33, 0.33}, {0.49, 0.49}, {0.49, 0.02}, {0.02, 0.49}}) {
            const Candidate middle = candidateAt(t, a + u * (b - a) + v * (c - a));
            double distance = std::numeric_limits<double>::infinity();
            for (const auto& pole : poles)
                distance = std::min(distance, norm(middle.spot.p - pole.second));
            if (distance > farthest) {
                farthest = distance;
                best = middle;
            }
        }
    }
    const int v = best ? insert(*best) : NONE;
    if (v == NONE) return;

    double longest = 0;
    int t = mesh_.v2t[v];
    do {
        if (all_.poleSideOf(t) == NONE) return;
        const int i = mesh_.T[t].indexOf(v);
        const std::array<Vec2, 3> corners = cornersOf(t);
        const Vec2 way = 0.5 * (corners[next(i)] + corners[prev(i)]) - corners[i];
        const double length = std::sqrt(spots_[v].metric.of(way));
        if (length > longest) {
            longest = length;
            best = candidateAt(t, corners[i] + std::min(spots_[v].h / length, 0.5) * way);
        }
        t = mesh_.T[t].n[next(i)];
    } while (t != mesh_.v2t[v]);
    insert(*best);
}

/// Adds a point in front of edge i of t. Returns NONE if there is no room for it.
int Sheet::insertAt(int t, int i)
{
    const std::optional<Candidate> c = idealPoint(t, i);
    return c ? insert(*c) : NONE;
}

/// Adds a point in front of an edge of t: the shortest front edge that allows it.
int Sheet::advance(int t)
{
    constexpr double SKIP = std::numeric_limits<double>::infinity();
    const Triangle tri = mesh_.T[t];
    std::array<double, 3> lengths;
    for (int i = 0; i < 3; ++i)
        lengths[i] =
            isFront(t, i) ? length2(spots_[tri.v[prev(i)]].p - spots_[tri.v[next(i)]].p) : SKIP;
    for (;;) {
        const int i = int(std::min_element(lengths.begin(), lengths.end()) - lengths.begin());
        if (lengths[i] == SKIP) return NONE;
        lengths[i] = SKIP;
        if (const int v = insertAt(t, i); v != NONE) return v;
    }
}

bool Sheet::step()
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

    if (advance(t) == NONE) {
        state_[t] = State::Frozen;
        wake(t);
        return true;
    }
    state_.resize(mesh_.T.size());
    radius_.resize(mesh_.T.size());
    const std::vector<int>& created = mesh_.created();
    for (const int u : created) classify(u);
    for (const int u : created) {
        enqueueIfFront(u);
        if (state_[u] == State::Done) wake(u);
    }
    // The point may be so far away that t is still there.
    if (!std::binary_search(created.begin(), created.end(), t)) enqueueIfFront(t);
    return true;
}

bool Sheet::run(double most)
{
    while (step())
        if (double(mesh_.T.size()) > most || isLost()) return false;
    return true;
}

bool Sheet::isLost() const { return steps_ > 1e7 + 1000 * double(mesh_.T.size() - before_); }

// ---- Smoothing ----

void Sheet::smooth(int first, int sweeps)
{
    // The neighbours of a vertex, counter-clockwise, and whether the way from the one before is at
    // a pole.
    std::vector<int> ring;
    std::vector<bool> atPole;
    const auto worst = [&](const Spot& s) {
        double q = 1;
        for (std::size_t k = 0; k < ring.size(); ++k)
            if (!atPole[k])
                q = std::min(
                    q, quality(s, spots_[ring[k > 0 ? k - 1 : ring.size() - 1]], spots_[ring[k]]));
        return q;
    };
    // The surface at x, or nothing if some edge of the ring cannot be seen from there.
    const auto lookAt = [&](Vec2 x) -> std::optional<Spot> {
        Room room;
        for (std::size_t k = 0; k < ring.size(); ++k) {
            const Vec2 a = mesh_.P[ring[k]], b = mesh_.P[ring[(k + 1) % ring.size()]];
            const double area2 = orient(a, b, x);
            if (!(area2 > 0)) return {};
            room.stopAt(b - a, area2);
        }
        return Spot(shape_(x, 0.5 * room.alongX(), 0.5 * room.alongY()));
    };

    // The front is done, so nothing refers to the old numbers any more.
    std::vector<Spot> sorted;
    sorted.reserve(spots_.size());
    for (const int v : mesh_.sort(first)) sorted.push_back(spots_[v]);
    spots_ = std::move(sorted);

    flipAll(true);
    bool isDone = false;
    for (int sweep = 0; sweep < std::min(sweeps, 100) && !isDone; ++sweep) {
        isDone = true;
        for (int v = first; v < int(mesh_.P.size()); ++v) {
            ring.clear();
            atPole.clear();
            Point3 sum;
            int count = 0; // of the places in it: a pole can have several vertices there
            int t = mesh_.v2t[v];
            do {
                const Triangle& tri = mesh_.T[t];
                const int k = tri.indexOf(v);
                ring.push_back(tri.v[prev(k)]);
                atPole.push_back(all_.isPoleAt(t, k));
                if (!atPole.back()) {
                    sum = sum + spots_[ring.back()].p;
                    ++count;
                }
                t = tri.n[next(k)];
            } while (t != mesh_.v2t[v]);

            const Spot old = spots_[v];
            const Vec2 place = mesh_.P[v];
            const Point3 d = 1.0 / count * sum - old.p;
            const Vec2 step = stepAlong(old.du, old.dv, d);
            if (!isFinite(step)) continue;
            // Not just 0: the quality is rounded, and a triangle must never turn over.
            const double before = std::max(worst(old), 1e-10);
            for (const double fraction : {1.0, 0.5, 0.25}) {
                const Vec2 x = place + fraction * step;
                std::optional<Spot> spot = lookAt(x);
                if (spot && worst(*spot) > before) {
                    spot->h = h_(spot->p);
                    mesh_.P[v] = x;
                    spots_[v] = *spot;
                    if (fraction * fraction * length2(d) >
                        1e-4 * length2(spots_[ring[0]].p - spot->p))
                        isDone = false; // more than a hundredth of the way to a neighbour
                    break;
                }
            }
        }
        flipAll(true);
    }
}

} // namespace adelaide::detail
