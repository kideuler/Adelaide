#include "patchwork.hpp"
#include "stop.hpp"
#include "triangulate.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <optional>
#include <random>
#include <set>

namespace adelaide::detail {
namespace {

/// The number of segments along a line of the flat mesh that is at a pole. They give the triangles
/// there different directions.
constexpr int AT_POLE = 16;

/// The power of two that is closest to x. Nothing is rounded if a number is multiplied by it.
double powerOf2(double x)
{
    return x > 0 && std::isfinite(x) ? std::exp2(std::round(std::log2(x))) : 1;
}

bool isFinite(Point3 p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }

/// A surface above a flat mesh, which is the (u, v) plane multiplied by `scale`. The domain has
/// this size there. If the derivatives are not known, they follow from two more places near by.
/// These are at most a millionth of the size of the domain away, but farther if the noise would be
/// too large for that: in a very narrow domain this can be all of its width.
Shape flatten(const UvSurface& surface, Vec2 scale, Vec2 size, double noise)
{
    const Vec2 back{1 / scale.x, 1 / scale.y};
    constexpr double LEAST = 1e-6, MOST = 1e-2;
    const double needed = std::min(std::sqrt(noise / norm(size)), MOST),
                 farthest = std::max(needed, LEAST), shortest = needed * norm(size);
    const auto at = [surface, back](Vec2 x) { return surface({back.x * x.x, back.y * x.y}); };
    return [at, back, size, farthest, shortest](Vec2 x, Vec2 b, Vec2 c) {
        checkStop();
        SurfacePoint s = at(x);
        if (isFinite(s.du) && isFinite(s.dv)) {
            s.du = back.x * s.du;
            s.dv = back.y * s.dv;
            return s;
        }
        // If the two ways are at an obtuse angle, take one between them that is at right angles to
        // b. If the angle is very small, they have to be equally long: then the bend of the surface
        // changes both differences in the same way.
        s.du = s.dv = {};
        if (const double k = -dot(b, c) / dot(b, b); k > 0) c = 1 / (1 + k) * (c + k * b);
        const auto lengthFor = [&](Vec2 d) {
            return std::min(norm(d), std::max(farthest / shareOf(d, size) * norm(d), shortest));
        };
        const double longestB = norm(b), longestC = norm(c);
        double lengthB = lengthFor(b), lengthC = lengthFor(c);
        if (dot(b, c) > 1e-6 * norm(b) * norm(c)) lengthB = lengthC = std::min(lengthB, lengthC);
        b = lengthB / norm(b) * b;
        c = lengthC / norm(c) * c;
        if (cross(b, c) == 0 || !std::isfinite(cross(b, c))) return s;
        Point3 toB = at(x + b).p - s.p, toC = at(x + c).p - s.p;
        // Near a pole the same step is shorter in space, so there is more noise in it.
        const auto lengthen = [&](Vec2& step, double longest, Point3& way) {
            const double more =
                std::min({longest / norm(step), farthest * norm(size) / norm(way), 10.0});
            if (!(farthest > LEAST && more > 2)) return;
            step = more * step;
            way = at(x + step).p - s.p;
        };
        lengthen(b, longestB, toB);
        lengthen(c, longestC, toC);
        const double area2 = cross(b, c);
        s.du = 1 / area2 * (c.y * toB - b.y * toC);
        s.dv = 1 / area2 * (b.x * toC - c.x * toB);
        return s;
    };
}

/// Divides the lines at poles into several segments.
void divideAtPoles(Part& part)
{
    const auto lengthOf = [&](const Segment& s) {
        return norm(part.points[s.b] - part.points[s.a]);
    };
    std::map<int, double> around; // the length of all lines at each pole
    for (std::size_t k = 0; k < part.segments.size(); ++k)
        if (part.isAtPole[k]) around[part.places[part.segments[k].a]] += lengthOf(part.segments[k]);
    for (std::size_t k = 0, all = part.segments.size(); k < all; ++k) {
        if (!part.isAtPole[k]) continue;
        const Segment s = part.segments[k];
        const int place = part.places[s.a];
        const Vec2 a = part.points[s.a], b = part.points[s.b];
        const int n = std::max(1, int(std::ceil(AT_POLE * lengthOf(s) / around[place] - 1e-6)));
        for (int i = 1; i < n; ++i) {
            const int point = int(part.points.size());
            part.points.push_back(a + double(i) / n * (b - a));
            part.places.push_back(place);
            Segment& last = i == 1 ? part.segments[k] : part.segments.back();
            Segment piece = last;
            last.b = piece.a = point;
            part.segments.push_back(piece);
            part.isAtPole.push_back(true);
        }
    }
}

/// What a triangle shows of the surface around one place. It looks from there along two ways that
/// lead to the opposite side, or from both ends of a side at a pole to the opposite corner.
struct Look {
    int place;
    std::array<Point3, 2> directions, normals; ///< on the two ways right beside the place
    std::vector<Tip::Ring> rings;              ///< the part of each ring that is between them
};

/// Looks from corner i of a triangle, or from its side i if that is at a pole.
Look lookFrom(const Region& region, int t, int i)
{
    const Cdt& flat = region.mesh.flat;
    const auto& v = flat.T[t].v;
    const Vec2 a = flat.P[v[next(i)]], b = flat.P[v[prev(i)]], c = flat.P[v[i]];
    const bool isPole = region.mesh.isPoleAt(t, i);
    const Spot& start = region.mesh.spots[isPole ? v[next(i)] : v[i]];
    Look result{start.place, {}, {}, {}};
    for (double part = 1.0 / (1 << 20); part < 1; part *= 2) {
        std::array<Point3, 2> ways;
        for (const int k : {0, 1}) {
            const Vec2 end = k == 0 ? a : b,
                       x = isPole ? end + part * (c - end) : c + part * (end - c);
            const Spot s = look(region.shape, x, {a, b, c});
            ways[k] = s.p - start.p;
            if (part > 1e-3) continue;
            result.normals[k] = s.normal;
            if (norm(ways[k]) > 0) result.directions[k] = 1 / norm(ways[k]) * ways[k];
        }
        // From a pole the two ways meet in c. The rings do not get shorter because of that.
        const Tip::Ring ring{0.5 * (norm(ways[0]) + norm(ways[1])),
                             norm(ways[1] - ways[0]) / (isPole ? 1 - part : 1)};
        if (ring.distance > (result.rings.empty() ? 0 : result.rings.back().distance))
            result.rings.push_back(ring);
    }
    return result;
}

std::vector<Look> looksFromPoles(const Region& region)
{
    std::vector<Look> looks;
    for (int t = 0; t < int(region.mesh.flat.T.size()); ++t)
        for (int i = 0; i < 3; ++i)
            if (region.mesh.isPoleAt(t, i)) looks.push_back(lookFrom(region, t, i));
    return looks;
}

/// Looks for tips. Around a smooth pole there is always space enough. The segments of the surface
/// should be long, so that one can see far from the poles.
std::vector<Tip> findTips(const Patchwork& surface)
{
    std::map<int, std::vector<Look>> poles;
    for (const Region& region : surface.regions)
        for (Look& look : looksFromPoles(region)) poles[look.place].push_back(std::move(look));
    if (poles.empty()) return {};
    // For others that end there it is only a corner.
    for (const Region& region : surface.regions)
        for (int t = 0; t < int(region.mesh.flat.T.size()); ++t)
            for (int i = 0; i < 3; ++i) {
                const Spot& s = region.mesh.spots[region.mesh.flat.T[t].v[i]];
                if (s.place == NONE || s.isPole) continue;
                if (const auto pole = poles.find(s.place); pole != poles.end())
                    pole->second.push_back(lookFrom(region, t, i));
            }

    std::vector<Tip> tips;
    for (const auto& [place, looks] : poles) {
        double angle = 0; // all around the pole, measured on the surface
        for (const Look& look : looks) {
            const auto& [a, b] = look.directions;
            angle += std::atan2(norm(cross(a, b)), dot(a, b));
        }
        if (angle > 5) continue;
        // There can be thousands of triangles. Some of them tell at which distances to have a ring.
        Tip tip{place, surface.places[place].p, {}};
        for (std::size_t k = 0; k < looks.size(); k += 1 + (looks.size() - 1) / 16)
            for (const Tip::Ring& ring : looks[k].rings) tip.rings.push_back({ring.distance, 0});
        std::sort(tip.rings.begin(), tip.rings.end(),
                  [](const Tip::Ring& a, const Tip::Ring& b) { return a.distance < b.distance; });
        for (Tip::Ring& ring : tip.rings) {
            checkStop();
            for (const Look& look : looks) ring.length += Tip::lengthOf(look.rings, ring.distance);
        }
        tips.push_back(std::move(tip));
    }
    return tips;
}

/// Leaves out the tips with an end of the surface beside them: no ring has to fit around those. The
/// segments must be so short that different ones do not join the same places.
std::vector<Tip> withoutThoseAtAnEnd(std::vector<Tip> tips, const Patchwork& surface)
{
    std::map<std::pair<int, int>, int> uses; // how many triangles have a segment between two places
    for (const Region& region : surface.regions)
        for (const Triangle& t : region.mesh.flat.T)
            for (int i = 0; i < 3; ++i)
                if (t.s[i] != NONE)
                    ++uses[std::minmax(region.mesh.spots[t.v[next(i)]].place,
                                       region.mesh.spots[t.v[prev(i)]].place)];
    std::set<int> ends;
    for (const auto& [places, count] : uses)
        if (places.first != places.second && count == 1) ends.insert({places.first, places.second});
    tips.erase(std::remove_if(tips.begin(), tips.end(),
                              [&](const Tip& tip) { return ends.count(tip.place) > 0; }),
               tips.end());
    return tips;
}

/// The segment on edge i of triangle t. There can be collapsed triangles beyond that edge. Two
/// edges of each are in the same place in space, and the segment can be on the last one.
int segmentOn(const SurfaceMesh& mesh, int t, int i)
{
    const std::vector<Triangle>& T = mesh.flat.T;
    while (T[t].s[i] == NONE && T[t].n[i] != NONE) {
        const Side other = mesh.flat.across({t, i});
        const int pole = mesh.poleSideOf(other.t);
        if (pole == NONE) return NONE;
        t = other.t;
        i = 3 - pole - other.i;
    }
    return T[t].s[i];
}

/// A triangle that is turned over, or is in the way of another one, because it is too large for the
/// bends of the surface there.
struct Flaw {
    int region, t;
    /// Its corners. If only one of its edges is in the way, two of them are the same.
    std::array<Point3, 3> where;
    std::array<Vec2, 3> flat; ///< the corners in the flat mesh
};

/// Looks for triangles that are wrong in space.
std::vector<Flaw> findFlaws(const std::vector<SurfaceMesh>& meshes)
{
    std::vector<Flaw> flaws;
    const auto add = [&](int k, int t, int side = NONE) {
        const Cdt& flat = meshes[k].flat;
        const auto& v = flat.T[t].v;
        std::array<Point3, 3> where = meshes[k].cornersOf(t);
        if (side != NONE) where[side] = where[next(side)];
        flaws.push_back({k, t, where, {flat.P[v[0]], flat.P[v[1]], flat.P[v[2]]}});
    };
    // Edges in the direction in which a triangle uses them, and triangles. Only those that touch
    // the boundary can have twins.
    struct Use {
        std::array<int, 3> points; // For an edge the last one is NONE.
        int mesh, t, side;         // The last one is NONE for a triangle.
        bool isSegment;
        bool operator<(const Use& other) const { return points < other.points; }
    };
    std::vector<Use> uses;
    int before = 0; // the vertices of the meshes before this one
    for (int k = 0; k < int(meshes.size()); ++k) {
        const std::vector<Triangle>& T = meshes[k].flat.T;
        std::vector<bool> isUsed(meshes[k].spots.size(), false);
        for (int t = 0; t < int(T.size()); ++t) {
            checkStop(t);
            if (meshes[k].poleSideOf(t) != NONE) continue;
            for (const int v : T[t].v) isUsed[v] = true;
            const auto spot = [&](int i) -> const Spot& { return meshes[k].spots[T[t].v[i]]; };
            if (quality(spot(0), spot(1), spot(2)) < -1e-6) add(k, t);
            // A place on the boundary has the same number wherever it is used. The others get
            // numbers that are less than NONE.
            std::array<int, 3> points;
            for (int i = 0; i < 3; ++i)
                points[i] = spot(i).place != NONE ? spot(i).place : NONE - 1 - before - T[t].v[i];
            if (std::max({points[0], points[1], points[2]}) < NONE) continue;
            for (int i = 0; i < 3; ++i)
                if (const int a = points[next(i)], b = points[prev(i)]; std::max(a, b) > NONE)
                    uses.push_back({{a, b, NONE}, k, t, i, segmentOn(meshes[k], t, i) != NONE});
            std::sort(points.begin(), points.end());
            uses.push_back({points, k, t, NONE, false});
        }
        for (std::size_t v = 0; v < isUsed.size(); ++v)
            if (!isUsed[v] && meshes[k].spots[v].place == NONE && meshes[k].flat.v2t[v] != NONE)
                add(k, meshes[k].flat.v2t[v]);
        before += int(meshes[k].spots.size());
    }
    // Two triangles may only use an edge in the same direction if it is on the boundary for both:
    // there a surface with one side can touch itself.
    std::sort(uses.begin(), uses.end());
    for (std::size_t k = 0, end = 0; k < uses.size(); k = end) {
        bool areSegments = true;
        for (end = k; end < uses.size() && uses[end].points == uses[k].points; ++end)
            areSegments = areSegments && uses[end].isSegment;
        if (end - k > 1 && !areSegments)
            for (std::size_t j = k; j < end; ++j) add(uses[j].mesh, uses[j].t, uses[j].side);
    }
    return flaws;
}

/// Looks near a triangle for a place where the surface has no normal, and where the normals beside
/// it point to opposite sides. There it is folded, or pinched like an umbrella.
std::optional<Point3> pinchNear(const SurfaceMesh& mesh, const Shape& shape, int start)
{
    const Cdt& flat = mesh.flat;
    // A place in a triangle. s and t tell how far it is from the first corner to the others.
    struct View {
        int t;
        double x, y;
    };
    const auto cornersOf = [&](int t) {
        const auto& [a, b, c] = flat.T[t].v;
        return std::array<Vec2, 3>{flat.P[a], flat.P[b], flat.P[c]};
    };
    const auto placeOf = [&](const View& v) {
        const auto [a, b, c] = cornersOf(v.t);
        return a + v.x * (b - a) + v.y * (c - a);
    };
    const auto spotAt = [&](const View& v) { return look(shape, placeOf(v), cornersOf(v.t)); };
    const auto normalAt = [&](const View& v) { // its length tells how large the surface is
        const Spot s = spotAt(v);
        return cross(s.du, s.dv);
    };
    // Goes from one place straight to another, or stops where a segment is in the way.
    const auto go = [&](const View& from, Vec2 x) -> std::optional<View> {
        int t = from.t;
        for (int k = 0; k < 100; ++k) {
            const auto c = cornersOf(t);
            const double area2 = orient(c[0], c[1], c[2]);
            const std::array<double, 3> part{orient(c[1], c[2], x) / area2,
                                             orient(c[2], c[0], x) / area2,
                                             orient(c[0], c[1], x) / area2};
            const int i = int(std::min_element(part.begin(), part.end()) - part.begin());
            if (part[i] >= 0) return View{t, part[1], part[2]};
            if (flat.T[t].s[i] != NONE || flat.T[t].n[i] == NONE) return {};
            t = flat.T[t].n[i];
        }
        return {};
    };

    const auto [a, b, c] = cornersOf(start);
    const double size = std::max({norm(b - a), norm(c - b), norm(a - c)});
    double most = 0;
    for (const View& v : {View{start, 0.01, 0.01}, {start, 0.98, 0.01}, {start, 0.01, 0.98}})
        most = std::max(most, norm(normalAt(v)));
    for (View v :
         {View{start, 0.33, 0.33}, {start, 0.1, 0.1}, {start, 0.8, 0.1}, {start, 0.1, 0.8}}) {
        const Vec2 from = placeOf(v);
        Point3 n = normalAt(v);
        for (int k = 0; k < 30 && norm(n) > 1e-4 * most; ++k) { // Newton's method
            const double step = v.x + v.y < 0.9 ? 1e-3 : -1e-3;
            const Point3 along = 1 / step * (normalAt({v.t, v.x + step, v.y}) - n),
                         across = 1 / step * (normalAt({v.t, v.x, v.y + step}) - n);
            const Metric m(along, across);
            const double E = m.E * (1 + 1e-9), G = m.G * (1 + 1e-9), det = E * G - m.F * m.F,
                         x = -dot(along, n), y = -dot(across, n);
            if (!(det > 0)) break;
            const auto [p, q, r] = cornersOf(v.t);
            const Vec2 here = placeOf(v),
                       way = (G * x - m.F * y) / det * (q - p) + (E * y - m.F * x) / det * (r - p);
            std::optional<View> next;
            for (double part = 1; part > 1e-3 && !next; part *= 0.5)
                if (const Vec2 to = here + part * way; norm(to - from) <= 3 * size)
                    next = go(v, to);
            if (!next) break;
            v = *next;
            n = normalAt(v);
        }
        if (norm(n) > 1e-4 * most) continue;
        std::vector<Point3> normals;
        for (int k = 0; k < 12; ++k)
            if (const double angle = k * 0.5235987755982988;
                const auto beside =
                    go(v, placeOf(v) + 0.01 * size * Vec2{std::cos(angle), std::sin(angle)}))
                normals.push_back(spotAt(*beside).normal);
        for (const Point3 one : normals)
            for (const Point3 other : normals)
                if (dot(one, other) < -0.9) return spotAt(v).p;
    }
    return {};
}

/// A place where a surface folds back onto itself. No mesh of it is fine there, unless a triangle
/// gets around the place.
struct Fold {
    int region;
    Point3 p;
    const char* what;
};

/// The folds behind some flaws, at most one for each region.
std::vector<Fold> findFolds(const std::vector<Flaw>& flaws, const std::vector<Region>& regions,
                            const std::vector<SurfaceMesh>& meshes)
{
    std::map<int, Fold> folds;
    for (std::size_t k = 0; k < flaws.size(); k += 1 + flaws.size() / 100) {
        const int r = flaws[k].region;
        if (folds.count(r) != 0) continue;
        if (const auto pinch = pinchNear(meshes[r], regions[r].shape, flaws[k].t))
            folds[r] = {r, *pinch, "the surface is folded or pinched"};
    }
    struct View {
        Vec2 x;
        Point3 normal;
    };
    for (const Flaw& flaw : flaws) {
        if (folds.count(flaw.region) != 0) continue;
        const Region& region = regions[flaw.region];
        const auto viewAt = [&](Vec2 x) {
            return View{x, look(region.shape, x, flaw.flat).normal};
        };
        std::vector<View> views;
        for (int i = 0; i < 3; ++i)
            for (const double part : {0.98, 0.5})
                views.push_back(viewAt(part * flaw.flat[i] + (0.99 - part) * flaw.flat[next(i)] +
                                       0.01 * flaw.flat[prev(i)]));
        // The surface turns on the way between two of them. Does that take some way, or does it
        // happen at once?
        View a, b;
        double cosine = 1;
        for (const View& s : views)
            for (const View& t : views)
                if (dot(s.normal, t.normal) < cosine) {
                    cosine = dot(s.normal, t.normal);
                    a = s;
                    b = t;
                }
        while (cosine < 0 && shareOf(b.x - a.x, region.size) > 1e-4) {
            const View middle = viewAt(0.5 * (a.x + b.x));
            const double toA = dot(middle.normal, a.normal), toB = dot(middle.normal, b.normal);
            (toA < toB ? b : a) = middle;
            cosine = std::min(toA, toB);
        }
        if (cosine < -0.95)
            folds[flaw.region] = {flaw.region, look(region.shape, a.x, flaw.flat).p,
                                  "the surface folds back onto itself"};
    }
    std::vector<Fold> all;
    for (const auto& [r, fold] : folds) all.push_back(fold);
    return all;
}

std::vector<std::array<Point3, 3>> trianglesOf(const SurfaceMesh& mesh)
{
    std::vector<std::array<Point3, 3>> triangles;
    triangles.reserve(mesh.flat.T.size());
    for (int t = 0; t < int(mesh.flat.T.size()); ++t) triangles.push_back(mesh.cornersOf(t));
    return triangles;
}

double areaOf(const std::vector<std::array<Point3, 3>>& triangles)
{
    double area = 0;
    for (const auto& [a, b, c] : triangles) area += 0.5 * norm(cross(b - a, c - a));
    return area;
}

/// h as it can be used on a surface.
class SurfaceSizes {
public:
    /// The regions tell what the surface is like. `h` must outlive this.
    SurfaceSizes(const SizeField& h, std::vector<Region> regions, const Options& options);

    const Sizes& operator()() const { return sizes_; }
    double area() const { return area_; } ///< of the surface
    double expectedTriangles() const;     ///< about how many will fill it

    /// Lowers them because of places from which h grows much faster than it seemed.
    void lower(const std::vector<Sample>& surprises);
    /// Lowers them where there are flaws.
    void lower(const std::vector<Flaw>& flaws, const std::vector<Fold>& folds);
    /// Lowers them after another look, see Sizes::lookAgain.
    void lookAgain(const std::vector<std::array<Point3, 3>>& triangles);

private:
    void look(int region);
    void update();
    std::vector<std::array<Point3, 3>> triangles() const;

    const SizeField* h_;
    std::vector<Region> regions_;
    double maxTurn_;
    std::vector<double> leastRadius_; // see SurveyRules
    std::vector<bool> hadFlaws_;      // for every region
    std::vector<Survey> surveys_;
    std::vector<Sample> sources_;
    Sizes sizes_;
    double area_ = 0;
};

} // namespace

// ---- Regions ----

Domain enclose(const std::vector<Vec2>& points, std::vector<Segment> segments, Interior rule)
{
    const Vec2 start = points[segments[0].a];
    Vec2 low = start, high = start;
    double area = 0; // around which the loops run counter-clockwise
    for (const Segment& s : segments) {
        const Vec2 a = points[s.a], b = points[s.b];
        low = {std::min({low.x, a.x, b.x}), std::min({low.y, a.y, b.y})};
        high = {std::max({high.x, a.x, b.x}), std::max({high.y, a.y, b.y})};
        area += s.side * cross(a - start, b - start);
    }
    const Vec2 size = high - low;
    if (!(size.x > 0 && size.y > 0))
        throw Error(ErrorCode::WrongLoops, "the boundary encloses no area");
    Vec2 scale{powerOf2(1 / size.x), powerOf2(1 / size.y)};
    // If they run clockwise, the triangles are to face the other side of the surface.
    if (rule == Interior::Oriented && area < 0) scale.x = -scale.x;

    std::vector<Vec2> flat;
    std::vector<Point3> places;
    for (const Vec2 x : points) {
        flat.push_back({scale.x * x.x, scale.y * x.y});
        places.push_back({flat.back().x, flat.back().y, 0});
    }
    double largest = 0;
    for (const Segment& s : segments)
        for (const int k : {s.a, s.b})
            largest = std::max({largest, std::abs(flat[k].x), std::abs(flat[k].y)});
    const double tolerance = 1e-12 * largest;

    // From here on, points in the same place have the same position.
    std::vector<int> first = weld(places, tolerance);
    for (std::size_t k = 0; k < flat.size(); ++k) flat[k] = flat[first[k]];
    Mesh1D welded; // for messages
    for (const Vec2 x : points) welded.points.push_back({x.x, x.y, 0});
    for (Segment& s : segments) {
        s.a = first[s.a];
        s.b = first[s.b];
    }
    welded.segments = segments;
    requireClosedLoops(welded, rule);
    Cdt mesh(std::move(flat), std::move(segments), tolerance);
    mesh.carve(rule);
    return {size, scale, std::move(first), std::move(mesh)};
}

double shareOf(Vec2 step, Vec2 size)
{
    return std::max(std::abs(step.x) / size.x, std::abs(step.y) / size.y);
}

std::vector<Probe> probesIn(const Cdt& mesh)
{
    std::vector<double> areas{0}; // of all triangles up to there
    for (const Triangle& t : mesh.T) {
        const Vec2 a = mesh.P[t.v[0]];
        areas.push_back(areas.back() + cross(mesh.P[t.v[1]] - a, mesh.P[t.v[2]] - a));
    }
    std::minstd_rand random; // the same numbers each time
    const auto part = [&] { return double(random()) / (double(random.max()) + 1); };
    constexpr int LOOKS = 200;
    std::vector<Probe> probes;
    for (int k = 0; k < LOOKS; ++k) {
        const double at = areas.back() * (k + part()) / LOOKS;
        const auto t = std::upper_bound(areas.begin() + 1, areas.end() - 1, at) - areas.begin() - 1;
        const auto& v = mesh.T[t].v;
        const std::array<Vec2, 3> corners{mesh.P[v[0]], mesh.P[v[1]], mesh.P[v[2]]};
        double b = part(), c = part();
        if (b + c > 1) b = 1 - b, c = 1 - c;
        probes.push_back(
            {corners[0] + b * (corners[1] - corners[0]) + c * (corners[2] - corners[0]), corners});
    }
    return probes;
}

Region regionOf(Part part, const std::vector<Place>& places)
{
    divideAtPoles(part);
    Domain domain = enclose(part.points, part.segments, Interior::Oriented);
    Region region{{std::move(domain.mesh), {}, {}}, {}, {}, part.width, part.height, part.noise};
    Cdt& mesh = region.mesh.flat;

    // Scale it until lengths in the flat mesh are about those in space.
    Vec2 scale = domain.scale;
    const auto lookFromAbove = [&] {
        region.size = {std::abs(scale.x) * domain.size.x, scale.y * domain.size.y};
        region.shape = flatten(part.surface, scale, region.size, part.noise);
    };
    for (int round = 0; round < 2; ++round) {
        lookFromAbove();
        const std::vector<Probe> probes = probesIn(mesh);
        Vec2 speed; // the mean length of the two derivatives
        for (const Probe& probe : probes) {
            const Spot s = look(region.shape, probe.x, probe.corners);
            speed = speed + 1.0 / double(probes.size()) * Vec2{norm(s.du), norm(s.dv)};
        }
        const Vec2 more{powerOf2(speed.x), powerOf2(speed.y)};
        for (Vec2& x : mesh.P) x = {more.x * x.x, more.y * x.y};
        scale = {more.x * scale.x, more.y * scale.y};
    }
    lookFromAbove();
    mesh.rebuild();
    for (Triangle& t : mesh.T)
        if (t.mat == 0) t.mat = part.matID;

    std::vector<Surroundings> around(mesh.P.begin(), mesh.P.end());
    for (const Triangle& t : mesh.T)
        for (const int v : t.v) around[v].add({mesh.P[t.v[0]], mesh.P[t.v[1]], mesh.P[t.v[2]]});
    std::vector<Spot>& spots = region.mesh.spots;
    spots.resize(mesh.P.size());
    for (std::size_t v = 0; v < mesh.P.size(); ++v) {
        if (mesh.v2t[v] == NONE) continue;
        spots[v] = around[v].look(region.shape);
        spots[v].place = part.places[v];
        spots[v].p = places[spots[v].place].p;
    }

    // Segments keep their numbers. If one is split, the other pieces come last.
    region.mesh.isAtPole = part.isAtPole;
    for (std::size_t k = 0; k < mesh.S.size(); ++k) {
        Spot &a = spots[mesh.S[k].a], &b = spots[mesh.S[k].b];
        if (k >= part.segments.size())
            region.mesh.isAtPole.push_back(a.isPole && b.isPole && isSamePlace(a, b));
        if (region.mesh.isAtPole[k])
            for (Spot* s : {&a, &b}) {
                s->isPole = true;
                s->normal = {};
            }
    }
    std::map<int, Point3> normals; // one at each pole
    std::set<int> tips;
    for (const Look& look : looksFromPoles(region))
        for (const Point3 normal : look.normals)
            if (norm(normals.emplace(look.place, normal).first->second - normal) > 0.1)
                tips.insert(look.place);
    for (Spot& s : spots) s.isTip = s.isPole && tips.count(s.place) > 0;
    return region;
}

double areaOf(const Region& region)
{
    const Cdt& flat = region.mesh.flat;
    double size = 0, share = 0; // the area of the flat mesh, and how much larger the surface is
    for (const Triangle& t : flat.T) {
        const Vec2 a = flat.P[t.v[0]];
        size += 0.5 * cross(flat.P[t.v[1]] - a, flat.P[t.v[2]] - a);
    }
    const std::vector<Probe> probes = probesIn(flat);
    for (const Probe& probe : probes) {
        const Spot s = look(region.shape, probe.x, probe.corners);
        share += norm(cross(s.du, s.dv)) / double(probes.size());
    }
    return share * size;
}

// ---- Sizes ----

namespace {

SurfaceSizes::SurfaceSizes(const SizeField& h, std::vector<Region> regions, const Options& options)
    : h_(&h), regions_(std::move(regions)), maxTurn_(options.maxTurn * std::acos(-1.0) / 180),
      leastRadius_(regions_.size(), SurveyRules().leastRadius), hadFlaws_(regions_.size(), false),
      surveys_(regions_.size()), sizes_(h)
{
    for (std::size_t r = 0; r < regions_.size(); ++r) look(int(r));
    update();
}

void SurfaceSizes::look(int r)
{
    const Region& region = regions_[r];
    surveys_[r] = survey(region.mesh, region.shape, Sizes(*h_),
                         {maxTurn_, leastRadius_[r], region.width, region.height, region.noise});
    Point3 low = region.mesh.spots[region.mesh.flat.T[0].v[0]].p, high = low;
    for (const auto& triangle : surveys_[r].triangles)
        for (const Point3 p : triangle) {
            low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
            high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
        }
    if (!(areaOf(surveys_[r].triangles) > 1e-12 * dot(high - low, high - low)))
        throw Error(ErrorCode::SamplingFailed, "the surface has no area");
}

void SurfaceSizes::update()
{
    std::vector<Bend> bends;
    for (const Survey& s : surveys_) bends.insert(bends.end(), s.bends.begin(), s.bends.end());
    const std::vector<std::array<Point3, 3>> domain = triangles();
    area_ = areaOf(domain);
    sizes_ = Sizes(*h_, domain, std::move(bends));
    if (!sources_.empty()) sizes_.lookAgain(domain, sources_);
}

std::vector<std::array<Point3, 3>> SurfaceSizes::triangles() const
{
    std::vector<std::array<Point3, 3>> all;
    for (const Survey& s : surveys_) all.insert(all.end(), s.triangles.begin(), s.triangles.end());
    return all;
}

double SurfaceSizes::expectedTriangles() const
{
    const double expected = sizes_.expected();
    return sizes_.isUniform() ? std::max(expected, countTriangles(area_, sizes_({}))) : expected;
}

void SurfaceSizes::lookAgain(const std::vector<std::array<Point3, 3>>& triangles)
{
    sizes_.lookAgain(triangles);
}

void SurfaceSizes::lower(const std::vector<Sample>& surprises)
{
    sources_.insert(sources_.end(), surprises.begin(), surprises.end());
    sizes_.lookAgain(triangles(), surprises);
}

void SurfaceSizes::lower(const std::vector<Flaw>& flaws, const std::vector<Fold>& folds)
{
    // If it does not help to lower h at the flaws, they may come from the bends that were left out.
    // But it does not help to look closer at a fold.
    std::set<int> again, folded;
    for (const Fold& fold : folds) folded.insert(fold.region);
    for (const Flaw& flaw : flaws) {
        const int r = flaw.region;
        if (hadFlaws_[r] && !surveys_[r].isComplete && leastRadius_[r] > 1e-3 &&
            folded.count(r) == 0) {
            again.insert(r);
            continue;
        }
        double longest = 0;
        for (int i = 0; i < 3; ++i)
            longest = std::max(longest, norm(flaw.where[next(i)] - flaw.where[i]));
        for (const Point3 p : flaw.where) {
            const double h = sizes_(p), lower = 0.5 * (longest > 0 ? std::min(h, longest) : h);
            sources_.push_back({p, std::max(lower, std::min(h, 20 * regions_[r].noise))});
        }
    }
    for (const Flaw& flaw : flaws) hadFlaws_[flaw.region] = true;
    for (const int r : again) {
        leastRadius_[r] /= 16;
        look(r);
    }
    update();
}

// ---- Meshes ----

/// How often to lower the sizes because of flaws.
constexpr int MOST_TRIES = 6, MOST_TRIES_AT_FOLDS = 4;

struct Filling {
    std::vector<SurfaceMesh> meshes;
    bool isComplete = true; ///< otherwise the front got lost in the last mesh
};

/// Fills the regions with triangles of these sizes. Returns nothing if it lowers the sizes because
/// h is much smaller somewhere than it seemed.
std::optional<Filling> fill(const std::vector<Region>& regions, const std::vector<Tip>& tips,
                            SurfaceSizes& sizes, int sweeps)
{
    const auto sizeAt = [&](Point3 p) { return sizes()(p); };
    const double expected = sizes.expectedTriangles();
    Filling all;
    for (const Region& region : regions) {
        all.meshes.push_back(region.mesh);
        SurfaceMesh& mesh = all.meshes.back();
        const int old = int(mesh.spots.size());
        std::vector<Tip> own;
        for (int v = 0; v < old; ++v) {
            Spot& s = mesh.spots[v];
            if (mesh.flat.v2t[v] == NONE) continue;
            s.h = sizeAt(s.p);
            for (const Tip& tip : tips)
                if (s.isPole && s.place == tip.place &&
                    (own.empty() || own.back().place != tip.place))
                    own.push_back(tip);
        }

        Sheet sheet(mesh, region.shape, sizeAt, std::move(own));
        // In a small place h can be much smaller than anywhere that has been looked at. If the
        // front gets there, it could go on almost for ever. But what it has done until then shows
        // the place.
        if (!sheet.run(2 * (expected + double(mesh.flat.T.size())) + 1e4)) {
            const std::vector<std::array<Point3, 3>> triangles = trianglesOf(mesh);
            if (sheet.isLost() || areaOf(triangles) > 4 * sizes.area()) {
                all.isComplete = false;
                return all;
            }
            sizes.lookAgain(triangles);
            return {};
        }
        sheet.smooth(old, sweeps);
    }
    return all;
}

/// Joins the meshes where they have the same places.
TriMesh join(const std::vector<SurfaceMesh>& meshes, const std::vector<Place>& places,
             const Sizes& sizes)
{
    // The places come first, in their order, then the new points.
    std::vector<bool> isUsed(places.size(), false);
    for (const SurfaceMesh& mesh : meshes)
        for (std::size_t v = 0; v < mesh.spots.size(); ++v)
            if (mesh.flat.v2t[v] != NONE && mesh.spots[v].place != NONE)
                isUsed[mesh.spots[v].place] = true;
    TriMesh out;
    const auto add = [&](Point3 p, int source) {
        out.points.push_back(p);
        out.source.push_back(source);
        out.h.push_back(sizes(p));
        return int(out.points.size()) - 1;
    };
    std::vector<int> index(places.size(), NONE);
    for (std::size_t k = 0; k < places.size(); ++k)
        if (isUsed[k]) index[k] = add(places[k].p, places[k].source);

    // A segment and the sides on which there are triangles.
    struct Border {
        Segment s;
        bool left = false, right = false;
    };
    std::map<std::pair<int, int>, std::vector<Border>> borders;
    for (const SurfaceMesh& mesh : meshes) {
        std::vector<int> vertex(mesh.spots.size(), NONE);
        for (std::size_t v = 0; v < vertex.size(); ++v) {
            if (mesh.flat.v2t[v] == NONE) continue;
            const Spot& s = mesh.spots[v];
            vertex[v] = s.place != NONE ? index[s.place] : add(s.p, -1);
        }
        std::vector<Border> sides;
        for (const Segment& s : mesh.flat.S)
            sides.push_back({{vertex[s.a], vertex[s.b], s.edge, s.side}});
        for (int t = 0; t < int(mesh.flat.T.size()); ++t) {
            checkStop(t);
            if (mesh.poleSideOf(t) != NONE) continue;
            const Triangle& tri = mesh.flat.T[t];
            const std::array<int, 3> v{vertex[tri.v[0]], vertex[tri.v[1]], vertex[tri.v[2]]};
            out.triangles.push_back(v);
            out.matID.push_back(tri.mat);
            for (int i = 0; i < 3; ++i) {
                const int s = segmentOn(mesh, t, i);
                if (s == NONE) continue;
                Border& side = sides[s];
                const bool isLeft = side.s.a == v[next(i)];
                (isLeft ? side.left : side.right) = true;
                (isLeft ? side.s.matLeft : side.s.matRight) = tri.mat;
            }
        }
        for (Border own : sides) {
            if (!own.left && !own.right) continue;
            // If another one is in the same place, the two are one, unless both have triangles on
            // the same side.
            std::vector<Border>& others = borders[std::minmax(own.s.a, own.s.b)];
            const auto isTwin = [&](Border& other) {
                if (other.s.a != own.s.a) { // look at it in the same direction
                    std::swap(own.s.a, own.s.b);
                    std::swap(own.s.matLeft, own.s.matRight);
                    std::swap(own.left, own.right);
                    own.s.side = -own.s.side;
                }
                return !(own.left && other.left) && !(own.right && other.right);
            };
            const auto twin = std::find_if(others.begin(), others.end(), isTwin);
            if (twin == others.end()) {
                others.push_back(own);
                continue;
            }
            twin->s.side += own.s.side;
            (own.left ? twin->s.matLeft : twin->s.matRight) =
                own.left ? own.s.matLeft : own.s.matRight;
            (own.left ? twin->left : twin->right) = true;
        }
    }
    for (const auto& [ends, sides] : borders)
        for (const Border& side : sides) out.segments.push_back(side.s);
    return out;
}

} // namespace

TriMesh triangulate(Patchwork outline, const Cutter& cut, const SizeField& h,
                    const Options& options)
{
    std::vector<Tip> tips = findTips(outline);
    SurfaceSizes sizes(h, std::move(outline.regions), options);
    const double first = std::max(sizes.expectedTriangles(), 1e4);
    int tries = 0;
    std::size_t before = 0; // the flaws in the last try
    bool areTipsKnown = tips.empty();
    for (int round = 0;; ++round) {
        requireFew(sizes.expectedTriangles(), sizes().cause());
        std::vector<Sample> surprises;
        const Patchwork surface = cut(sizes(), areTipsKnown ? tips : std::vector<Tip>{}, surprises);
        if (!surprises.empty() && round < MOST_ROUNDS) {
            sizes.lower(surprises);
            continue;
        }
        if (!areTipsKnown) {
            areTipsKnown = true;
            tips = withoutThoseAtAnEnd(std::move(tips), surface);
            if (!tips.empty()) continue;
        }
        const auto filling = fill(surface.regions, tips, sizes, options.smoothingSweeps);
        const std::vector<Flaw> flaws = filling ? findFlaws(filling->meshes) : std::vector<Flaw>{};
        if (filling && filling->isComplete && flaws.empty())
            return join(filling->meshes, surface.places, sizes());
        if (!flaws.empty()) {
            const std::vector<Fold> folds = findFolds(flaws, surface.regions, filling->meshes);
            ++tries;
            if (!folds.empty() && tries >= MOST_TRIES_AT_FOLDS)
                failAt(ErrorCode::SamplingFailed, folds[0].what, folds[0].p);
            // If there are ever more of them, or if the surface is full of such sharp bends that
            // it takes far more triangles than it seemed, smaller ones are no solution.
            bool isHopeless = tries == MOST_TRIES;
            if (tries > 1 && flaws.size() > std::max<std::size_t>(1000, 10 * before))
                isHopeless = true;
            before = flaws.size();
            if (!isHopeless) {
                sizes.lower(flaws, folds);
                isHopeless = sizes.expectedTriangles() > std::min(100 * first, first + 1e7);
            }
            if (isHopeless) {
                const auto& [a, b, c] = flaws[0].where;
                failAt(ErrorCode::TooCoarse,
                       "the surface bends too sharply, or its segments are too long,",
                       1.0 / 3 * (a + b + c));
            }
        } else if (filling || round > 3 * MOST_ROUNDS) {
            throw Error(ErrorCode::SamplingFailed, "the surface is not smooth");
        }
    }
}

} // namespace adelaide::detail
