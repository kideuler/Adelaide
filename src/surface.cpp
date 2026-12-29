// Patches of surfaces in, triangles out (docs/algorithm.md, section 11). A surface can be any
// function of two parameters.
#include "environment.hpp"
#include "middle.hpp"
#include "patchwork.hpp"
#include "ruler.hpp"
#include "stop.hpp"
#include "triangulate.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <tuple>

namespace adelaide {
namespace {

using namespace detail;

/// Runs a step for patch k. If that throws an error, this turns the numbers of its segments into
/// what the caller knows, and if there are several patches, the message tells which one it is.
template <class Step, class Given>
auto inPatch(const std::vector<Patch>& patches, std::size_t k, const Given& given, const Step& step)
{
    try {
        return step();
    } catch (const Error& e) {
        if (e.code() == ErrorCode::Stopped) throw;
        std::vector<int> segments;
        for (const int s : e.segments()) segments.push_back(given(s));
        const std::string patch = patches.size() > 1 ? "patch " + std::to_string(k) + ": " : "";
        throw Error(e.code(), patch + e.what(), e.edges(), std::move(segments));
    }
}

bool isFinite(Point3 p)
{
    return std::abs(p.x) <= HUGE_LENGTH && std::abs(p.y) <= HUGE_LENGTH &&
           std::abs(p.z) <= HUGE_LENGTH;
}

SurfacePoint evaluate(const Surface& surface, Vec2 x)
{
    checkStop();
    const SurfacePoint s = surface(x.x, x.y);
    if (isFinite(s.p)) return s;
    char text[120];
    std::snprintf(text, sizeof text, "the surface is not finite at u = %.6g, v = %.6g", x.x, x.y);
    throw Error(ErrorCode::SamplingFailed, text);
}

/// How far apart points may be that are to be one. That is at most `most`, and as far as possible
/// from all distances between two of them. So it is clear what is one point and what are two.
double toleranceFor(const std::vector<Point3>& points, double most)
{
    // Which distances there are, in powers of 2. STEPS[k] is about most / 2^(k - ABOVE).
    constexpr int ABOVE = 5, BELOW = 4, STEPS = 18;
    std::array<bool, ABOVE + STEPS + BELOW> isThere{};
    std::vector<int> index;
    const std::vector<int> first = weld(points, std::ldexp(most, -STEPS - BELOW));
    for (int k = 0; k < int(points.size()); ++k)
        if (first[k] == k) index.push_back(k);
    const BoxTree tree(index, [&](int k) { return Box{points[k], points[k]}; });
    for (std::size_t i = 0; i < index.size(); ++i) {
        double reach = std::ldexp(most, ABOVE);
        int seen = 0;
        tree.search(points[index[i]], reach, [&](int j) {
            const double distance = norm(points[index[j]] - points[index[i]]);
            const double step = ABOVE - std::log2(distance / most);
            if (step >= 0 && step < double(isThere.size())) isThere[std::size_t(step)] = true;
            if (++seen > 1000) reach = 0; // there are more than enough
        });
    }

    int best = 0, bestRoom = -1;
    for (int k = 0; k < STEPS; ++k) {
        int above = 0, below = 0;
        while (above < ABOVE && !isThere[ABOVE + k - 1 - above]) ++above;
        while (below < BELOW && !isThere[ABOVE + k + below]) ++below;
        const int room = std::min(above, below + ABOVE - BELOW);
        if (room > bestRoom) {
            best = k;
            bestRoom = room;
        }
    }
    return std::ldexp(most, -best);
}

/// Throws an Error if the function tells derivatives that do not go with its places, unless that
/// can be noise. The probes are in a mesh that is `scale` times as large as the (u, v) plane.
void checkDerivatives(const Surface& surface, const std::vector<Probe>& probes, Vec2 scale,
                      double noise)
{
    int right = 0;
    std::vector<Vec2> wrong;
    for (const Probe& probe : probes) {
        const auto placeOf = [&](Vec2 x) { return Vec2{x.x / scale.x, x.y / scale.y}; };
        const Vec2 x = placeOf(probe.x);
        const SurfacePoint s = evaluate(surface, x);
        if (!isFinite(s.du) || !isFinite(s.dv)) continue; // they are not used either
        bool isRight = true, isKnown = true;
        for (const int i : {0, 1}) { // two small steps, which stay in the triangle
            const Vec2 step = 1e-4 * (placeOf(probe.corners[i]) - x);
            const Point3 way = evaluate(surface, x + step).p - s.p,
                         told = step.x * s.du + step.y * s.dv;
            const double length = std::max(norm(way), norm(told));
            isKnown = isKnown && length > std::max(1e-10 * norm(s.p), 20 * noise);
            isRight = isRight && norm(way - told) <= 0.1 * length;
        }
        if (!isKnown) continue;
        if (isRight)
            ++right;
        else
            wrong.push_back(x);
    }
    if (int(wrong.size()) <= right) return; // there can be creases
    char text[160];
    std::snprintf(text, sizeof text,
                  "the function of the surface returns wrong derivatives, as at u = %.6g, v = %.6g",
                  wrong[0].x, wrong[0].y);
    throw Error(ErrorCode::InvalidInput, text);
}

/// How far two looks at the same place can be from each other. Three places on a very short way are
/// evenly spaced if the surface is smooth. It can also stand still and then jump, if it is rounded.
/// The probes are in a mesh that is `scale` times as large as the (u, v) plane, and about as large
/// as the unit square. Throws an Error if there is too much noise for h.
double noiseOf(const Surface& surface, const std::vector<Probe>& probes, Vec2 scale, const Sizes& h)
{
    double most = 0;
    for (std::size_t k = 0; k < probes.size(); k += 4) {
        const Vec2 x = probes[k].x, way = probes[k].corners[0] - x;
        const auto at = [&](double part) {
            const Vec2 y = x + part * way;
            return evaluate(surface, {y.x / scale.x, y.y / scale.y}).p;
        };
        const Point3 p = at(0);
        double noise = 0, moved = 0;
        for (double part = 1e-8 / std::max(std::abs(way.x), std::abs(way.y));
             moved == 0 && part < 0.5; part *= 10) {
            const Point3 first = at(part) - p, both = at(2 * part) - p;
            noise = norm(both - 2 * first);
            moved = norm(first) + norm(both);
        }
        if (noise > 0.01 * h(p)) {
            requireExact(norm(p), h(p)); // it can also come from rounding
            failAt(ErrorCode::SamplingFailed, "the surface has too much noise for this h", p);
        }
        most = std::max(most, noise);
    }
    return most;
}

/// The triangles of a mesh, in groups that are separated by segments.
std::vector<std::vector<int>> piecesOf(const Cdt& mesh)
{
    std::vector<std::vector<int>> pieces;
    std::vector<bool> isKnown(mesh.T.size(), false);
    for (int start = 0; start < int(mesh.T.size()); ++start) {
        if (isKnown[start]) continue;
        isKnown[start] = true;
        std::vector<int> piece{start};
        for (std::size_t k = 0; k < piece.size(); ++k)
            for (int i = 0; i < 3; ++i) {
                const Triangle& t = mesh.T[piece[k]];
                if (t.s[i] != NONE || t.n[i] == NONE || isKnown[t.n[i]]) continue;
                isKnown[t.n[i]] = true;
                piece.push_back(t.n[i]);
            }
        pieces.push_back(std::move(piece));
    }
    return pieces;
}

/// Patches that are to be joined where their sides meet. A line that divides a patch makes two
/// parts of it: the surface can have a crease there.
class Quilt {
public:
    /// `patches` must outlive this.
    Quilt(const std::vector<Patch>& patches, const SizeField& h, const Options& options);

    /// The patches with their segments as they are given.
    Patchwork outline() const { return assemble(parts_, places_); }
    /// See Cutter.
    Patchwork cut(const Sizes& sizes, const std::vector<Tip>& tips,
                  std::vector<Sample>& surprises) const;

private:
    /// A stretch of a segment. t is 0 where the segment starts and 1 where it ends.
    struct Stretch {
        int part, segment;
        double from, to;
    };
    /// Stretches that are in the same place in space, all the way from one place to another.
    struct Seam {
        int start, end;
        std::vector<Stretch> sides;
    };
    /// A place in the middle of a segment.
    struct Joint {
        double t;
        int place;
    };

    Vec2 uvAt(int part, int segment, double t) const;
    auto curveOf(const Stretch& s) const
    {
        return [this, s](double x) {
            const double t = x == 1 ? s.to : s.from + x * (s.to - s.from);
            return parts_[s.part].surface(uvAt(s.part, s.segment, t)).p;
        };
    }
    void findPoles();
    void findJoints();
    void findSeams();
    bool areTogether(const Stretch& a, const Stretch& b) const;
    void findThinParts();
    Region regionOf(const Part& part, int patch, const std::vector<Place>& places) const;
    Patchwork assemble(const std::vector<Part>& parts, std::vector<Place> places) const;

    const std::vector<Patch>& patches_;
    Sizes sizes_;
    double tolerance_; // places that are closer to each other than this are one
    std::vector<Part> parts_;
    std::vector<int> patchOf_; // for each part
    std::vector<Place> places_;
    std::vector<std::vector<std::vector<Joint>>> joints_; // for each segment of each part
    std::vector<Seam> seams_;
    std::vector<bool> isThin_; // for each part whether nothing is left of it
};

Quilt::Quilt(const std::vector<Patch>& patches, const SizeField& h, const Options& options)
    : patches_(patches), sizes_(h)
{
    double least = HUGE_LENGTH, largest = 0, noise = 0;
    Point3 low{HUGE_LENGTH, HUGE_LENGTH, HUGE_LENGTH}, high = -1.0 * low;
    const auto evaluateAt = [&](std::size_t k, Vec2 x) {
        const Point3 p = evaluate(patches[k].surface, x).p;
        low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
        high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
        largest = std::max({largest, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
        return p;
    };
    int before = 0, segmentsBefore = 0; // the numbers of points and segments in the last patches
    const auto given = [&](int s) { return segmentsBefore + s; };
    for (std::size_t k = 0; k < patches.size(); ++k)
        inPatch(patches, k, given, [&] {
            const Mesh1D& boundary = patches[k].boundary;
            validate(boundary);
            std::vector<Vec2> points;
            for (const Point3& p : boundary.points) points.push_back({p.x, p.y});
            const Domain domain = enclose(points, boundary.segments, options.interior);
            const Cdt& mesh = domain.mesh;
            const std::vector<Probe> probes = probesIn(mesh);
            for (const Probe& probe : probes)
                evaluateAt(k, {probe.x.x / domain.scale.x, probe.x.y / domain.scale.y});
            const double own = noiseOf(patches[k].surface, probes, domain.scale, sizes_);
            noise = std::max(noise, own);
            checkDerivatives(patches[k].surface, probes, domain.scale, own);

            // Only what is in the domain matters from here on. Its segments do not overlap.
            std::vector<int> index(mesh.P.size(), NONE), number(mesh.S.size(), NONE);
            for (const std::vector<int>& piece : piecesOf(mesh)) {
                Part part;
                part.surface = [&surface = patches[k].surface](Vec2 x) {
                    return evaluate(surface, x);
                };
                part.noise = own;
                const int mat = mesh.T[piece[0]].mat;
                part.matID = mat != 0 ? mat : patches[k].matID;
                for (const int t : piece)
                    for (const int v : mesh.T[t].v) {
                        if (index[v] != NONE) continue;
                        index[v] = int(part.points.size());
                        part.points.push_back(points[domain.first[v]]);
                        part.places.push_back(int(places_.size()));
                        const Point3 p = evaluateAt(k, part.points.back());
                        places_.push_back({p, before + domain.first[v]});
                        least = std::min(least, sizes_(p));
                    }
                for (const int t : piece)
                    for (int i = 0; i < 3; ++i) {
                        const Triangle& tri = mesh.T[t];
                        if (tri.s[i] == NONE) continue;
                        const Segment& s = mesh.S[tri.s[i]];
                        const int side = s.a == tri.v[next(i)] ? 1 : -1;
                        int& known = number[tri.s[i]];
                        if (known != NONE) { // the other side of it is in this part, too
                            part.segments[known].side += side;
                            continue;
                        }
                        known = int(part.segments.size());
                        part.segments.push_back({index[s.a], index[s.b], s.edge, side});
                        part.given.push_back(given(mesh.given[tri.s[i]]));
                    }
                for (const int t : piece) {
                    for (const int v : mesh.T[t].v) index[v] = NONE;
                    for (const int s : mesh.T[t].s)
                        if (s != NONE) number[s] = NONE;
                }
                parts_.push_back(std::move(part));
                patchOf_.push_back(int(k));
            }
            before += int(boundary.points.size());
            segmentsBefore += int(boundary.segments.size());
        });
    requireExact(largest, least);

    std::vector<Point3> positions;
    for (const Place& place : places_) positions.push_back(place.p);
    tolerance_ = std::max({toleranceFor(positions, std::min(1e-6 * norm(high - low), 1e-3 * least)),
                           1e-15 * largest, 2 * noise});
    const std::vector<int> first = weld(positions, tolerance_);
    for (Part& part : parts_)
        for (int& place : part.places) place = first[place];
    findPoles();
    isThin_.resize(parts_.size(), false);
    if (options.keepSegments) return;
    findJoints();
    findSeams();
    findThinParts();
}

Vec2 Quilt::uvAt(int part, int segment, double t) const
{
    const std::vector<Vec2>& points = parts_[part].points;
    const Segment& s = parts_[part].segments[segment];
    const Vec2 a = points[s.a], b = points[s.b];
    return t == 1 ? b : a + t * (b - a);
}

/// Looks for segments that never leave one place in space.
void Quilt::findPoles()
{
    for (int k = 0; k < int(parts_.size()); ++k) {
        Part& part = parts_[k];
        for (int s = 0; s < int(part.segments.size()); ++s) {
            const int place = part.places[part.segments[s].a];
            bool isAtPole = part.places[part.segments[s].b] == place;
            const auto curve = curveOf({k, s, 0, 1});
            for (int i = 1; i < 4; ++i)
                isAtPole =
                    isAtPole && norm(curve(spread(i, 4)) - places_[place].p) <= 2 * tolerance_;
            part.isAtPole.push_back(isAtPole);
        }
    }
}

/// Looks for places that are in the middle of a segment, so that it can be cut there.
void Quilt::findJoints()
{
    struct Step { // a short part of a segment
        Stretch where;
        Point3 a, b;
        double bulge; // how far the middle of the curve is from that of its ends
    };
    std::vector<Step> steps;
    std::vector<bool> isUsed(places_.size(), false);
    for (int k = 0; k < int(parts_.size()); ++k) {
        const Part& part = parts_[k];
        joints_.emplace_back(part.segments.size());
        for (int s = 0; s < int(part.segments.size()); ++s) {
            for (const int v : {part.segments[s].a, part.segments[s].b})
                isUsed[part.places[v]] = true;
            if (part.isAtPole[s]) continue;
            const auto curve = curveOf({k, s, 0, 1});
            Ruler ruler(0, part.noise);
            ruler.extend(curve, 1, sizes_);
            for (std::size_t i = 1; i < ruler.size(); ++i) {
                const double from = ruler.parameter(i - 1), to = ruler.parameter(i);
                const Point3 a = curve(from), b = curve(to);
                steps.push_back(
                    {{k, s, from, to}, a, b, norm(curve(0.5 * (from + to)) - 0.5 * (a + b))});
            }
        }
    }
    const BoxTree tree(steps, [&](const Step& step) {
        const double more = 3 * step.bulge + tolerance_;
        const Point3 a = step.a, b = step.b, margin{more, more, more};
        return Box{Point3{std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)} - margin,
                   Point3{std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)} + margin};
    });
    struct Touch { // a place that is on a step
        int part, segment, place;
        double from, to; // the step
        double distance, t;
    };
    std::vector<Touch> touches;
    for (int place = 0; place < int(places_.size()); ++place) {
        if (!isUsed[place]) continue;
        const Point3 p = places_[place].p;
        tree.search(p, std::numeric_limits<double>::min(), [&](int i) {
            const Stretch& s = steps[i].where;
            const Part& part = parts_[s.part];
            const Segment& segment = part.segments[s.segment];
            if (part.places[segment.a] == place || part.places[segment.b] == place) return;
            const auto [distance, t] = closest(curveOf(s), 0, 1, p);
            if (distance <= tolerance_)
                touches.push_back({s.part, s.segment, place, s.from, s.to, distance,
                                   s.from + t * (s.to - s.from)});
        });
    }
    const auto keyOf = [](const Touch& t) { return std::tie(t.part, t.segment, t.place, t.from); };
    std::sort(touches.begin(), touches.end(),
              [&](const Touch& a, const Touch& b) { return keyOf(a) < keyOf(b); });
    for (std::size_t i = 0, end = 0; i < touches.size(); i = end) {
        // It can be on two steps that follow each other. One of them is the better one.
        Touch best = touches[i];
        for (end = i + 1; end < touches.size(); ++end) {
            const Touch& t = touches[end];
            if (t.part != best.part || t.segment != best.segment || t.place != best.place ||
                t.from > touches[end - 1].to)
                break;
            if (t.distance < best.distance) best = t;
        }
        joints_[best.part][best.segment].push_back({best.t, best.place});
    }
    for (auto& segments : joints_)
        for (std::vector<Joint>& joints : segments)
            std::sort(joints.begin(), joints.end(),
                      [](const Joint& a, const Joint& b) { return a.t < b.t; });
}

/// Finds out which sides meet.
void Quilt::findSeams()
{
    std::map<std::pair<int, int>, std::vector<int>> between; // two places: the seams there
    for (int k = 0; k < int(parts_.size()); ++k) {
        const Part& part = parts_[k];
        for (int s = 0; s < int(part.segments.size()); ++s) {
            if (part.isAtPole[s]) continue;
            Joint start{0, part.places[part.segments[s].a]};
            std::vector<Joint> ends = joints_[k][s];
            ends.push_back({1, part.places[part.segments[s].b]});
            for (const Joint& end : ends) {
                Stretch forward{k, s, start.t, end.t}, backward{k, s, end.t, start.t};
                if (start.place > end.place) std::swap(forward, backward);
                const auto [from, to] = std::minmax(start.place, end.place);
                std::vector<int>& seams = between[{from, to}];
                bool isNew = true;
                for (const int i : seams) {
                    std::vector<Stretch>& sides = seams_[i].sides;
                    if (areTogether(sides[0], forward))
                        sides.push_back(forward);
                    else if (from == to && areTogether(sides[0], backward))
                        sides.push_back(backward);
                    else
                        continue;
                    isNew = false;
                    break;
                }
                if (isNew) {
                    seams.push_back(int(seams_.size()));
                    seams_.push_back({from, to, {forward}});
                }
                start = end;
            }
        }
    }
}

/// Whether two stretches with the same ends are in the same place all the way.
bool Quilt::areTogether(const Stretch& a, const Stretch& b) const
{
    const auto alongA = curveOf(a), alongB = curveOf(b);
    Ruler rulerA(0, parts_[a.part].noise), rulerB(0, parts_[b.part].noise);
    rulerA.extend(alongA, 1, sizes_);
    rulerB.extend(alongB, 1, sizes_);
    const double length = rulerB.length();
    if (std::abs(rulerA.length() - length) > 0.01 * length) return false;
    for (int k = 1; k < 5; ++k) {
        const double part = spread(k, 5);
        const Point3 p = alongA(rulerA.parameterAt(part * rulerA.length()));
        // Lengths have small errors. So the place on the other one can be a bit farther along.
        const auto parameterAt = [&](double along) { return rulerB.parameterAt(along); };
        const double away = norm(alongB(parameterAt(part * length)) - p);
        if (away <= tolerance_) continue;
        if (away > 0.02 * length || closest(alongB, parameterAt(part * length - 2 * away),
                                            parameterAt(part * length + 2 * away), p)
                                            .first > tolerance_)
            return false;
    }
    return true;
}

/// Looks for parts that are so narrow that their sides meet each other. They vanish: what is beside
/// them is joined.
void Quilt::findThinParts()
{
    // Each side of such a part runs back where another one has come from. But so it is with a
    // sphere, too.
    std::vector<double> length(parts_.size(), 0);
    isThin_.assign(parts_.size(), true);
    for (const Seam& seam : seams_) {
        std::map<int, int> balance;
        for (const Stretch& s : seam.sides)
            balance[s.part] += (s.from < s.to ? 1 : -1) * parts_[s.part].segments[s.segment].side;
        for (const auto& [part, sum] : balance)
            if (sum != 0) isThin_[part] = false;
        for (const Stretch& s : seam.sides) {
            if (!isThin_[s.part]) continue;
            Ruler ruler(0, parts_[s.part].noise);
            ruler.extend(curveOf(s), 1, sizes_);
            length[s.part] += ruler.length();
        }
    }
    for (std::size_t k = 0; k < parts_.size(); ++k)
        if (isThin_[k])
            isThin_[k] = areaOf(regionOf(parts_[k], patchOf_[k], places_)) <=
                         tolerance_ * (length[k] + 16 * tolerance_);
    if (std::find(isThin_.begin(), isThin_.end(), false) == isThin_.end())
        throw Error(ErrorCode::SamplingFailed, "the surface has no area");
}

Patchwork Quilt::cut(const Sizes& sizes, const std::vector<Tip>& tips,
                     std::vector<Sample>& surprises) const
{
    std::vector<std::vector<Ruler>> rulers; // for the sides of each seam
    std::vector<Line> lines;
    for (const auto& [start, end, sides] : seams_) {
        std::vector<Ruler>& own = rulers.emplace_back();
        for (const Stretch& s : sides) {
            own.emplace_back(0, parts_[s.part].noise);
            own.back().extend(curveOf(s), 1, sizes);
        }
        const auto placeAt = [curve = curveOf(sides[0]), k = lines.size(), &rulers](double along) {
            return curve(rulers[k][0].parameterAt(along));
        };
        lines.push_back({placeAt, 0, own[0].length(), start, end});
    }
    const std::vector<std::vector<double>> ends = divide(lines, sizes, tips, surprises);

    std::vector<Place> places = places_;
    std::vector<std::vector<std::vector<Joint>>> cuts = joints_;
    for (std::size_t k = 0; k < seams_.size(); ++k) {
        const std::vector<Stretch>& sides = seams_[k].sides;
        if (ends[k].empty()) {
            const auto& [part, segment, from, to] = sides[0];
            throw Error(ErrorCode::InvalidInput,
                        "h is too small: a segment would be cut into more than 10 million pieces",
                        {parts_[part].segments[segment].edge}, {parts_[part].given[segment]});
        }
        for (std::size_t i = 0; i + 1 < ends[k].size(); ++i) {
            const int place = int(places.size());
            places.push_back({lines[k].at(ends[k][i])});
            for (std::size_t j = 0; j < sides.size(); ++j) {
                const Stretch& s = sides[j];
                const Ruler& ruler = rulers[k][j];
                const double part = ruler.parameterAt(ends[k][i] / lines[k].to * ruler.length());
                cuts[s.part][s.segment].push_back({s.from + part * (s.to - s.from), place});
            }
        }
    }

    std::vector<Part> parts = parts_;
    for (int k = 0; k < int(parts.size()); ++k) {
        Part& part = parts[k];
        for (int s = 0; s < int(cuts[k].size()); ++s) {
            std::sort(cuts[k][s].begin(), cuts[k][s].end(),
                      [](const Joint& a, const Joint& b) { return a.t < b.t; });
            const int end = part.segments[s].b;
            for (std::size_t i = 0; i < cuts[k][s].size(); ++i) {
                const int point = int(part.points.size());
                part.points.push_back(uvAt(k, s, cuts[k][s][i].t));
                part.places.push_back(cuts[k][s][i].place);
                Segment& last = i == 0 ? part.segments[s] : part.segments.back();
                Segment piece = last;
                last.b = piece.a = point;
                piece.b = end;
                part.segments.push_back(piece);
                part.given.push_back(part.given[s]);
                part.isAtPole.push_back(false);
            }
        }
    }
    return assemble(parts, std::move(places));
}

Patchwork Quilt::assemble(const std::vector<Part>& parts, std::vector<Place> places) const
{
    Patchwork patchwork;
    for (std::size_t k = 0; k < parts.size(); ++k)
        if (!isThin_[k]) patchwork.regions.push_back(regionOf(parts[k], patchOf_[k], places));
    patchwork.places = std::move(places);
    return patchwork;
}

Region Quilt::regionOf(const Part& part, int patch, const std::vector<Place>& places) const
{
    const auto given = [&](int s) { return part.given[s]; };
    return inPatch(patches_, patch, given, [&] { return detail::regionOf(part, places); });
}

} // namespace

Mesh1D rectangle(double u0, double u1, double v0, double v1)
{
    return {{{u0, v0}, {u1, v0}, {u1, v1}, {u0, v1}}, {{0, 1, 1}, {1, 2, 2}, {2, 3, 3}, {3, 0, 4}}};
}

TriMesh triangulate(const std::vector<Patch>& patches, const SizeField& h, const Options& options)
{
    const PlainArithmetic plain;
    const StopGuard guard(options.shouldStop);
    validate(options);
    if (patches.empty()) throw Error(ErrorCode::InvalidInput, "there are no patches");
    const Quilt quilt(patches, h, options);
    const auto cut = [&](const Sizes& sizes, const std::vector<Tip>& tips,
                         std::vector<Sample>& surprises) {
        return options.keepSegments ? quilt.outline() : quilt.cut(sizes, tips, surprises);
    };
    return detail::triangulate(quilt.outline(), cut, h, options);
}

TriMesh triangulate(const Patch& patch, const SizeField& h, const Options& options)
{
    return triangulate(std::vector<Patch>{patch}, h, options);
}

} // namespace adelaide
