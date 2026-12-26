// Patches of surfaces in, triangles out (docs/algorithm.md, section 12). A surface can be any
// function of two parameters.
#include "environment.hpp"
#include "patchwork.hpp"
#include "ruler.hpp"
#include "triangulate.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>

namespace adelaide {
namespace {

using namespace detail;

/// Runs a step for patch k. If there are several, messages tell which one they are about.
template <class Step>
auto inPatch(const std::vector<Patch>& patches, std::size_t k, const Step& step)
{
    try {
        return step();
    } catch (const Error& e) {
        if (patches.size() == 1) throw;
        throw Error(e.code(), "patch " + std::to_string(k) + ": " + e.what(), e.edges());
    }
}

bool isFinite(Point3 p)
{
    return std::abs(p.x) <= HUGE_LENGTH && std::abs(p.y) <= HUGE_LENGTH &&
           std::abs(p.z) <= HUGE_LENGTH;
}

SurfacePoint evaluate(const Surface& surface, Vec2 x)
{
    const SurfacePoint s = surface(x.x, x.y);
    if (isFinite(s.p)) return s;
    char text[120];
    std::snprintf(text, sizeof text, "the surface is not finite at u = %.6g, v = %.6g", x.x, x.y);
    throw Error(ErrorCode::SamplingFailed, text);
}

UvSurface uvSurfaceOf(const Surface& surface)
{
    return [&surface](Vec2 x) {
        SurfacePoint s = evaluate(surface, x);
        constexpr double UNKNOWN = std::numeric_limits<double>::quiet_NaN();
        if (!surface.hasDerivatives()) s.du = {UNKNOWN, UNKNOWN, UNKNOWN};
        return s;
    };
}

/// The least distance between p and a curve from `from` to `to`, and the parameter there. The curve
/// is short enough to have only one place that is the closest.
template <class Curve>
std::pair<double, double> closest(const Curve& curve, double from, double to, Point3 p)
{
    constexpr double GOLDEN = 0.61803398874989484820;
    const auto distanceAt = [&](double t) { return norm(curve(t) - p); };
    double a = to - GOLDEN * (to - from), b = from + GOLDEN * (to - from);
    double atA = distanceAt(a), atB = distanceAt(b);
    for (int k = 0; k < 50; ++k) {
        if (atA < atB) {
            to = b;
            b = a;
            atB = atA;
            atA = distanceAt(a = to - GOLDEN * (to - from));
        } else {
            from = a;
            a = b;
            atA = atB;
            atB = distanceAt(b = from + GOLDEN * (to - from));
        }
    }
    std::pair<double, double> best{atA, a};
    for (const double t : {b, from, to}) best = std::min(best, {distanceAt(t), t});
    return best;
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
    Patchwork assemble(const std::vector<Part>& parts, std::vector<Place> places) const;

    const std::vector<Patch>& patches_;
    Sizes sizes_;
    double tolerance_; // places that are closer to each other than this are one
    std::vector<Part> parts_;
    std::vector<int> patchOf_; // for each part
    std::vector<Place> places_;
    std::vector<std::vector<std::vector<Joint>>> joints_; // for each segment of each part
    std::vector<Seam> seams_;
};

Quilt::Quilt(const std::vector<Patch>& patches, const SizeField& h, const Options& options)
    : patches_(patches), sizes_(h)
{
    double least = HUGE_LENGTH, largest = 0;
    Point3 low{HUGE_LENGTH, HUGE_LENGTH, HUGE_LENGTH}, high = -1.0 * low;
    const auto evaluateAt = [&](std::size_t k, Vec2 x) {
        const Point3 p = evaluate(patches[k].surface, x).p;
        low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
        high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
        largest = std::max({largest, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
        return p;
    };
    int before = 0; // the number of points in the patches before this one
    for (std::size_t k = 0; k < patches.size(); ++k)
        inPatch(patches, k, [&] {
            const Mesh1D& boundary = patches[k].boundary;
            validate(boundary);
            std::vector<Vec2> points;
            for (const Point3& p : boundary.points) points.push_back({p.x, p.y});
            const Domain domain = enclose(points, boundary.segments, options.interior);
            const Cdt& mesh = domain.mesh;
            for (const Probe& probe : probesIn(mesh))
                evaluateAt(k, {probe.x.x / domain.scale.x, probe.x.y / domain.scale.y});

            // Only what is in the domain matters from here on. Its segments do not overlap.
            std::vector<int> index(mesh.P.size(), NONE), number(mesh.S.size(), NONE);
            for (const std::vector<int>& piece : piecesOf(mesh)) {
                Part part;
                part.surface = uvSurfaceOf(patches[k].surface);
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
                            part.segments[known].w += side;
                            continue;
                        }
                        known = int(part.segments.size());
                        part.segments.push_back({index[s.a], index[s.b], s.edge, side});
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
        });
    if (least < 1e-12 * largest)
        throw Error(ErrorCode::InvalidInput, "h is too small for coordinates as large as these");

    tolerance_ = std::max(std::min(1e-6 * norm(high - low), 1e-3 * least), 1e-15 * largest);
    std::vector<Point3> positions;
    for (const Place& place : places_) positions.push_back(place.p);
    const std::vector<int> first = weld(positions, tolerance_);
    for (Part& part : parts_)
        for (int& place : part.places) place = first[place];
    findPoles();
    if (options.keepSegments) return;
    findJoints();
    findSeams();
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
            for (const double t : {0.25, 0.5, 0.75})
                isAtPole = isAtPole && norm(curve(t) - places_[place].p) <= 2 * tolerance_;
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
            Ruler ruler(0);
            ruler.extend(curve, 1, sizes_);
            for (std::size_t i = 1; i < ruler.size(); ++i) {
                const double from = ruler.parameter(i - 1), to = ruler.parameter(i);
                steps.push_back({{k, s, from, to}, curve(from), curve(to)});
            }
        }
    }
    const BoxTree tree(steps, [&](const Step& step) {
        // The curve is almost straight there.
        const double more = 0.01 * norm(step.b - step.a) + tolerance_;
        const Point3 a = step.a, b = step.b, margin{more, more, more};
        return Box{Point3{std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)} - margin,
                   Point3{std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)} + margin};
    });
    for (int place = 0; place < int(places_.size()); ++place) {
        if (!isUsed[place]) continue;
        const Point3 p = places_[place].p;
        tree.search(p, std::numeric_limits<double>::min(), [&](int i) {
            const Stretch& s = steps[i].where;
            const Part& part = parts_[s.part];
            const Segment& segment = part.segments[s.segment];
            if (part.places[segment.a] == place || part.places[segment.b] == place) return;
            const auto [distance, t] = closest(curveOf(s), 0, 1, p);
            if (distance > tolerance_) return;
            joints_[s.part][s.segment].push_back({s.from + t * (s.to - s.from), place});
        });
    }
    for (auto& segments : joints_)
        for (std::vector<Joint>& joints : segments) {
            std::sort(joints.begin(), joints.end(),
                      [](const Joint& a, const Joint& b) { return a.t < b.t; });
            joints.erase(
                std::unique(joints.begin(), joints.end(), // it can be on two steps
                            [](const Joint& a, const Joint& b) { return a.place == b.place; }),
                joints.end());
        }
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
    Ruler rulerA(0), rulerB(0);
    rulerA.extend(alongA, 1, sizes_);
    rulerB.extend(alongB, 1, sizes_);
    const double length = rulerB.length();
    if (std::abs(rulerA.length() - length) > 0.01 * length) return false;
    for (const double part : {0.25, 0.5, 0.75}) {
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

Patchwork Quilt::cut(const Sizes& sizes, const std::vector<Tip>& tips,
                     std::vector<Sample>& surprises) const
{
    std::vector<Place> places = places_;
    std::vector<std::vector<std::vector<Joint>>> cuts = joints_;
    for (const auto& [start, end, sides] : seams_) {
        const int edge = parts_[sides[0].part].segments[sides[0].segment].edge;
        const auto curve = curveOf(sides[0]);
        std::vector<Ruler> rulers;
        for (const Stretch& s : sides) {
            rulers.emplace_back(0);
            rulers.back().extend(curveOf(s), 1, sizes);
        }
        const double length = rulers[0].length();
        const auto placeAt = [&](double along) { return curve(rulers[0].parameterAt(along)); };
        const auto sizeAt = [&](double along) { return sizes(placeAt(along)); };
        std::vector<double> jumps;
        std::vector<double> ends = sizes.isUniform()
                                       ? divide(0, length, sizeAt(0))
                                       : divide(0, length, sizeAt, sizes.slope(), jumps);
        for (const double along : jumps) surprises.push_back({placeAt(along), sizeAt(along)});
        if (ends.empty())
            throw Error(ErrorCode::InvalidInput,
                        "h is too small: a segment would be cut into more than 10 million pieces",
                        {edge});

        for (const Tip& tip : tips) {
            if (tip.place != start && tip.place != end) continue;
            const auto isTooClose = [&](double along) {
                const Point3 p = placeAt(along);
                return tip.around(p) < 3 * sizes(p);
            };
            ends.erase(std::remove_if(ends.begin(), ends.end() - 1, isTooClose), ends.end() - 1);
        }

        // Each piece turns into a straight line. That must not be much shorter than the piece: a
        // circle gets at least three of them.
        std::vector<double> all{0};
        const std::function<void(double, int)> add = [&](double to, int depth) {
            const double from = all.back(), chord = norm(placeAt(to) - placeAt(from));
            const int n = depth > 10 || chord > 0.8 * (to - from) ? 1
                          : chord > 0.3 * (to - from)             ? 2
                                                                  : 3;
            if (n == 1) return all.push_back(to);
            for (int i = 1; i <= n; ++i) add(from + (to - from) * i / n, depth + 1);
        };
        for (const double to : ends) add(to, 0);

        for (std::size_t i = 1; i + 1 < all.size(); ++i) {
            const int place = int(places.size());
            places.push_back({placeAt(all[i])});
            for (std::size_t k = 0; k < sides.size(); ++k) {
                const Stretch& s = sides[k];
                const double part = rulers[k].parameterAt(all[i] / length * rulers[k].length());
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
        patchwork.regions.push_back(
            inPatch(patches_, patchOf_[k], [&] { return regionOf(parts[k], places); }));
    patchwork.places = std::move(places);
    return patchwork;
}

} // namespace

Mesh1D rectangle(double u0, double u1, double v0, double v1)
{
    return {{{u0, v0}, {u1, v0}, {u1, v1}, {u0, v1}}, {{0, 1, 1}, {1, 2, 2}, {2, 3, 3}, {3, 0, 4}}};
}

TriMesh triangulate(const std::vector<Patch>& patches, const SizeField& h, const Options& options)
{
    const PlainArithmetic plain;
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
