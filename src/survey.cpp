#include "survey.hpp"
#include "middle.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace adelaide::detail {

void failAt(ErrorCode code, const char* what, Point3 p)
{
    char text[160];
    std::snprintf(text, sizeof text, "%s near (%.6g, %.6g, %.6g)", what, p.x, p.y, p.z);
    throw Error(code, text);
}

namespace {

/// How much a piece of the surface may turn that counts as flat, in radians.
constexpr double FLAT = 0.4;
/// Normals can have errors of this size, in radians, or larger ones if places have.
constexpr double NOISE = 1e-4;
/// Pieces that are smaller than this part of the domain show nothing new.
constexpr double TINY = 1e-9;
constexpr std::size_t MOST_PIECES = 3000000;

/// Each triangle of the flat mesh is seen as a square whose first side is one point, the corner
/// that is opposite to the shortest side. So the square is about as long as the triangle in one
/// direction and as wide as it in the other one. It is halved in either direction until all pieces
/// are almost flat. This comes to an end whatever the surface is like, and a long strip does not
/// need narrower pieces than a short one.
class Surveyor {
public:
    Surveyor(const SurfaceMesh& mesh, const Shape& shape, const Sizes& sizes,
             const SurveyRules& rules);

    Survey result;

private:
    /// A part of the square with nine places on it: in the corners, near the middle of the sides
    /// and near its own middle.
    struct Piece {
        std::array<std::array<double, 3>, 2> at; ///< along the square and across it
        std::array<std::array<Spot, 3>, 3> spots;
    };

    /// What a piece is like in one direction.
    struct Extent {
        double width = 0;  ///< in the flat mesh, compared to the parts of the box around it
        double length = 0; ///< on the surface
        double turn = 0;   ///< how much the surface turns, in radians
        double bend = 0;   ///< the same, or how much a line on it bends if that is more
    };

    Vec2 placeOf(double along, double across) const;
    Spot spotAt(double along, double across) const;
    const Spot& spot(const Piece& q, int direction, int line, int k) const;
    double noiseOf(const Spot& s) const;
    Extent extentOf(const Piece& q, int direction) const;
    std::array<double, 3> placesBetween(double from, double to);
    void lookAt(int t);
    void split(const Piece& q, int direction);
    std::array<double, 2> curvatureOf(const Piece& q) const;
    void visit(const Piece& q);
    void add(const Piece& q, double most);

    const SurfaceMesh& mesh_;
    const Shape& shape_;
    const Sizes& sizes_;
    const SurveyRules& rules_;
    Vec2 box_;        // around the domain in the flat mesh
    double extent_;   // its size. In space the surface is about as large.
    double noise_;    // of the normals, where no direction is much shorter in space
    double shortest_; // the shortest way between two places whose direction is known well
    std::vector<Piece> ahead_;
    NearMiddle nearMiddle_;

    // The triangle that is looked at. The first corner is the point where the square starts.
    std::array<Vec2, 3> corners_;
    std::array<Spot, 3> known_;  // of its corners
    std::array<bool, 3> isPole_; // its sides, opposite to the corners
};

Surveyor::Surveyor(const SurfaceMesh& mesh, const Shape& shape, const Sizes& sizes,
                   const SurveyRules& rules)
    : mesh_(mesh), shape_(shape), sizes_(sizes), rules_(rules)
{
    const Cdt& flat = mesh.flat;
    Vec2 low = flat.P[flat.T[0].v[0]], high = low;
    for (std::size_t v = 0; v < flat.P.size(); ++v) {
        if (flat.v2t[v] == NONE) continue;
        const Vec2 x = flat.P[v];
        low = {std::min(low.x, x.x), std::min(low.y, x.y)};
        high = {std::max(high.x, x.x), std::max(high.y, x.y)};
    }
    box_ = high - low;
    extent_ = norm(box_);
    noise_ = std::sqrt(rules.noise / extent_);
    shortest_ = std::max(1e-9 * extent_, 20 * rules.noise);
    for (int t = 0; t < int(flat.T.size()); ++t) lookAt(t);
}

Vec2 Surveyor::placeOf(double along, double across) const
{
    const auto& [a, b, c] = corners_;
    if (along == 1 && across == 1) return c;
    return a + along * ((b - a) + across * (c - b));
}

Spot Surveyor::spotAt(double along, double across) const
{
    Spot s;
    if (along == 0)
        s = known_[0];
    else if (along == 1 && across == 0)
        s = known_[1];
    else if (along == 1 && across == 1)
        s = known_[2];
    else {
        s = look(shape_, placeOf(along, across), corners_);
        for (const int side : {0, 1, 2}) {
            const bool isOnIt = side == 0 ? along == 1 : side == 1 ? across == 1 : across == 0;
            if (!isOnIt || !isPole_[side]) continue;
            const Spot& pole = known_[next(side)];
            s.p = pole.p;
            s.normal = {};
            s.isPole = true;
            s.isTip = pole.isTip;
        }
    }
    s.h = sizes_(s.p);
    return s;
}

/// The places of a piece lie on three lines in each direction.
const Spot& Surveyor::spot(const Piece& q, int direction, int line, int k) const
{
    return direction == 0 ? q.spots[k][line] : q.spots[line][k];
}

/// How large the error of a normal can be, in radians, because places are not exact.
double Surveyor::noiseOf(const Spot& s) const
{
    return noise_ / std::sqrt(std::min({s.metric.E, s.metric.G, 1.0}));
}

Surveyor::Extent Surveyor::extentOf(const Piece& q, int direction) const
{
    Extent extent;
    for (int line = 0; line < 3; ++line) {
        const std::array<const Spot*, 3> s{&spot(q, direction, line, 0),
                                           &spot(q, direction, line, 1),
                                           &spot(q, direction, line, 2)};
        const Point3 a = s[0]->p, b = s[1]->p, c = s[2]->p;
        const double length = norm(b - a) + norm(c - b);
        extent.length = std::max(extent.length, length);
        if (length > 0) {
            const auto& [from, middle, to] = q.at[direction];
            const Point3 bulge = b - (a + (middle - from) / (to - from) * (c - a)),
                         normal = s[1]->normal;
            extent.bend = std::max(extent.bend, 4 * norm(bulge) / length);
            extent.turn = std::max(
                extent.turn,
                4 / length * (norm(normal) > 0 ? std::abs(dot(bulge, normal)) : norm(bulge)));
        }
        for (const auto& [i, j] : {std::pair{0, 1}, {1, 2}, {0, 2}}) {
            const Point3 m = s[i]->normal, n = s[j]->normal, way = s[j]->p - s[i]->p;
            if (!(norm(m) > 0 && norm(n) > 0)) continue;
            // The way from one to the other is at right angles to both normals, unless there are
            // waves between them that three places alone do not show.
            const double sine =
                norm(way) > shortest_
                    ? std::max(std::abs(dot(way, m)), std::abs(dot(way, n))) / norm(way)
                    : 0;
            extent.turn = std::max(extent.turn, std::max(norm(m - n), 2 * sine) - noiseOf(*s[i]) -
                                                    noiseOf(*s[j]));
        }
    }
    extent.bend = std::max(extent.bend, extent.turn);
    const auto place = [&](int k, int line) {
        const double at = q.at[direction][2 * k], other = q.at[1 - direction][2 * line];
        return direction == 0 ? placeOf(at, other) : placeOf(other, at);
    };
    for (const int line : {0, 1}) {
        const Vec2 side = place(1, line) - place(0, line);
        extent.width = std::max({extent.width, std::abs(side.x) * rules_.width / box_.x,
                                 std::abs(side.y) * rules_.height / box_.y});
    }
    return extent;
}

/// Both ends, and a place near the middle.
std::array<double, 3> Surveyor::placesBetween(double from, double to)
{
    return {from, from + nearMiddle_() * (to - from), to};
}

void Surveyor::lookAt(int t)
{
    const Triangle& tri = mesh_.flat.T[t];
    int first = 0;
    double shortest = std::numeric_limits<double>::infinity();
    for (int i = 0; i < 3; ++i) {
        const double side = norm(mesh_.flat.P[tri.v[prev(i)]] - mesh_.flat.P[tri.v[next(i)]]);
        if (side < shortest) {
            shortest = side;
            first = i;
        }
    }
    for (int k = 0; k < 3; ++k) {
        const int i = (first + k) % 3;
        corners_[k] = mesh_.flat.P[tri.v[i]];
        known_[k] = mesh_.spots[tri.v[i]];
        isPole_[k] = mesh_.isPoleAt(t, i);
    }
    // The point of an edge can be a little beside the surface. A pole is one place, though its
    // corners can differ by rounding.
    for (int k = 0; k < 3; ++k) known_[k].p = look(shape_, corners_[k], corners_).p;
    for (int k = 0; k < 3; ++k)
        if (isPole_[k]) known_[prev(k)].p = known_[next(k)].p;
    Piece all{{placesBetween(0, 1), placesBetween(0, 1)}, {}};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) all.spots[i][j] = spotAt(all.at[0][i], all.at[1][j]);
    ahead_.push_back(all);
    while (!ahead_.empty()) {
        const Piece q = ahead_.back();
        ahead_.pop_back();
        visit(q);
    }
}

/// Halves the piece.
void Surveyor::split(const Piece& q, int direction)
{
    const auto& [from, middle, to] = q.at[direction];
    for (const int half : {0, 1}) {
        Piece part = q;
        part.at[direction] = half == 0 ? placesBetween(from, middle) : placesBetween(middle, to);
        for (int k = 0; k < 3; ++k)
            for (int line = 0; line < 3; ++line) {
                const int i = direction == 0 ? k : line, j = direction == 0 ? line : k;
                part.spots[i][j] = k == 1 ? spotAt(part.at[0][i], part.at[1][j])
                                          : spot(q, direction, line, half + k / 2);
            }
        ahead_.push_back(part);
    }
}

/// The least and the greatest curvature in the four quarters of a piece: how much the surface turns
/// on the way through one of them, divided by the length of that way. 0 where it cannot be told.
std::array<double, 2> Surveyor::curvatureOf(const Piece& q) const
{
    double low = std::numeric_limits<double>::infinity(), high = 0;
    for (const int i : {0, 1})
        for (const int j : {0, 1}) {
            const Spot &a = q.spots[i][j], &b = q.spots[i + 1][j], &c = q.spots[i][j + 1],
                       &d = q.spots[i + 1][j + 1];
            // Along and across the quarter, between the middles of its sides.
            const auto along = [](Point3 from1, Point3 to1, Point3 from2, Point3 to2) {
                return 0.5 * (to1 + to2 - from1 - from2);
            };
            const Point3 x = along(a.p, b.p, c.p, d.p), y = along(a.p, c.p, b.p, d.p);
            const Metric way(x, y);
            const double width = way.G - way.F * way.F / way.E; // squared, at right angles to x
            double curvature = 0;
            const bool isKnown = norm(a.normal) > 0 && norm(b.normal) > 0 && norm(c.normal) > 0 &&
                                 norm(d.normal) > 0;
            if (isKnown && way.E > 0 && width > 1e-12 * way.E) {
                const Point3 n = along(a.normal, b.normal, c.normal, d.normal),
                             m = along(a.normal, c.normal, b.normal, d.normal);
                const double noise =
                    std::max({NOISE, noiseOf(a), noiseOf(b), noiseOf(c), noiseOf(d)});
                const auto speed = [&](Point3 turn, double length2) {
                    const double angle = norm(turn);
                    return std::max(0.0, 1 - noise / angle) / std::sqrt(length2) * turn;
                };
                const Metric turn(speed(n, way.E), speed(m - way.F / way.E * n, width));
                curvature = std::sqrt(0.5 * (turn.E + turn.G) +
                                      std::hypot(0.5 * (turn.E - turn.G), turn.F));
            }
            low = std::min(low, curvature);
            high = std::max(high, curvature);
        }
    return {low, high};
}

void Surveyor::visit(const Piece& q)
{
    double least = std::numeric_limits<double>::infinity(), greatest = 0;
    bool isAtTip = false; // there the surface turns as much as anywhere, however close one looks
    for (const auto& line : q.spots)
        for (const Spot& s : line) {
            least = std::min(least, s.h);
            greatest = std::max(greatest, s.h);
            isAtTip = isAtTip || s.isTip;
        }
    const double
        h = std::min(greatest, extent_),
        radius = rules_.leastRadius * std::min(least, extent_),
        // Almost flat pieces of such bends are longer. In shorter ones there is only noise.
        shortest = std::max(FLAT * radius, 10 * rules_.noise);
    const std::array<Extent, 2> extents{extentOf(q, 0), extentOf(q, 1)};
    const int longer = extents[0].length < extents[1].length,
              wider = extents[0].width < extents[1].width;
    const auto canBeHalved = [&](int i) {
        if (extents[i].length <= shortest) return false;
        if (extents[i].width < TINY)
            failAt(ErrorCode::SamplingFailed, "the surface jumps", q.spots[1][1].p);
        return true;
    };

    // Halve it until it is almost flat. The halves are not equal: three times 0.56 of 8 is 1.405.
    if (extents[wider].width > 1.41 && extents[longer].length > shortest) return split(q, wider);
    bool isCrease = false, isSharp = false; // the first can also be one of the (u, v) lines alone
    for (const int i : {longer, 1 - longer}) {
        if (extents[i].bend <= FLAT) continue;
        if (canBeHalved(i)) return split(q, i);
        isCrease = true;
        isSharp = isSharp || extents[i].turn > FLAT;
    }
    // The outer half is not at the tip, so it can tell how much the surface bends around it.
    const bool isWhole = q.at[longer][0] == 0 && q.at[longer][2] == 1;
    if (isAtTip && extents[longer].length > (isWhole ? shortest : h)) return split(q, longer);

    // How long may an edge be there?
    double most = h;
    if (!isCrease && !isAtTip) {
        const auto [low, high] = curvatureOf(q);
        most = rules_.maxTurn / high;
        if (most < h && high > 2 * low && extents[longer].length > most && canBeHalved(longer))
            return split(q, longer);
        isSharp = high * radius > 1;
    }
    if (isSharp) result.isComplete = false;
    add(q, most < h && !isSharp ? most : 0);
}

/// Adds the two triangles that a piece consists of, and how long edges may be there if that is less
/// than h.
void Surveyor::add(const Piece& q, double most)
{
    const Point3 a = q.spots[0][0].p, b = q.spots[2][0].p, c = q.spots[2][2].p, d = q.spots[0][2].p;
    const std::array<std::array<Point3, 3>, 2> both{{{a, b, c}, {a, c, d}}};
    double away = 0;
    if (most > 0)
        for (const auto& line : q.spots)
            for (const Spot& s : line)
                away = std::max(away, std::min(distance(s.p, both[0]), distance(s.p, both[1])));
    for (const std::array<Point3, 3>& t : both) {
        if (q.at[0][0] == 0 && t[2].x == a.x && t[2].y == a.y && t[2].z == a.z) continue;
        result.triangles.push_back(t);
        if (most > 0) result.bends.push_back({t, most, away});
    }
    if (result.triangles.size() > 2 * MOST_PIECES)
        failAt(ErrorCode::SamplingFailed, "the surface has far too many bends", q.spots[1][1].p);
}

} // namespace

Survey survey(const SurfaceMesh& mesh, const Shape& shape, const Sizes& sizes,
              const SurveyRules& rules)
{
    return Surveyor(mesh, shape, sizes, rules).result;
}

} // namespace adelaide::detail
