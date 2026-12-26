#include "survey.hpp"
#include "striptree.hpp"

#include <algorithm>
#include <cmath>

namespace adelaide::detail {
namespace {

/// How much a piece of the surface may turn that counts as flat, in radians.
constexpr double FLAT = 0.4;

class Surveyor {
public:
    Surveyor(const SurfaceMesh& mesh, const Shape& shape, const Sizes& sizes,
             const SurveyRules& rules);

    Survey result;

private:
    struct Corner {
        Vec2 x;
        Spot s;
    };
    struct Piece {
        std::array<Corner, 3> corners;
        std::array<bool, 3> isAtPole; ///< the sides

        const Corner& operator[](int i) const { return corners[i]; }
    };

    static double bendOf(const Corner& a, const Corner& b);
    double curvatureAt(const Piece& q, Vec2 x) const;
    double lengthOf(const Piece& q, int i) const;
    double widthOf(const Piece& q, int i) const;
    void split(const Piece& q, int i);
    void visit(const Piece& q);

    const Shape& shape_;
    const Sizes& sizes_;
    const SurveyRules& rules_;
    Vec2 box_;      // around the domain in the flat mesh
    double extent_; // its size. In space the surface is about as large.
    std::vector<Piece> ahead_;
};

Surveyor::Surveyor(const SurfaceMesh& mesh, const Shape& shape, const Sizes& sizes,
                   const SurveyRules& rules)
    : shape_(shape), sizes_(sizes), rules_(rules)
{
    const Cdt& flat = mesh.flat;
    Vec2 low = flat.P[flat.T[0].v[0]], high = low;
    std::vector<Corner> corners;
    for (std::size_t v = 0; v < flat.P.size(); ++v) {
        const Vec2 x = flat.P[v];
        corners.push_back({x, mesh.spots[v]});
        if (flat.v2t[v] == NONE) continue;
        low = {std::min(low.x, x.x), std::min(low.y, x.y)};
        high = {std::max(high.x, x.x), std::max(high.y, x.y)};
        corners.back().s.h = sizes(corners.back().s.p);
    }
    box_ = high - low;
    extent_ = norm(box_);
    for (int t = 0; t < int(flat.T.size()); ++t) {
        const auto& [a, b, c] = flat.T[t].v;
        ahead_.push_back({{corners[a], corners[b], corners[c]},
                          {mesh.isPoleAt(t, 0), mesh.isPoleAt(t, 1), mesh.isPoleAt(t, 2)}});
        while (!ahead_.empty()) {
            const Piece q = ahead_.back();
            ahead_.pop_back();
            visit(q);
        }
    }
}

/// How much the surface turns from a to b, in radians, about. It also counts if the speed changes.
double Surveyor::bendOf(const Corner& a, const Corner& b)
{
    // If the surface went on as it does at a or at b, the way between them would be:
    const Vec2 d = b.x - a.x;
    const Point3 atA = d.x * a.s.du + d.y * a.s.dv, atB = d.x * b.s.du + d.y * b.s.dv,
                 way = b.s.p - a.s.p;
    const double length = std::max({norm(atA), norm(atB), norm(way)});
    if (length == 0) return 0;
    const double bend = 2 * std::max(norm(way - atA), norm(way - atB)) / length;
    if (norm(a.s.normal) == 0 || norm(b.s.normal) == 0) return bend;
    return std::max(bend, norm(a.s.normal - b.s.normal));
}

/// The largest curvature at x, a place in the piece: how much the surface turns on a short way,
/// divided by the length of that. 0 if it cannot be told.
double Surveyor::curvatureAt(const Piece& q, Vec2 x) const
{
    const std::array<Vec2, 3> corners{q[0].x, q[1].x, q[2].x};
    const Spot here = look(shape_, x, corners);
    const Metric& m = here.metric;
    const double width = m.G - m.F * m.F / m.E;
    if (!(m.E > 0 && width > 0)) return 0;
    // Two short steps at right angles that stay in the piece: 2% of the radius of the circle in it.
    double around = 0;
    for (int i = 0; i < 3; ++i) around += std::sqrt(m.of(q[next(i)].x - q[i].x));
    const double area2 = std::abs(cross(q[1].x - q[0].x, q[2].x - q[0].x)) * std::sqrt(m.E * width);
    const double step = 0.02 * area2 / around;
    if (!(step > 1e-12 * around)) return 0;
    const Spot s = look(shape_, x, corners, {step / std::sqrt(m.E), 0}),
               t = look(shape_, x, corners, step / std::sqrt(width) * Vec2{-m.F / m.E, 1});
    if (norm(here.normal) == 0 || norm(s.normal) == 0 || norm(t.normal) == 0) return 0;
    const Metric turn(1 / step * (s.normal - here.normal), 1 / step * (t.normal - here.normal));
    return std::sqrt(0.5 * (turn.E + turn.G) + std::hypot(0.5 * (turn.E - turn.G), turn.F));
}

/// The length of side i on the surface, about: the greatest one that a corner tells. If the piece
/// is so thin that its sides are almost on one line, the longest side in the flat mesh is always
/// the longest one here, too. So if that is divided, the pieces do not get thinner and thinner.
double Surveyor::lengthOf(const Piece& q, int i) const
{
    const Vec2 side = q[prev(i)].x - q[next(i)].x;
    double length = 1e-3 * norm(side); // on the average the lengths there are those on the surface
    for (const Corner& corner : q.corners)
        length = std::max(length, std::sqrt(corner.s.metric.of(side)));
    return length;
}

/// How wide side i is in the flat mesh, compared to the parts of the box around the domain.
double Surveyor::widthOf(const Piece& q, int i) const
{
    const Vec2 side = q[prev(i)].x - q[next(i)].x;
    return std::max(std::abs(side.x) * rules_.width / box_.x,
                    std::abs(side.y) * rules_.height / box_.y);
}

/// Halves the piece at the middle of side i.
void Surveyor::split(const Piece& q, int i)
{
    const Corner &a = q[i], &b = q[next(i)], &c = q[prev(i)];
    const Vec2 x = 0.5 * (b.x + c.x);
    Corner middle{x, Spot(shape_(x, b.x - x, a.x - x))};
    if (q.isAtPole[i]) {
        middle.s.p = b.s.p;
        middle.s.normal = {};
        middle.s.isTip = b.s.isTip;
    }
    middle.s.h = sizes_(middle.s.p);
    ahead_.push_back({{a, b, middle}, {q.isAtPole[i], false, q.isAtPole[prev(i)]}});
    ahead_.push_back({{a, middle, c}, {q.isAtPole[i], q.isAtPole[next(i)], false}});
}

void Surveyor::visit(const Piece& q)
{
    std::array<double, 3> lengths;
    int longest = 0, widest = 0, bent = NONE; // the last one is the longest one of those that are
    bool isAtTip = false; // there the surface turns as much as anywhere, however close one looks
    for (int i = 0; i < 3; ++i) {
        lengths[i] = lengthOf(q, i);
        if (lengths[i] > lengths[longest]) longest = i;
        if (widthOf(q, i) > widthOf(q, widest)) widest = i;
        if (!q.isAtPole[i] && bendOf(q[next(i)], q[prev(i)]) > FLAT &&
            (bent == NONE || lengths[i] > lengths[bent]))
            bent = i;
        isAtTip = isAtTip || q[i].s.isTip;
    }
    const double length = lengths[longest];
    const auto [least, greatest] = std::minmax({q[0].s.h, q[1].s.h, q[2].s.h});
    const double h = std::min(greatest, extent_), finest = rules_.finest * std::min(least, extent_);

    // Divide it until it is almost flat. A long side can look straight only because the surface is
    // the same at both ends.
    const bool isSmall = length <= finest || widthOf(q, widest) < 1e-9;
    if (!isSmall && widthOf(q, widest) > 1 + 1e-9) return split(q, widest);
    bool isBent = bent != NONE;
    if (!isSmall && isBent && lengths[bent] > finest)
        return split(q, lengths[bent] < 0.5 * length ? bent : longest);
    const Vec2 middle = 1.0 / 3 * (q[0].x + q[1].x + q[2].x);
    if (!isBent) {
        const Spot s = look(shape_, middle, {q[0].x, q[1].x, q[2].x});
        const Point3 mean = 1.0 / 3 * (q[0].s.p + q[1].s.p + q[2].s.p);
        isBent = norm(s.p - mean) > 0.25 * FLAT * length;
        for (const Corner& corner : q.corners)
            if (norm(corner.s.normal) > 0 && norm(corner.s.normal - s.normal) > FLAT) isBent = true;
        if (!isSmall && isBent) return split(q, longest);
    }
    if (isAtTip && length > h) return split(q, longest);

    // How long may an edge be there?
    double most = h;
    if (!isBent && !isAtTip) {
        double high = curvatureAt(q, middle), low = high;
        if (high * h > rules_.maxTurn / 4)
            for (int i = 0; i < 3; ++i) {
                const double curvature = curvatureAt(q, 0.7 * q[i].x + 0.3 * middle);
                high = std::max(high, curvature);
                low = std::min(low, curvature);
            }
        most = rules_.maxTurn / high;
        if (most < h && high > 2 * low && length > most && !isSmall) return split(q, longest);
    }
    result.triangles.push_back({q[0].s.p, q[1].s.p, q[2].s.p});
    if (result.triangles.size() > 3000000)
        throw Error(ErrorCode::InvalidInput, "the surface has far too many bends");
    if (isBent || most < finest)
        result.isComplete = false;
    else if (most < h)
        result.bends.push_back({result.triangles.back(), most});
}

} // namespace

Survey survey(const SurfaceMesh& mesh, const Shape& shape, const Sizes& sizes,
              const SurveyRules& rules)
{
    return Surveyor(mesh, shape, sizes, rules).result;
}

} // namespace adelaide::detail
