// Lines on a surface, and how they are cut into pieces (docs/algorithm.md, section 11).
#pragma once

#include "sheet.hpp"
#include "sizes.hpp"

#include <functional>
#include <utility>
#include <vector>

namespace adelaide::detail {

/// A line on a surface from one place to another. at(s) is the point after a length s.
struct Line {
    std::function<Point3(double)> at;
    double from, to; ///< such lengths
    int start, end;  ///< the numbers of the places, see Place
};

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

/// Cuts lines into pieces of these sizes, and returns where the pieces of each line end: nowhere
/// for a line that would have more than 10 million. Where a line comes from a tip, the first piece
/// ends where a ring around the tip is at least 3 sizes long. Adds the places to `surprises` from
/// which h grows much faster than it seemed.
///
/// The pieces become straight. Where two lines are so close to each other that a piece of one would
/// cut across the other, they get points that are opposite to each other.
std::vector<std::vector<double>> divide(const std::vector<Line>& lines, const Sizes& sizes,
                                        const std::vector<Tip>& tips,
                                        std::vector<Sample>& surprises);

} // namespace adelaide::detail
