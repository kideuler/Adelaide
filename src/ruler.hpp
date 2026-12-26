// Measures curves along their length (docs/algorithm.md, section 3).
#pragma once

#include "middle.hpp"
#include "point3.hpp"
#include "sizes.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace adelaide::detail {

/// A table that tells how long a curve is up to a place on it. The curve is a function that turns
/// a parameter into a Point3. It is always the same one.
class Ruler {
public:
    /// Two looks at the same place on the curve can be so far from each other.
    explicit Ruler(double start, double noise = 0) : noise_(noise), u_{start}, s_{0} {}

    /// Extends the table to parameter `to`. The curve is smooth up to there.
    template <class Curve>
    void extend(const Curve& curve, double to, const Sizes& sizes)
    {
        const double from = u_.back();
        add(curve, stepBetween(curve, from, curve(from), to, curve(to)), sizes, 0);
    }

    /// The same for a part of the curve with constant speed that is known to be so long.
    void extend(double to, double length)
    {
        u_.push_back(to);
        s_.push_back(s_.back() + length);
    }

    double length() const { return s_.back(); }
    double lengthUpTo(double parameter) const { return interpolate(u_, s_, parameter); }
    double parameterAt(double length) const { return interpolate(s_, u_, length); }

    /// The entries of the table: parameters, and the length up to there.
    std::size_t size() const { return u_.size(); }
    double parameter(std::size_t k) const { return u_[k]; }
    double lengthAt(std::size_t k) const { return s_[k]; }

    /// How long the curve is from one place to another, and rather more than less. It would not do
    /// to subtract them: between two entries of the table they are not so exact, because the speed
    /// of the curve is not quite constant.
    template <class Curve>
    double lengthBetween(const Curve& curve, double from, double to) const
    {
        const double u = parameterAt(from), v = parameterAt(to);
        const auto part = [&](double a, double b) {
            const Point3 p = curve(a), q = curve(0.5 * (a + b)), r = curve(b);
            return 2 * (norm(q - p) + norm(r - q)) - norm(r - p);
        };
        const std::size_t first = std::upper_bound(u_.begin(), u_.end(), u) - u_.begin(),
                          end = std::lower_bound(u_.begin(), u_.end(), v) - u_.begin();
        if (first >= end) return part(u, v); // there is no entry between them
        return part(u, u_[first]) + (s_[end - 1] - s_[first]) + part(u_[end - 1], v);
    }

private:
    /// A step along the curve: its ends and a place near its middle, at this part of the way.
    struct Step {
        double from, to, part;
        Point3 a, b, c;

        double middle() const { return from + part * (to - from); }
        double length() const { return norm(b - a) + norm(c - b); }
    };

    template <class Curve>
    Step stepBetween(const Curve& curve, double from, Point3 a, double to, Point3 c)
    {
        Step step{from, to, nearMiddle_(), a, a, c};
        step.b = curve(step.middle());
        return step;
    }

    /// Whether the curve is not straight there, or its speed changes: between two entries of the
    /// table a place is wrong by about uneven / 8.
    bool isBent(const Step& s, double h) const
    {
        const double a = norm(s.b - s.a), b = norm(s.c - s.b), chord = norm(s.c - s.a),
                     bulge = norm(s.b - (s.a + s.part * (s.c - s.a))),
                     uneven = 0.5 * std::abs(a / s.part - b / (1 - s.part));
        return a + b > 1e-4 * h && bulge > 3 * noise_ &&
               (uneven > std::min(0.004 * h, 0.1 * (a + b)) || a + b > 1.0001 * chord);
    }

    /// Extends the table by a step. It is divided until both of its halves are straight: a single
    /// one can seem so by chance. But not all curves get straight, however small the steps are.
    /// They are not longer than h either, unless there would be more than about a thousand of them.
    template <class Curve>
    void add(const Curve& curve, const Step& step, const Sizes& sizes, int depth)
    {
        const double u = step.middle();
        const std::array<Step, 2> halves{stepBetween(curve, step.from, step.a, u, step.b),
                                         stepBetween(curve, u, step.b, step.to, step.c)};
        bool isCoarse = depth < 2;
        double bent = 0, pieces = 0;
        for (const Step& half : halves) {
            const double length = half.length();
            if (!(length <= HUGE_LENGTH)) continue;
            const double h = sizes(half.b);
            if (length >= MAX_PIECES * h) continue;
            pieces += length / h;
            bent += isBent(half, h);
            isCoarse = isCoarse || bent > 0 || (length > h && depth < 9);
        }
        if (isCoarse && depth < 19 && bent_ < 10000 + 100 * pieces_) {
            for (const Step& half : halves) add(curve, half, sizes, depth + 1);
            return;
        }
        bent_ += bent;
        pieces_ += pieces;
        for (const Step& half : halves) add(half);
    }

    /// Adds a step that is short enough. A piece of a curve is longer than its chord, by about the
    /// third power of its length. The chord of both pieces tells by how much.
    void add(const Step& s)
    {
        const double a = norm(s.b - s.a), b = norm(s.c - s.b), less = a + b - norm(s.c - s.a);
        const auto lengthOf = [&](double one, double other) {
            return one + std::min(1.0, one * one / (3 * other * (one + other))) * less;
        };
        const bool isMoving = a > 0 && b > 0;
        extend(s.middle(), isMoving ? lengthOf(a, b) : a);
        extend(s.to, isMoving ? lengthOf(b, a) : b);
    }

    static double interpolate(const std::vector<double>& x, const std::vector<double>& y, double at)
    {
        const std::size_t k = std::lower_bound(x.begin(), x.end(), at) - x.begin();
        if (k == 0) return y.front();
        if (k == x.size()) return y.back();
        return y[k - 1] + (y[k] - y[k - 1]) * (at - x[k - 1]) / (x[k] - x[k - 1]);
    }

    double noise_;
    std::vector<double> u_, s_; // parameters, and the length of the curve up to there
    double bent_ = 0;           // the number of the smallest steps that are not straight
    double pieces_ = 0;         // about how many pieces the curve will get
    NearMiddle nearMiddle_;
};

} // namespace adelaide::detail
