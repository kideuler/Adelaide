// Measures curves along their length (docs/algorithm.md, section 3).
#pragma once

#include "point3.hpp"
#include "sizes.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace adelaide::detail {

/// A table that tells how long a curve is up to a place on it. The curve is a function that turns
/// a parameter into a Point3. It is always the same one.
class Ruler {
public:
    explicit Ruler(double start) : u_{start}, s_{0} {}

    /// Extends the table to parameter `to`. The curve is smooth up to there.
    template <class Curve>
    void extend(const Curve& curve, double to, const Sizes& sizes)
    {
        add(curve, curve(u_.back()), to, curve(to), sizes, 0);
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
            return lengthOf(curve(a), curve(0.5 * (a + b)), curve(b), 1);
        };
        const std::size_t first = std::upper_bound(u_.begin(), u_.end(), u) - u_.begin(),
                          end = std::lower_bound(u_.begin(), u_.end(), v) - u_.begin();
        if (first >= end) return part(u, v); // there is no entry between them
        return part(u, u_[first]) + (s_[end - 1] - s_[first]) + part(u_[end - 1], v);
    }

private:
    /// The length of a short curve through three points: that of the chords, and a bit more. With
    /// twice as many chords the error is about a quarter, so the sum would end at a third more.
    static double lengthOf(Point3 a, Point3 b, Point3 c, double more = 1.0 / 3)
    {
        const double two = norm(b - a) + norm(c - b);
        return two + more * (two - norm(c - a));
    }

    /// Extends the table to parameter u in steps so small that the curve is almost straight, and
    /// that its speed hardly changes: between two entries a place is wrong by |a - b| / 8. But not
    /// all curves get straight, however small the steps are.
    template <class Curve>
    void add(const Curve& curve, Point3 first, double u, Point3 last, const Sizes& sizes, int depth)
    {
        const double uMiddle = 0.5 * (u_.back() + u);
        const Point3 middle = curve(uMiddle);
        const double a = norm(middle - first), b = norm(last - middle);
        const bool isFinite = a + b <= HUGE_LENGTH;
        const double h = isFinite ? sizes(middle) : 1;
        const bool isUneven = std::abs(a - b) > std::min(0.004 * h, 0.1 * (a + b));
        const bool coarse = a + b > 1e-4 * h && a + b < MAX_PIECES * h &&
                            (isUneven || a + b > 1.0001 * norm(last - first));
        if (isFinite && (depth < 3 || (coarse && depth < 20 && bent_ < 10000))) {
            add(curve, first, uMiddle, middle, sizes, depth + 1);
            add(curve, middle, u, last, sizes, depth + 1);
        } else {
            if (coarse) ++bent_;
            const double longer = a + b > 0 ? lengthOf(first, middle, last) / (a + b) : 1;
            u_.push_back(uMiddle);
            s_.push_back(s_.back() + longer * a);
            u_.push_back(u);
            s_.push_back(s_.back() + longer * b);
        }
    }

    static double interpolate(const std::vector<double>& x, const std::vector<double>& y, double at)
    {
        const std::size_t k = std::lower_bound(x.begin(), x.end(), at) - x.begin();
        if (k == 0) return y.front();
        if (k == x.size()) return y.back();
        return y[k - 1] + (y[k] - y[k - 1]) * (at - x[k - 1]) / (x[k] - x[k - 1]);
    }

    std::vector<double> u_, s_; // parameters, and the length of the curve up to there
    int bent_ = 0;              // the number of the smallest steps that are not straight
};

} // namespace adelaide::detail
