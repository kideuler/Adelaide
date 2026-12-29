// Finds the lines that are close to another one.
#pragma once

#include "predicates.hpp"
#include "stop.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <tuple>
#include <vector>

namespace adelaide::detail {

/// All places that are at most `reach` away from the straight line between a and b.
struct Strip {
    Vec2 a, b;
    double reach = 0;
};

inline double norm(Vec2 a) { return std::sqrt(dot(a, a)); }

/// How far x is from the straight line between a and b.
inline double distance(Vec2 x, Vec2 a, Vec2 b)
{
    const Vec2 d = b - a, toX = x - a;
    const double all = dot(d, d);
    return norm(toX - (all > 0 ? std::clamp(dot(toX, d) / all, 0.0, 1.0) : 0) * d);
}

/// Whether the straight lines in the middle of two strips cross each other.
inline bool isAcross(const Strip& s, const Strip& t)
{
    const auto isDivided = [](const Strip& line, const Strip& by) {
        const double a = orient(by.a, by.b, line.a), b = orient(by.a, by.b, line.b);
        return (a > 0 && b < 0) || (a < 0 && b > 0);
    };
    return isDivided(s, t) && isDivided(t, s);
}

/// Whether two strips have a place in common, or almost.
inline bool areClose(const Strip& s, const Strip& t)
{
    const double length = norm(t.b - t.a), size = norm(s.b - s.a) + length,
                 reach = s.reach + t.reach + 1e-12 * size, away = distance(t.a, s.a, s.b);
    if (away <= reach) return true;
    if (away > reach + length) return false;
    return distance(t.b, s.a, s.b) <= reach || distance(s.a, t.a, t.b) <= reach ||
           distance(s.b, t.a, t.b) <= reach || isAcross(s, t);
}

/// A tree of strips. Each branch has one around all that is in it, and may divide into two. Strips
/// follow lines that run across the axes. Boxes around those overlap if the lines are close to each
/// other, as in a stack of thin layers.
class StripTree {
public:
    StripTree() = default;

    /// Sorts the things, so that the tree and later searches find neighbours in one place.
    /// stripOf(thing) is the strip of one of them.
    template <class Thing, class StripOf>
    StripTree(std::vector<Thing>& things, const StripOf& stripOf)
    {
        if (!things.empty()) grow(things, stripOf, 0, int(things.size()));
    }

    /// Calls test(k) for all things whose strips have a place in common with this one, and for a
    /// few others, until it returns true. May leave out those whose line is shorter than
    /// `shortest`.
    template <class Test>
    bool anyNear(const Strip& strip, const Test& test, double shortest = 0) const
    {
        return !branches_.empty() && anyNear(0, strip, test, shortest);
    }

private:
    struct Branch {
        Strip strip;
        double longest; // line in it
        int from, to;   // the things in it
        int second; // the second half, if it is divided, else 0. The first half is the next branch
    };

    template <class Thing, class StripOf>
    int grow(std::vector<Thing>& things, const StripOf& stripOf, int from, int to)
    {
        checkStop();
        // The ends in an order that does not depend on the direction of the line.
        const auto endsOf = [&](const Thing& thing) {
            const Strip s = stripOf(thing);
            return std::tie(s.a.x, s.a.y) < std::tie(s.b.x, s.b.y)
                       ? std::array<double, 4>{s.a.x, s.a.y, s.b.x, s.b.y}
                       : std::array<double, 4>{s.b.x, s.b.y, s.a.x, s.a.y};
        };
        std::array<double, 4> low = endsOf(things[from]), high = low;
        double reach = 0, longest = 0;
        for (int k = from; k < to; ++k) {
            const std::array<double, 4> ends = endsOf(things[k]);
            longest = std::max(longest, norm(Vec2{ends[2] - ends[0], ends[3] - ends[1]}));
            for (int i = 0; i < 4; ++i) {
                low[i] = std::min(low[i], ends[i]);
                high[i] = std::max(high[i], ends[i]);
            }
            reach = std::max(reach, stripOf(things[k]).reach);
        }
        std::array<double, 4> middle, size;
        for (int i = 0; i < 4; ++i) {
            middle[i] = 0.5 * (low[i] + high[i]);
            size[i] = high[i] - low[i];
        }
        // No line is farther from the one in the middle than its ends are.
        const double away =
            0.5 * std::max(std::hypot(size[0], size[1]), std::hypot(size[2], size[3]));
        const int branch = int(branches_.size());
        branches_.push_back(
            {{{middle[0], middle[1]}, {middle[2], middle[3]}, reach + away}, longest, from, to, 0});
        if (to - from <= 4) return branch;

        const auto widest = std::max_element(size.begin(), size.end()) - size.begin();
        const int half = (from + to) / 2;
        std::nth_element(
            things.begin() + from, things.begin() + half, things.begin() + to,
            [&](const Thing& a, const Thing& b) { return endsOf(a)[widest] < endsOf(b)[widest]; });
        grow(things, stripOf, from, half);
        const int second = grow(things, stripOf, half, to);
        branches_[branch].second = second;
        return branch;
    }

    template <class Test>
    bool anyNear(int k, const Strip& strip, const Test& test, double shortest) const
    {
        const Branch& branch = branches_[k];
        if (branch.longest < shortest || !areClose(branch.strip, strip)) return false;
        if (branch.second != 0)
            return anyNear(k + 1, strip, test, shortest) ||
                   anyNear(branch.second, strip, test, shortest);
        for (int i = branch.from; i < branch.to; ++i)
            if (test(i)) return true;
        return false;
    }

    std::vector<Branch> branches_;
};

} // namespace adelaide::detail
