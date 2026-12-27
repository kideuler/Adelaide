// Linear programs with few variables (docs/algorithm.md, section 12).
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace adelaide::detail {

/// All x with a[0]·x[0] + ... + a[N - 1]·x[N - 1] <= b. The largest a should be about 1.
template <std::size_t N>
struct HalfSpace {
    std::array<double, N> a;
    double b;
};

/// The point x that is farthest in direction c, of those that are in a box and in the first `count`
/// half spaces. The half spaces must be in random order. Then most of them have the best point so
/// far inside and change nothing. If one has not, the new best point is on its border, and that is
/// a problem with one variable less.
///
/// There should be such points. If there are none, or if they are so close together that rounding
/// errors hide them, the result is a little outside of some half spaces.
template <std::size_t N>
std::array<double, N> farthest(const std::vector<HalfSpace<N>>& spaces, std::size_t count,
                               const std::array<double, N>& c, const std::array<double, N>& low,
                               const std::array<double, N>& high)
{
    std::array<double, N> x;
    if constexpr (N == 1) {
        double from = low[0], to = high[0];
        for (std::size_t k = 0; k < count; ++k) {
            const auto& [a, b] = spaces[k];
            if (a[0] > 0) to = std::min(to, b / a[0]);
            if (a[0] < 0) from = std::max(from, b / a[0]);
        }
        if (from > to) from = to = 0.5 * (from + to);
        x[0] = c[0] < 0 ? from : to;
    } else {
        for (std::size_t i = 0; i < N; ++i) x[i] = c[i] < 0 ? low[i] : high[i];
        std::vector<HalfSpace<N - 1>> border;
        for (std::size_t k = 0; k < count; ++k) {
            const HalfSpace<N>& h = spaces[k];
            double beyond = -h.b, size = std::abs(h.b);
            for (std::size_t i = 0; i < N; ++i) {
                beyond += h.a[i] * x[i];
                size += std::abs(h.a[i] * x[i]);
            }
            if (!(beyond > 2e-15 * size)) continue;
            // On the border, one variable follows from the others.
            std::size_t p = 0;
            for (std::size_t i = 1; i < N; ++i)
                if (std::abs(h.a[i]) > std::abs(h.a[p])) p = i;
            const auto without = [&](const std::array<double, N>& a, double part) {
                std::array<double, N - 1> rest;
                for (std::size_t i = 0, j = 0; i < N; ++i)
                    if (i != p) rest[j++] = a[i] - part * h.a[i];
                return rest;
            };
            border.clear();
            const auto add = [&](const std::array<double, N>& a, double b) {
                const double part = a[p] / h.a[p];
                HalfSpace<N - 1> rest{without(a, part), b - part * h.b};
                double largest = 0;
                for (const double r : rest.a) largest = std::max(largest, std::abs(r));
                // If the two borders are parallel, there is nothing left but rounding errors.
                if (!(largest > 1e-14 * std::max(1.0, std::abs(part)))) return;
                for (double& r : rest.a) r /= largest;
                rest.b /= largest;
                border.push_back(rest);
            };
            for (std::size_t j = 0; j < k; ++j) add(spaces[j].a, spaces[j].b);
            std::array<double, N> unit{};
            unit[p] = 1;
            add(unit, high[p]);
            unit[p] = -1;
            add(unit, -low[p]);
            const auto y = farthest(border, border.size(), without(c, c[p] / h.a[p]),
                                    without(low, 0), without(high, 0));
            x[p] = h.b;
            for (std::size_t i = 0, j = 0; i < N; ++i)
                if (i != p) x[p] -= h.a[i] * (x[i] = y[j++]);
            x[p] /= h.a[p];
        }
    }
    return x;
}

} // namespace adelaide::detail
