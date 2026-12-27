// Linear programs with few variables.
#include "program.hpp"

#include "random_support.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <optional>
#include <vector>

using namespace adelaide;
using namespace adelaide::detail;

namespace {

template <std::size_t N>
double product(const std::array<double, N>& a, const std::array<double, N>& x)
{
    double sum = 0;
    for (std::size_t i = 0; i < N; ++i) sum += a[i] * x[i];
    return sum;
}

/// How far x is outside of the worst of them. Not positive if it is inside of all.
template <std::size_t N>
double outside(const std::vector<HalfSpace<N>>& spaces, const std::array<double, N>& x)
{
    double most = -1e300;
    for (const auto& [a, b] : spaces) most = std::max(most, product(a, x) - b);
    return most;
}

/// Where the borders of N half spaces meet, if that is one point.
template <std::size_t N>
std::optional<std::array<double, N>> corner(std::array<HalfSpace<N>, N> rows)
{
    for (std::size_t i = 0; i < N; ++i) {
        std::size_t p = i;
        for (std::size_t j = i; j < N; ++j)
            if (std::abs(rows[j].a[i]) > std::abs(rows[p].a[i])) p = j;
        if (std::abs(rows[p].a[i]) < 1e-9) return std::nullopt;
        std::swap(rows[i], rows[p]);
        for (std::size_t j = 0; j < N; ++j) {
            if (j == i) continue;
            const double part = rows[j].a[i] / rows[i].a[i];
            for (std::size_t k = i; k < N; ++k) rows[j].a[k] -= part * rows[i].a[k];
            rows[j].b -= part * rows[i].b;
        }
    }
    std::array<double, N> x;
    for (std::size_t i = 0; i < N; ++i) x[i] = rows[i].b / rows[i].a[i];
    return x;
}

/// The best of all corners. The box must be among the half spaces.
template <std::size_t N>
double bestCorner(const std::vector<HalfSpace<N>>& spaces, const std::array<double, N>& c,
                  std::array<HalfSpace<N>, N>& chosen, std::size_t depth = 0, std::size_t from = 0)
{
    double best = -1e300;
    if (depth == N) {
        const auto x = corner(chosen);
        return x && outside(spaces, *x) < 1e-12 ? product(c, *x) : best;
    }
    for (std::size_t k = from; k < spaces.size(); ++k) {
        chosen[depth] = spaces[k];
        best = std::max(best, bestCorner(spaces, c, chosen, depth + 1, k + 1));
    }
    return best;
}

template <std::size_t N>
void compareWithAllCorners(int cases)
{
    int solved = 0;
    for (int i = 0; i < cases; ++i) {
        Random random(i);
        SCOPED_TRACE("case " + std::to_string(i));
        std::array<double, N> low, high, c, inside;
        for (std::size_t k = 0; k < N; ++k) {
            low[k] = -1;
            high[k] = 1;
            c[k] = random.number(-1, 1);
            inside[k] = random.number(-0.5, 0.5);
        }
        // Often there is hardly any room, or many borders go through one point, or twice the same.
        std::vector<HalfSpace<N>> spaces;
        const bool isTight = random.oneIn(3), hasTwins = random.oneIn(3);
        for (int k = 1 + random.below(10); k > 0; --k) {
            HalfSpace<N> h{};
            for (double& a : h.a) a = random.oneIn(5) ? 0 : random.number(-1, 1);
            h.a[std::size_t(random.below(int(N)))] = random.oneIn(2) ? 1 : -1;
            h.b = product(h.a, inside);
            if (isTight)
                h.b += random.oneIn(2) ? 0 : random.size(1e-10, 1);
            else
                h.b += random.number(-0.1, 0.7);
            spaces.push_back(h);
            if (hasTwins && random.oneIn(2)) spaces.push_back(h);
        }
        random.shuffle(spaces);
        const auto x = farthest<N>(spaces, spaces.size(), c, low, high);

        std::vector<HalfSpace<N>> all = spaces;
        for (std::size_t k = 0; k < N; ++k)
            for (const double sign : {1.0, -1.0}) {
                HalfSpace<N> h{};
                h.a[k] = sign;
                h.b = 1;
                all.push_back(h);
            }
        std::array<HalfSpace<N>, N> chosen{};
        const double best = bestCorner(all, c, chosen);
        if (best == -1e300) continue; // no point is in all of them
        ++solved;
        ASSERT_LT(outside(all, x), 1e-11);
        ASSERT_NEAR(product(c, x), best, 1e-9);
    }
    EXPECT_GT(solved, cases / 2);
}

TEST(LinearProgram, FindsTheBestCorner)
{
    compareWithAllCorners<1>(2000);
    compareWithAllCorners<2>(2000);
    compareWithAllCorners<3>(2000);
    compareWithAllCorners<4>(500);
}

TEST(LinearProgram, WithoutHalfSpacesItIsACornerOfTheBox)
{
    const auto x = farthest<3>({}, 0, {1, -1, 0}, {-2, -3, -4}, {5, 6, 7});
    EXPECT_EQ(x[0], 5);
    EXPECT_EQ(x[1], -3);
}

} // namespace
