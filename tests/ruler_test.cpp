// How long curves are up to places on them, compared with sums over very many short pieces.
#include "ruler.hpp"

#include <gtest/gtest.h>

#include <random>

using namespace adelaide;
using namespace adelaide::detail;

namespace {

/// Checks the table for a curve from 0 to 1. Returns how often it looked at the curve.
template <class Curve>
int checkLengths(const Curve& curve, double h, int pieces, double noise = 0)
{
    int looks = 0;
    const SizeField field(h);
    Ruler ruler(0, noise);
    ruler.extend([&](double t) { return ++looks, curve(t); }, 1, Sizes(field));

    std::vector<double> lengths{0};
    for (int k = 1; k <= pieces; ++k)
        lengths.push_back(lengths.back() +
                          norm(curve(double(k) / pieces) - curve(double(k - 1) / pieces)));
    EXPECT_NEAR(ruler.length() / lengths.back(), 1, 1e-3);
    double worst = 0;
    for (int k = 0; k <= pieces; k += pieces / 1000)
        worst = std::max(worst, std::abs(ruler.lengthUpTo(double(k) / pieces) - lengths[k]));
    EXPECT_LT(worst, std::max(0.01 * h, 1e-3 * lengths.back()));
    return looks;
}

} // namespace

TEST(Ruler, CurvesWithHardlyAnyBends)
{
    const auto line = [](double t) { return Point3{3 * t, 4 * t, 0}; };
    EXPECT_LT(checkLengths(line, 1, 10000), 50);
    const auto faster = [](double t) { return Point3{t + t * t, 0, 0}; };
    EXPECT_LT(checkLengths(faster, 0.1, 10000), 500);
    const auto circle = [](double t) { return Point3{std::cos(6 * t), std::sin(6 * t), 0}; };
    EXPECT_LT(checkLengths(circle, 0.1, 100000), 1000);
}

TEST(Ruler, Waves)
{
    // Three places on a wave can be on a straight line by chance. That happens often if there are
    // very many waves.
    for (const double count : {1, 12, 64, 160, 320, 640, 1600}) {
        SCOPED_TRACE(count);
        for (const double h : {0.3, 0.01}) {
            const auto wave = [=](double t) {
                return Point3{t, 0, 0.05 * std::cos(6.283185307179586 * count * t)};
            };
            EXPECT_LT(checkLengths(wave, h, 1000000), 1000 + 600 * count);
        }
    }
}

TEST(Ruler, CornersAndStops)
{
    const auto corner = [](double t) { return Point3{t, std::abs(t - 0.3), 0}; };
    EXPECT_LT(checkLengths(corner, 0.1, 100000), 500);
    const auto stop = [](double t) { return Point3{std::max(t, 0.6), 0, 0}; };
    EXPECT_LT(checkLengths(stop, 0.1, 100000), 500);
    const auto root = [](double t) { return Point3{std::sqrt(t), 0, 0}; };
    EXPECT_LT(checkLengths(root, 0.1, 1000000), 1000);
}

TEST(Ruler, Noise)
{
    // Noise must not make the curve longer, or take many looks.
    std::mt19937 random;
    const auto shake = [&] { return 1e-5 * (double(random()) / double(random.max()) - 0.5); };
    const auto line = [&](double t) { return Point3{t + shake(), shake(), shake()}; };
    EXPECT_LT(checkLengths(line, 0.1, 1000, 1e-5), 500);
}
