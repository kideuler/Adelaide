// Where to look at a curve or a surface (docs/algorithm.md, sections 3 and 11). If the places were
// evenly spaced, something that is repeated along a curve or all over a surface could be in step
// with them, and nobody would see it.
#pragma once

#include <random>

namespace adelaide::detail {

/// Place k of n + 1 places along a way, as a part of its length: 0 is where it starts and n where
/// it ends. They are closer to each other towards the end.
inline double spread(int k, int n)
{
    const double t = double(k) / n;
    return t * (1.3 - 0.3 * t);
}

/// Tells where to divide a step, as a part of its length: near the middle, but at another place
/// each time.
class NearMiddle {
public:
    double operator()() { return 0.44 + 0.12 * double(random_()) / double(random_.max()); }

private:
    std::minstd_rand random_; // the same numbers each time
};

} // namespace adelaide::detail
