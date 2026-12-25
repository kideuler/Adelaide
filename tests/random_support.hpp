// Random input for tests that can run for as long as one likes.
//
// Each of them tries a fixed number of cases. To look for errors that are rarer than that, set
//     ADELAIDE_TEST_SECONDS   how long each test shall go on
//     ADELAIDE_TEST_CASE      the case to start with, 0 by default
// A failure tells the number of its case. With ADELAIDE_TEST_CASE alone, only that one is run.
#pragma once

#include "support.hpp"

#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>

namespace adelaide {

/// The numbers that a case is made of. They are the same on every machine.
class Random {
public:
    explicit Random(long number) : engine_(std::uint64_t(number)) {}

    /// 0, 1, ... or n - 1.
    int below(int n) { return int(engine_() % std::uint64_t(n)); }
    bool oneIn(int n) { return below(n) == 0; }
    double number(double low, double high)
    {
        return low + (high - low) * double(engine_() >> 11) * 0x1p-53;
    }
    /// Every order of magnitude is as likely as the others.
    double size(double low, double high) { return low * std::pow(high / low, number(0, 1)); }

    template <class T>
    const T& oneOf(const std::vector<T>& list)
    {
        return list[std::size_t(below(int(list.size())))];
    }
    template <class T>
    void shuffle(std::vector<T>& list)
    {
        for (int k = int(list.size()); k > 1; --k) std::swap(list[k - 1], list[below(k)]);
    }

private:
    std::mt19937_64 engine_;
};

/// Runs this for the numbers of one case after the other, and stops when one has failed.
template <class Case>
void runCases(long count, const Case& run)
{
    using Clock = std::chrono::steady_clock;
    const char *first = std::getenv("ADELAIDE_TEST_CASE"),
               *seconds = std::getenv("ADELAIDE_TEST_SECONDS");
    if (first && !seconds) count = 1;
    const auto end = Clock::now() + std::chrono::duration<double>(seconds ? std::atof(seconds) : 0);
    const long from = first ? std::atol(first) : 0;
    long k = 0;
    for (; seconds ? Clock::now() < end : k < count; ++k) {
        SCOPED_TRACE("ADELAIDE_TEST_CASE=" + std::to_string(from + k));
        Random random(from + k);
        try {
            run(random);
        } catch (const std::exception& e) {
            ADD_FAILURE() << e.what();
        }
        if (testing::Test::HasFailure()) return;
    }
    if (seconds) std::cout << k << " cases\n";
}

/// Where a plane shape is in space: moved, larger or smaller, and perhaps tilted.
class Placement {
public:
    explicit Placement(Random& random)
        : scale(random.oneIn(2) ? 1 : random.size(1e-5, 1e5)), isTilted_(random.oneIn(2)),
          x_(random.oneIn(2) ? 0 : random.number(-10, 10)),
          y_(random.oneIn(2) ? 0 : random.number(-10, 10))
    {}

    Point3 operator()(double x, double y) const
    {
        const Point3 p{scale * (x_ + x), scale * (y_ + y)};
        return isTilted_ ? tilt(p) : p;
    }
    Point3 operator()(Point3 p) const { return (*this)(p.x, p.y); }
    Point3 normal() const { return isTilted_ ? TILTED : Point3{0, 0, 1}; }

    const double scale;

private:
    const bool isTilted_;
    const double x_, y_;
};

} // namespace adelaide
