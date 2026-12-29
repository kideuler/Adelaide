// How the caller can stop a run.
#include "solid_support.hpp"
#include "support.hpp"
#include "surface_support.hpp"

#include <atomic>
#include <chrono>
#include <functional>
#include <stdexcept>
#include <thread>

using namespace adelaide;

namespace {

using Clock = std::chrono::steady_clock;

double secondsSince(Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

Options stoppedBy(std::function<bool()> shouldStop)
{
    Options options;
    options.shouldStop = std::move(shouldStop);
    return options;
}

Mesh1D square() { return loops({box(0, 0, 1, 1)}, 1); }

/// Every function that can take long.
std::vector<std::function<void(const Options&)>> allFunctions()
{
    const Patch ball{sphere(), wholeSphere()};
    return {
        [](const Options& options) { triangulate(square(), 1, options); },
        [](const Options& options) { splitLongSegments(square(), 0.1, options); },
        [=](const Options& options) { triangulate(ball, 0.5, options); },
        [=](const Options& options) { triangulate(std::vector<Patch>{ball}, 0.5, options); },
        [](const Options& options) { splitLongEdges(block(), 0.5, options); },
        [](const Options& options) { tetrahedralize(block(), 1, options); },
    };
}

/// Meshes that take far longer than any test should.
std::vector<std::function<void(const Options&)>> longRuns()
{
    return {
        [](const Options& options) { triangulate(square(), 0.0005, options); },
        [](const Options& options) {
            triangulate(square(), [](Point3 p) { return 0.0005 + 0.0002 * p.x; }, options);
        },
        [](const Options& options) { triangulate(Patch{sphere(), wholeSphere()}, 0.002, options); },
        [](const Options& options) { tetrahedralize(block(), 0.01, options); },
    };
}

TEST(Stop, BeforeTheStart)
{
    for (const auto& function : allFunctions()) {
        int calls = 0;
        expectError(ErrorCode::Stopped, "shouldStop returned true", [&] {
            function(stoppedBy([&] {
                ++calls;
                return true;
            }));
        });
        EXPECT_EQ(calls, 1);
        function(stoppedBy([] { return false; })); // the next run knows nothing about that
        function({});
    }
}

TEST(Stop, WhatItThrowsIsPassedOn)
{
    struct Closed : std::exception {};
    for (const auto& function : allFunctions())
        EXPECT_THROW(function(stoppedBy([]() -> bool { throw Closed(); })), Closed);
    for (const auto& run : longRuns()) {
        int calls = 0;
        EXPECT_THROW(run(stoppedBy([&] { return ++calls < 3 ? false : throw Closed(); })), Closed);
    }
}

TEST(Stop, SoonAtAnyTime)
{
    for (const auto& run : longRuns())
        for (const double seconds : {0.15, 1.0}) {
            SCOPED_TRACE(seconds);
            const Clock::time_point start = Clock::now();
            expectError(ErrorCode::Stopped, "stopped",
                        [&] { run(stoppedBy([&] { return secondsSince(start) > seconds; })); });
            EXPECT_LT(secondsSince(start), seconds + 0.1 * PATIENCE);
        }
}

TEST(Stop, AskedTenTimesASecond)
{
    int calls = 0;
    const Clock::time_point start = Clock::now();
    const auto count = [&] {
        ++calls;
        return secondsSince(start) > 1.2;
    };
    expectError(ErrorCode::Stopped, "stopped", [&] { longRuns()[0](stoppedBy(count)); });
    EXPECT_LE(calls, 1 + 10 * secondsSince(start));
    EXPECT_GE(calls, 4); // more if the computer has nothing else to do
}

TEST(Stop, FromAnotherThread)
{
    std::atomic<bool> isOver{false};
    std::vector<std::thread> threads;
    std::atomic<int> stopped{0};
    for (const auto& run : longRuns())
        threads.emplace_back([&stopped, &isOver, run] {
            try {
                run(stoppedBy([&] { return isOver.load(); }));
            } catch (const Error& e) {
                stopped += e.code() == ErrorCode::Stopped;
            }
        });
    // One that nobody stops does not end with the others.
    const TriMesh expected = triangulate(square(), 0.01);
    std::this_thread::sleep_for(std::chrono::milliseconds(200));
    isOver = true;
    EXPECT_TRUE(isSame(triangulate(square(), 0.01), expected));
    for (std::thread& thread : threads) thread.join();
    EXPECT_EQ(stopped, int(threads.size()));
}

TEST(Stop, DoesNotChangeTheMesh)
{
    const Options options = stoppedBy([] { return false; });
    const SizeField h([](Point3 p) { return 0.005 + 0.01 * p.x; });
    EXPECT_TRUE(isSame(triangulate(square(), h, options), triangulate(square(), h)));
    EXPECT_TRUE(isSame(tetrahedralize(block(), 0.1, options), tetrahedralize(block(), 0.1)));
}

TEST(Stop, FunctionThatMeshesSomethingItself)
{
    // For example the events of a window: they can lead to a mesh, too. Nobody asks in there.
    int calls = 0;
    const auto shouldStop = [&] {
        ++calls;
        EXPECT_EQ(triangulate(square(), 1).triangles.size(), 2);
        EXPECT_FALSE(triangulate(square(), 0.005).triangles.empty());
        return calls == 3;
    };
    expectError(ErrorCode::Stopped, "stopped", [&] { longRuns()[0](stoppedBy(shouldStop)); });
    EXPECT_EQ(calls, 3);
}

TEST(Stop, SizesThatMeshSomethingThemselves)
{
    // If h uses the library, too, that ends with the rest.
    for (const auto& run : longRuns()) {
        const Clock::time_point start = Clock::now();
        const auto h = [&](Point3) {
            run({});
            return 0.5;
        };
        const Options options = stoppedBy([&] { return secondsSince(start) > 0.3; });
        expectError(ErrorCode::Stopped, "stopped", [&] { triangulate(square(), h, options); });
        EXPECT_LT(secondsSince(start), 0.3 + 0.1 * PATIENCE);
    }
}

} // namespace
