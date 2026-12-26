// Input at the limits: extreme numbers, strange shapes, hostile environments, and shapes that could
// take very long. Most of these went wrong once.
#include "support.hpp"
#include "surface_support.hpp"
#include "triangulate.hpp"

#include <cfenv>
#include <limits>
#include <new>
#include <random>

#if defined(__unix__) || defined(__APPLE__)
#include <pthread.h>
#endif

using namespace adelaide;

namespace {

constexpr double INF = std::numeric_limits<double>::infinity();
constexpr double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();

Mesh1D square(double h) { return loops({box(0, 0, 1, 1)}, h); }

// ---- Numbers ----

TEST(Limits, FarTooSmallSizesAreToldInWords)
{
    const auto run = [](double h) { return [h] { triangulate(square(1), h); }; };
    expectError(ErrorCode::InvalidInput, "would have about 2.4e+10 triangles", run(1e-5));
    expectError(ErrorCode::InvalidInput, "would have about 2.4e+60 triangles", run(1e-30));
    const auto split = [](double h) { return [h] { splitLongSegments(square(1), h); }; };
    expectError(ErrorCode::InvalidInput, "would have about 4e+12 segments", split(1e-12));
    expectError(ErrorCode::InvalidInput, "into more than 10 million pieces", split(5e-8));
}

TEST(Limits, FarTooSmallSizesAreToldEarly)
{
    // Before the hundreds of thousands of segments are triangulated.
    const Mesh1D boundary = square(1e-5);
    const double early = secondsOf([&] {
        expectError(ErrorCode::InvalidInput, "h is too small",
                    [&] { triangulate(boundary, 1e-5); });
    });
    EXPECT_LT(early, 0.2 * secondsOf([&] { triangulate(boundary, 1); }));
}

TEST(Limits, FarTooSmallSizesInASmallPart)
{
    // Nearly all of the billions of triangles would be in a small part of the domain, so places all
    // over that do not tell. To count the triangles would take a minute or more.
    const auto check = [](const std::string& where, const SizeField& h) {
        SCOPED_TRACE(where);
        const double time = secondsOf([&] {
            expectError(ErrorCode::InvalidInput, "far too many triangles",
                        [&] { splitLongSegments(square(1), h); });
        });
        EXPECT_LT(time, 0.5 * PATIENCE);
    };
    check("in a corner", [](Point3 p) { return length(p, {}) < 0.01 ? 1e-7 : 0.1; });
    check("inside", [](Point3 p) { return length(p, {0.4, 0.3}) < 0.05 ? 1e-7 : 0.1; });
    check("on a line", [](Point3 p) { return std::max(1e-9, 0.3 * std::abs(p.y - 0.3)); });
    // Only the cuts of the side find this one. Then there are 200 000 points in it, and each of the
    // triangles between them has a small part of it.
    check("on a side", [](Point3 p) { return length(p, {0.55, 0}) < 0.0005 ? 5e-9 : 0.1; });
    // Here the rest has nearly too many triangles, too.
    check("far from there", [](Point3 p) {
        return length(p, {0.8, 0.3}) < 0.1 ? 1e-7 : p.x < 0.5 ? 7e-5 : 0.1;
    });
}

TEST(Limits, FarTooSmallSizesThatOnlyTheFrontFinds)
{
    // Usually h is looked at everywhere before, but a small spot can be missed. When the front gets
    // there, it must not go on for ever.
    double least = 1e-3;
    const SizeField h = [&](Point3 p) { return length(p, {0.4, 0.3}) < 0.1 ? least : 0.1; };
    const detail::Sizes nothingIsKnown(h);
    const Mesh1D boundary = square(0.1);
    const TriMesh mesh = detail::triangulate(boundary, nothingIsKnown, {});
    checkMesh(boundary, mesh, 1, 1);
    checkSizes(mesh, 0.3); // as if the spot had been found before
    EXPECT_NEAR(double(mesh.triangles.size()), 80000, 8000);
    least = 1e-9;
    expectError(ErrorCode::InvalidInput, "far too many triangles",
                [&] { detail::triangulate(boundary, nothingIsKnown, {}); });
}

TEST(Limits, SpotsThatOnlyTheCutsOfAnEdgeFind)
{
    // To cut an edge, h is looked at more closely than elsewhere. What shows there must count for
    // the rest, too. Otherwise the edge gets far too many points and a row of needles.
    Mesh1D corners;
    addLoop(corners, box(0, 0, 1, 1));
    for (const double r : {0.01, 0.002, 0.0005}) {
        SCOPED_TRACE(r);
        const auto h = [&](Point3 p) { return length(p, {0.3, 0}) < r ? 0.05 * r : 0.1; };
        const Mesh1D boundary = splitLongSegments(corners, h);
        EXPECT_LT(boundary.segments.size(), 140);
        const TriMesh mesh = triangulate(boundary, h);
        checkMesh(boundary, mesh, 1, 1);
        checkSizes(mesh, 0.3);
    }
}

TEST(Limits, SpotsOnOpenLines)
{
    // There is nothing to triangulate here, but the pieces must not grow too fast either.
    const auto h = [](Point3 p) { return length(p, {0.3, 0}) < 0.0005 ? 2.5e-5 : 0.1; };
    const Mesh1D line = splitLongSegments({{{0, 0}, {1, 0}}, {{0, 1}}}, h);
    EXPECT_LT(line.segments.size(), 110);
    double last = 0.1;
    for (const Segment& s : line.segments) {
        const double piece = length(line.points[s.a], line.points[s.b]);
        EXPECT_LT(std::max(piece, last) / std::min(piece, last), 2) << line.points[s.a].x;
        last = piece;
    }
}

TEST(Limits, RangeOfNumbers)
{
    const Mesh1D boundary = square(1);
    for (const double h : {0.0, -1.0, 1e31, 1e-31, INF, NOT_A_NUMBER})
        expectError(ErrorCode::InvalidInput, "h must be between 1e-30 and 1e30",
                    [&] { triangulate(boundary, h); });
    Mesh1D far = boundary;
    for (const double x : {1e31, INF, NOT_A_NUMBER}) {
        far.points[2].x = x;
        expectError(ErrorCode::InvalidInput, "not a number up to 1e30",
                    [&] { triangulate(far, 1); });
        expectError(ErrorCode::InvalidInput, "not a number up to 1e30",
                    [&] { splitLongSegments(far, 1); });
    }
    for (const double scale : {1e-29, 1e29}) {
        const Mesh1D shape = loops({box(0, 0, scale, scale)}, 0.1 * scale);
        checkMesh(shape, triangulate(shape, 0.1 * scale), scale * scale, 1);
    }
}

TEST(Limits, ShapesFarSmallerThanTheSize)
{
    for (int k = 0; k <= 320; ++k) {
        SCOPED_TRACE(k);
        const double s = std::pow(10, -k);
        Mesh1D triangle;
        addLoop(triangle, {{0, 0}, {s, 0}, {0, s}});
        for (const Mesh1D& shape : {triangle, tilt(triangle)}) {
            const auto run = [&](const SizeField& h) { return triangulate(shape, h); };
            for (const SizeField& h : {SizeField(1), SizeField([](Point3) { return 1; })}) {
                if (k < 30)
                    EXPECT_EQ(run(h).triangles.size(), 1);
                else if (k > 30)
                    expectError(ErrorCode::WrongLoops, "encloses no area", [&] { run(h); });
            }
        }
    }
}

TEST(Limits, SmallShapesFarFromTheOrigin)
{
    // Points closer than 1e-12 times the coordinates are one. That can be all of them.
    for (const double x : {1.0, 1e6, 1e20}) {
        for (const double size : {1e-9, 3e-12, 3e-13, 3e-15, 1e-20}) {
            SCOPED_TRACE(size);
            const double y = 0.5 * x, s = size * x;
            Mesh1D triangle;
            addLoop(triangle, {{x, y}, {x + s, y}, {x, y + s}});
            for (const Mesh1D& shape : {triangle, tilt(triangle)}) {
                if (size > 1e-12)
                    EXPECT_EQ(triangulate(shape, 0.1 * x).triangles.size(), 1);
                else
                    expectError(ErrorCode::WrongLoops, "encloses no area: it is a point",
                                [&] { triangulate(shape, 0.1 * x); });
            }
        }
    }
}

TEST(Limits, FunctionsInShapesAsSmallAsTheRoundingErrors)
{
    // The points of the disk are only a few of the possible numbers apart. So there may be no
    // place between two of them, however closely one looks. There may be an error.
    const double x = 1e9;
    for (const double r : {1e-15, 2e-15, 3e-15, 5e-15, 1e-14, 1e-13}) {
        for (int n = 3; n <= 30; ++n) {
            Mesh1D disk;
            for (const Point3& p : circle(0, 0, r, n))
                disk.points.push_back({x * (0.3 + p.x), x * (1 + p.y), 0});
            for (int k = 0; k < n; ++k) disk.segments.push_back({k, (k + 1) % n});
            for (const Mesh1D& shape : {disk, tilt(disk)}) {
                try {
                    const TriMesh mesh = triangulate(shape, [&](Point3) { return 1.1e-12 * x; });
                    EXPECT_LT(areaOf(mesh), 100 * r * r * x * x);
                } catch (const Error&) {
                }
            }
        }
    }
}

TEST(Limits, FunctionsThatAreNotPositive)
{
    const auto message = [](const SizeField& h, const std::string& text) {
        expectError(ErrorCode::InvalidInput, text, [&] { splitLongSegments(square(1), h); });
        expectError(ErrorCode::InvalidInput, text, [&] { triangulate(square(1), h); });
    };
    message([](Point3 p) { return p.x - 0.3; }, "h must be positive, but is -0.3 at (0, 0, 0)");
    message([](Point3 p) { return 1 - p.x; }, "h must be positive, but is 0 at (1, 0, 0)");
    message([](Point3) { return 0; }, "h must be positive, but is 0 at (");
    message([](Point3) { return NOT_A_NUMBER; }, "h must be positive, but is nan at (");
    message([](Point3) { return 1e-40; }, "h is too small: 1e-40 at (");
}

TEST(Limits, AnyNumberOfSmoothingSweeps)
{
    const Mesh1D boundary = loops({circle(0, 0, 1, 12)}, 0.1);
    Options options;
    for (const int sweeps :
         {std::numeric_limits<int>::min(), -1, std::numeric_limits<int>::max()}) {
        options.smoothingSweeps = sweeps; // the last one must not take for ever
        TriMesh mesh;
        EXPECT_LT(secondsOf([&] { mesh = triangulate(boundary, 0.1, options); }), PATIENCE);
        checkMesh(boundary, mesh, polygonArea(12, 1), 1);
    }
}

TEST(Limits, AnyNormal)
{
    const Mesh1D boundary = square(0.2);
    Options options;
    for (const double length : {1e-300, 1.0, 1e300}) {
        options.normal = {0, 0, length};
        checkMesh(boundary, triangulate(boundary, 0.2, options), 1, 1);
        options.normal = {0, 0, -length};
        expectError(ErrorCode::WrongLoops, "the wrong way about the normal",
                    [&] { triangulate(boundary, 0.2, options); });
    }
    for (const Interior rule : {Interior::Left, Interior::EvenOdd}) {
        options.interior = rule;
        for (const double x : {INF, NOT_A_NUMBER}) {
            options.normal = {0, x, 1};
            expectError(ErrorCode::InvalidInput, "normal is not finite",
                        [&] { triangulate(boundary, 0.2, options); });
        }
        options.normal = {1, 2, 0};
        expectError(ErrorCode::InvalidInput, "normal lies in the plane",
                    [&] { triangulate(boundary, 0.2, options); });
    }
}

TEST(Limits, AnyPlaneTolerance)
{
    Mesh1D bent = square(0.5);
    bent.points[0].z = 0.1;
    Options options;
    options.planeTolerance = INF;
    EXPECT_NO_THROW(triangulate(bent, 0.5, options));
    for (const double tolerance : {-1.0, NOT_A_NUMBER}) {
        options.planeTolerance = tolerance;
        expectError(ErrorCode::InvalidInput, "planeTolerance must be 0 or more",
                    [&] { triangulate(bent, 0.5, options); });
    }
}

TEST(Limits, SizesCloseToTheRoundingErrors)
{
    // The numbers next to x are 1e-16 x away. No point can be closer to its neighbour.
    for (const double x : {1.0, 1e6}) {
        for (const double h : {2e-14, 3e-15, 1e-15, 3e-16, 1e-16, 1e-17}) {
            SCOPED_TRACE(h);
            const double r = std::max(3 * h, 1e-15);
            Mesh1D disk;
            for (const Point3& p : circle(0, 0, r, 20))
                disk.points.push_back({x * (1 + p.x), x * p.y, 0});
            for (int k = 0; k < 20; ++k) disk.segments.push_back({k, (k + 1) % 20});
            if (h > 2e-15)
                EXPECT_NEAR(areaOf(triangulate(disk, h * x)), PI * r * r * x * x,
                            0.1 * r * r * x * x);
            else
                expectError(ErrorCode::InvalidInput, "too small for coordinates as large as these",
                            [&] { triangulate(disk, h * x); });
        }
    }
}

TEST(Limits, FarFromTheOrigin)
{
    // The coordinates are rounded to steps of 0.016. In the plane z = 1e14 that does no harm.
    Mesh1D flat = square(0.1);
    for (Point3& p : flat.points) p.z = 1e14;
    checkMesh(flat, triangulate(flat, 0.1), 1, 1);
    checkMesh(flat, triangulate(flat, [](Point3) { return 0.1; }), 1, 1);
    Mesh1D tilted = tilt(square(0.1));
    for (Point3& p : tilted.points) p = {p.x + 1e14, p.y - 1e14, p.z + 1e14};
    expectError(ErrorCode::InvalidInput, "too small for coordinates as large as these",
                [&] { triangulate(tilted, 0.1); });
}

TEST(Limits, ManyPointsThatAreAlmostInOnePlace)
{
    // Neighbours are closer to each other than 1e-12 times the coordinates. Some may become one
    // point, but not all of them.
    const double x = 1e6, r = 3e-3;
    Mesh1D disk;
    addLoop(disk, circle(x, 0, r, 40000));
    const TriMesh mesh = triangulate(disk, 2e-3);
    checkMesh(disk, mesh, areaOf(mesh), 1);
    EXPECT_NEAR(areaOf(mesh), PI * r * r, 1e-3 * PI * r * r);
}

// ---- Shapes ----

TEST(Shapes, LoopsThatEncloseNothing)
{
    // Twice the same square: with Interior::EvenOdd all is outside.
    const Mesh1D twice = loops({box(0, 0, 1, 1), box(0, 0, 1, 1)}, 0.5);
    Options evenOdd;
    evenOdd.interior = Interior::EvenOdd;
    // There and back: both are gone.
    const Mesh1D gone = loops({box(0, 0, 1, 1), reversed(box(0, 0, 1, 1))}, 0.5);
    for (const bool isTilted : {false, true}) {
        expectError(ErrorCode::WrongLoops, "do not enclose a domain",
                    [&] { triangulate(isTilted ? tilt(twice) : twice, 0.5, evenOdd); });
        expectError(ErrorCode::WrongLoops, "do not enclose a domain",
                    [&] { triangulate(isTilted ? tilt(gone) : gone, 0.5); });
    }
}

TEST(Shapes, FigureEight)
{
    // Its halves cancel each other, but what is wrong is the crossing.
    const Mesh1D eight = loops({{{0, 0}, {1, 1}, {1, 0}, {0, 1}}}, 2);
    for (const Mesh1D& boundary : {eight, tilt(eight)})
        expectError(ErrorCode::Crossing, "crosses", [&] { triangulate(boundary, 1); });
}

TEST(Shapes, NewPointsStayOffTheSegments)
{
    // Segments longer than h. The best place for a new point is right on one of them, and in a
    // slanted plane rounding decides on which side.
    const std::vector<Point3> wedge{{0, 0}, {2, 0}, {0, 2}};
    const std::vector<Point3> hook{{0, 0}, {4, 0}, {4, 2}, {2, 2}, {2, 4}, {0, 4}};
    Options options;
    options.smoothingSweeps = 0;
    for (const auto& [points, area] : {std::pair(wedge, 2.0), std::pair(hook, 12.0)}) {
        const Mesh1D boundary = tilt(loops({points}, 10));
        for (const double h : {std::sqrt(3), 1.5, 1.0, 0.5, 0.106}) {
            const TriMesh mesh = triangulate(boundary, h, options);
            checkMesh(boundary, mesh, area, 1, TILTED);
            for (std::size_t v = points.size(); v < mesh.points.size(); ++v)
                for (const Segment& s : mesh.segments) {
                    const Point3 a = mesh.points[s.a], b = mesh.points[s.b], p = mesh.points[v];
                    ASSERT_GT(length(a, p) + length(p, b), length(a, b) + 0.01 * h * h);
                }
        }
    }
}

TEST(Shapes, EveryCrossingIsReported)
{
    // Edge 9 crosses edges 1 to 5, and those that are found first must not hide the others.
    Mesh1D boundary = loops({box(-1, -1, 6, 2)}, 10);
    for (int k = 1; k <= 5; ++k)
        addInterface(boundary, {{double(k), 0}, {double(k), 1}}, 0, 0, false, k);
    addInterface(boundary, {{0, 0.4}, {5.5, 0.6}}, 0, 0, false, 9);
    addInterface(boundary, {{0, 0.6}, {5.5, 0.3}}, 0, 0, false, 8);
    try {
        triangulate(boundary, 10);
        FAIL();
    } catch (const Error& e) {
        EXPECT_EQ(e.code(), ErrorCode::Crossing);
        std::multiset<int> edges(e.edges().begin(), e.edges().end());
        EXPECT_EQ(edges.size(), 22u) << e.what();
        for (int k = 1; k <= 5; ++k) EXPECT_EQ(edges.count(k), 2u) << k;
        EXPECT_EQ(edges.count(8), 6u);
        EXPECT_EQ(edges.count(9), 6u);
    }
}

TEST(Interpolate, TrianglesWithoutArea)
{
    // Two corners in one place, all three, or all on a line.
    TriMesh mesh;
    mesh.points = {{0, 0}, {1, 0}, {0, 0}, {1, 0}, {2, 0}};
    const std::vector<double> values{1, 2, 1, 2, 3};
    const auto check = [&](std::array<int, 3> triangle, Point3 p, double expected) {
        mesh.triangles = {triangle};
        EXPECT_NEAR(interpolate(mesh, values)(p), expected, 1e-12);
    };
    for (const std::array<int, 3>& t : {std::array{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {0, 1, 3}}) {
        check(t, {0.25, 0}, 1.25);
        check(t, {0.25, 7}, 1.25);
        check(t, {-1, 0}, 1);
        check(t, {5, 0}, 2);
    }
    check({0, 2, 0}, {3, 4}, 1);
    check({0, 1, 4}, {1.5, 1}, 2.5);
    check({0, 4, 1}, {9, 0}, 3);
}

// ---- Environments ----

/// What a program may do with the library.
std::vector<std::function<TriMesh()>> uses()
{
    const Mesh1D shape = tilt(loops({box(0, 0, 2, 1), reversed(circle(0.6, 0.5, 0.3, 16))}, 0.1));
    Mesh1D odd = shape; // with a point that is there twice, and a segment between the two
    odd.points.push_back(odd.points[0]);
    odd.segments[0].a = int(odd.points.size()) - 1;
    odd.segments.push_back({0, odd.segments[0].a});
    SizeField size = [](Point3 p) { return p.x < 0.1 ? 0.05 : INF; };
    size.maxGrowth = INF;
    return {
        [=] { return triangulate(odd, 0.1); },
        [=] { return triangulate(splitLongSegments(shape, size), size); },
        [=] {
            const TriMesh coarse = triangulate(shape, 0.1);
            const SizeField h =
                interpolate(coarse, std::vector<double>(coarse.points.size(), 0.06));
            return triangulate(splitLongSegments(shape, h), h);
        },
        [=] {
            const Patch ball{sphere(), wholeSphere()};
            const TriMesh coarse = triangulate(ball, 0.8);
            return triangulate(ball,
                               interpolate(coarse, std::vector<double>(coarse.points.size(), 0.5)));
        },
        [=] { // a cup: its bottom has a pole in the middle, and its wall a line
            const Mesh1D wall = withLine(rectangle(0, 2 * PI, 0, 1), {{1, 0, 0}, {2, 1, 0}});
            return triangulate({{cylinder(), wall, 1}, {disk(), rectangle(0, 2 * PI, 0, 1), 2}},
                               [](Point3 p) { return 0.3 + 0.2 * p.z; });
        },
    };
}

TEST(Environment, OtherRoundingModes)
{
    for (const auto& use : uses()) {
        const TriMesh expected = use();
        for (const int mode : {FE_UPWARD, FE_DOWNWARD, FE_TOWARDZERO}) {
            std::fesetround(mode);
            const TriMesh mesh = use();
            EXPECT_THROW(triangulate(Mesh1D{}, 1), Error);
            const int after = std::fegetround();
            std::fesetround(FE_TONEAREST);
            EXPECT_EQ(after, mode);
            EXPECT_TRUE(isSame(mesh, expected));
        }
    }
}

#ifdef __GLIBC__
TEST(Environment, FloatingPointTraps)
{
    // As in programs that call OSD::SetSignal of Open CASCADE.
    constexpr int TRAPS = FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW;
    if (feenableexcept(TRAPS) < 0) GTEST_SKIP() << "this processor cannot do that";
    fedisableexcept(TRAPS);
    for (const auto& use : uses()) {
        const TriMesh expected = use();
        std::feclearexcept(FE_ALL_EXCEPT);
        feenableexcept(TRAPS);
        const TriMesh mesh = use();
        EXPECT_THROW(triangulate(square(1), NOT_A_NUMBER), Error);
        EXPECT_THROW(triangulate(square(1), [](Point3) { return NOT_A_NUMBER; }), Error);
        const int after = fedisableexcept(TRAPS);
        EXPECT_EQ(after, TRAPS);
        EXPECT_TRUE(isSame(mesh, expected));
    }
}
#endif

TEST(Environment, TooLittleMemory)
{
    // Whichever allocation fails, that is what the caller must be told, and nothing may leak.
    for (const auto& use : uses()) {
        const TriMesh expected = use();
        int failures = 0;
        for (long n = 0; n >= 0; n += 1 + n / 50) {
            allocationsLeft = n;
            try {
                const TriMesh mesh = use();
                allocationsLeft = -1;
                EXPECT_TRUE(isSame(mesh, expected));
                break;
            } catch (const std::bad_alloc&) {
                allocationsLeft = -1;
                ++failures;
            }
        }
#ifdef __GLIBC__ // elsewhere a shared library may use another operator new
        EXPECT_GT(failures, 50);
#endif
    }
}

TEST(Environment, SeveralThreads)
{
    for (const auto& use : uses()) checkThreads(use); // they share the input
}

#if defined(__unix__) || defined(__APPLE__)
TEST(Environment, SmallStack)
{
    // Threads get 512 KB on macOS and 128 KB with musl. However large the mesh is, about 50 KB are
    // enough.
    std::function<void()> run = [] {
        for (const auto& use : uses()) use();
        EXPECT_GT(triangulate(square(0.01), 0.01).triangles.size(), 20000);
        std::vector<Point3> star = circle(0, 0, 1, 5000);
        for (std::size_t k = 0; k < star.size(); k += 2) star[k] = {star[k].x / 9, star[k].y / 9};
        EXPECT_EQ(triangulate(loops({star}, 10), 10).triangles.size(), star.size() - 2);
    };
    pthread_attr_t attributes;
    pthread_attr_init(&attributes);
    ASSERT_EQ(pthread_attr_setstacksize(&attributes, 128 * 1024), 0);
    const auto start = [](void* p) -> void* {
        (*static_cast<std::function<void()>*>(p))();
        return nullptr;
    };
    pthread_t thread;
    ASSERT_EQ(pthread_create(&thread, &attributes, start, &run), 0);
    pthread_join(thread, nullptr);
    pthread_attr_destroy(&attributes);
}
#endif

// ---- Shapes that could take very long ----

/// The area on the left of a loop.
double areaOf(const std::vector<Point3>& loop)
{
    double area = 0;
    for (std::size_t k = 0; k < loop.size(); ++k) {
        const Point3 a = loop[k], b = loop[(k + 1) % loop.size()];
        area += 0.5 * (a.x * b.y - a.y * b.x);
    }
    return area;
}

void expectFast(const Mesh1D& boundary, double h, double area)
{
    TriMesh mesh;
    EXPECT_LT(secondsOf([&] { mesh = triangulate(boundary, h); }), PATIENCE);
    EXPECT_NEAR(areas(mesh)[0], area, 1e-9 * area);
}

TEST(Speed, ManySegmentsInOnePoint)
{
    const int n = 60000;
    Mesh1D wheel, brush; // with and without a rim
    addLoop(wheel, circle(0, 0, 1, n));
    addLoop(brush, box(-2, -2, 2, 2));
    brush.points.push_back({});
    for (const Point3& p : circle(0, 0, 1, n)) brush.points.push_back(p);
    wheel.points.push_back({});
    for (int k = 0; k < n; ++k) {
        wheel.segments.push_back({n, k, 1, 0});
        brush.segments.push_back({4, 5 + k, 1, 0});
    }
    expectFast(wheel, 10, polygonArea(n, 1));
    expectFast(brush, 10, 16);
}

TEST(Speed, SegmentAcrossManyEdges)
{
    // A line that all but touches an arc: it crosses what joins the points of the arc.
    const int n = 100000;
    std::vector<Point3> points;
    for (int k = 0; k <= n; ++k) {
        const double x = -1 + 2.0 * k / n;
        points.push_back({x, -0.3 * x * x});
    }
    points.insert(points.end(), {{1, 1}, {-1, 1}});
    Mesh1D boundary;
    addLoop(boundary, points);
    addInterface(boundary, {{-0.9, 1e-7}, {0.9, 1e-7}}, 0, 0);
    expectFast(boundary, 1e9, areaOf(points));
}

TEST(Speed, ManyPointsInASmallPlace)
{
    std::mt19937 random(1);
    std::uniform_real_distribution<double> u(0, 1);
    Mesh1D boundary;
    addLoop(boundary, box(-1, -1, 1, 1));
    for (int k = 0; k < 100000; ++k)
        boundary.points.push_back({0.3 + 1e-6 * u(random), 0.4 + 1e-10 * u(random)});
    expectFast(boundary, 1e9, 4);
}

TEST(Speed, PointsOnALineInAnyDirection)
{
    // In whatever direction points are sorted, those on a line across it are all the same.
    const int n = 100000;
    for (const auto& [x, y] : {std::pair(1.0, 0.0), {0.0, 1.0}, {0.6337, -0.4811}, {0.7, 0.7}}) {
        Mesh1D boundary;
        addLoop(boundary, box(-2, -2, 2, 2));
        for (int k = 0; k < n; ++k) {
            const double t = -1 + 2.0 * k / n;
            boundary.points.push_back({t * x, t * y});
        }
        expectFast(boundary, 1e9, 16);
    }
}

TEST(Speed, SideThatWasNotSplit)
{
    // Many triangles lean on it. A new point beside it would change them all.
    const int n = 300000;
    Mesh1D boundary;
    addLoop(boundary, box(0, 0, 1, 1));
    for (int k = 0; k < n; ++k)
        boundary.points.push_back({(k + 0.5) / n, 1e-3 / n * (1 + k * 7919LL % 100)});
    expectFast(boundary, 0.1, 1);
}

TEST(Speed, SegmentsInAnUnfortunateOrder)
{
    // Each one crosses edges that go to the end of the one before.
    const int n = 20000;
    Mesh1D boundary;
    addLoop(boundary, box(-1, -1, 2, 2));
    for (int k = 0; k < n; ++k) {
        const double y = double(k) / n;
        addInterface(boundary, {{0, y}, {1, 1 - std::pow(1 - y, 3)}}, 0, 0);
    }
    expectFast(boundary, 1e9, 9);
}

TEST(Speed, FineBesideCoarse)
{
    const int n = 40000;
    std::vector<Point3> side, zigzag;
    for (int k = 0; k < n; ++k) {
        side.push_back({10.0 * k / n, 0});
        zigzag.push_back({10.0 * k / n, 0.02 * (k % 2)});
    }
    const std::vector<Point3> gap{{10, 0}, {10, 1.3}, {0, 1.3}}, wedge{{10, 0}, {0, 2.5}};
    for (const auto& [fine, coarse] : {std::pair(side, gap), {side, wedge}, {zigzag, gap}}) {
        std::vector<Point3> points = fine;
        points.insert(points.end(), coarse.begin(), coarse.end());
        Mesh1D boundary;
        addLoop(boundary, points);
        expectFast(boundary, 1, areaOf(points));
    }

    Mesh1D hole;
    addLoop(hole, box(-100, -100, 100, 100));
    addLoop(hole, reversed(circle(0, 0, 1e-3, n)));
    for (const double h : {3, 10, 30}) expectFast(hole, h, 40000 - polygonArea(n, 1e-3));
}

} // namespace
