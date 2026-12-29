// Surfaces at the limits: extreme numbers, functions that are no proper surface, poles of all
// kinds, long and thin shapes, and shapes that could take very long. Most of these went wrong once.
#include "surface_support.hpp"

#include <limits>
#include <random>

namespace adelaide {
namespace {

constexpr double INF = std::numeric_limits<double>::infinity();
constexpr double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();

const auto fromSphere = [](Point3 p) { return norm(p) - 1; };
const auto fromCylinder = [](Point3 p) { return std::hypot(p.x, p.y) - 1; };

const Patch BALL{sphere(), wholeSphere()}, PIPE{cylinder(), rectangle(0, 2 * PI, 0, 5)};
const Mesh1D SQUARE = rectangle(0, 1, 0, 1);

// ---- Numbers ----

TEST(SurfaceLimits, AnyScale)
{
    const double expected = double(triangulate(BALL, 0.2).triangles.size());
    for (const double scale : {1e-15, 1e-6, 1e9, 1e25}) {
        SCOPED_TRACE(scale);
        const TriMesh mesh = triangulate(Patch{sphere(scale), wholeSphere()}, 0.2 * scale);
        checkSurface(mesh, 2, true, [=](Point3 p) { return norm(p) - scale; });
        EXPECT_NEAR(double(mesh.triangles.size()) / expected, 1, 0.05);
        EXPECT_GT(measure(mesh).minAngle, 25);
    }
}

TEST(SurfaceLimits, FarFromTheOrigin)
{
    const double expected = double(triangulate(BALL, 0.2).triangles.size());
    const auto at = [](double far) { return Patch{sphere(1, {far, -far, far}), wholeSphere()}; };
    const TriMesh mesh = triangulate(at(1e6), 0.2);
    checkSurface(mesh, 2, true, [](Point3 p) { return norm(p - Point3{1e6, -1e6, 1e6}) - 1; });
    EXPECT_NEAR(double(mesh.triangles.size()) / expected, 1, 0.05);

    // There the coordinates are multiples of 2e-6, or even 3e-5.
    for (const double far : {1e10, 1.9e11}) {
        SCOPED_TRACE(far);
        const TriMesh rough = triangulate(at(far), 0.2);
        checkSurface(rough, 2, true);
        EXPECT_NEAR(double(rough.triangles.size()) / expected, 1, 0.05);
        EXPECT_NEAR(areaOf(rough), 4 * PI, 0.2);
    }
    for (const double far : {1e12, 1e14, 1e20})
        expectError(ErrorCode::InvalidInput, "h is too small for coordinates as large as these",
                    [&] { triangulate(at(far), 0.2); });
}

TEST(SurfaceLimits, SizesThatMakeNoSense)
{
    const auto run = [](const SizeField& h) { return [h] { triangulate(BALL, h); }; };
    for (const double h : {0.0, -1.0, NOT_A_NUMBER, INF, 1e-40})
        expectError(ErrorCode::InvalidInput, "h must be between", run(h));
    expectError(ErrorCode::InvalidInput, "h must be positive, but is nan",
                run([](Point3 p) { return p.z > 0.9 ? NOT_A_NUMBER : 0.1; }));
    expectError(ErrorCode::InvalidInput, "h must be positive, but is -1",
                run([](Point3 p) { return p.z > 0.9 ? -1 : 0.1; }));

    const double time = secondsOf([&] {
        expectError(ErrorCode::InvalidInput, "e+13 triangles", run(1e-6));
        expectError(ErrorCode::InvalidInput, "far too many triangles",
                    run([](Point3) { return 1e-6; }));
        expectError(ErrorCode::InvalidInput, "far too many triangles",
                    run([](Point3 p) { return p.x > 0.7 && p.y > 0.5 ? 1e-7 : 0.1; }));
    });
    EXPECT_LT(time, 0.5 * PATIENCE);
}

TEST(SurfaceLimits, SizesThatGrowFromAlmostNothing)
{
    // The same place inside, at the seam, and at a pole
    for (const Point3 fine : {Point3{0.48, 0.64, 0.6}, Point3{1, 0, 0}, Point3{0, 0, 1}}) {
        const auto h = [=](Point3 p) { return 1e-7 + 0.2 * length(p, fine); };
        const TriMesh mesh = triangulate(BALL, h);
        checkSurface(mesh, 2, true, fromSphere);
        EXPECT_GT(measure(mesh).minAngle, 25);
        double shortest = INF;
        for (const auto& t : mesh.triangles)
            shortest = std::min(shortest, length(mesh.points[t[0]], mesh.points[t[1]]));
        EXPECT_LT(shortest, 1e-6);
        EXPECT_LT(mesh.triangles.size(), 20000u);
    }
}

TEST(SurfaceLimits, SizesFarLargerThanTheSurface)
{
    const auto anySize = [](Point3) { return INF; };
    for (const SizeField& h : {SizeField(30), SizeField(1e30), SizeField(anySize)}) {
        const TriMesh ball = triangulate(BALL, h);
        checkSurface(ball, 2, true, fromSphere);
        EXPECT_LT(ball.triangles.size(), 100u);
        EXPECT_GT(volumeOf(ball), 0.7 * 4 * PI / 3);
        checkSurface(triangulate(PIPE, h), 0, false, fromCylinder);
        // One corner is a pole there.
        checkSurface(triangulate(Patch{sphere(), rectangle(0, 0.1, PI / 2 - 0.1, PI / 2)}, h), 1,
                     false, fromSphere);
        // All rulings of a cone are straight, but it bends around its tip.
        for (const double slope : {0.5, 1.0, 3.0}) {
            SCOPED_TRACE(slope);
            const Surface lid = [](double u, double v) {
                return Point3{v * std::sin(u), v * std::cos(u), 1};
            };
            const TriMesh mesh = triangulate({{cone(slope), rectangle(0, 2 * PI, 0, 1), 1},
                                              {lid, rectangle(PI / 2, 5 * PI / 2, 0, slope), 2}},
                                             h);
            checkSurface(mesh, 2, true);
            EXPECT_GT(volumeOf(mesh), 0.85 * PI * slope * slope / 3);
        }
    }
}

TEST(SurfaceLimits, MaxTurn)
{
    Options options;
    options.maxTurn = INF; // Even then nothing may be turned over.
    for (const double h : {0.5, 1.3, 10.0}) {
        const TriMesh mesh = triangulate(BALL, h, options);
        checkSurface(mesh, 2, true, fromSphere);
        EXPECT_GT(volumeOf(mesh), 0.5);
    }
    for (const double turn : {20.0, 5.0, 2.0})
        for (const double h : {0.5, 5.0}) {
            SCOPED_TRACE(testing::Message() << turn << " " << h);
            options.maxTurn = turn;
            const TriMesh fine = triangulate(BALL, h, options);
            checkSurface(fine, 2, true, fromSphere);
            EXPECT_NEAR(measure(fine).meanEdge / (turn * PI / 180), 0.97, 0.04);
            EXPECT_LT(*std::max_element(fine.h.begin(), fine.h.end()), 1.1 * turn * PI / 180);
        }
    for (const double turn : {0.0, -1.0, NOT_A_NUMBER}) {
        options.maxTurn = turn;
        expectError(ErrorCode::InvalidInput, "maxTurn must be more than 0",
                    [&] { triangulate(BALL, 0.5, options); });
    }
    // This once took forever: sizes can be smaller than the rounding errors of the coordinates, and
    // there are parts without an area at the poles, which seemed to need no triangles.
    const SizeField number = 0.5, function = [](Point3) { return 0.5; };
    for (const auto& [turn, h] :
         {std::pair{1e-3, &number}, {1e-15, &number}, {1e-300, &number}, {1e-9, &function}}) {
        SCOPED_TRACE(turn);
        options.maxTurn = turn;
        expectError(ErrorCode::InvalidInput, "h or maxTurn is too small: the mesh would have",
                    [&, size = h] { triangulate(BALL, *size, options); });
    }
}

// ---- Boundaries ----

TEST(SurfaceErrors, Boundaries)
{
    Mesh1D bowTie, open = PIPE.boundary, wrongMaterial, twoOnOneSide = PIPE.boundary;
    addLoop(bowTie, {{0, 0}, {2, 2}, {2, 0}, {0, 2}}, 4);
    open.segments.pop_back();
    addLoop(wrongMaterial, box(0, 0, 1, 1));
    wrongMaterial.segments[2].matRight = 3;
    twoOnOneSide.segments[0].matLeft = 1;
    twoOnOneSide.segments[1].matLeft = 2;
    struct Case {
        Mesh1D boundary;
        ErrorCode code;
        std::string text;
    };
    for (const auto& [boundary, code, text] : std::vector<Case>{
             {{}, ErrorCode::InvalidInput, "has no segments"},
             {rectangle(0, 2, 1, 1), ErrorCode::WrongLoops, "encloses no area"},
             {bowTie, ErrorCode::Crossing, "crosses"},
             {open, ErrorCode::OpenBoundary, "point"},
             {plus(PIPE.boundary, circle(3, 2, 0.5, 30)), ErrorCode::WrongLoops,
              "same way as a loop"},
             {plus(PIPE.boundary, reversed(circle(9, 2, 0.5, 30))), ErrorCode::WrongLoops, "loop"},
             {wrongMaterial, ErrorCode::WrongMaterials, "3"},
             {twoOnOneSide, ErrorCode::WrongMaterials, "1"}}) {
        SCOPED_TRACE(text);
        const Patch patch{cylinder(), boundary};
        expectError(code, text, [&] { triangulate(patch, 0.2); });
    }
    expectError(ErrorCode::InvalidInput, "there are no patches",
                [] { triangulate(std::vector<Patch>{}, 0.2); });
    Options options;
    options.keepSegments = true;
    expectError(ErrorCode::TooCoarse, "segments are too long",
                [&] { triangulate(PIPE, 0.2, options); });
}

TEST(SurfaceErrors, SegmentsOfSeveralPatches)
{
    // The boundary of the second patch is wrong. The first one has 4 segments, too.
    const auto check = [](ErrorCode code, Mesh1D boundary, const std::set<int>& segments,
                          const SizeField& h) {
        for (int k = 0; k < 4; ++k) boundary.segments[k].edge = 11 + k;
        std::vector<Segment> all = PIPE.boundary.segments;
        all.insert(all.end(), boundary.segments.begin(), boundary.segments.end());
        const Surface plane = [](double u, double v) { return Point3{u, v}; };
        for (const bool isAlone : {false, true}) {
            SCOPED_TRACE(isAlone);
            const Patch tiny{plane, rectangle(5, 5 + 1e-7, 0, 1e-7)}, wrong{plane, boundary};
            try {
                triangulate(isAlone ? std::vector<Patch>{wrong} : std::vector<Patch>{tiny, wrong},
                            h);
                ADD_FAILURE() << "nothing was thrown";
            } catch (const Error& e) {
                EXPECT_EQ(e.code(), code) << e.what();
                EXPECT_EQ(std::string(e.what()).find("patch 1: ") == 0,
                          !isAlone && code != ErrorCode::InvalidInput)
                    << e.what();
                std::set<int> expected;
                for (const int s : segments) expected.insert(isAlone ? s : 4 + s);
                EXPECT_EQ(std::set<int>(e.segments().begin(), e.segments().end()), expected);
                checkSegments(e, isAlone ? boundary.segments : all);
            }
        }
    };
    Mesh1D bowTie, open = rectangle(0, 1, 0, 1), wrongWay = open;
    addLoop(bowTie, {{0, 0}, {2, 2}, {2, 0}, {0, 2}});
    check(ErrorCode::Crossing, bowTie, {0, 2}, 0.2);
    open.segments[1].b = open.segments[1].a;
    check(ErrorCode::OpenBoundary, open, {0}, 0.2);
    addLoop(wrongWay, {{0.2, 0.2}, {0.4, 0.2}, {0.2, 0.4}});
    wrongWay.segments[5].matRight = 3;
    check(ErrorCode::WrongLoops, wrongWay, {4}, 0.2);
    check(ErrorCode::InvalidInput, rectangle(0, 3e-8, 0, 1), {3}, 1e-8); // or segment 1
}

TEST(SurfaceLimits, VeryFineBoundary)
{
    // The segments that are given are kept, even if they are much shorter than h.
    const TriMesh round = triangulate(Patch{sphere(), plus({}, circle(0, 0, 0.8, 3000))}, 0.3);
    checkSurface(round, 1, false, fromSphere);
    EXPECT_EQ(round.segments.size(), 3000u);

    Mesh1D boundary;
    std::vector<Point3> loop;
    for (int k = 0; k < 2000; ++k) loop.push_back({2 * PI * k / 2000, 0});
    for (const Point3 p : {Point3{2 * PI, 0}, Point3{2 * PI, 2}, Point3{0, 2}}) loop.push_back(p);
    addLoop(boundary, loop);
    checkSurface(triangulate(Patch{cylinder(), boundary}, 0.3), 0, false, fromCylinder);
}

TEST(SurfaceLimits, HolesOfAllKinds)
{
    // A tiny one, one that touches the seam from both sides, and one around a pole
    const TriMesh tiny =
        triangulate(Patch{sphere(), plus(wholeSphere(), reversed(circle(3, 0, 1e-4, 20)))}, 0.2);
    checkSurface(tiny, 1, false, fromSphere);

    Mesh1D notched;
    addLoop(notched, {{0, -1},
                      {2 * PI, -1},
                      {2 * PI, -0.3},
                      {2 * PI - 0.4, 0},
                      {2 * PI, 0.3},
                      {2 * PI, 1},
                      {0, 1},
                      {0, 0.3},
                      {0.4, 0},
                      {0, -0.3}});
    const TriMesh atSeam = triangulate(Patch{cylinder(), notched}, 0.1);
    checkSurface(atSeam, -1, false, fromCylinder);
    EXPECT_GT(measure(atSeam).minAngle, 30);

    const TriMesh around =
        triangulate(Patch{sphere(), rectangle(0, 2 * PI, -PI / 2, PI / 2 - 1e-3)}, 0.2);
    checkSurface(around, 1, false, fromSphere);
}

// ---- Functions that are no smooth surface ----

TEST(BadSurfaces, NotFinite)
{
    const auto run = [](const Surface& s) { return [s] { triangulate(Patch{s, SQUARE}, 0.1); }; };
    expectError(ErrorCode::SamplingFailed, "the surface is not finite at u = ",
                run(graph([](double x, double) { return x > 0.5 ? NOT_A_NUMBER : 0; })));
    expectError(ErrorCode::SamplingFailed, "the surface jumps near (0.5, ",
                run(graph([](double x, double) { return 1 / (x - 0.5); })));
    expectError(ErrorCode::SamplingFailed, "the surface is not finite at u = 0, v = 0",
                run(graph([](double x, double y) { return std::log(x + y); })));
}

TEST(BadSurfaces, ThatThrow)
{
    struct Mine {};
    const Surface surface = [](double u, double v) -> Point3 {
        if (u > 0.7) throw Mine{};
        return {u, v, 0};
    };
    EXPECT_THROW(triangulate(Patch{surface, SQUARE}, 0.1), Mine);
}

TEST(BadSurfaces, WithoutArea)
{
    for (const Surface& surface :
         {Surface([](double, double) { return Point3{1, 2, 3}; }),
          Surface([](double u, double) { return Point3{u, 2, 3}; }),
          Surface([](double u, double v) { return Point3{u + v, 2, 3 * (u + v)}; })})
        expectError(ErrorCode::SamplingFailed, "the surface has no area",
                    [&] { triangulate(Patch{surface, SQUARE}, 0.1); });
}

TEST(BadSurfaces, ThatJump)
{
    for (const double step : {0.3, 1e-3})
        for (const double h : {0.1, 0.01}) {
            SCOPED_TRACE(testing::Message() << step << " " << h);
            const Surface surface = graph([=](double x, double) { return x > 0.473 ? step : 0; });
            if (step > 0.1 * h)
                expectError(ErrorCode::SamplingFailed, "the surface jumps near (0.473",
                            [&] { triangulate(Patch{surface, SQUARE}, h); });
            else // nobody sees it
                checkSurface(triangulate(Patch{surface, SQUARE}, h), 1, false);
        }
    // A steep step is a surface, though.
    const Surface steep =
        graph([](double x, double) { return 0.1 * std::atan(1000 * (x - 0.473)); });
    const TriMesh mesh = triangulate(Patch{steep, SQUARE}, 0.1);
    checkSurface(mesh, 1, false);
    EXPECT_NEAR(areaOf(mesh), 1.29, 0.03);
}

/// Three surfaces with known derivatives, and the Euler number of their meshes.
const std::vector<std::pair<Patch, int>> SMOOTH{
    {{[](double u, double v) {
          const double a = std::cos(u), b = std::sin(u), c = std::cos(v), d = std::sin(v);
          return SurfacePoint{{c * a, c * b, d}, {-c * b, c * a, 0}, {-d * a, -d * b, c}};
      },
      wholeSphere()},
     2},
    {{[](double u, double v) {
          const double a = std::cos(u), b = std::sin(u);
          return SurfacePoint{{a, b, v}, {-b, a, 0}, {0, 0, 1}};
      },
      rectangle(0, 2 * PI, 0, 2)},
     0},
    {{[](double u, double v) {
          return SurfacePoint{{u, v, 0.2 * u * u}, {1, 0, 0.4 * u}, {0, 1, 0}};
      },
      rectangle(-1, 1, 0, 1)},
     1}};

/// The same surface, but its places are not exact: change(p, u, v).
template <class Change>
Patch changed(const Patch& patch, bool hasDerivatives, const Change& change)
{
    const auto at = [=](double u, double v) {
        SurfacePoint s = patch.surface(u, v);
        s.p = change(s.p, u, v);
        return s;
    };
    if (hasDerivatives) return {at, patch.boundary};
    return {[=](double u, double v) { return at(u, v).p; }, patch.boundary};
}

/// As if the places came from a solver that stops when it is close enough. The same place always
/// gets the same error.
auto noise(double size)
{
    return [=](Point3 p, double u, double v) {
        const auto wave = [&](double k) {
            return size * std::sin(k * 1e9 * u) * std::sin(k * 1.3e9 * v + k);
        };
        return p + Point3{wave(1), wave(1.1), wave(1.2)};
    };
}
/// As if they had been written with few digits.
auto rounding(double step)
{
    return [=](Point3 p, double, double) {
        const auto round = [&](double x) { return step * std::round(x / step); };
        return Point3{round(p.x), round(p.y), round(p.z)};
    };
}

TEST(BadSurfaces, Noise)
{
    const double h = 0.1;
    for (const auto& [patch, euler] : SMOOTH) {
        const double expected = double(triangulate(patch, h).triangles.size());
        const int number = euler; // C++17 cannot capture a part of a pair
        const auto check = [&](const Patch& bad) {
            const TriMesh mesh = triangulate(bad, h);
            checkSurface(mesh, number, number == 2);
            EXPECT_NEAR(double(mesh.triangles.size()) / expected, 1, 0.05);
            EXPECT_GT(measure(mesh).minAngle, 25);
        };
        for (const bool hasDerivatives : {true, false}) {
            SCOPED_TRACE(testing::Message() << euler << " " << hasDerivatives);
            for (const double e : {1e-12, 1e-9, 1e-7, 1e-6, 1e-5}) {
                SCOPED_TRACE(e);
                check(changed(patch, hasDerivatives, noise(e)));
                check(changed(patch, hasDerivatives, rounding(10 * e)));
            }
            check(changed(patch, hasDerivatives, [](Point3 p, double, double) {
                return Point3{float(p.x), float(p.y), float(p.z)};
            }));
        }
    }
}

TEST(BadSurfaces, TooMuchNoise)
{
    // This once took hours, because the triangles never got small enough to be smooth.
    const double h = 0.1;
    const double time = secondsOf([&] {
        for (const auto& [patch, euler] : SMOOTH)
            for (const bool hasDerivatives : {true, false})
                for (const double e : {0.1, 1.0, 10.0})
                    for (const Patch& bad : {changed(patch, hasDerivatives, noise(e * h)),
                                             changed(patch, hasDerivatives, rounding(e * h))}) {
                        SCOPED_TRACE(testing::Message() << hasDerivatives << " " << e);
                        try {
                            triangulate(bad, h);
                            ADD_FAILURE() << "nothing was thrown";
                        } catch (const Error& error) {
                            EXPECT_EQ(error.code(), ErrorCode::SamplingFailed) << error.what();
                        }
                    }
    });
    EXPECT_LT(time, 0.5 * PATIENCE);
    expectError(ErrorCode::SamplingFailed, "the surface has too much noise for this h near (",
                [&] { triangulate(changed(SMOOTH[1].first, true, noise(h)), h); });

    // Between these two, there can be a mesh or an error.
    for (const auto& [patch, euler] : SMOOTH)
        for (const bool hasDerivatives : {true, false})
            for (const double e : {3e-4, 1e-3, 3e-3, 1e-2, 3e-2})
                for (const Patch& bad : {changed(patch, hasDerivatives, noise(e * h)),
                                         changed(patch, hasDerivatives, rounding(e * h))}) {
                    SCOPED_TRACE(testing::Message() << hasDerivatives << " " << e);
                    const int number = euler;
                    EXPECT_LT(secondsOf([&] { meshOrFlaw(bad, {h}, number, number == 2); }),
                              0.5 * PATIENCE);
                }
}

TEST(BadSurfaces, Creases)
{
    // A line there makes the mesh exact. Without it, the triangles cut off the crease.
    const Surface surface = graph([](double x, double) { return std::abs(x - 0.473); });
    const TriMesh with =
        triangulate(Patch{surface, withLine(SQUARE, {{0.473, 0}, {0.473, 1}})}, 0.1);
    checkSurface(with, 1, false, [](Point3 p) { return p.z - std::abs(p.x - 0.473); });
    EXPECT_NEAR(areaOf(with), std::sqrt(2), 1e-9);
    EXPECT_GT(measure(with).minAngle, 30);
    const TriMesh without = triangulate(Patch{surface, SQUARE}, 0.1);
    checkSurface(without, 1, false, [](Point3 p) { return p.z - std::abs(p.x - 0.473); });
    EXPECT_NEAR(areaOf(without), std::sqrt(2), 0.05);
}

TEST(BadSurfaces, KinksOfTheParameterizationAlone)
{
    // The surface is a plane, but the lines u = const have a kink, and steps get three times
    // longer.
    const Surface surface = [](double u, double v) {
        const double x = u < 0.4 ? 3 * u : 1.2 + (u - 0.4);
        return Point3{x, v + 0.8 * std::abs(u - 0.4), 0};
    };
    for (const double h : {0.3, 0.05}) {
        const TriMesh mesh = triangulate(Patch{surface, SQUARE}, h);
        checkSurface(mesh, 1, false, [](Point3 p) { return p.z; });
        EXPECT_NEAR(areaOf(mesh), 1.8, 0.1 * h);
        EXPECT_LT(mesh.triangles.size(), 1.3 * 1.8 / (0.433 * h * h));
    }
}

TEST(BadSurfaces, ThatFoldBack)
{
    int errors = 0;
    for (const double slope : {0.0, 1.0}) {
        const auto folded = [=](double u, double v) {
            return Point3{std::abs(u - 0.3 - 0.4 * slope * v), v, 0};
        };
        errors += meshOrFlaw({folded, SQUARE}, {0.3, 0.1, 0.05, 0.03, 0.02}, 1, false);
    }
    EXPECT_GT(errors, 3);
}

TEST(BadSurfaces, ThatArePinched)
{
    // The normal turns around once on the way around the middle, however close that is. A mesh is
    // fine if a triangle gets around that.
    const auto umbrella = [](double u, double v) { return Point3{u * v, u, v * v}; };
    const double time = secondsOf([&] {
        for (const double shift : {0.0, 0.1, 0.123, 0.2, 0.3})
            meshOrFlaw({umbrella, rectangle(-1 - shift, 1, -1, 1 + shift)},
                       {1, 0.5, 0.3, 0.2, 0.1, 0.05}, 1, false);
    });
    EXPECT_LT(time, 0.5 * PATIENCE); // it does not help to look closer and closer
}

TEST(BadSurfaces, WrongDerivatives)
{
    // It is a common mistake to leave out a factor, or to forget them.
    const Mesh1D half = rectangle(0, 180, 0, 2);
    const auto pipe = [&](double speed, double up) {
        return Patch{[=](double u, double v) {
                         const double x = u * PI / 180, c = std::cos(x), s = std::sin(x);
                         return SurfacePoint{{c, s, v}, {-speed * s, speed * c, 0}, {0, 0, up}};
                     },
                     half};
    };
    checkSurface(triangulate(pipe(PI / 180, 1), 0.2), 1, false, fromCylinder);
    for (const auto& [speed, up] : {std::pair{1.0, 1.0}, {0.0, 1.0}, {PI / 180, -1.0}, {0.0, 0.0}})
        expectError(ErrorCode::InvalidInput, "wrong derivatives",
                    [patch = pipe(speed, up)] { triangulate(patch, 0.2); });
    // If they are not finite, the library finds them itself.
    for (const double number : {NOT_A_NUMBER, INF})
        checkSurface(triangulate(pipe(number, 1), 0.2), 1, false, fromCylinder);
}

TEST(BadSurfaces, ThatCoverThemselves)
{
    // Two times around a pipe. Only the corners know that they are in the same places.
    const TriMesh mesh = triangulate(Patch{cylinder(), rectangle(0, 4 * PI, 0, 2)}, 0.2);
    checkSurface(mesh, 0, false, fromCylinder);
    EXPECT_NEAR(areaOf(mesh), 8 * PI, 0.1);
}

TEST(BadSurfaces, NothingHangs)
{
    // Whatever these give, it must be an Error or a mesh, and soon.
    std::mt19937 random;
    const std::vector<Surface> surfaces{
        [](double u, double v) { // far too many bends
            return SurfacePoint{
                {u, v, 0.05 * std::sin(1e6 * u)}, {1, 0, 5e4 * std::cos(1e6 * u)}, {0, 1, 0}};
        },
        graph([](double x, double y) { return 5 * std::sin(1e7 * x) * std::sin(1.3e7 * y); }),
        graph([&](double, double) { return 1e-9 * double(random()); }),
        graph([](double x, double) { return std::abs(x - 0.473) * 1e9; }),
        graph([](double x, double) { return std::sqrt(std::abs(x - 0.473)); }),
        [](double u, double v) { return Point3{std::abs(u - 0.473), v, 0}; },
        [](double u, double v) { return Point3{(u - 0.473) * (u - 0.473), v, 0}; },
        [](double u, double v) { return Point3{u * v, u * v * v, 0}; },
        [](double u, double v) { return Point3{std::floor(9 * u), std::floor(9 * v), u + v}; },
        [](double u, double v) { return Point3{std::exp(700 * u), v, 0}; },
    };
    for (std::size_t k = 0; k < surfaces.size(); ++k) {
        SCOPED_TRACE(k);
        const double time = secondsOf([&] {
            try {
                const TriMesh mesh = triangulate(Patch{surfaces[k], SQUARE}, 0.1);
                EXPECT_FALSE(mesh.triangles.empty());
            } catch (const Error&) {
            }
        });
        EXPECT_LT(time, 2 * PATIENCE);
    }
}

// ---- Waves ----

/// So many waves along x per unit, and how high they are from their middle.
Surface waves(double count, double height, double phase = 0)
{
    return graph([=](double x, double) { return height * std::cos(2 * PI * count * x + phase); });
}

/// How long a line along these waves is, per unit of x.
double lengthOfWaves(double count, double height)
{
    double sum = 0;
    constexpr int STEPS = 1000;
    for (int k = 0; k < STEPS; ++k)
        sum += std::hypot(1, 2 * PI * count * height * std::sin(2 * PI * k / STEPS)) / STEPS;
    return sum;
}

TEST(Waves, InStepWithThePlacesThatAreLookedAt)
{
    // Evenly spaced places could all be on crests, or all on one straight line.
    for (const double count : {12, 16, 32, 64})
        for (const double phase : {0.0, PI / 4, PI / 2}) {
            SCOPED_TRACE(count);
            SCOPED_TRACE(phase);
            const double height = 0.25 / count, width = 0.5 / count;
            const TriMesh mesh =
                triangulate(Patch{waves(count, height, phase), rectangle(0, 1, 0, width)}, width);
            checkSurface(mesh, 1, false);
            EXPECT_NEAR(areaOf(mesh) / (width * lengthOfWaves(count, height)), 1, 0.01);
            EXPECT_LT(mesh.triangles.size(), 400 * count);
        }
}

TEST(Waves, SidesThatMeetInAFewPlaces)
{
    // The sides of these two patches are waves that mirror each other. They have the same length
    // and the same ends, and they meet after each quarter, or more often. But they are not one.
    for (const int count : {1, 2, 4}) {
        SCOPED_TRACE(count);
        const auto patch = [&](int side) {
            const auto place = [=](double u, double v) {
                const double wave = 0.1 / count * std::sin(4 * PI * count * u);
                return Point3{u, side * v, side * wave * (1 - v)};
            };
            return Patch{place, rectangle(0, 1, 0, 0.2)};
        };
        const TriMesh mesh = triangulate(std::vector<Patch>{patch(1), patch(-1)}, 0.1 / count);
        checkSurface(mesh, 0, false); // two disks with two common points
        for (const Segment& s : mesh.segments) EXPECT_TRUE(s.matLeft == 0 || s.matRight == 0);
    }
}

TEST(Waves, ThatAreVerySteep)
{
    // Lines along these waves are much longer than any chord on them. The crests are sharp: a
    // triangle in the middle of the way up is a hundred times as large as those on them.
    const double width = 0.005;
    for (const auto& [count, height] : {std::pair{50, 0.05}, {100, 0.01}}) {
        SCOPED_TRACE(count);
        const TriMesh mesh =
            triangulate(Patch{waves(count, height), rectangle(0, 1, 0, width)}, 0.1);
        checkSurface(mesh, 1, false);
        EXPECT_NEAR(areaOf(mesh) / (width * lengthOfWaves(count, height)), 1, 0.01);
    }
}

TEST(Waves, MuchSmallerThanH)
{
    // The sides are half as long again as the straight lines between their ends.
    const TriMesh mesh = triangulate(Patch{waves(13, 0.02), SQUARE}, 2);
    checkSurface(mesh, 1, false);
    EXPECT_GT(measure(mesh).minAngle, 30);
}

TEST(Waves, OnANarrowStrip)
{
    // It is narrower than the waves are long, and much narrower than h.
    const TriMesh mesh = triangulate(Patch{waves(100, 0.05), rectangle(0, 1, 0, 2e-4)}, 0.1);
    checkSurface(mesh, 1, false);
    EXPECT_NEAR(areaOf(mesh) / (2e-4 * lengthOfWaves(100, 0.05)), 1, 1e-3);
}

TEST(Waves, ThatAreHopeless)
{
    // It would take many millions of triangles to follow the sharp crests, but there must be an
    // answer soon.
    const double time = secondsOf([&] {
        expectError(ErrorCode::TooCoarse, "the surface bends too sharply",
                    [] { triangulate(Patch{waves(30, 1.7), rectangle(0, 1, 0, 0.1)}, 0.1); });
    });
    EXPECT_LT(time, PATIENCE);
}

// ---- Poles ----

TEST(Poles, SharpTips)
{
    for (const double slope : {0.2, 0.05, 0.0175})
        for (const SizeField& h :
             {SizeField(0.1), SizeField([](Point3 p) { return 1e-3 + 0.1 * p.z; })}) {
            SCOPED_TRACE(slope);
            const TriMesh mesh = triangulate(Patch{cone(slope), rectangle(0, 2 * PI, 0, 2)}, h);
            checkSurface(mesh, 1, false,
                         [=](Point3 p) { return std::hypot(p.x, p.y) - slope * p.z; });
            EXPECT_NEAR(areaOf(mesh) / (4 * PI * slope * std::hypot(1, slope)), 1, 0.05);
        }
}

TEST(Poles, RingsOfThreeEdges)
{
    // That is what is left of a ring close to the tip of a needle. No flip may make one of two
    // edges from it.
    for (int k = 0; k < 100; ++k) {
        const double slope = 0.017 + 1e-5 * k;
        SCOPED_TRACE(slope);
        const TriMesh mesh = triangulate(Patch{cone(slope), rectangle(0, 2 * PI, 0, 2)}, 0.3);
        checkSurface(mesh, 1, false, [=](Point3 p) { return std::hypot(p.x, p.y) - slope * p.z; });
    }
}

TEST(Poles, VeryManySegments)
{
    // A cone with its tip divided into thousands of segments, which are all in one place.
    constexpr int n = 15000;
    std::vector<Point3> loop;
    for (int k = 0; k <= n; ++k) loop.push_back({2 * PI * k / n, 0});
    loop.push_back({2 * PI, 1});
    loop.push_back({0, 1});
    Mesh1D boundary;
    addLoop(boundary, loop);
    TriMesh mesh;
    EXPECT_LT(secondsOf([&] { mesh = triangulate(Patch{cone(0.3), boundary}, 0.1); }), PATIENCE);
    checkSurface(mesh, 1, false);
    EXPECT_NEAR(areaOf(mesh) / (PI * 0.3 * std::hypot(1, 0.3)), 1, 0.02);
}

TEST(Poles, FlatLens)
{
    // The faces of both halves are almost in the same place.
    for (const double height : {0.1, 1e-4}) {
        const auto cap = [=](double sign) {
            return [=](double u, double v) {
                return Point3{v * std::cos(u), v * std::sin(u), sign * height * (1 - v * v)};
            };
        };
        const TriMesh mesh = triangulate(
            {{cap(1), rectangle(2 * PI, 0, 0, 1), 1}, {cap(-1), rectangle(0, 2 * PI, 0, 1), 2}},
            0.2);
        checkSurface(mesh, 2, true);
        EXPECT_NEAR(volumeOf(mesh) / (PI * height), 1, 0.05);
        EXPECT_GT(measure(mesh).minAngle, 25);
    }
}

TEST(Poles, SlicesOfASphere)
{
    for (const double angle : {3.0, 0.5, 0.05, 1e-3}) {
        SCOPED_TRACE(angle);
        const TriMesh mesh =
            triangulate(Patch{sphere(), rectangle(0, angle, -PI / 2, PI / 2)}, 0.1);
        checkSurface(mesh, 1, false, fromSphere);
        EXPECT_NEAR(areaOf(mesh) / (2 * angle), 1, 0.01);
    }
}

TEST(Poles, SeveralInOnePlace)
{
    // Two cones that touch with their tips, in two patches or in one with a pole across it
    const auto both = [](double u, double v) {
        return Point3{v * std::cos(u), v * std::sin(u), v};
    };
    const TriMesh two = triangulate(
        {{both, rectangle(0, 2 * PI, 0, 1), 1}, {both, rectangle(0, 2 * PI, -1, 0), 2}}, 0.1);
    checkSurface(two, 1, false, [](Point3 p) { return std::hypot(p.x, p.y) - std::abs(p.z); });
    EXPECT_NEAR(areaOf(two), 2 * PI * std::sqrt(2), 0.02);
    const TriMesh one =
        triangulate(Patch{both, withLine(rectangle(0, 2 * PI, -1, 1), {{0, 0}, {2 * PI, 0}})}, 0.1);
    checkSurface(one, 1, false, [](Point3 p) { return std::hypot(p.x, p.y) - std::abs(p.z); });
    EXPECT_NEAR(areaOf(one), 2 * PI * std::sqrt(2), 0.02);
}

TEST(Poles, ToriThatTouchThemselves)
{
    // The sides of the patch are where the tube touches itself in one point.
    const TriMesh horn = triangulate(Patch{torus(1, 1), rectangle(0, 2 * PI, -PI, PI)}, 0.2);
    checkSurface(horn, 1, true);
    EXPECT_NEAR(areaOf(horn) / (4 * PI * PI), 1, 0.01);

    // This one goes through itself, so there is a small part inside of the other one. They have two
    // points in common, where the tube is on the axis.
    const Surface spindle = torus(0.5, 1);
    const double end = 2 * PI / 3;
    const std::vector<Patch> parts{{spindle, rectangle(0, 2 * PI, -end, end), 1},
                                   {spindle, rectangle(0, 2 * PI, end, 2 * PI - end), 2}};
    for (const double h : {0.4, 0.2, 0.1}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = triangulate(parts, h);
        checkSurface(mesh, 2, true);
        const std::map<int, double> area = areas(mesh);
        EXPECT_NEAR(area.at(1) / (2 * PI * (end + 2 * std::sin(end))), 1, h * h);
        EXPECT_NEAR(area.at(2) / (2 * PI * (2 * std::sin(end) - (PI - end))), 1, h);
    }
    // The normal of the surface turns over there. Without a line that divides the patch, that is a
    // matter of luck.
    meshOrFlaw({spindle, rectangle(0, 2 * PI, 0, 2 * PI)}, {0.5, 0.3, 0.2, 0.1, 0.05}, 0, true);
}

TEST(Poles, Cusps)
{
    // A torus that gets thinner and thinner towards one place, from both sides.
    const auto radius = [](double u) { return 0.35 * std::pow(std::sin(u / 2), 2); };
    const Surface surface = [=](double u, double v) { return torus(1, radius(u))(u, v); };
    double area = 0;
    constexpr int n = 200;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            const double u = 2 * PI * (i + 0.5) / n, v = 2 * PI * (j + 0.5) / n, r = radius(u);
            area += r * std::hypot(1 + r * std::cos(v), 0.175 * std::sin(u)) * 4 * PI * PI / n / n;
        }
    for (const double h : {0.5, 0.3, 0.17, 0.08}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = triangulate(Patch{surface, rectangle(0, 2 * PI, 0, 2 * PI)}, h);
        checkSurface(mesh, 1, true);
        EXPECT_NEAR(areaOf(mesh) / area, 1, 0.03);
        for (const auto& t : mesh.triangles)
            for (int i = 0; i < 3; ++i) {
                const Point3 a = mesh.points[t[i]], b = mesh.points[t[(i + 1) % 3]];
                if (std::min(a.x, b.x) < 0) {
                    EXPECT_LT(norm(b - a), 1.7 * h);
                }
            }
    }
}

TEST(Poles, WithoutAnyEdgeBesideThem)
{
    // The whole boundary of this patch is one pole, and not even a straight one. No edge of it can
    // start the front.
    const auto surface = [](double u, double v) {
        const double d = std::hypot(u, v), a = PI * std::min(d, 1.0);
        return d > 0 ? Point3{std::sin(a) * u / d, std::sin(a) * v / d, std::cos(a)}
                     : Point3{0, 0, 1};
    };
    for (const double h : {3.0, 0.5, 0.1}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = triangulate(Patch{surface, plus({}, circle(0, 0, 1.2, 9))}, h);
        checkSurface(mesh, 2, true, fromSphere);
        EXPECT_GT(volumeOf(mesh), 0.5 * 4 * PI / 3);
    }
}

/// A part of the unit sphere from this height up to the pole. If `slow` is not 0, places are closer
/// to each other or farther apart near the ends of the domain than in the middle.
Patch capFrom(double v, double width, double slow = 0, int matID = 0)
{
    const auto cap = [=](double x, double y) {
        const double t = y + slow / (2 * PI) * std::sin(2 * PI * y);
        return sphere()(width * x, v + t * (PI / 2 - v)).p;
    };
    return {cap, SQUARE, matID};
}

TEST(Poles, CapsThatAreHardlyLargerThanTheTriangles)
{
    // The size of the parameters there changes much along a single edge.
    for (const double slow : {-0.8, 0.0, 0.8})
        for (double share = 1.4; share < 3.5; share += 0.1) {
            SCOPED_TRACE(testing::Message() << slow << ", radius " << share << " h");
            const double r = 0.21, v = std::acos(r);
            const TriMesh mesh = triangulate(capFrom(v, 2 * PI, slow), r / share);
            checkSurface(mesh, 1, false, fromSphere);
            EXPECT_NEAR(edgeLengths(mesh).mean, 1, 0.25);
            EXPECT_GT(measure(mesh).minAngle, 20);
        }
}

TEST(Poles, CapsWithSpeedsThatChange)
{
    // How far a step in the parameters goes is different at every end of it. So the first guess for
    // a new point can be off by more than an edge.
    const auto uneven = [](double t, int waves) {
        return t + 0.8 / (2 * PI * waves) * std::sin(2 * PI * waves * t);
    };
    for (double low = -0.4; low < 0.7; low += 0.1)
        for (const int waves : {-2, -1, 1, 2}) { // slow or fast at the ends
            const auto cap = [=](double u, double v) {
                const double x = 2 * PI * uneven(u, waves),
                             y = low + (PI / 2 - low) * uneven(v, waves);
                return Point3{std::cos(x) * std::cos(y), std::sin(x) * std::cos(y), std::sin(y)};
            };
            for (double h = 0.25; h < 0.55 * std::cos(low); h *= 1.1) {
                SCOPED_TRACE(testing::Message() << low << ", " << waves << " waves, h " << h);
                const TriMesh mesh = triangulate(Patch{cap, rectangle(0, 1, 0, 1)}, h);
                checkSurface(mesh, 1, false, fromSphere);
                EXPECT_NEAR(edgeLengths(mesh).mean, 1, 0.22);
                EXPECT_GT(measure(mesh).minAngle, 24);
            }
        }
}

TEST(Poles, SlenderPartsOfASphere)
{
    // All its triangles have corners on both long sides. None may have one at the pole and one on
    // the side across from there.
    for (const double slow : {-0.8, -0.4, 0.0, 0.4, 0.8})
        for (const double width : {0.02, 0.1, 0.25, 0.4}) {
            SCOPED_TRACE(testing::Message() << slow << ", width " << width);
            const TriMesh mesh = triangulate(capFrom(0.2, width, slow), 0.2);
            checkSurface(mesh, 1, false, fromSphere);
            EXPECT_NEAR(areaOf(mesh) / (width * (1 - std::sin(0.2))), 1, 0.02);
        }
}

// ---- Long and thin ----

TEST(Strips, ThinTubes)
{
    for (const double r : {0.01, 1e-3}) {
        SCOPED_TRACE(r);
        const TriMesh mesh = triangulate(Patch{cylinder(r), rectangle(0, 2 * PI, 0, 1)}, 0.1);
        checkSurface(mesh, 0, false, [=](Point3 p) { return std::hypot(p.x, p.y) - r; });
        EXPECT_GT(areaOf(mesh), 0.8 * 2 * PI * r);
    }
}

TEST(Strips, Springs)
{
    // The seam of the pipe is wound up as well.
    const Patch patch{spring(1, 0.2, 0.6), rectangle(0, 2 * PI, 0, 40 * PI)};
    for (const double h : {0.15, 1.0}) {
        const TriMesh mesh = triangulate(patch, h);
        checkSurface(mesh, 0, false);
        EXPECT_NEAR(areaOf(mesh) / (2 * PI * 0.2 * 40 * PI * std::hypot(1, 0.3 / PI)), 1, 0.03);
        EXPECT_GT(measure(mesh).minAngle, 30);
    }
}

TEST(Strips, Threads)
{
    // A strip around an axis, 100 times. In the plane it would be 600 times as long as wide, or
    // 600000 times.
    const Surface screw = [](double u, double v) {
        return Point3{v * std::cos(u), v * std::sin(u), 0.1 * u};
    };
    for (const double width : {0.1, 1e-3}) {
        const TriMesh mesh = triangulate(Patch{screw, rectangle(0, 200 * PI, 1, 1 + width)}, 0.1);
        checkSurface(mesh, 1, false);
        EXPECT_NEAR(areaOf(mesh) / (200 * PI * width * std::hypot(1 + width / 2, 0.1)), 1, 0.01);
    }
}

TEST(Strips, ThinRing)
{
    // The two long sides must be cut in the same places.
    const TriMesh mesh = triangulate(Patch{cylinder(), rectangle(0, 5, 0, 1e-4)}, 0.1);
    checkSurface(mesh, 1, false, fromCylinder);
    EXPECT_NEAR(areaOf(mesh) / 5e-4, 1, 1e-3);
}

TEST(Strips, BumpsThatAreEasilyMissed)
{
    const auto bump = [](double height, double width) {
        return graph([=](double x, double y) {
            const double a = (x - 0.4) / width, b = (y - 0.6) / width;
            return height * std::exp(-a * a - b * b);
        });
    };
    const TriMesh mesh = triangulate(Patch{bump(0.1, 0.03), SQUARE}, 0.1);
    checkSurface(mesh, 1, false);
    EXPECT_GT(measure(mesh).minAngle, 30);
    double highest = 0;
    for (const Point3 p : mesh.points) highest = std::max(highest, p.z);
    EXPECT_GT(highest, 0.09);
}

TEST(Strips, PatchesThatAreHardlyWiderThanNothing)
{
    // From some width on they vanish, and what is beside them is joined.
    const Surface flat = [](double u, double v) { return Point3{u, v}; };
    const double end = 2 * PI;
    for (const auto& [surface, euler] : {std::pair{flat, 1}, {cylinder(), 0}})
        for (double width = 1e-3; width > 1e-10; width *= 0.3) {
            SCOPED_TRACE(width);
            const TriMesh mesh = triangulate({{surface, rectangle(0, end, 0, 1), 1},
                                              {surface, rectangle(0, end, 1, 1 + width), 2},
                                              {surface, rectangle(0, end, 1 + width, 2), 3}},
                                             0.3);
            checkSurface(mesh, euler, false);
            const std::map<int, double> found = areas(mesh);
            EXPECT_NEAR(found.at(1), end, 0.05 * end);
            EXPECT_NEAR(found.at(3), end, 0.05 * end);
            if (width > 1e-6 || width < 1e-8) {
                EXPECT_EQ(found.count(2), width > 1e-6);
            }
        }
    expectError(ErrorCode::SamplingFailed, "no area",
                [&] { triangulate(Patch{flat, rectangle(0, 1, 0, 1e-8)}, 0.3); });
}

TEST(Strips, PatchesThatAreHardlyWiderThanRoundingErrors)
{
    // They vanish, also beside patches that are so small that they could be details.
    for (const double width : {5e-13, 5e-14, 1e-15}) {
        SCOPED_TRACE(width);
        const double v = 0.8 + width;
        const Surface strip = [=](double u, double t) {
            return sphere()(u, (1 - t) * 0.8 + t * v).p;
        };
        std::vector<Patch> patches{{sphere(), rectangle(0, 0.5, 0.6, 0.8), 1}};
        const std::array cuts{0.0, 0.2, 0.2 + 2e-7, 0.4, 0.4 + 5e-10, 0.5};
        for (std::size_t k = 1; k < cuts.size(); ++k) {
            patches.push_back({strip, rectangle(cuts[k - 1], cuts[k], 0, 1), 2});
            patches.push_back({sphere(), rectangle(cuts[k - 1], cuts[k], v, 1), 3});
        }
        const TriMesh mesh = triangulate(patches, 0.1);
        checkSurface(mesh, 1, false, fromSphere);
        const std::map<int, double> found = areas(mesh);
        EXPECT_NEAR(found.at(1), 0.5 * (std::sin(0.8) - std::sin(0.6)), 1e-3);
        EXPECT_EQ(found.count(2), 0u);
        EXPECT_NEAR(found.at(3), 0.5 * (std::sin(1) - std::sin(0.8)), 1e-3);
    }
}

TEST(Strips, ThatAreMuchNarrowerThanTheTriangles)
{
    // Their sides are cut into straight pieces. Without points opposite to each other these would
    // cross, and the triangles between them would lie across the strip.
    const double a = 2 * PI;
    for (const Surface& surface : {cylinder(), sphere(), torus(1, 0.4)})
        for (const double width : {1e-2, 1e-3, 1e-4, 1e-5, 2e-6})
            for (const double h : {0.7, 0.4, 0.2}) {
                SCOPED_TRACE(testing::Message() << width << ", h " << h);
                // The corners are in different places everywhere.
                std::vector<Patch> patches;
                double v = 0.3;
                for (const auto& [start, cut, height] : {std::array{0.0, 0.3, 0.4},
                                                         {1.0, 0.1, width},
                                                         {-0.2, 0.43, 0.3 * width},
                                                         {2.0, 0.77, width},
                                                         {0.7, 0.5, 0.5}}) {
                    for (const auto& [from, to] : {std::pair{0.0, cut}, {cut, 1.0}})
                        patches.push_back(
                            {surface, rectangle(start + from * a, start + to * a, v, v + height),
                             int(patches.size()) + 1});
                    v += height;
                }
                const TriMesh mesh = triangulate(patches, h);
                checkSurface(mesh, 0, false);
                EXPECT_EQ(areas(mesh).size(), patches.size());
                EXPECT_GT(edgeLengths(mesh).most, 0.7); // it is not refined to the width
                EXPECT_LT(mesh.triangles.size(), 200 + 60 / (h * h));
            }
}

TEST(Strips, NecksBetweenTheSamePoints)
{
    // Two patches touch each other in two points, and both are so narrow there that an edge would
    // go straight across. It would be the same one for both.
    for (const double width : {0.2, 0.05, 7e-3, 1e-3, 1e-5}) {
        SCOPED_TRACE(width);
        const double w = width / 2;
        Mesh1D sandglass;
        addLoop(sandglass, {{-1, -1}, {1, -1}, {w, 0}, {1, 1}, {-1, 1}, {-w, 0}});
        const Surface flat = [](double u, double v) { return Point3{u, v}; };
        const Surface bent = [=](double u, double v) { return Point3{u, w * w - u * u, v}; };
        for (const double h : {0.3, 0.1}) {
            const TriMesh mesh = triangulate({{flat, sandglass, 1}, {bent, sandglass, 2}}, h);
            checkSurface(mesh, 0, false); // two disks that share two points
            EXPECT_LT(mesh.triangles.size(), 3000 + 20 / (h * h));
        }
    }
}

TEST(Strips, TinyPatchesAroundAPole)
{
    // Their sides are so short that it matters where exactly the corner of one is on the other.
    for (double small = 1e-3; small > 1e-10; small *= 0.23)
        for (const double part : {0.001, 0.02, 0.1, 0.37}) {
            SCOPED_TRACE(testing::Message() << small << ", " << part);
            const double v = PI / 2 - small, a = 2 * PI;
            const TriMesh mesh = triangulate({{sphere(), rectangle(0.3, 0.3 + a, 0.8, v), 1},
                                              {sphere(), rectangle(0, part * a, v, PI / 2), 2},
                                              {sphere(), rectangle(part * a, a, v, PI / 2), 3}},
                                             0.2);
            checkSurface(mesh, 1, false, fromSphere);
        }
}

TEST(Strips, TinyPatchesInTinyPatches)
{
    // The details have quite different sizes, so none of them can be taken for nothing.
    const double a = 2 * PI, end = PI / 2;
    for (const double large : {1e-2, 1e-4, 4e-6})
        for (const double small : {0.1, 5e-3, 1e-4}) {
            SCOPED_TRACE(testing::Message() << large << ", " << small);
            const double v = end - large, w = end - small * large;
            const TriMesh mesh =
                triangulate({{sphere(), rectangle(0.6, 0.6 + a, 0.8, v), 1},
                             {sphere(), rectangle(0, 0.05 * a, v, w), 2},
                             {sphere(), rectangle(0.05 * a, 0.6 * a, v, w), 3},
                             {sphere(), rectangle(0.6 * a, a, v, w), 4},
                             {sphere(), rectangle(0.2, 0.2 + 0.6 * a, w, end), 5},
                             {sphere(), rectangle(0.2 + 0.6 * a, 0.2 + a, w, end), 6}},
                            0.1);
            checkSurface(mesh, 1, false, fromSphere);
        }
}

// ---- Shapes that could take very long ----

TEST(Speed, SurfacesWithManyHoles)
{
    Mesh1D boundary = rectangle(0, 1, 0, 1);
    for (int i = 0; i < 20; ++i)
        for (int j = 0; j < 20; ++j)
            addLoop(boundary, reversed(circle((i + 0.5) / 20, (j + 0.5) / 20, 0.015, 12)));
    const Patch patch{graph([](double x, double y) { return 0.1 * std::sin(5 * x + 3 * y); }),
                      boundary};
    TriMesh mesh;
    EXPECT_LT(secondsOf([&] { mesh = triangulate(patch, 0.01); }), PATIENCE);
    checkSurface(mesh, 1 - 400, false);
}

TEST(Speed, ManyPatches)
{
    std::vector<Patch> patches;
    const Surface surface = graph([](double x, double y) { return 0.1 * std::sin(5 * x + 3 * y); });
    for (int i = 0; i < 25; ++i)
        for (int j = 0; j < 25; ++j)
            patches.push_back({surface, rectangle(i / 25., (i + 1) / 25., j / 25., (j + 1) / 25.),
                               1 + (i + j) % 7});
    TriMesh mesh;
    EXPECT_LT(secondsOf([&] { mesh = triangulate(patches, 0.02); }), PATIENCE);
    checkSurface(mesh, 1, false);
}

} // namespace
} // namespace adelaide
