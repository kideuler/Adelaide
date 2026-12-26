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

    // There the coordinates are multiples of 2e-6, and a normal has an error of some degrees.
    const TriMesh rough = triangulate(at(1e10), 0.2);
    checkSurface(rough, 2, true);
    EXPECT_NEAR(areaOf(rough), 4 * PI, 0.2);
    expectError(ErrorCode::InvalidInput, "h is too small for coordinates as large as these",
                [&] { triangulate(at(1e14), 0.2); });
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
        expectError(ErrorCode::InvalidInput, "would have about 2.9e+13 triangles", run(1e-6));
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
    options.maxTurn = 5;
    const TriMesh fine = triangulate(BALL, 0.5, options);
    checkSurface(fine, 2, true, fromSphere);
    EXPECT_NEAR(measure(fine).meanEdge, 5 * PI / 180, 0.005);
    for (const double turn : {0.0, -1.0, NOT_A_NUMBER}) {
        options.maxTurn = turn;
        expectError(ErrorCode::InvalidInput, "maxTurn must be more than 0",
                    [&] { triangulate(BALL, 0.5, options); });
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
        expectError(code, text,
                    [&, &boundary = boundary] { triangulate(Patch{cylinder(), boundary}, 0.2); });
    }
    expectError(ErrorCode::InvalidInput, "there are no patches",
                [] { triangulate(std::vector<Patch>{}, 0.2); });
    Options options;
    options.keepSegments = true;
    expectError(ErrorCode::TooCoarse, "segments are too long",
                [&] { triangulate(PIPE, 0.2, options); });
}

TEST(SurfaceErrors, EdgesOfSeveralPatches)
{
    // The segments that cross are in the second patch.
    Mesh1D bowTie;
    addLoop(bowTie, {{0, 0}, {2, 2}, {2, 0}, {0, 2}});
    for (int k = 0; k < 4; ++k) bowTie.segments[k].edge = 11 + k;
    try {
        triangulate({PIPE, {cylinder(), bowTie}}, 0.2);
        ADD_FAILURE() << "nothing was thrown";
    } catch (const Error& e) {
        EXPECT_EQ(e.code(), ErrorCode::Crossing);
        EXPECT_EQ(std::set<int>(e.edges().begin(), e.edges().end()), (std::set<int>{11, 13}));
    }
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
    expectError(ErrorCode::SamplingFailed, "the surface is not finite at u = 0.5, v = ",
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

TEST(BadSurfaces, Noise)
{
    // As if the function had been computed with single precision
    const double expected = double(
        triangulate(Patch{graph([](double, double) { return 0; }), SQUARE}, 0.1).triangles.size());
    for (const double noise : {1e-14, 1e-10, 1e-7, 1e-6, 1e-5}) {
        SCOPED_TRACE(noise);
        const Surface surface = graph(
            [=](double x, double y) { return noise * std::sin(1e7 * x) * std::sin(1.3e7 * y); });
        const TriMesh mesh = triangulate(Patch{surface, SQUARE}, 0.1);
        checkSurface(mesh, 1, false);
        if (noise > 1e-6) continue; // that much looks like bends
        EXPECT_NEAR(double(mesh.triangles.size()) / expected, 1, 0.1);
        EXPECT_GT(measure(mesh).minAngle, 30);
    }
    const auto single = [](double u, double v) {
        const float a = float(u), b = float(v);
        return Point3{std::cos(b) * std::cos(a), std::cos(b) * std::sin(a), std::sin(b)};
    };
    const TriMesh mesh = triangulate(Patch{single, wholeSphere()}, 0.2);
    EXPECT_NEAR(areaOf(mesh), 4 * PI, 0.15);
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

TEST(BadSurfaces, WrongDerivatives)
{
    // If they are not finite, the library finds them itself.
    const auto pipe = [](Point3 du) {
        return Patch{[=](double u, double v) {
                         return SurfacePoint{{std::cos(u), std::sin(u), v}, du, {1, 0, 0}};
                     },
                     rectangle(0, 2 * PI, 0, 2)};
    };
    checkSurface(triangulate(pipe({NOT_A_NUMBER, 0, 0}), 0.2), 0, false, fromCylinder);
    checkSurface(triangulate(pipe({INF, 0, 0}), 0.2), 0, false, fromCylinder);
    const double time = secondsOf([&] {
        EXPECT_THROW(triangulate(pipe({0, 0, 1}), 0.2), Error);
        EXPECT_THROW(triangulate(pipe({0, 0, 0}), 0.2), Error);
    });
    EXPECT_LT(time, PATIENCE);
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
        graph([](double x, double) { return std::abs(x - 0.473) * 1e6; }),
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
