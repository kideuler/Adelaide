// Meshes of surfaces that are given as functions of two parameters.
#include "patchwork.hpp"
#include "surface_support.hpp"

namespace adelaide {
namespace {

const auto fromSphere = [](Point3 p) { return norm(p) - 1; };
const auto fromCylinder = [](Point3 p) { return std::hypot(p.x, p.y) - 1; };

const Patch BALL{sphere(), wholeSphere()}, PIPE{cylinder(), rectangle(0, 2 * PI, 0, 5)};

/// Squeezes a square into a disk, and wraps a sphere with that: its whole boundary is one place.
Point3 wrapped(double x, double y)
{
    const double u = x * std::sqrt(1 - y * y / 2), v = y * std::sqrt(1 - x * x / 2),
                 d = std::hypot(u, v), f = d > 0 ? std::sin(PI * d) / d : PI;
    return {f * u, f * v, std::cos(PI * d)};
}

/// A sphere on a square ring: both boundaries of that are poles.
Point3 onRing(double x, double y)
{
    const double d = std::hypot(x, y), a = PI * (std::max(std::abs(x), std::abs(y)) - 1);
    return {std::sin(a) * x / d, std::sin(a) * y / d, std::cos(a)};
}

/// Side k of a cube that is blown up to a sphere.
Patch cubeSide(int k)
{
    const auto f = [k](double u, double v) {
        const double sign = k < 3 ? 1 : -1;
        std::array<double, 3> x;
        x[k % 3] = sign;
        x[(k + 1) % 3] = sign * std::tan(u);
        x[(k + 2) % 3] = std::tan(v);
        const double r = std::hypot(x[0], x[1], x[2]);
        return Point3{x[0] / r, x[1] / r, x[2] / r};
    };
    return {f, rectangle(-PI / 4, PI / 4, -PI / 4, PI / 4), k + 1};
}

std::vector<Shape> shapes()
{
    const double ball = 4 * PI / 3;
    const Mesh1D around = rectangle(0, 2 * PI, 0, 2 * PI);
    std::vector<Shape> all{
        {"sphere", {BALL}, 2, true, 4 * PI, ball, fromSphere},
        {"half a sphere",
         {{sphere(), rectangle(0, 2 * PI, 0, PI / 2)}},
         1,
         false,
         2 * PI,
         0,
         fromSphere},
        {"an eighth of a sphere",
         {{sphere(), rectangle(0, PI / 2, 0, PI / 2)}},
         1,
         false,
         PI / 2,
         0,
         fromSphere},
        {"pipe", {PIPE}, 0, false, 10 * PI, 0, fromCylinder},
        {"part of a pipe", {{cylinder(), rectangle(0.3, 5, 0, 2)}}, 1, false, 9.4, 0, fromCylinder},
        {"torus",
         {{torus(1, 0.4), around}},
         0,
         true,
         1.6 * PI * PI,
         0.32 * PI * PI,
         [](Point3 p) { return std::hypot(std::hypot(p.x, p.y) - 1, p.z) - 0.4; }},
        {"disk",
         {{disk(), rectangle(0, 2 * PI, 0, 1)}},
         1,
         false,
         PI,
         0,
         [](Point3 p) { return p.z; }},
        {"waves",
         {{graph([](double x, double y) { return 0.3 * std::sin(3 * x) * std::cos(3 * y); }),
           rectangle(-2, 2, -2, 2)}},
         1,
         false,
         0,
         0,
         [](Point3 p) { return p.z - 0.3 * std::sin(3 * p.x) * std::cos(3 * p.y); }},
        {"screw",
         {{[](double u, double v) { return Point3{v * std::cos(u), v * std::sin(u), 0.3 * u}; },
           rectangle(0, 4 * PI, 0.2, 1)}}},
        {"sphere with two holes",
         {{sphere(), plus(plus(wholeSphere(), reversed(circle(1.5, 0.2, 0.4, 10))),
                          reversed(circle(4, -0.3, 0.6, 14)))}},
         0,
         false,
         0,
         0,
         fromSphere},
        {"whole boundary in one place",
         {{wrapped, rectangle(-1, 1, -1, 1)}},
         2,
         true,
         4 * PI,
         ball,
         fromSphere,
         15},
        {"both boundaries are poles",
         {{onRing, plus(rectangle(-2, 2, -2, 2), reversed(box(-1, -1, 1, 1)))}},
         2,
         true,
         4 * PI,
         ball,
         fromSphere,
         1},
    };
    for (const double degrees : {45.0, 20.0, 5.0}) {
        const double slope = std::tan(degrees * PI / 180);
        all.push_back({"cone with " + std::to_string(int(degrees)) + " degrees",
                       {{cone(slope), rectangle(0, 2 * PI, 0, 2)}},
                       1,
                       false,
                       4 * PI * slope * std::hypot(1, slope),
                       0,
                       [=](Point3 p) { return std::hypot(p.x, p.y) - slope * p.z; },
                       degrees == 5 ? 5.0 : 15.0});
    }

    // With one side only. There the triangles change their direction at the seam.
    all.push_back({"Moebius strip",
                   {{[](double u, double v) {
                         const double r = 1 + v * std::cos(u / 2);
                         return Point3{r * std::cos(u), r * std::sin(u), v * std::sin(u / 2)};
                     },
                     rectangle(0, 2 * PI, -0.35, 0.35)}},
                   0});
    all.push_back({"Klein bottle",
                   {{[](double u, double v) {
                         const double c = std::cos(u / 2), s = std::sin(u / 2), a = std::sin(v),
                                      b = std::sin(2 * v), r = 1 + 0.35 * (c * a - s * b);
                         return Point3{r * std::cos(u), r * std::sin(u), 0.35 * (s * a + c * b)};
                     },
                     around}},
                   0,
                   true});

    // Several patches
    all.push_back({"can",
                   {{cylinder(), rectangle(0, 2 * PI, 0, 2), 1},
                    {disk(2), rectangle(2 * PI, 0, 0, 1), 2},
                    {disk(0), rectangle(0, 2 * PI, 0, 1), 3}},
                   2,
                   true,
                   6 * PI,
                   2 * PI});
    std::vector<Patch> cube, fan;
    for (int k = 0; k < 6; ++k) cube.push_back(cubeSide(k));
    all.push_back({"sphere without poles", cube, 2, true, 4 * PI, ball, fromSphere});
    for (int k = 0; k < 3; ++k)
        fan.push_back({[a = 2 * PI * k / 3](double u, double v) {
                           return Point3{u * std::cos(a), u * std::sin(a), v};
                       },
                       rectangle(0, 1, 0, 2), k + 1});
    all.push_back({"three planes that meet at a line", fan, 1, false, 6});
    return all;
}

TEST(Surfaces, AllShapes)
{
    for (const Shape& shape : shapes())
        for (const double h : {0.4, 0.12}) {
            SCOPED_TRACE(testing::Message() << shape.name << ", h " << h);
            const TriMesh mesh = triangulate(shape.patches, h);
            checkSurface(mesh, shape);
            const double tolerance = h > 0.2 ? 0.05 : 0.02;
            if (shape.area != 0) {
                EXPECT_NEAR(areaOf(mesh) / shape.area, 1, tolerance);
            }
            if (shape.volume != 0) {
                EXPECT_NEAR(volumeOf(mesh) / shape.volume, 1, 2 * tolerance);
            }
            EXPECT_GT(measure(mesh).minAngle, shape.minAngle);
        }
}

TEST(Surfaces, EdgesAreAsLongAsWanted)
{
    // In the second one a step in y is ten times as long as one in x, and both change on the way.
    const Patch uneven{[](double u, double v) {
                           const double x = u + 0.3 * u * u, y = 10 * v + 2 * std::sin(3 * v);
                           return Point3{x, y, 0.5 * std::sin(2 * x) * std::cos(0.8 * y)};
                       },
                       rectangle(0, 4, 0, 1)};
    for (const auto& [patch, h] :
         {std::pair{Patch{sphere(6), wholeSphere()}, 0.9}, {uneven, 0.2}}) {
        SCOPED_TRACE(h);
        const TriMesh mesh = triangulate(patch, h);
        const EdgeLengths edges = edgeLengths(mesh);
        EXPECT_NEAR(edges.mean, 0.96, 0.03);
        EXPECT_LT(edges.deviation, 0.12);
        EXPECT_GT(edges.least, 0.5);
        EXPECT_LT(edges.most, 1.5);
        EXPECT_GT(measure(mesh).minAngle, 30);
        for (const double size : mesh.h) EXPECT_DOUBLE_EQ(size, h);
    }
}

TEST(Surfaces, ParameterizationDoesNotMatter)
{
    // The same pipe in other coordinates: (angle, height) = (a u + b v, c u + d v)
    const double c = std::cos(0.5), s = std::sin(0.5);
    const std::size_t expected = triangulate(PIPE, 0.2).triangles.size();
    for (const auto& [name, m] :
         std::map<std::string, std::array<double, 4>>{{"large numbers", {1e-12, 0, 0, 1e-12}},
                                                      {"small numbers", {1e12, 0, 0, 1e12}},
                                                      {"one large, one small", {1e9, 0, 0, 1e-9}},
                                                      {"sheared", {1, 3, 0, 1}},
                                                      {"turned", {c, -s, s, c}},
                                                      {"mirrored", {0, 1, 1, 0}},
                                                      {"backwards", {-1, 0, 0, -1}}}) {
        SCOPED_TRACE(name);
        const auto [a, b, d, e] = m;
        const double area = a * e - b * d;
        Mesh1D boundary = PIPE.boundary;
        for (Point3& p : boundary.points)
            p = {(e * p.x - b * p.y) / area, (a * p.y - d * p.x) / area};
        const TriMesh mesh = triangulate(Patch{[n = m](double u, double v) {
                                                   const double angle = n[0] * u + n[1] * v;
                                                   return Point3{std::cos(angle), std::sin(angle),
                                                                 n[2] * u + n[3] * v};
                                               },
                                               boundary},
                                         0.2);
        checkSurface(mesh, 0, false, fromCylinder);
        EXPECT_NEAR(double(mesh.triangles.size()) / double(expected), 1, 0.05);
        EXPECT_LT(edgeLengths(mesh).deviation, 0.1);
        EXPECT_GT(measure(mesh).minAngle, 30);
    }
}

TEST(Surfaces, TrianglesFaceTheNormal)
{
    // It follows from the direction of the boundary.
    for (const double sign : {1.0, -1.0}) {
        const Mesh1D boundary = sign > 0 ? wholeSphere() : rectangle(2 * PI, 0, -PI / 2, PI / 2);
        const TriMesh mesh = triangulate(Patch{sphere(), boundary}, 0.2);
        checkSurface(mesh, 2, true, fromSphere);
        for (const auto& t : mesh.triangles) {
            const Point3 n = normalOf(mesh, t);
            EXPECT_GT(sign * dot(n, mesh.points[t[0]]), 0.95 * norm(n));
        }
        EXPECT_NEAR(volumeOf(mesh), sign * 4 * PI / 3, 0.1);
    }
}

TEST(Surfaces, FlatPatchIsLikeAPlaneDomain)
{
    Mesh1D boundary = rectangle(0, 2, 0, 1);
    addLoop(boundary, reversed(circle(0.7, 0.5, 0.3, 24)));
    const Patch patch{graph([](double, double) { return 3; }), boundary};
    const TriMesh mesh = triangulate(patch, 0.1);
    checkMesh(mesh, 2 - polygonArea(24, 0.3), 0);
    const std::size_t expected =
        triangulate(splitLongSegments(boundary, 0.1), 0.1).triangles.size();
    EXPECT_NEAR(double(mesh.triangles.size()) / double(expected), 1, 0.03);
}

// ---- The function ----

TEST(Surfaces, DerivativesSaveCalls)
{
    int calls = 0;
    const auto place = [&calls](double u, double v) {
        ++calls;
        const double a = std::cos(u), b = std::sin(u), c = std::cos(v), d = std::sin(v);
        return SurfacePoint{{c * a, c * b, d}, {-c * b, c * a, 0}, {-d * a, -d * b, c}};
    };
    const Surface with = place, without = [=](double u, double v) { return place(u, v).p; };
    std::array<double, 2> callsPerTriangle;
    for (const bool is : {false, true}) {
        calls = 0;
        const TriMesh mesh = triangulate(Patch{is ? with : without, wholeSphere()}, 0.05);
        checkSurface(mesh, 2, true, fromSphere);
        EXPECT_GT(measure(mesh).minAngle, 28);
        callsPerTriangle[is] = calls / double(mesh.triangles.size());
    }
    EXPECT_LT(callsPerTriangle[true], 10);
    EXPECT_LT(callsPerTriangle[true], 0.4 * callsPerTriangle[false]);
}

TEST(Surfaces, DerivativesCanBeMissing)
{
    const Surface sphereOfPoints = sphere();
    const double h = 0.2;
    const TriMesh expected = triangulate(Patch{sphereOfPoints, wholeSphere()}, h);
    const auto near = [](double u, double v) { // on one half of it, except at the pole
        const double a = std::cos(u), b = std::sin(u), c = std::cos(v), d = std::sin(v);
        SurfacePoint s{{c * a, c * b, d}};
        if (v > 0 && v < 1.57) s = {s.p, {-c * b, c * a, 0}, {-d * a, -d * b, c}};
        return s;
    };
    const auto nowhere = [&](double u, double v) { return SurfacePoint{sphereOfPoints(u, v).p}; };
    for (const Surface& surface : {Surface(near), Surface(nowhere)}) {
        const TriMesh mesh = triangulate(Patch{surface, wholeSphere()}, h);
        checkSurface(mesh, 2, true, fromSphere);
        EXPECT_GT(measure(mesh).minAngle, 28);
        EXPECT_NEAR(double(mesh.triangles.size()) / double(expected.triangles.size()), 1, 0.03);
    }
    EXPECT_EQ(triangulate(Patch{nowhere, wholeSphere()}, h).triangles, expected.triangles);
}

TEST(Surfaces, FunctionIsOnlyCalledInTheDomain)
{
    // The square root of a negative number would be NaN.
    const std::vector<Point3> corners{{0, 0}, {1, 0}, {1, 0.4}, {0.4, 0.4}, {0.4, 1}, {0, 1}};
    const auto isInside = [](double u, double v) {
        constexpr double E = 1e-14; // rounding errors
        return u >= 0 && v >= 0 && u <= 1 + E && v <= 1 + E && (u <= 0.4 + E || v <= 0.4 + E) &&
               std::max(std::abs(u - 0.2), std::abs(v - 0.2)) >= 0.1 - E;
    };
    Mesh1D boundary;
    addLoop(boundary, corners);
    addLoop(boundary, reversed(box(0.1, 0.1, 0.3, 0.3)));
    int outside = 0;
    const Surface surface = [&](double u, double v) {
        outside += !isInside(u, v);
        return Point3{u * std::sqrt(u), v * std::sqrt(v), u * v};
    };
    for (const SizeField& h :
         {SizeField(0.1), SizeField([](Point3 p) { return 0.005 + 0.2 * std::hypot(p.x, p.y); })})
        checkSurface(triangulate(Patch{surface, boundary}, h), 0, false);
    EXPECT_EQ(outside, 0);
}

TEST(Surfaces, SameMeshEachTime)
{
    const auto run = [] {
        return triangulate(BALL, [](Point3 p) { return 0.03 + 0.2 * length(p, {0, 0.6, 0.8}); });
    };
    EXPECT_TRUE(isSame(run(), run()));
    checkThreads(run);
}

// ---- Boundaries and what is inside of them ----

TEST(Surfaces, OutputTellsWherePointsAndSegmentsComeFrom)
{
    // The half pipes start at different corners, so the second one runs down.
    const Patch front{cylinder(), rectangle(0, PI, 0, 2), 4},
        back{cylinder(), rectangle(2 * PI, PI, 2, 0), 5};
    const TriMesh mesh = triangulate({front, back}, 0.3);
    checkSurface(mesh, 0, false, fromCylinder);

    std::vector<Point3> corners;
    for (const Patch& patch : {front, back})
        for (const Point3 p : patch.boundary.points) corners.push_back(patch.surface(p.x, p.y).p);
    std::set<int> sources;
    for (std::size_t v = 0; v < mesh.points.size(); ++v) {
        if (mesh.source[v] < 0) continue;
        EXPECT_EQ(length(mesh.points[v], corners.at(mesh.source[v])), 0);
        EXPECT_TRUE(sources.insert(mesh.source[v]).second);
    }
    EXPECT_EQ(sources.size(), 4u); // each corner is one of both patches

    // Edges 2 and 4 are the sides at which they meet: there is only one of the two.
    std::map<int, int> count;
    for (const Segment& s : mesh.segments) {
        ++count[s.edge];
        const bool isSide = s.edge == 2 || s.edge == 4;
        EXPECT_EQ(std::min(s.matLeft, s.matRight), isSide ? 4 : 0);
        EXPECT_GE(std::max(s.matLeft, s.matRight), isSide ? 5 : 4);
        EXPECT_EQ(s.side == 0, isSide);
    }
    EXPECT_EQ(count[1] + count[3], 2 * 2 * 11); // pi / 0.3
    EXPECT_EQ(count[2] + count[4], 2 * 7);
}

TEST(Surfaces, SidesAreJoinedHoweverTheyRun)
{
    // Two sides meet that run in other directions, with another speed and with other corners.
    const Patch low{graph([](double, double) { return 0; }), rectangle(0, 2, 0, 1), 1};
    const auto high = [](double from, double to, int mat) {
        return Patch{[=](double u, double v) {
                         const double s = u * u; // runs from 1 to 0
                         return Point3{from + (to - from) * s, 1 + 0.6 * v, 0.8 * v};
                     },
                     rectangle(0, 1, 0, 1), mat};
    };
    const TriMesh mesh = triangulate({low, high(1.3, 0, 2), high(1.3, 2, 3)}, 0.1);
    checkSurface(mesh, 1, false);
    EXPECT_NEAR(areaOf(mesh), 4, 1e-9);
    for (const auto& [mat, area] : areas(mesh))
        EXPECT_NEAR(area, mat == 1 ? 2 : mat == 2 ? 1.3 : 0.7, 1e-9);
}

TEST(Surfaces, InterfacesAndLines)
{
    // A spiral around a pipe divides it. Another line has free ends.
    std::vector<Point3> spiral;
    for (int k = 0; k <= 5; ++k) spiral.push_back({2 * PI * k / 5, double(k)});
    Mesh1D boundary = withLine(PIPE.boundary, spiral, 1, 2);
    const TriMesh divided = triangulate(Patch{cylinder(), boundary}, 0.2);
    checkSurface(divided, 0, false, fromCylinder);
    EXPECT_NEAR(areas(divided).at(1), 5 * PI, 0.1);
    EXPECT_NEAR(areas(divided).at(2), 5 * PI, 0.1);
    for (const Segment& s : divided.segments)
        if (s.edge == 9) {
            for (const int v : {s.a, s.b}) {
                const Point3 p = divided.points[v];
                const double turns = p.z / 5 * 2 * PI;
                EXPECT_NEAR(length(p, {std::cos(turns), std::sin(turns), p.z}), 0, 1e-9);
            }
            EXPECT_EQ(std::pair(s.matLeft, s.matRight), std::pair(1, 2));
        }

    boundary = withLine(PIPE.boundary, {{1, 1}, {4, 1}, {4, 3}});
    const TriMesh lined = triangulate(Patch{cylinder(), boundary, 7}, 0.2);
    checkSurface(lined, 0, false, fromCylinder);
    double length9 = 0;
    for (const Segment& s : lined.segments) {
        if (s.edge != 9) continue;
        length9 += length(lined.points[s.a], lined.points[s.b]);
        EXPECT_EQ(std::pair(s.matLeft, s.matRight), std::pair(7, 7));
    }
    EXPECT_NEAR(length9, 5, 0.01);
}

TEST(Surfaces, PointsWithoutSegments)
{
    Mesh1D boundary = PIPE.boundary;
    boundary.points.push_back({1, 1});
    boundary.points.push_back({4, 2.5});
    boundary.points.push_back({4, 7}); // outside
    const TriMesh mesh = triangulate(Patch{cylinder(), boundary}, 0.2);
    checkSurface(mesh, 0, false, fromCylinder);
    std::map<int, Point3> at;
    for (std::size_t v = 0; v < mesh.points.size(); ++v) at[mesh.source[v]] = mesh.points[v];
    EXPECT_NEAR(length(at.at(4), {std::cos(1), std::sin(1), 1}), 0, 1e-15);
    EXPECT_NEAR(length(at.at(5), {std::cos(4), std::sin(4), 2.5}), 0, 1e-15);
    EXPECT_EQ(at.count(6), 0u);
}

TEST(Surfaces, DirectionOfLoopsCanBeIgnored)
{
    Options options;
    options.interior = Interior::EvenOdd;
    const Patch patch{sphere(), plus(wholeSphere(), circle(3, 0, 0.5, 30))};
    checkSurface(triangulate(patch, 0.2, options), 1, false, fromSphere);
}

TEST(Surfaces, SegmentsCanBeKept)
{
    Options options;
    options.keepSegments = true;
    Mesh1D boundary;
    addLoop(boundary, circle(0, 0, 0.5, 40));
    const TriMesh mesh = triangulate(Patch{sphere(), boundary}, 0.05, options);
    checkSurface(mesh, 1, false, fromSphere);
    EXPECT_EQ(mesh.segments.size(), 40u);
    options.keepSegments = false;
    EXPECT_GT(triangulate(Patch{sphere(), boundary}, 0.05, options).segments.size(), 60u);
}

// ---- Sizes ----

TEST(Regions, StartWithShortEdges)
{
    // A pipe that is as long as 1000 of its segments, unrolled. The proportions are quite different
    // in the (u, v) plane.
    const Surface surface = cylinder(0.5);
    detail::Part part;
    part.surface = [&](detail::Vec2 x) { return surface(x.x, x.y); };
    std::vector<detail::Place> places;
    constexpr int n = 1000;
    for (int k = 0; k <= n; ++k) places.push_back({surface(0, k).p});
    for (int k = 0; k <= n; ++k)
        part.places.push_back(k), part.points.push_back({2 * PI, double(k)});
    for (int k = n; k >= 0; --k) part.places.push_back(k), part.points.push_back({0, double(k)});
    for (int k = 0; k < 2 * n + 2; ++k) part.segments.push_back({k, (k + 1) % (2 * n + 2)});
    part.isAtPole.assign(part.segments.size(), false);
    const detail::Region region = regionOf(part, places);

    const detail::Cdt& flat = region.mesh.flat;
    EXPECT_EQ(defects(flat), "");
    EXPECT_EQ(int(flat.T.size()), 2 * n);
    for (const detail::Triangle& t : flat.T)
        for (int i = 0; i < 3; ++i)
            EXPECT_LT(std::abs(region.mesh.spots[t.v[i]].p.z -
                               region.mesh.spots[t.v[detail::next(i)]].p.z),
                      1.5);
}

TEST(Regions, NarrowStripsWithoutDerivatives)
{
    // Between two places of a narrow strip there can be nothing but rounding errors, if they are
    // too close to each other.
    for (const double width : {1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-13}) {
        SCOPED_TRACE(width);
        const Surface surface = [=](double u, double v) {
            return Point3{sphere()(u, 0.7 + width * v).p};
        };
        detail::Part part;
        part.surface = [&](detail::Vec2 x) { return surface(x.x, x.y); };
        part.noise = 2e-16;
        std::vector<detail::Place> places;
        for (const auto& [u, v] : {std::pair{0, 0}, {1, 0}, {1, 1}, {0, 1}}) {
            const int k = int(places.size());
            places.push_back({surface(u, v).p});
            part.places.push_back(k), part.points.push_back({double(u), double(v)});
            part.segments.push_back({k, (k + 1) % 4});
        }
        part.isAtPole.assign(4, false);
        EXPECT_NEAR(areaOf(regionOf(part, places)) / (width * std::cos(0.7)), 1, 0.02);
    }
}

TEST(Tips, HowLongARingIs)
{
    using detail::Tip;
    EXPECT_EQ(Tip::lengthOf({}, 1), 0);
    EXPECT_NEAR(Tip::lengthOf({{1, 0.5}}, 0.5), 0.25, 1e-15);
    EXPECT_NEAR(Tip::lengthOf({{1, 0.5}}, 4), 2, 1e-15);
    const std::vector<Tip::Ring> cone{{0.25, 0.05}, {0.5, 0.1}, {1, 0.2}},
        cusp{{0.25, 0.0625}, {0.5, 0.25}, {0.99, 0.9801}, {1, 1}}, pipe{{1, 2}, {3, 2}};
    EXPECT_NEAR(Tip::lengthOf(cone, 0.75), 0.15, 1e-15);
    EXPECT_NEAR(Tip::lengthOf(cone, 100), 20, 1e-12);
    EXPECT_NEAR(Tip::lengthOf(cusp, 10), 100, 1e-10);
    EXPECT_NEAR(Tip::lengthOf(pipe, 10), 2, 1e-15);
}

TEST(Surfaces, SizesFollowAFunction)
{
    // Fine at a place in the middle, at the seam, and at a pole.
    for (const Point3 fine : {Point3{0, 0.6, 0.8}, Point3{1, 0, 0}, Point3{0, 0, 1}}) {
        SCOPED_TRACE(testing::Message() << fine.x << " " << fine.y << " " << fine.z);
        const auto h = [=](Point3 p) { return 0.01 + 0.2 * length(p, fine); };
        const TriMesh mesh = triangulate(BALL, h);
        checkSurface(mesh, 2, true, fromSphere);
        checkSizes(mesh, 0.3);
        for (std::size_t v = 0; v < mesh.points.size(); ++v)
            EXPECT_NEAR(mesh.h[v], h(mesh.points[v]), 1e-12);
        EXPECT_LT(mesh.triangles.size(), triangulate(BALL, 0.05).triangles.size());
    }
}

TEST(Surfaces, SizesAreLoweredWhereTheyGrowTooFast)
{
    const auto h = [](Point3 p) { return p.z < 0 ? 0.03 : 0.5; };
    const TriMesh mesh = triangulate(BALL, h);
    checkSurface(mesh, 2, true, fromSphere);
    checkGrowth(mesh, 0.3);
    EXPECT_GT(measure(mesh).minAngle, 25);

    SizeField fast = h;
    fast.maxGrowth = 2;
    EXPECT_LT(double(triangulate(BALL, fast).triangles.size()),
              0.95 * double(mesh.triangles.size()));
}

TEST(Surfaces, AdaptiveLoop)
{
    // A front across a torus: the mesh gets finer where a function changes much from point to
    // point.
    const Patch patch{torus(1, 0.4), rectangle(0, 2 * PI, 0, 2 * PI)};
    const auto f = [](Point3 p) { return std::tanh(20 * (p.x - 0.3)); };
    TriMesh mesh = triangulate(patch, 0.2);
    for (int round = 0; round < 3; ++round) {
        std::vector<double> sizes = mesh.h;
        for (const auto& t : mesh.triangles)
            for (int i = 0; i < 3; ++i) {
                const int a = t[i], b = t[(i + 1) % 3];
                if (std::abs(f(mesh.points[a]) - f(mesh.points[b])) > 0.2)
                    sizes[a] = std::min(sizes[a], 0.5 * mesh.h[a]);
            }
        mesh = triangulate(patch, interpolate(mesh, sizes));
        checkSurface(mesh, 0, true);
        EXPECT_GT(measure(mesh).minAngle, 25);
    }
    double most = 0;
    for (const auto& t : mesh.triangles)
        most = std::max(most, std::abs(f(mesh.points[t[0]]) - f(mesh.points[t[1]])));
    EXPECT_LT(most, 0.6);
    EXPECT_LT(mesh.triangles.size(), triangulate(patch, 0.03).triangles.size() / 2);
}

TEST(Surfaces, BendsLowerTheSizes)
{
    // However large h is, this many edges go around a pipe. Along it they can be longer.
    Options options;
    const auto around = [&](double h) {
        const TriMesh mesh = triangulate(PIPE, h, options);
        checkSurface(mesh, 0, false, fromCylinder);
        int count = 0;
        for (const Segment& s : mesh.segments) count += s.edge == 1;
        return count;
    };
    EXPECT_EQ(around(100), 8);
    EXPECT_EQ(around(1e30), 8);
    EXPECT_EQ(around(0.2), 32);
    options.maxTurn = 90;
    EXPECT_EQ(around(100), 4);
    options.maxTurn = 10;
    EXPECT_EQ(around(100), 36);
}

TEST(Surfaces, SmallBendsAreTakenForEdges)
{
    // Two planes with a rounded edge between them. If that is tiny, it does not need many points.
    const auto trianglesWith = [](double r) {
        const Surface surface = [=](double u, double v) {
            const double arc = PI / 2 * r;
            if (u < 1) return Point3{u, v, 0};
            if (u > 1 + arc) return Point3{1 + r, v, r + u - 1 - arc};
            const double a = (u - 1) / r;
            return Point3{1 + r * std::sin(a), v, r - r * std::cos(a)};
        };
        const double arc = PI / 2 * r;
        Mesh1D boundary = rectangle(0, 2 + arc, 0, 1);
        boundary = withLine(withLine(boundary, {{1, 0}, {1, 1}}), {{1 + arc, 0}, {1 + arc, 1}});
        const TriMesh mesh = triangulate(Patch{surface, boundary}, 0.1);
        checkSurface(mesh, 1, false);
        return double(mesh.triangles.size());
    };
    const double sharp = 2 * 2.31 / (0.1 * 0.1);
    EXPECT_NEAR(trianglesWith(0.3) / sharp, 1.25, 0.1); // it is larger, too
    EXPECT_GT(trianglesWith(0.03) / sharp, 2);
    EXPECT_NEAR(trianglesWith(0.003) / sharp, 1, 0.15);
}

} // namespace
} // namespace adelaide
