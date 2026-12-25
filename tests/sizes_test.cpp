// Edge lengths that depend on the position: docs/algorithm.md, section 3.
#include "sizes.hpp"
#include "support.hpp"

#include <functional>
#include <limits>
#include <random>

using namespace adelaide;

namespace {

constexpr double INF = std::numeric_limits<double>::infinity();
constexpr double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();

using Function = std::function<double(Point3)>;
using Function1D = std::function<double(double)>;

Mesh1D outline(const std::vector<Point3>& points)
{
    Mesh1D mesh;
    addLoop(mesh, points);
    return mesh;
}

const Mesh1D SQUARE = outline(rectangle(0, 0, 1, 1));

/// The size grows with this slope from a point, a line and a circle, or it goes up and down.
const std::vector<std::pair<std::string, Function>> FUNCTIONS{
    {"point", [](Point3 p) { return 0.01 + 0.2 * std::hypot(p.x - 0.3, p.y - 0.4); }},
    {"line", [](Point3 p) { return 0.01 + 0.2 * std::abs(p.x - 0.6); }},
    {"circle", [](Point3 p) { return 0.01 + 0.2 * std::abs(std::hypot(p.x, p.y) - 0.7); }},
    {"waves", [](Point3 p) { return 0.04 + 0.02 * std::sin(9 * p.x) * std::sin(7 * p.y); }},
};

SizeField withGrowth(SizeField h, double maxGrowth)
{
    h.maxGrowth = maxGrowth;
    return h;
}

TriMesh meshOf(const Mesh1D& outline, const SizeField& h, const Options& options = {})
{
    return triangulate(splitLongSegments(outline, h), h, options);
}

/// Moves the plane z = 0 to another place, where its normal is TILTED, and back.
Point3 move(Point3 p)
{
    const Point3 q = tilt(p);
    return {3 + q.x, -1 + q.y, 2 + q.z};
}
Point3 moveBack(Point3 q)
{
    return {0.6 * (q.x - 3) + 0.8 * (q.z - 2),
            0.48 * (q.x - 3) + 0.8 * (q.y + 1) - 0.36 * (q.z - 2)};
}

template <class Mesh>
Mesh move(Mesh mesh)
{
    for (Point3& p : mesh.points) p = move(p);
    return mesh;
}

// ---- What a size can be ----

double tenth(Point3) { return 0.1; }

TEST(Sizes, NumbersAndFunctions)
{
    struct Functor {
        double value;
        double operator()(Point3) const { return value; }
    };
    const Mesh1D boundary = splitLongSegments(SQUARE, 0.1);
    const TriMesh expected = triangulate(boundary, 0.1);
    EXPECT_EQ(expected.h, std::vector<double>(expected.points.size(), 0.1));

    const TriMesh coarse = triangulate(splitLongSegments(SQUARE, 0.5), 0.5);
    const std::vector<double> values(coarse.points.size(), 0.1);
    float counted = 0.1f;
    for (const SizeField& h :
         {SizeField([](Point3) { return 0.1; }), SizeField(tenth), SizeField(&tenth),
          SizeField(Function(tenth)), SizeField(Functor{0.1}),
          SizeField([counted](Point3) mutable { return (counted += 1, 0.1); })}) {
        const TriMesh mesh = triangulate(boundary, h);
        EXPECT_EQ(mesh.triangles, expected.triangles);
        EXPECT_EQ(mesh.h, expected.h);
        EXPECT_EQ(splitLongSegments(SQUARE, h).points.size(), boundary.points.size());
    }
    const TriMesh mesh = triangulate(boundary, interpolate(coarse, values));
    EXPECT_NEAR(double(mesh.triangles.size()), double(expected.triangles.size()), 4);
    for (const double h : mesh.h) EXPECT_NEAR(h, 0.1, 1e-15);
}

TEST(Sizes, EdgesFollowTheFunction)
{
    for (const auto& [name, h] : FUNCTIONS) {
        SCOPED_TRACE(name);
        const Mesh1D boundary = splitLongSegments(SQUARE, h);
        const TriMesh mesh = triangulate(boundary, h);
        checkMesh(boundary, mesh, 1, 1);
        checkSizes(mesh, 0.3);
        for (std::size_t v = 0; v < mesh.points.size(); ++v)
            EXPECT_LE(mesh.h[v], h(mesh.points[v]));
    }
    // Where the function does not grow too fast it is used as it is.
    const Function& gentle = FUNCTIONS[0].second;
    const TriMesh mesh = meshOf(SQUARE, gentle);
    for (std::size_t v = 0; v < mesh.points.size(); ++v)
        EXPECT_EQ(mesh.h[v], gentle(mesh.points[v]));
}

TEST(Sizes, EdgesFollowTheFunctionBeforeSmoothing)
{
    // This spread goes up to 0.1 if the front does not ask how long the edges are to be at a new
    // point, or if it does not start where the edges are longest in units of h.
    Options options;
    options.smoothingSweeps = 0;
    const auto h = [](Point3 p) { return std::hypot(p.x - 0.4, p.y - 0.45) < 0.2 ? 0.01 : 0.12; };
    const TriMesh mesh = meshOf(SQUARE, h, options);
    double sum = 0;
    for (const auto& [a, b, c] : mesh.triangles)
        for (const auto& [v, w] : {std::pair(a, b), std::pair(b, c), std::pair(c, a)}) {
            const double wanted = 0.5 * (mesh.h[v] + mesh.h[w]);
            sum += std::pow(length(mesh.points[v], mesh.points[w]) / wanted - 0.98, 2);
        }
    EXPECT_LT(std::sqrt(sum / (3 * double(mesh.triangles.size()))), 0.092); // is 0.084
}

TEST(Sizes, BoundaryFollowsTheFunction)
{
    const auto h = [](Point3 p) { return 0.01 + 0.2 * p.x; };
    const Mesh1D fine = splitLongSegments(SQUARE, h);
    for (int k = 0; k < 4; ++k) EXPECT_EQ(length(fine.points[k], SQUARE.points[k]), 0);
    std::map<double, int> pieces; // of the vertical sides
    for (const Segment& s : fine.segments) {
        const Point3 p = fine.points[s.a], q = fine.points[s.b];
        EXPECT_LE(length(p, q), std::max(h(p), h(q)) * (1 + 1e-6));
        EXPECT_GT(length(p, q), 0.9 * std::min(h(p), h(q)));
        if (p.x == q.x) ++pieces[p.x];
    }
    EXPECT_EQ(pieces, (std::map<double, int>{{0, 100}, {1, 5}}));
}

TEST(Sizes, LengthsScaleWithTheInput)
{
    const std::size_t expected = meshOf(SQUARE, FUNCTIONS[2].second).triangles.size();
    for (const double scale : {1e-6, 1e-3, 1e3, 1e6}) {
        const auto h = [&](Point3 p) {
            return scale * FUNCTIONS[2].second({p.x / scale - 1, p.y / scale - 2});
        };
        const TriMesh mesh = meshOf(outline(rectangle(scale, 2 * scale, 2 * scale, 3 * scale)), h);
        checkMesh(mesh, scale * scale, 1);
        checkSizes(mesh, 0.3);
        EXPECT_NEAR(double(mesh.triangles.size()), double(expected), 0.03 * double(expected));
    }
}

TEST(Sizes, AnyPlaneInSpace)
{
    // The function sees points in space.
    const Function& flat = FUNCTIONS[2].second;
    const TriMesh mesh = meshOf(move(SQUARE), [&](Point3 q) { return flat(moveBack(q)); });
    checkMesh(mesh, 1, 1, TILTED);
    checkSizes(mesh, 0.3);
    const double expected = double(meshOf(SQUARE, flat).triangles.size());
    EXPECT_NEAR(double(mesh.triangles.size()), expected, 0.03 * expected);
}

TEST(Sizes, OnlyTheDomainIsLookedAt)
{
    // Long segments, so that some triangles near them would have their best apex outside. And a
    // point that belongs to nothing.
    Mesh1D boundary = SQUARE;
    addLoop(boundary, reversed(circle(0.5, 0.5, 0.2, 6)));
    boundary.points.push_back({7, 7});
    int calls = 0;
    const auto h = [&](Point3 p) {
        ++calls;
        const bool isInSquare = p.x >= 0 && p.x <= 1 && p.y >= 0 && p.y <= 1;
        const bool isInHole = std::hypot(p.x - 0.5, p.y - 0.5) < 0.2 * std::sqrt(0.75) - 1e-9;
        return isInSquare && !isInHole ? 0.02 + 0.1 * p.x : NOT_A_NUMBER;
    };
    const double area = 1 - polygonArea(6, 0.2);
    const TriMesh coarse = triangulate(boundary, h);
    checkMesh(boundary, coarse, area, 0);
    EXPECT_LT(calls, 15 * int(coarse.triangles.size()));
    const TriMesh fine = meshOf(boundary, h);
    checkMesh(fine, area, 0);
    checkSizes(fine, 0.3);
}

TEST(Sizes, FineAtTheBoundaryOnly)
{
    // Wherever the segments end h is so small that a mesh of this size would never fit into any
    // computer. But that is so in a few places only.
    const auto atCorners = [](Point3 p) {
        return 1e-6 + 0.25 * std::hypot(std::min(p.x, 1 - p.x), std::min(p.y, 1 - p.y));
    };
    const TriMesh corners = meshOf(SQUARE, atCorners);
    checkMesh(corners, 1, 1);
    checkSizes(corners, 0.3);
    EXPECT_LT(corners.triangles.size(), 4000u);

    int calls = 0;
    const auto atSides = [&](Point3 p) {
        ++calls;
        return 0.001 + 0.25 * std::min({p.x, 1 - p.x, p.y, 1 - p.y});
    };
    const Mesh1D boundary = splitLongSegments(SQUARE, atSides);
    EXPECT_EQ(boundary.points.size(), 4000u);
    const TriMesh sides = triangulate(boundary, atSides);
    checkSizes(sides, 0.3);
    EXPECT_LT(calls, 20 * int(sides.triangles.size()));
}

TEST(Sizes, TrianglesAreCountedInAdvance)
{
    for (const auto& [name, h] : FUNCTIONS) {
        SCOPED_TRACE(name);
        const SizeField field = h;
        const detail::Sizes sizes(field, {{Point3{0, 0}, Point3{1, 0}, Point3{1, 1}},
                                          {Point3{0, 0}, Point3{1, 1}, Point3{0, 1}}});
        const double count = double(meshOf(SQUARE, h).triangles.size());
        EXPECT_NEAR(sizes.expectedTriangles(), count, 0.1 * count);
    }
    // When there are more than a million, places all over the domain tell whether there are far
    // too many. None of those places is outside.
    const SizeField fine = [](Point3 p) {
        const bool isInside = p.x >= 0 && p.y >= 0 && p.x + p.y <= 1 + 1e-9;
        return isInside ? 0.0007 * (1 + p.x) : NOT_A_NUMBER;
    };
    const detail::Sizes sizes(fine, {{Point3{0, 0}, Point3{1, 0}, Point3{0, 1}}});
    EXPECT_NEAR(sizes.expectedTriangles(), 1.5e6, 0.05e6); // the integral of 2.4 / h^2
}

// ---- Sizes that grow too fast ----

double jump(Point3 p) { return p.x < 0.5 ? 0.01 : 0.2; }

TEST(Sizes, OneGuessCanBeFarTooHigh)
{
    // While the first square is looked at, the number of triangles in the second one is guessed,
    // with h at a few places. If it is very small at one of them, that seems to be true for a large
    // part of the square. But other guesses do not see it.
    const auto domain = [] {
        std::vector<std::array<Point3, 3>> triangles;
        for (const double x : {0, 2}) {
            triangles.push_back({Point3{x, 0}, {x + 1, 0}, {x + 1, 1}});
            triangles.push_back({Point3{x, 0}, {x + 1, 1}, {x, 1}});
        }
        return triangles;
    }();
    const auto smooth = [](Point3 p) { return p.x < 1.5 ? 0.0015 : 0.0019; };
    Point3 guessed, last;
    const SizeField watched = [&](Point3 p) {
        if (p.x < 1.5 && last.x > 1.5) guessed = last;
        last = p;
        return smooth(p);
    };
    const double before = detail::Sizes(watched, domain).expectedTriangles();
    ASSERT_GT(guessed.x, 1.5);
    const SizeField spot = [&](Point3 p) { return length(p, guessed) < 5e-4 ? 1.1e-6 : smooth(p); };
    const double after = detail::Sizes(spot, domain).expectedTriangles();
    EXPECT_NEAR(after - before, 2.4 * PI * 5e-4 * 5e-4 / (1.1e-6 * 1.1e-6), 2e5);
}

TEST(Growth, JumpsAreMadeGentle)
{
    const TriMesh mesh = meshOf(SQUARE, jump);
    checkMesh(mesh, 1, 1);
    checkSizes(mesh, 0.3);
    for (std::size_t v = 0; v < mesh.points.size(); ++v) {
        const Point3 p = mesh.points[v];
        const double expected = std::min(jump(p), 0.01 + 0.3 * std::max(p.x - 0.5, 0.0));
        EXPECT_NEAR(mesh.h[v], expected, 0.06 * expected + 0.003);
    }
}

TEST(Growth, CanBeChosen)
{
    std::size_t last = std::numeric_limits<std::size_t>::max();
    for (const double maxGrowth : {1.1, 1.2, 1.5, 2.0}) {
        SCOPED_TRACE(maxGrowth);
        const TriMesh mesh = meshOf(SQUARE, withGrowth(jump, maxGrowth));
        if (maxGrowth <= 1.5) checkSizes(mesh, maxGrowth - 1);
        EXPECT_LT(mesh.triangles.size(), last);
        last = mesh.triangles.size();
    }
    const TriMesh mesh = meshOf(SQUARE, withGrowth(jump, INF));
    checkMesh(mesh, 1, 1);
    EXPECT_LT(mesh.triangles.size(), last);
    for (std::size_t v = 0; v < mesh.points.size(); ++v) EXPECT_EQ(mesh.h[v], jump(mesh.points[v]));
    EXPECT_LT(measure(mesh).minAngle, 25); // this is why there is a limit
}

TEST(Growth, AlsoWhereTheEdgesAreAsLongAsTheDomain)
{
    // The places that are looked at are much closer to each other than h is long.
    for (const double slope : {0.12, 0.3, 1.0}) {
        const auto h = [&](Point3 p) { return 1 + slope * p.x; };
        const TriMesh mesh = triangulate(SQUARE, withGrowth(h, 1.1));
        const auto [least, most] = std::minmax_element(mesh.h.begin(), mesh.h.end());
        EXPECT_EQ(*least, 1);
        EXPECT_LE(*most, 1.15 + 1e-12) << slope;
    }
}

TEST(Growth, SpotsAreFoundAnywhere)
{
    // The places that are looked at are at most a tenth of the domain apart, no matter how large h
    // is there.
    std::mt19937 random(3);
    std::uniform_real_distribution<double> at(0, 1), length(1, 10);
    for (int k = 0; k < 100; ++k) {
        const double width = length(random), height = width * (1 + at(random)) / 2;
        const Point3 middle{width * at(random), height * at(random)};
        const double r = 0.075 * std::hypot(width, height), around = k % 2 ? r : INF;
        const auto h = [&](Point3 p) {
            return std::hypot(p.x - middle.x, p.y - middle.y) < r ? 0.1 * r : around;
        };
        const TriMesh mesh = meshOf(outline(rectangle(0, 0, width, height)), h);
        checkMesh(mesh, width * height, 1);
        checkGrowth(mesh, 0.3);
        EXPECT_EQ(*std::min_element(mesh.h.begin(), mesh.h.end()), 0.1 * r);
        EXPECT_GT(mesh.triangles.size(), 80u);
    }
}

TEST(Growth, ThinLinesAreFollowed)
{
    // They are much thinner than the edges around them would be, so only parts of them are found
    // at first.
    std::mt19937 random(5);
    std::uniform_real_distribution<double> at(0, 1);
    for (int k = 0; k < 20; ++k) {
        const double x = 0.3 + 0.4 * at(random), wave = 0.2 * at(random), phase = 6 * at(random);
        const auto h = [&](Point3 p) {
            return std::abs(p.x - x - wave * std::sin(7 * p.y + phase)) < 0.01 ? 0.005 : 0.05;
        };
        const TriMesh mesh = meshOf(SQUARE, h);
        checkMesh(mesh, 1, 1);
        checkSizes(mesh, 0.3);
    }
}

TEST(Growth, InfiniteWhereAnyLengthWillDo)
{
    const auto anyLength = [](Point3) { return INF; };
    EXPECT_EQ(splitLongSegments(SQUARE, anyLength).segments.size(), 4u);
    const TriMesh coarsest = triangulate(SQUARE, anyLength);
    EXPECT_EQ(coarsest.triangles.size(), 2u);
    for (const double h : coarsest.h) EXPECT_TRUE(std::isfinite(h)); // so one can calculate with it
    const auto atCorner = [](Point3 p) { return p.x + p.y == 0 ? 0.01 : INF; };
    const TriMesh mesh = meshOf(SQUARE, atCorner);
    checkSizes(mesh, 0.3);
    for (std::size_t v = 0; v < mesh.points.size(); ++v)
        EXPECT_NEAR(mesh.h[v], 0.01 + 0.3 * std::hypot(mesh.points[v].x, mesh.points[v].y), 1e-12);
}

TEST(Growth, LineIsSplitAsFinely)
{
    // How long the pieces may be depends on what is inside, however the boundary is given.
    const std::size_t expected = splitLongSegments(SQUARE, jump).points.size();
    EXPECT_GT(expected, splitLongSegments(SQUARE, withGrowth(jump, INF)).points.size() + 5);
    Mesh1D mixed = SQUARE;
    std::swap(mixed.segments[0].a, mixed.segments[0].b);
    EXPECT_EQ(splitLongSegments(mixed, jump).points.size(), expected);
    Mesh1D bent = SQUARE;
    bent.points[2].z = 0.01;
    EXPECT_NEAR(double(splitLongSegments(bent, jump).points.size()), double(expected), 1);
}

// ---- With several materials ----

TEST(Sizes, FineAtAnInterface)
{
    Mesh1D boundary = SQUARE;
    boundary.points.insert(boundary.points.end(), {{0.3, 0}, {0.6, 1}});
    boundary.segments = {{0, 4}, {4, 1}, {1, 2}, {2, 5}, {5, 3}, {3, 0}, {4, 5, 1, 0, 7, 9}};
    const auto h = [](Point3 p) {
        return 0.01 + 0.25 * std::abs((p.x - 0.3) - 0.3 * p.y) / std::hypot(1, 0.3);
    };
    const Mesh1D fine = splitLongSegments(boundary, h);
    const TriMesh mesh = triangulate(fine, h);
    checkMesh(fine, mesh, 1, 1);
    checkConformity(fine, mesh);
    checkSizes(mesh, 0.3);
    EXPECT_NEAR(areas(mesh).at(7), 0.45, 1e-12);
    EXPECT_NEAR(areas(mesh).at(9), 0.55, 1e-12);
}

TEST(Sizes, SideThatIsUsedTwiceGetsTheSamePoints)
{
    // Two regions, each with its own loop. They share the slanted side 1 - 2.
    Mesh1D boundary;
    boundary.points = {{0, 0}, {0.37, 0}, {0.71, 1}, {0, 1}, {1, 0}, {1, 1}};
    for (const auto& [mat, corners] :
         {std::pair(1, std::vector<int>{0, 1, 2, 3}), std::pair(2, std::vector<int>{4, 5, 2, 1})})
        for (std::size_t k = 0; k < corners.size(); ++k)
            boundary.segments.push_back(
                {corners[k], corners[(k + 1) % corners.size()], 0, 1, mat, 0});
    for (const auto& [name, h] : FUNCTIONS) {
        SCOPED_TRACE(name);
        const Mesh1D fine = splitLongSegments(boundary, h);
        const TriMesh mesh = triangulate(fine, h);
        checkMesh(mesh, 1, 1);
        checkConformity(fine, mesh);
        checkSizes(mesh, 0.3);
        EXPECT_NEAR(areas(mesh).at(1), 0.54, 1e-12);
    }
}

// ---- interpolate ----

TEST(Interpolate, LinearInsideNearestOutside)
{
    const auto f = [](Point3 p) { return 5 + 2 * p.x - 3 * p.y; };
    std::vector<double> values;
    TriMesh mesh = meshOf(SQUARE, FUNCTIONS[0].second);
    for (const Point3& p : mesh.points) values.push_back(f(p));
    const Interpolation g = interpolate(mesh, values);
    for (std::size_t v = 0; v < values.size(); ++v) EXPECT_EQ(g(mesh.points[v]), values[v]);
    mesh = {}; // is not needed any more

    std::mt19937 random(1);
    std::uniform_real_distribution<double> at(-1, 2);
    for (int k = 0; k < 3000; ++k) {
        const Point3 p{at(random), at(random), k % 2 ? 0 : at(random)};
        EXPECT_NEAR(g(p), f({std::clamp(p.x, 0.0, 1.0), std::clamp(p.y, 0.0, 1.0)}), 1e-12);
    }
}

TEST(Interpolate, AnyPlaneInSpace)
{
    const TriMesh mesh = meshOf(SQUARE, FUNCTIONS[3].second);
    const Interpolation flat = interpolate(mesh, mesh.h), tilted = interpolate(move(mesh), mesh.h);
    std::mt19937 random(1);
    std::uniform_real_distribution<double> at(0, 1);
    for (int k = 0; k < 3000; ++k) {
        const Point3 p{at(random), at(random)};
        EXPECT_NEAR(tilted(move(p)), flat(p), 1e-12);
    }
}

TEST(Interpolate, NearestTriangleOfMany)
{
    // The mesh has a hole. Compare with a search through all triangles.
    Mesh1D boundary = SQUARE;
    addLoop(boundary, reversed(circle(0.5, 0.5, 0.3, 24)));
    const TriMesh mesh = meshOf(boundary, 0.12);
    std::mt19937 random(1);
    std::uniform_real_distribution<double> at(0, 1);
    std::vector<double> values;
    for (std::size_t v = 0; v < mesh.points.size(); ++v) values.push_back(at(random));
    const Interpolation g = interpolate(mesh, values);
    for (int k = 0; k < 500; ++k) {
        const Point3 p{at(random), at(random)};
        double nearest = INF, value = 0;
        for (const auto& t : mesh.triangles) {
            TriMesh one;
            std::vector<double> its;
            for (const int v : t) {
                one.points.push_back(mesh.points[v]);
                its.push_back(values[v]);
            }
            one.triangles = {{0, 1, 2}};
            std::vector<double> x, y;
            for (const Point3& q : one.points) {
                x.push_back(q.x);
                y.push_back(q.y);
            }
            const double distance =
                std::hypot(interpolate(one, x)(p) - p.x, interpolate(one, y)(p) - p.y);
            if (distance < nearest - 1e-12) {
                nearest = distance;
                value = interpolate(one, its)(p);
            }
        }
        EXPECT_NEAR(g(p), value, 1e-9);
    }
}

TEST(Interpolate, WrongValues)
{
    const TriMesh mesh = triangulate(SQUARE, 1);
    EXPECT_THROW(interpolate(mesh, {1, 2, 3}), Error);
    EXPECT_THROW(interpolate(mesh, {1, 2, 3, 4, 5}), Error);
    EXPECT_THROW(interpolate({}, {}), Error);
    for (const int wrong : {-1, 4}) {
        TriMesh other = mesh;
        other.triangles[1][2] = wrong;
        EXPECT_THROW(interpolate(other, {1, 2, 3, 4}), Error) << wrong;
    }
    for (const double wrong : {INF, NOT_A_NUMBER}) {
        TriMesh other = mesh;
        other.points[2].y = wrong;
        EXPECT_THROW(interpolate(other, {1, 2, 3, 4}), Error) << wrong;
    }
    // As a size they must be positive.
    EXPECT_THROW(triangulate(SQUARE, interpolate(mesh, {1, 0, 1, 1})), Error);
    EXPECT_THROW(triangulate(SQUARE, interpolate(mesh, {1, -1, 1, 1})), Error);
    EXPECT_THROW(triangulate(SQUARE, interpolate(mesh, {1, NOT_A_NUMBER, 1, 1})), Error);
}

// ---- Adaptive refinement ----

TEST(Adaptive, SmallerWhereItIsWanted)
{
    const TriMesh coarse = meshOf(SQUARE, 0.1);
    std::vector<double> h = coarse.h;
    for (std::size_t v = 0; v < h.size(); ++v)
        if (coarse.points[v].x < 0.25) h[v] = 0.02;
    const TriMesh mesh = meshOf(SQUARE, interpolate(coarse, h));
    checkMesh(mesh, 1, 1);
    checkSizes(mesh, 0.3);
    EXPECT_GT(mesh.triangles.size(), 4 * coarse.triangles.size());
    for (std::size_t v = 0; v < mesh.points.size(); ++v) {
        const double x = mesh.points[v].x;
        if (x < 0.1) {
            EXPECT_NEAR(mesh.h[v], 0.02, 1e-12);
        } else if (x > 0.6) {
            EXPECT_NEAR(mesh.h[v], 0.1, 1e-12);
        }
    }
}

TEST(Adaptive, OnePointIsEnough)
{
    // No matter how large the others are.
    const TriMesh coarse = meshOf(SQUARE, 0.2);
    std::vector<double> h(coarse.points.size(), INF);
    const int v0 = int(h.size()) - 1;
    h[v0] = 0.01;
    const TriMesh mesh = meshOf(SQUARE, interpolate(coarse, h));
    checkMesh(mesh, 1, 1);
    checkSizes(mesh, 0.3);
    for (std::size_t v = 0; v < mesh.points.size(); ++v)
        EXPECT_NEAR(mesh.h[v], 0.01 + 0.3 * length(mesh.points[v], coarse.points[v0]), 1e-12);
}

TEST(Adaptive, GentleSizesStayAsTheyAre)
{
    const auto h = [](Point3 p) { return 0.01 + 0.2 * p.x + 0.15 * p.y; }; // its slope is 0.25
    const TriMesh coarse = meshOf(SQUARE, 0.4);
    std::vector<double> values;
    for (const Point3& p : coarse.points) values.push_back(h(p));
    const TriMesh mesh = meshOf(SQUARE, interpolate(coarse, values));
    checkSizes(mesh, 0.3);
    for (std::size_t v = 0; v < mesh.points.size(); ++v)
        EXPECT_NEAR(mesh.h[v], h(mesh.points[v]), 1e-12);
}

TEST(Adaptive, LargerDomainThanBefore)
{
    // Outside the old mesh h goes on as it is at the edge of it: there is a fine corner, so the
    // whole quadrant beyond it is fine.
    const TriMesh coarse = meshOf(SQUARE, 0.3);
    std::vector<double> h = coarse.h;
    h[0] = 0.05;
    const TriMesh mesh = meshOf(outline(rectangle(-1, -1, 2, 2)), interpolate(coarse, h));
    checkMesh(mesh, 9, 1);
    checkSizes(mesh, 0.3);
    for (std::size_t v = 0; v < mesh.points.size(); ++v) {
        const double x = std::clamp(mesh.points[v].x, 0.0, 1.0);
        const double y = std::clamp(mesh.points[v].y, 0.0, 1.0);
        EXPECT_NEAR(mesh.h[v], std::min(0.3, 0.05 + 0.3 * std::hypot(x, y)), 1e-12);
    }
}

TEST(Adaptive, FarTooFineOutsideTheOldMesh)
{
    // Inside it, there is only one point where h is so small.
    const TriMesh coarse = meshOf(SQUARE, 0.3);
    std::vector<double> h = coarse.h;
    h[0] = 1e-6;
    checkMesh(meshOf(SQUARE, interpolate(coarse, h)), 1, 1);
    Mesh1D larger = SQUARE;
    larger.points[0] = {-1, -1};
    expectError(ErrorCode::InvalidInput, "far too many triangles",
                [&] { triangulate(larger, interpolate(coarse, h)); });
}

TEST(Adaptive, FarTooFineInManyTriangles)
{
    // None of them alone has too many triangles.
    const auto outside = [](Point3 p) { return length(p, {0.4, 0.3}) - 0.003; };
    const TriMesh graded =
        meshOf(SQUARE, [&](Point3 p) { return std::max(1e-4, 0.3 * outside(p)); });
    std::vector<double> h;
    for (const Point3& p : graded.points) h.push_back(outside(p) < 0 ? 3e-8 : 0.1);
    const double time = secondsOf([&] {
        expectError(ErrorCode::InvalidInput, "far too many triangles",
                    [&] { triangulate(SQUARE, interpolate(graded, h)); });
    });
    EXPECT_LT(time, 0.5 * PATIENCE);
}

TEST(Adaptive, NeedlesAndInfiniteSizes)
{
    // At the shortest side of this triangle both angles are right ones, but for rounding.
    TriMesh needle;
    needle.points = {{0, 0}, {1, 0}, {0, 1e-9}};
    needle.triangles = {{0, 1, 2}};
    const TriMesh mesh = meshOf(SQUARE, interpolate(needle, {0.05, INF, 0.05}));
    checkMesh(mesh, 1, 1);
    checkGrowth(mesh, 0.3);
}

TEST(Adaptive, TheSizesOfAMeshGiveSuchAMesh)
{
    TriMesh mesh = meshOf(SQUARE, FUNCTIONS[2].second);
    const double expected = double(mesh.triangles.size());
    for (int round = 0; round < 5; ++round) mesh = meshOf(SQUARE, interpolate(mesh, mesh.h));
    checkMesh(mesh, 1, 1);
    checkSizes(mesh, 0.3);
    EXPECT_NEAR(double(mesh.triangles.size()), expected, 0.05 * expected);
}

TEST(Adaptive, ReachesATolerance)
{
    // The steep function is only known at the corners and linear in between.
    const auto f = [](Point3 p) { return std::atan(40 * (std::hypot(p.x, p.y) - 0.7)); };
    const auto errorIn = [&](const TriMesh& mesh, const std::array<int, 3>& t) {
        Point3 middle;
        double mean = 0;
        for (const int v : t) {
            middle.x += mesh.points[v].x / 3;
            middle.y += mesh.points[v].y / 3;
            mean += f(mesh.points[v]) / 3;
        }
        return std::abs(f(middle) - mean);
    };
    const double tolerance = 0.02;
    TriMesh mesh = meshOf(SQUARE, 0.1);
    int steps = 0;
    for (double largest = INF; largest > tolerance; ++steps) {
        ASSERT_LT(steps, 12);
        largest = 0;
        std::vector<double> h = mesh.h;
        for (const auto& t : mesh.triangles) {
            const double error = errorIn(mesh, t);
            largest = std::max(largest, error);
            if (error > 0.5 * tolerance)
                for (const int v : t) h[v] = 0.5 * mesh.h[v];
        }
        if (largest > tolerance) mesh = meshOf(SQUARE, interpolate(mesh, h));
    }
    checkMesh(mesh, 1, 1);
    checkSizes(mesh, 0.3);
    // Far from the steep part the triangles are still large.
    const auto [finest, coarsest] = std::minmax_element(mesh.h.begin(), mesh.h.end());
    EXPECT_LT(*finest, 0.02);
    EXPECT_GT(*coarsest, 0.05);
}

// ---- Errors ----

std::string messageOf(const SizeField& h, const Mesh1D& boundary = SQUARE)
{
    std::string message;
    for (const bool isSplit : {false, true}) try {
            isSplit ? void(splitLongSegments(boundary, h)) : void(triangulate(boundary, h));
            ADD_FAILURE() << "nothing was thrown";
        } catch (const Error& e) {
            EXPECT_EQ(e.code(), ErrorCode::InvalidInput);
            message = e.what();
        }
    return message;
}

TEST(SizesErrors, NotASize)
{
    for (const double wrong : {0.0, -0.1, NOT_A_NUMBER}) {
        SCOPED_TRACE(wrong);
        messageOf([=](Point3) { return wrong; });
        // The places are at most 0.14 apart, so one of them is in the strip.
        const std::string message =
            messageOf([=](Point3 p) { return p.x > 0.4 && p.x < 0.6 ? wrong : 0.3; });
        EXPECT_NE(message.find("h must be positive, but is"), std::string::npos) << message;
        EXPECT_NE(message.find("at (0."), std::string::npos) << message;
    }
    messageOf(Function());
    for (const double maxGrowth : {1.0, 0.5, -INF, NOT_A_NUMBER}) {
        messageOf(withGrowth(0.1, maxGrowth));
        messageOf(withGrowth(tenth, maxGrowth));
    }
}

TEST(SizesErrors, TooSmall)
{
    // This must not run for hours before it fails.
    for (const double tiny : {1e-5, 1e-9, 1e-40}) {
        const std::string message = messageOf([=](Point3) { return tiny; });
        EXPECT_NE(message.find("h is too small"), std::string::npos) << message;
        EXPECT_THROW(triangulate(SQUARE, tiny), Error);
    }
    messageOf([](Point3 p) { return std::hypot(p.x - 0.5, p.y - 0.5) < 0.2 ? 1e-7 : 0.1; });
    messageOf([](Point3 p) { return 0.2 * std::hypot(p.x - 0.37, p.y - 0.41); });
}

TEST(SizesErrors, NotPlanarWhereTheyAreSmall)
{
    // Points may be off the plane by a thousandth of h. That is less than 1e-4 for x < 0.2.
    const auto h = [](Point3 p) { return 0.05 + 0.25 * p.x; };
    const Mesh1D boundary = splitLongSegments(SQUARE, h);
    for (std::size_t k = 0; k < boundary.points.size(); ++k) {
        Mesh1D bent = boundary;
        bent.points[k].z = 1e-4;
        try {
            triangulate(bent, h);
            EXPECT_GT(bent.points[k].x, 0.1);
        } catch (const Error& e) {
            EXPECT_EQ(e.code(), ErrorCode::NotPlanar);
            EXPECT_LT(bent.points[k].x, 0.3);
        }
    }
}

TEST(SizesErrors, OfTheFunctionArePassedOn)
{
    const auto h = [](Point3) -> double { throw std::out_of_range("no data here"); };
    EXPECT_THROW(triangulate(SQUARE, h), std::out_of_range);
    EXPECT_THROW(splitLongSegments(SQUARE, h), std::out_of_range);
}

TEST(SizesErrors, OfTheBoundaryAreFoundAsBefore)
{
    Mesh1D open = SQUARE;
    open.segments.pop_back();
    try {
        triangulate(open, FUNCTIONS[0].second);
        FAIL();
    } catch (const Error& e) {
        EXPECT_EQ(e.code(), ErrorCode::OpenBoundary);
    }
}

// ---- Lines ----

TEST(SplitLongSegments, LineThatEnclosesNothing)
{
    Mesh1D line;
    line.points = {{0, 0}, {1, 0}, {1, 1}};
    line.segments = {{0, 1}, {1, 2}};
    const auto h = [](Point3 p) { return 0.01 + 0.2 * p.x; };
    const Mesh1D fine = splitLongSegments(line, h);
    EXPECT_EQ(fine.segments.size(), 16u + 5u); // log(21) / 0.2 = 15.2
    for (std::size_t s = 1; s < fine.segments.size(); ++s)
        EXPECT_EQ(fine.segments[s - 1].b, fine.segments[s].a);
}

TEST(Divide, EqualPieces)
{
    using Ends = std::vector<double>;
    EXPECT_EQ(detail::divide(2, 5, 1.0), (Ends{3, 4, 5}));
    EXPECT_EQ(detail::divide(0, 1, 0.6), (Ends{0.5, 1}));
    EXPECT_EQ(detail::divide(0, 1, 0.5 * (1 - 1e-9)), (Ends{0.5, 1})); // a rounding error
    EXPECT_EQ(detail::divide(0, 1, 7.0), Ends{1});
    EXPECT_EQ(detail::divide(3, 3, 1.0), Ends{3});
    EXPECT_EQ(detail::divide(0, 1, 1e-8), Ends{});
}

TEST(Divide, PiecesThatGrow)
{
    const auto divide = [](double from, double to, const Function1D& size) {
        std::vector<double> jumps;
        const std::vector<double> ends = detail::divide(from, to, size, 0.2, jumps);
        EXPECT_TRUE(jumps.empty());
        return ends;
    };
    // Up to s the line needs log(1 + 20 s) / 0.2 pieces.
    const auto size = [](double s) { return 0.01 + 0.2 * s; };
    const std::vector<double> ends = divide(0, 3, size);
    ASSERT_EQ(ends.size(), 21u); // 20.6
    EXPECT_EQ(ends.back(), 3);
    for (std::size_t k = 0; k < ends.size(); ++k) {
        const double expected = (std::pow(61, double(k + 1) / 21) - 1) / 20;
        EXPECT_NEAR(ends[k], expected, 0.01 * size(expected));
    }
    EXPECT_EQ(divide(0, 1, [](double) { return 0.25; }), (std::vector<double>{0.25, 0.5, 0.75, 1}));
    EXPECT_EQ(divide(1, 1, size), std::vector<double>{1});
    EXPECT_EQ(divide(1, 2, [](double) { return 1e-17; }), std::vector<double>{});
    EXPECT_EQ(divide(0, 1, [](double) { return INF; }), std::vector<double>{1});
}

TEST(Divide, JumpsAreReported)
{
    // One step ends in the short part, at 0.425. What is before that may be long or short.
    const auto size = [](double s) { return s > 0.41 && s < 0.5 ? 1e-4 : 0.1; };
    std::vector<double> jumps;
    const std::vector<double> ends = detail::divide(0, 1, size, 0.3, jumps);
    ASSERT_EQ(jumps.size(), 2u);
    EXPECT_NEAR(jumps[0], 0.425, 1e-9);
    EXPECT_NEAR(jumps[1], 0.5, 1e-4);
    EXPECT_EQ(size(jumps[1]), 1e-4);
    EXPECT_NEAR(double(ends.size()), 750 + 9, 5); // not a thousand in the space before
}

TEST(BoxTree, FindsTheNearest)
{
    std::mt19937 random(1);
    std::uniform_real_distribution<double> at(0, 1);
    std::vector<detail::Box> boxes;
    for (int k = 0; k < 500; ++k) {
        const Point3 p{at(random), at(random), k % 5 ? 0 : at(random)};
        boxes.push_back({p, {p.x + 0.1 * at(random), p.y, p.z}, 0.05 * at(random)});
    }
    const detail::BoxTree tree(boxes, [](const detail::Box& box) { return box; });
    int visits = 0;
    for (int k = 0; k < 500; ++k) {
        const Point3 p{2 * at(random), 2 * at(random), at(random)};
        double nearest = INF, best = INF;
        for (const detail::Box& box : boxes) nearest = std::min(nearest, box.distance(p));
        tree.search(p, best, [&](int i) {
            ++visits;
            best = std::min(best, boxes[i].distance(p));
        });
        EXPECT_EQ(best, nearest);
    }
    EXPECT_LT(visits, 500 * 20); // is 10, and 500 without a tree
    detail::BoxTree().search({}, INF, [](int) { FAIL(); });
}

TEST(BoxTree, DistanceToABox)
{
    const detail::Box box{{1, 2, 3}, {4, 6, 8}, 0.5};
    EXPECT_EQ(box.distance({2, 3, 4}), 0.5); // inside
    EXPECT_EQ(box.distance({0, 4, 5}), 1.5);
    EXPECT_EQ(box.distance({2, 9, 5}), 3.5);
    EXPECT_EQ(box.distance({2, 3, 1}), 2.5);
    EXPECT_EQ(box.distance({7, -2, 20}), 13.5); // 3, 4 and 12 away
}

} // namespace
