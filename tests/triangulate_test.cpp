// Meshing a 1D mesh through the public interface. The shapes are those of docs/algorithm.md,
// section 10.
#include "support.hpp"

#include <limits>
#include <random>

using namespace adelaide;

namespace {

ErrorCode errorOf(const Mesh1D& boundary, double h, const Options& options = {})
{
    try {
        triangulate(boundary, h, options);
    } catch (const Error& e) {
        EXPECT_STRNE(e.what(), "");
        return e.code();
    }
    ADD_FAILURE() << "nothing was thrown";
    return {};
}

TEST(Triangulate, Square)
{
    for (const int k : {1, 2, 3, 10, 40}) {
        SCOPED_TRACE(k);
        const Mesh1D boundary = loops({box(0, 0, 1, 1)}, 1.0 / k);
        ASSERT_EQ(boundary.points.size(), std::size_t(4 * k));
        const TriMesh mesh = triangulate(boundary, 1.0 / k);
        checkMesh(boundary, mesh, 1, 1);
        EXPECT_EQ(mesh.segments.size(), boundary.segments.size());
        EXPECT_GT(measure(mesh).minAngle, 30);
        if (k >= 10) {
            EXPECT_NEAR(measure(mesh).meanEdge * k, 1, 0.05);
        }
    }
}

TEST(Triangulate, EdgeLengthFollowsH)
{
    std::size_t last = 0;
    for (const double h : {0.4, 0.2, 0.1, 0.05}) {
        const Mesh1D boundary = loops({circle(0, 0, 1, int(std::ceil(2 * PI / h)))}, h);
        const TriMesh mesh = triangulate(boundary, h);
        checkMesh(boundary, mesh, polygonArea(int(boundary.points.size()), 1), 1);
        // A coarse mesh has less room for choice.
        EXPECT_NEAR(measure(mesh).meanEdge / h, 1, 0.02 + 0.4 * h);
        EXPECT_GT(measure(mesh).minAngle, 30);
        EXPECT_GT(mesh.triangles.size(), 3 * last);
        last = mesh.triangles.size();
    }
}

TEST(Triangulate, LengthsScaleWithTheInput)
{
    // The same shape in other units and far from the origin gives the same triangles.
    const auto shape = [](double scale, double shift) {
        std::vector<Point3> points = circle(0, 0, 1, 40);
        for (Point3& p : points) p = {scale * p.x + shift, scale * p.y - shift};
        return loops({points}, scale);
    };
    const std::size_t expected = triangulate(shape(1, 0), 0.16).triangles.size();
    for (const double scale : {1e-6, 1e-3, 1e3, 1e6}) {
        const TriMesh mesh = triangulate(shape(scale, 0), 0.16 * scale);
        EXPECT_NEAR(double(mesh.triangles.size()), double(expected), 0.03 * double(expected));
        checkMesh(shape(scale, 0), mesh, polygonArea(40, scale), 1);
    }
    EXPECT_GT(measure(triangulate(shape(1, 1e6), 0.16)).minAngle, 30);
}

TEST(Triangulate, HolesAndIslands)
{
    const double h = 0.1;
    const Mesh1D boundary = loops({box(0, 0, 4, 4), reversed(box(1, 1, 3, 3)),
                                   box(1.5, 1.5, 2.5, 2.5), reversed(circle(0.5, 0.5, 0.3, 20))},
                                  h);
    const TriMesh mesh = triangulate(boundary, h);
    checkMesh(boundary, mesh, 16 - 4 + 1 - polygonArea(20, 0.3), 2 - 2);
    EXPECT_GT(measure(mesh).minAngle, 25);
}

TEST(Triangulate, SharpCorners)
{
    for (const double degrees : {1.0, 10.0}) {
        SCOPED_TRACE(degrees);
        const double y = std::tan(degrees * PI / 180);
        const Mesh1D boundary = loops({{{0, 0}, {1, 0}, {1, y}}}, 0.02);
        const TriMesh mesh = triangulate(boundary, 0.02);
        checkMesh(boundary, mesh, y / 2, 1);
        EXPECT_GT(measure(mesh).minAngle, 0.5 * degrees); // the corner itself cannot be better
    }
}

TEST(Triangulate, CirclesThatAlmostTouch)
{
    const double h = 0.1;
    for (const double gap : {1e-2, 1e-4, 1e-6}) {
        SCOPED_TRACE(gap);
        // A hole next to the outline. The outline has a corner of its polygon at the gap.
        const Mesh1D boundary =
            loops({circle(0, 0, 1, 64), reversed(circle(0.6 - gap, 0, 0.4, 26))}, h);
        checkMesh(boundary, triangulate(boundary, h), polygonArea(64, 1) - polygonArea(26, 0.4), 0);

        // Two separate disks.
        const Mesh1D two = loops({circle(-1, 0, 1, 64), circle(1 + gap, 0, 1, 64, PI)}, h);
        checkMesh(two, triangulate(two, h), 2 * polygonArea(64, 1), 2);
    }
}

TEST(Triangulate, HoleThatTouchesTheOutline)
{
    // One common point, given twice.
    const Mesh1D boundary = loops({box(0, 0, 2, 2), {{0, 0}, {0.5, 1}, {1, 0.5}}}, 0.2);
    const TriMesh mesh = triangulate(boundary, 0.2);
    checkMesh(boundary, mesh, 4 - 0.375, 0);
    EXPECT_EQ(mesh.points.size() + 1,
              boundary.points.size() +
                  std::size_t(std::count(mesh.source.begin(), mesh.source.end(), -1)));
}

TEST(Triangulate, CoordinatePlanesAreExact)
{
    // The coordinates are used as they are: the corner of the hole is found to lie on the
    // diagonal, and every triangle of the result is exactly counter-clockwise.
    for (const double size : {1.0, 3.0, 7.0, 49.0})
        for (int plane = 0; plane < 6; ++plane) {
            SCOPED_TRACE(testing::Message() << "size " << size << ", plane " << plane);
            // The axes that take the place of x, y and z.
            const int x = plane % 3, y = (x + 1) % 3, z = (x + 2) % 3;
            const double side = plane < 3 ? 1 : -1;
            Mesh1D boundary =
                loops({{{0, 0}, {4, 0}, {4, 4}}, {{1, 1}, {3, 2}, {2.125, 0.25}}}, 0.7);
            for (Point3& p : boundary.points) {
                double c[3];
                c[x] = size * p.x;
                c[y] = size * p.y;
                c[z] = 0.1;
                p = {c[0], c[1], c[2]};
            }
            if (side < 0)
                for (Segment& s : boundary.segments) std::swap(s.a, s.b);

            const TriMesh mesh = triangulate(boundary, 0.7 * size);
            EXPECT_EQ(mesh.segments.size(), boundary.segments.size() + 1);
            std::vector<detail::Vec2> flat;
            for (const Point3& p : mesh.points) {
                const double c[3] = {p.x, p.y, p.z};
                EXPECT_EQ(c[z], 0.1);
                flat.push_back({c[x], c[y]});
            }
            for (const auto& t : mesh.triangles) {
                EXPECT_GT(side * detail::orient(flat[t[0]], flat[t[1]], flat[t[2]]), 0);
            }
        }
}

TEST(Triangulate, NarrowStrip)
{
    // Height h / 10, the points of the upper side shifted by h / 2.
    Mesh1D boundary;
    std::vector<Point3> points;
    for (int k = 0; k <= 50; ++k) points.push_back({double(k), 0});
    for (int k = 50; k >= 0; --k) points.push_back({k + 0.5, 0.1});
    addLoop(boundary, points);
    const TriMesh mesh = triangulate(boundary, 1);
    checkMesh(boundary, mesh, 5, 1);
    EXPECT_EQ(mesh.points.size(), boundary.points.size());
}

TEST(Triangulate, LinesAndPointsInside)
{
    // An open line across the square, a line from the outline, and a single point.
    Mesh1D boundary = loops({box(0, 0, 1, 1)}, 0.1);
    const double outline = double(boundary.segments.size());
    const int p = int(boundary.points.size());
    boundary.points.insert(boundary.points.end(),
                           {{0.31, 0.37}, {0.67, 0.73}, {0.4, 0.2}, {0.8, 0.2}});
    boundary.segments.push_back({p, p + 1, 5, 0});
    boundary.segments.push_back({0, p + 2, 6, 0});
    boundary = splitLongSegments(boundary, 0.1);

    const TriMesh mesh = triangulate(boundary, 0.1);
    checkMesh(boundary, mesh, 1, 1);
    double inner[2] = {0, 0};
    for (const Segment& s : mesh.segments) {
        if (s.side != 0) continue;
        ASSERT_TRUE(s.edge == 5 || s.edge == 6);
        inner[s.edge - 5] += length(mesh.points[s.a], mesh.points[s.b]);
    }
    EXPECT_NEAR(inner[0], std::hypot(0.36, 0.36), 1e-12);
    EXPECT_NEAR(inner[1], std::hypot(0.4, 0.2), 1e-12);
    EXPECT_EQ(double(mesh.segments.size()), outline + 6 + 5);
    EXPECT_EQ(std::count(mesh.source.begin(), mesh.source.end(), p + 3), 1); // the single point
}

// It was once a matter of luck which one stays. Points of the outline could vanish.
TEST(Triangulate, TheFirstOfPointsInTheSamePlaceStays)
{
    Mesh1D boundary = loops({box(0, 0, 1, 1)}, 0.1);
    const std::size_t old = boundary.points.size();
    for (std::size_t k = 0; k < old; ++k)
        boundary.points.push_back({boundary.points[k].x + 1e-14, boundary.points[k].y});
    const TriMesh mesh = triangulate(boundary, 0.1);
    checkMesh(boundary, mesh, 1, 1);
    for (std::size_t v = 0; v < old; ++v) EXPECT_EQ(mesh.source[v], int(v));
}

TEST(Triangulate, HoleTiedToTheOutlineByASlit)
{
    // One loop that runs along the slit twice, as a polygon with a bridge does.
    Mesh1D boundary;
    addLoop(boundary,
            {{0, 0}, {3, 0}, {3, 3}, {0, 3}, {0, 0}, {1, 1}, {1, 2}, {2, 2}, {2, 1}, {1, 1}});
    boundary = splitLongSegments(boundary, 0.25);
    const TriMesh mesh = triangulate(boundary, 0.25);
    checkMesh(boundary, mesh, 8, 0);
    EXPECT_EQ(std::count_if(mesh.segments.begin(), mesh.segments.end(),
                            [](Segment s) { return s.side == 0; }),
              6);
}

TEST(Triangulate, RegionsThatShareASide)
{
    // Two squares side by side. Their common side is used in both directions.
    const Mesh1D boundary = loops({box(0, 0, 1, 1), box(1, 0, 2, 1)}, 0.125);
    const TriMesh mesh = triangulate(boundary, 0.125);
    checkMesh(boundary, mesh, 2, 1);
    int common = 0;
    for (const Segment& s : mesh.segments)
        if (s.side == 0) {
            EXPECT_EQ(mesh.points[s.a].x, 1);
            ++common;
        }
    EXPECT_EQ(common, 8);

    // Without directions the side counts twice, too.
    const Mesh1D undirected = loops({box(0, 0, 1, 1), reversed(box(1, 0, 2, 1))}, 0.125);
    Options options;
    options.interior = Interior::EvenOdd;
    checkMesh(undirected, triangulate(undirected, 0.125, options), 2, 1);
}

TEST(Triangulate, PointOnASegmentSplitsIt)
{
    // The corner of the hole lies in the middle of a segment of the outline.
    const Mesh1D boundary = loops({box(0, 0, 3, 3), {{1.5, 0}, {1, 1}, {2, 1}}}, 1);
    const TriMesh mesh = triangulate(boundary, 1);
    checkMesh(boundary, mesh, 9 - 0.5, 0);
    EXPECT_EQ(mesh.segments.size(), boundary.segments.size() + 1);
}

TEST(Triangulate, AnyPlaneInSpace)
{
    const double h = 0.15;
    const Mesh1D flat = loops({box(0, 0, 2, 1), reversed(circle(1, 0.5, 0.25, 12))}, h);
    const double area = 2 - polygonArea(12, 0.25);
    std::mt19937 random(8);
    std::normal_distribution<double> g;
    for (int run = 0; run < 20; ++run) {
        // Two random unit vectors at a right angle.
        Point3 u{g(random), g(random), g(random)}, w{g(random), g(random), g(random)};
        if (run < 3) u = {double(run == 0), double(run == 1), double(run == 2)}; // the axes too
        if (run < 3) w = {double(run == 2), double(run == 0), double(run == 1)};
        const double lu = std::sqrt(u.x * u.x + u.y * u.y + u.z * u.z);
        u = {u.x / lu, u.y / lu, u.z / lu};
        Point3 n{u.y * w.z - u.z * w.y, u.z * w.x - u.x * w.z, u.x * w.y - u.y * w.x};
        const double ln = std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z);
        n = {n.x / ln, n.y / ln, n.z / ln};
        const Point3 v{n.y * u.z - n.z * u.y, n.z * u.x - n.x * u.z, n.x * u.y - n.y * u.x};

        Mesh1D boundary = flat;
        for (Point3& p : boundary.points)
            p = {5 + p.x * u.x + p.y * v.x, -7 + p.x * u.y + p.y * v.y, 9 + p.x * u.z + p.y * v.z};
        const TriMesh mesh = triangulate(boundary, h);
        checkMesh(boundary, mesh, area, 0, n);
        for (const Point3& p : mesh.points)
            ASSERT_NEAR((p.x - 5) * n.x + (p.y + 7) * n.y + (p.z - 9) * n.z, 0, 1e-14 * 100);

        // All loops the other way round: the other side of the plane.
        for (Segment& s : boundary.segments) std::swap(s.a, s.b);
        checkMesh(boundary, triangulate(boundary, h), area, 0, {-n.x, -n.y, -n.z});
    }
}

TEST(Triangulate, SegmentsWithoutDirection)
{
    // The segments of a 1D mesh from elsewhere: shuffled, each in a random direction.
    const double h = 0.1;
    Mesh1D boundary = loops({box(0, 0, 3, 2), circle(1, 1, 0.5, 30), box(2, 0.5, 2.5, 1.5)}, h);
    std::mt19937 random(9);
    std::shuffle(boundary.segments.begin(), boundary.segments.end(), random);
    for (Segment& s : boundary.segments)
        if (random() % 2) std::swap(s.a, s.b);
    EXPECT_EQ(errorOf(boundary, h), ErrorCode::OpenBoundary);

    Options options;
    options.interior = Interior::EvenOdd;
    const double area = 6 - polygonArea(30, 0.5) - 0.5;
    checkMesh(boundary, triangulate(boundary, h, options), area, -1);

    // The normal does not depend on the directions either: +z, else +y, else +x.
    const auto turned = [&](auto&& map) {
        Mesh1D m = boundary;
        for (Point3& p : m.points) p = map(p);
        return m;
    };
    const double s = std::sqrt(0.5);
    const Mesh1D xz = turned([](Point3 p) { return Point3{p.x, 0, p.y}; });
    checkMesh(xz, triangulate(xz, h, options), area, -1, {0, 1, 0});
    const Mesh1D yz = turned([](Point3 p) { return Point3{1, p.y, p.x}; });
    checkMesh(yz, triangulate(yz, h, options), area, -1, {1, 0, 0});
    const Mesh1D diagonal = turned([s](Point3 p) { return Point3{s * p.x, s * p.x, p.y}; });
    checkMesh(diagonal, triangulate(diagonal, h, options), area, -1, {-s, s, 0});
}

TEST(Triangulate, NormalCanBeChosen)
{
    const Mesh1D boundary = loops({box(0, 0, 3, 3), reversed(box(1, 1, 2, 2))}, 0.5);
    Options options;
    options.normal = {0, 0, 1};
    checkMesh(boundary, triangulate(boundary, 0.5, options), 8, 0);
    options.normal = {0.3, 0.2, -1}; // only the side matters
    EXPECT_EQ(errorOf(boundary, 0.5, options), ErrorCode::WrongLoops);
    options.interior = Interior::EvenOdd;
    checkMesh(boundary, triangulate(boundary, 0.5, options), 8, 0, {0, 0, -1});
}

TEST(Triangulate, ManyShapesAtRandom)
{
    // Star-shaped outlines with a hole, coarse to fine.
    std::mt19937 random(10);
    std::uniform_real_distribution<double> u(0, 1);
    for (int run = 0; run < 150; ++run) {
        SCOPED_TRACE(run);
        const int n = 3 + int(random() % 30), m = 3 + int(random() % 10);
        std::vector<Point3> outer, hole;
        double area = 0;
        for (int k = 0; k < n; ++k) {
            const double r = 0.4 + 0.6 * u(random), a = 2 * PI * (k + 0.8 * u(random)) / n;
            outer.push_back({r * std::cos(a), r * std::sin(a)});
        }
        for (int k = 0; k < m; ++k) {
            const double r = 0.02 + 0.1 * u(random), a = -2 * PI * (k + 0.8 * u(random)) / m;
            hole.push_back({r * std::cos(a), r * std::sin(a)});
        }
        for (const auto* loop : {&outer, &hole})
            for (std::size_t k = 0; k < loop->size(); ++k) {
                const Point3 a = (*loop)[k], b = (*loop)[(k + 1) % loop->size()];
                area += 0.5 * (a.x * b.y - a.y * b.x);
            }
        const double h = std::pow(10, -1.5 * u(random));
        const Mesh1D boundary = loops({outer, hole}, h);
        try {
            checkMesh(boundary, triangulate(boundary, h), area, 0);
        } catch (const Error& e) {
            // Only possible if a corner of the outline cuts into the hole (n = 3 or 4).
            EXPECT_TRUE(e.code() == ErrorCode::Crossing || e.code() == ErrorCode::WrongLoops);
            EXPECT_LT(n, 6) << e.what();
        }
    }
}

TEST(Triangulate, OptionsAreUsed)
{
    const Mesh1D boundary = loops({circle(0, 0, 1, 40)}, 0.16);
    Options rough;
    rough.smoothingSweeps = 0;
    const TriMesh a = triangulate(boundary, 0.16, rough), b = triangulate(boundary, 0.16);
    ASSERT_EQ(a.points.size(), b.points.size());
    double moved = 0;
    for (std::size_t v = 0; v < a.points.size(); ++v) moved += length(a.points[v], b.points[v]);
    EXPECT_GT(moved, 0);

    Mesh1D bent = boundary;
    bent.points[3].z = 1e-3;
    EXPECT_EQ(errorOf(bent, 0.16), ErrorCode::NotPlanar);
    Options tolerant;
    tolerant.planeTolerance = 0.1;
    EXPECT_FALSE(triangulate(bent, 0.16, tolerant).triangles.empty());
}

TEST(Triangulate, ResultIsReproducible)
{
    const Mesh1D boundary = loops({circle(0, 0, 1, 40), reversed(circle(0.2, 0.1, 0.3, 14))}, 0.16);
    const TriMesh a = triangulate(boundary, 0.16), b = triangulate(boundary, 0.16);
    EXPECT_EQ(a.triangles, b.triangles);
}

TEST(TriangulateErrors, InvalidInput)
{
    const Mesh1D good = loops({box(0, 0, 1, 1)}, 0.5);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (const double h : {0.0, -1.0, nan, inf}) {
        EXPECT_EQ(errorOf(good, h), ErrorCode::InvalidInput);
    }
    EXPECT_EQ(errorOf(good, 1e-9), ErrorCode::InvalidInput); // 10^18 triangles
    EXPECT_EQ(errorOf(good, 1e200), ErrorCode::InvalidInput);
    EXPECT_EQ(errorOf({}, 1), ErrorCode::InvalidInput);

    Mesh1D bad = good;
    bad.segments[2].b = int(bad.points.size());
    EXPECT_EQ(errorOf(bad, 0.5), ErrorCode::InvalidInput);
    bad.segments[2].b = -1;
    EXPECT_EQ(errorOf(bad, 0.5), ErrorCode::InvalidInput);
    bad = good;
    bad.points[1].y = nan;
    EXPECT_EQ(errorOf(bad, 0.5), ErrorCode::InvalidInput);
    bad = good;
    bad.segments[0].side = 2;
    EXPECT_EQ(errorOf(bad, 0.5), ErrorCode::InvalidInput);

    const auto smaller = [](Point3 p) { return 0.1 + 0.1 * p.x; };
    for (const SizeField& h : {SizeField(0.1), SizeField(smaller)}) {
        bad = good;
        bad.segments[2].b = 1000000;
        EXPECT_THROW(splitLongSegments(bad, h), Error);
        bad = good;
        bad.points[1].y = nan;
        EXPECT_THROW(splitLongSegments(bad, h), Error);
    }
}

TEST(TriangulateErrors, OpenBoundary)
{
    Mesh1D open = loops({box(0, 0, 1, 1)}, 0.5);
    open.segments.pop_back();
    EXPECT_EQ(errorOf(open, 0.5), ErrorCode::OpenBoundary);
    Options options;
    options.interior = Interior::EvenOdd;
    EXPECT_EQ(errorOf(open, 0.5, options), ErrorCode::OpenBoundary);
}

TEST(TriangulateErrors, SegmentsThatTheyAreAbout)
{
    // Segment k has the number 100 + k.
    const auto check = [](Mesh1D boundary, const std::set<int>& segments, const auto& run) {
        for (std::size_t k = 0; k < boundary.segments.size(); ++k)
            boundary.segments[k].edge = 100 + int(k);
        try {
            run(boundary);
            ADD_FAILURE() << "nothing was thrown";
        } catch (const Error& e) {
            EXPECT_EQ(std::set<int>(e.segments().begin(), e.segments().end()), segments)
                << e.what();
            checkSegments(e, boundary.segments);
        }
    };
    const auto mesh = [](const Mesh1D& boundary) { triangulate(boundary, 1); };
    const Mesh1D good = loops({box(0, 0, 4, 4)}, 4);
    Mesh1D bad = good;
    bad.segments[2].b = 4;
    check(bad, {2}, mesh);
    bad = good;
    bad.segments[1].side = -2;
    check(bad, {1}, mesh);

    bad = good;
    bad.segments.erase(bad.segments.begin() + 2); // now 1 and 2 do not meet
    check(bad, {1}, mesh);
    addInterface(bad, {{4, 4}, {2, 2}}, 0, 0); // that is allowed to end there
    check(bad, {1}, mesh);
    bad = good;
    bad.segments[3].side = -1;
    check(bad, {0, 3}, mesh);

    // A line that is cut in two by a point, and one that crosses its second part.
    bad = good;
    addInterface(bad, {{1, 1}, {3, 3}}, 0, 0);
    addInterface(bad, {{2.2, 2.8}, {2.8, 2.2}}, 0, 0);
    bad.points.push_back({2, 2});
    check(bad, {4, 5}, mesh);
    std::swap(bad.segments[4], bad.segments[1]);
    check(bad, {1, 5}, mesh);
    bad = good;
    bad.points.push_back({2, 0}); // on segment 0
    bad.points.push_back({3, 0});
    bad.segments.push_back({4, 5, 0, 0});
    check(bad, {0, 4}, mesh);

    // The one that is too long is not the first.
    bad = loops({box(0, 0, 1e-8, 1)}, 1);
    check(bad, {1}, [](const Mesh1D& boundary) { splitLongSegments(boundary, 5e-8); });
}

TEST(TriangulateErrors, NotPlanar)
{
    Mesh1D bent = loops({box(0, 0, 1, 1)}, 0.5);
    bent.points[0].z = 0.1;
    EXPECT_EQ(errorOf(bent, 0.5), ErrorCode::NotPlanar);
}

TEST(TriangulateErrors, NoArea)
{
    Mesh1D line;
    addLoop(line, {{0, 0}, {1, 0}, {2, 0}});
    EXPECT_EQ(errorOf(line, 1), ErrorCode::WrongLoops);
    for (const double x : {0, 1}) {
        Mesh1D dot;
        addLoop(dot, {{x, x}, {x, x}, {x, x}});
        EXPECT_EQ(errorOf(dot, 1), ErrorCode::WrongLoops);
    }
    Options options;
    options.interior = Interior::EvenOdd;
    EXPECT_EQ(errorOf(line, 1, options), ErrorCode::WrongLoops);
}

TEST(TriangulateErrors, CrossingLoopsNameTheirEdges)
{
    Mesh1D boundary;
    addLoop(boundary, box(0, 0, 2, 2), 1);
    addLoop(boundary, box(1, 1, 3, 3), 2);
    try {
        triangulate(splitLongSegments(boundary, 0.3), 0.3);
        FAIL();
    } catch (const Error& e) {
        EXPECT_EQ(e.code(), ErrorCode::Crossing);
        EXPECT_EQ(e.edges(), (std::vector<int>{1, 2, 1, 2})); // at (2, 1) and (1, 2)
    }
}

TEST(TriangulateErrors, HoleThatRunsTheWrongWay)
{
    const Mesh1D boundary = loops({box(0, 0, 3, 3), box(1, 1, 2, 2)}, 0.5);
    EXPECT_EQ(errorOf(boundary, 0.5), ErrorCode::WrongLoops);
    Options options;
    options.interior = Interior::EvenOdd;
    checkMesh(boundary, triangulate(boundary, 0.5, options), 8, 0);
}

TEST(SplitLongSegments, KeepsShortOnesAndOldPoints)
{
    Mesh1D boundary;
    addLoop(boundary, box(0, 0, 1, 0.3), 4);
    const Mesh1D fine = splitLongSegments(boundary, 0.3);
    EXPECT_EQ(fine.points.size(), 4u + 3 + 3);
    ASSERT_EQ(fine.segments.size(), 4u + 1 + 4 + 1);
    for (int k = 0; k < 4; ++k) EXPECT_EQ(length(fine.points[k], boundary.points[k]), 0);
    for (const Segment& s : fine.segments) {
        EXPECT_LE(length(fine.points[s.a], fine.points[s.b]), 0.3 * (1 + 1e-6));
        EXPECT_EQ(s.edge, 4);
    }
    EXPECT_THROW(splitLongSegments(boundary, 0), Error);
    EXPECT_THROW(splitLongSegments(boundary, 1e-12), Error);
}

} // namespace
