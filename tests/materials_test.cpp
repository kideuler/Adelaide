// Several materials in one mesh: docs/algorithm.md, section 6.
#include "support.hpp"

#include <limits>
#include <random>

using namespace adelaide;

namespace {

/// Meshes the domain, checks everything that must hold, and returns the area of each material.
std::map<int, double> meshAreas(const Mesh1D& boundary, double h, double area, int euler = 1,
                                const Options& options = {})
{
    const TriMesh mesh = triangulate(boundary, h, options);
    checkMesh(boundary, mesh, area, euler);
    checkConformity(boundary, mesh);
    return areas(mesh);
}

void expectAreas(const std::map<int, double>& found, const std::map<int, double>& expected)
{
    ASSERT_EQ(found.size(), expected.size());
    for (const auto& [mat, area] : expected) {
        ASSERT_EQ(found.count(mat), 1u) << "there is no material " << mat;
        EXPECT_NEAR(found.at(mat), area, 1e-9) << "material " << mat;
    }
}

Error errorOf(const Mesh1D& boundary, double h, const Options& options = {})
{
    try {
        triangulate(boundary, h, options);
    } catch (const Error& e) {
        return e;
    }
    ADD_FAILURE() << "nothing was thrown";
    return {ErrorCode::InvalidInput, ""};
}

/// A square [0, 2] x [0, 2] with a slanted interface from (0.5, 0) to (1.5, 2).
Mesh1D twoMaterials(int left, int right)
{
    Mesh1D mesh;
    addLoop(mesh, {{0, 0}, {0.5, 0}, {2, 0}, {2, 2}, {1.5, 2}, {0, 2}});
    mesh.segments.push_back({1, 4, 1, 0, left, right});
    return mesh;
}

TEST(Materials, ZeroIfNoneIsGiven)
{
    const TriMesh mesh = triangulate(loops({box(0, 0, 1, 1)}, 0.2), 0.2);
    EXPECT_EQ(mesh.matID, std::vector<int>(mesh.triangles.size(), 0));
}

TEST(Materials, LineAcrossTheDomain)
{
    for (const double h : {3.0, 0.5, 0.1, 0.03}) {
        SCOPED_TRACE(h);
        const Mesh1D boundary = splitLongSegments(twoMaterials(1, 2), h);
        expectAreas(meshAreas(boundary, h, 4), {{1, 2}, {2, 2}});
    }
}

TEST(Materials, AnyNumberIsAnId)
{
    const int least = std::numeric_limits<int>::min(), most = std::numeric_limits<int>::max();
    for (const auto& [left, right] : {std::pair(-1, -2), {0, 7}, {7, 0}, {least, most}}) {
        const Mesh1D boundary = splitLongSegments(twoMaterials(left, right), 0.2);
        expectAreas(meshAreas(boundary, 0.2, 4), {{left, 2}, {right, 2}});
    }
}

TEST(Materials, OneNamePerRegionIsEnough)
{
    // Only the outline names materials, and only once each.
    Mesh1D boundary = twoMaterials(0, 0);
    boundary.segments[5].matLeft = 4; // the left side
    boundary.segments[2].matLeft = 5; // the right side
    boundary = splitLongSegments(boundary, 0.2);
    expectAreas(meshAreas(boundary, 0.2, 4), {{4, 2}, {5, 2}});
    int named = 0;
    for (Segment& s : boundary.segments)
        if (s.matLeft == 4 && named++ > 0) s.matLeft = 0;
    expectAreas(meshAreas(boundary, 0.2, 4), {{4, 2}, {5, 2}});

    // A region that no segment names gets 0.
    for (Segment& s : boundary.segments)
        if (s.matLeft == 4) s.matLeft = 0;
    expectAreas(meshAreas(boundary, 0.2, 4), {{0, 2}, {5, 2}});
}

TEST(Materials, CurvedLayers)
{
    // Three layers with wavy interfaces that end on the outline.
    const double h = 0.05;
    const int n = 50;
    const auto wave = [&](double y, double height) {
        std::vector<Point3> points;
        for (int k = 0; k <= n; ++k) {
            const double x = 2.0 * k / n;
            const bool isInside = k > 0 && k < n; // at the ends the sine would not be quite 0
            points.push_back({x, isInside ? y + height * std::sin(2 * PI * x) : y});
        }
        return points;
    };
    Mesh1D boundary;
    addLoop(boundary, {{0, 0}, {2, 0}, {2, 0.3}, {2, 0.5}, {2, 1}, {0, 1}, {0, 0.5}, {0, 0.3}});
    boundary = splitLongSegments(boundary, h);
    addInterface(boundary, wave(0.3, 0.1), 2, 1);
    addInterface(boundary, wave(0.5, 0.15), 3, 2);
    // The waves are symmetric, so they do not change the areas.
    const std::map<int, double> found = meshAreas(boundary, h, 2);
    expectAreas(found, {{1, 0.6}, {2, 0.4}, {3, 1}});
    EXPECT_GT(measure(triangulate(boundary, h)).minAngle, 20);
}

TEST(Materials, InclusionsWithCoatings)
{
    const double h = 0.06;
    Mesh1D boundary = loops({box(0, 0, 2, 1), reversed(circle(1, 0.5, 0.1, 12))}, h);
    addInterface(boundary, circle(0.5, 0.5, 0.3, 32), 2, 1, true, 7); // a coated fibre
    addInterface(boundary, circle(0.5, 0.5, 0.25, 26), 3, 2, true, 8);
    addInterface(boundary, reversed(circle(1.5, 0.5, 0.3, 32)), 1, 4, true, 9); // clockwise
    const double hole = polygonArea(12, 0.1), outer = polygonArea(32, 0.3),
                 inner = polygonArea(26, 0.25);
    const TriMesh mesh = triangulate(boundary, h);
    expectAreas(meshAreas(boundary, h, 2 - hole, 0),
                {{1, 2 - hole - 2 * outer}, {2, outer - inner}, {3, inner}, {4, outer}});

    // The result names both materials of every interface.
    std::map<int, int> count;
    for (const Segment& s : mesh.segments)
        if (s.side == 0) {
            ++count[s.edge];
            if (s.edge == 7) {
                EXPECT_EQ(std::pair(s.matLeft, s.matRight), std::pair(2, 1));
            }
        }
    EXPECT_EQ(count, (std::map<int, int>{{7, 32}, {8, 26}, {9, 32}}));
}

TEST(Materials, RegionsAsLoops)
{
    // Three squares side by side and one below. Common sides are given twice.
    for (const double h : {2.0, 0.5, 0.07}) {
        SCOPED_TRACE(h);
        Mesh1D boundary;
        const auto addRegion = [&](const std::vector<Point3>& points, int mat) {
            const std::size_t first = boundary.segments.size();
            addLoop(boundary, points);
            for (std::size_t s = first; s < boundary.segments.size(); ++s)
                boundary.segments[s].matLeft = mat;
        };
        for (int k = 0; k < 3; ++k) {
            std::vector<Point3> points = box(k, 0, k + 1, 1);
            addRegion(points, 10 + k);
        }
        addRegion({{0, -1}, {3, -1}, {3, 0}, {2, 0}, {1, 0}, {0, 0}}, 20);
        boundary = splitLongSegments(boundary, h);
        const TriMesh mesh = triangulate(boundary, h);
        checkMesh(boundary, mesh, 6, 1);
        expectAreas(areas(mesh), {{10, 1}, {11, 1}, {12, 1}, {20, 3}});
        for (const Segment& s : mesh.segments) {
            const Point3 a = mesh.points[s.a], b = mesh.points[s.b];
            const bool outline =
                std::max(std::abs(a.x + b.x - 3), std::abs(a.y + b.y) + 1) > 3 - 1e-9;
            EXPECT_EQ(s.side, outline ? 1 : 0) << a.x << ' ' << a.y;
            EXPECT_EQ(s.matLeft != s.matRight, true);
        }
    }
}

TEST(Materials, ManyRegionsMeetInOnePoint)
{
    // A regular polygon, cut like a cake.
    for (const int n : {2, 3, 4, 7, 12}) {
        SCOPED_TRACE(n);
        const double h = 0.1;
        Mesh1D boundary;
        const std::vector<Point3> rim = circle(0, 0, 1, 2 * n);
        addLoop(boundary, rim);
        boundary.points.push_back({0, 0});
        std::map<int, double> expected;
        for (int k = 0; k < n; ++k) { // the piece on the left of spoke k is number k + 1
            boundary.segments.push_back({2 * n, 2 * k, 1 + k, 0, k + 1, k > 0 ? k : n});
            expected[k + 1] = polygonArea(2 * n, 1) / n;
        }
        boundary = splitLongSegments(boundary, h);
        expectAreas(meshAreas(boundary, h, polygonArea(2 * n, 1)), expected);
    }
}

TEST(Materials, LayersFarThinnerThanH)
{
    // Between 1 and 1.001 there is one row of triangles, and it follows both sides.
    const double h = 0.1;
    for (const double thickness : {1e-3, 1e-6, 1e-9}) {
        SCOPED_TRACE(thickness);
        const double top = 1 + thickness;
        Mesh1D boundary;
        addLoop(boundary, {{0, 0}, {3, 0}, {3, 1}, {3, top}, {3, 2}, {0, 2}, {0, top}, {0, 1}});
        boundary.segments.push_back({7, 2, 1, 0, 2, 1});
        boundary.segments.push_back({6, 3, 1, 0, 3, 2});
        boundary = splitLongSegments(boundary, h);
        const TriMesh mesh = triangulate(boundary, h);
        checkMesh(boundary, mesh, 6, 1);
        checkConformity(boundary, mesh);
        const std::map<int, double> found = areas(mesh);
        EXPECT_NEAR(found.at(1), 3, 1e-12);
        EXPECT_NEAR(found.at(2), 3 * thickness, 1e-12);
        EXPECT_NEAR(found.at(3), 3 * (2 - top), 1e-12);
        EXPECT_EQ(std::count(mesh.matID.begin(), mesh.matID.end(), 2), 60);
    }
}

TEST(Materials, TinyDomainFarFromTheOrigin)
{
    // Rounding errors grow with the distance, but points that are apart must stay apart: the
    // layer in the middle is 2.4e-7 thick, a millionth of a millionth of a coordinate is 1e-6.
    const double far = std::ldexp(1, 20), h = std::ldexp(1, -17), thickness = h / 32;
    const double top = 2 * h + thickness;
    Mesh1D boundary;
    addLoop(boundary, {{0, 0},
                       {8 * h, 0},
                       {8 * h, 2 * h},
                       {8 * h, top},
                       {8 * h, 4 * h},
                       {0, 4 * h},
                       {0, top},
                       {0, 2 * h}});
    boundary.segments.push_back({7, 2, 1, 0, 2, 1});
    boundary.segments.push_back({6, 3, 1, 0, 3, 2});
    boundary = splitLongSegments(boundary, h);
    for (Point3& p : boundary.points) p = {p.x + far, p.y - far, 0};
    const TriMesh mesh = triangulate(boundary, h);
    checkMesh(boundary, mesh, 32 * h * h, 1);
    checkConformity(boundary, mesh);
    EXPECT_EQ(std::count(mesh.matID.begin(), mesh.matID.end(), 2), 16);
}

TEST(Materials, LinesWithinOneMaterial)
{
    // An open line does not separate anything. It may name its material or not.
    for (const int mat : {0, 1}) {
        Mesh1D boundary = loops({box(0, 0, 1, 1)}, 0.1);
        boundary.segments[3].matLeft = 1;
        addInterface(boundary, {{0.31, 0.37}, {0.67, 0.73}}, mat, mat);
        boundary = splitLongSegments(boundary, 0.1);
        expectAreas(meshAreas(boundary, 0.1, 1), {{1, 1}});
    }
}

TEST(Materials, SegmentsWithoutDirection)
{
    // Left and right belong to the direction of the segment, whatever that is.
    const double h = 0.1;
    Mesh1D boundary = loops({box(0, 0, 3, 2), circle(2.2, 1, 0.4, 25)}, h); // with a hole
    for (Segment& s : boundary.segments) s.matLeft = s.edge == 0 && s.a < 4 ? 1 : 0;
    addInterface(boundary, circle(1, 1, 0.5, 30), 2, 1, true);
    std::mt19937 random(9);
    std::shuffle(boundary.segments.begin(), boundary.segments.end(), random);
    for (Segment& s : boundary.segments)
        if (random() % 2) {
            std::swap(s.a, s.b);
            std::swap(s.matLeft, s.matRight);
        }
    Options options;
    options.interior = Interior::EvenOdd;
    const double hole = polygonArea(25, 0.4), inclusion = polygonArea(30, 0.5);
    const TriMesh mesh = triangulate(boundary, h, options);
    checkMesh(boundary, mesh, 6 - hole, 0);
    expectAreas(areas(mesh), {{1, 6 - hole - inclusion}, {2, inclusion}});
}

TEST(Materials, AnyPlaneFromEitherSide)
{
    const double stretch = std::sqrt(1 + 0.25 * 0.25 + 9);
    for (const bool inclined : {false, true})
        for (const bool below : {false, true}) {
            Mesh1D boundary = splitLongSegments(twoMaterials(1, 2), 0.2);
            for (Point3& p : boundary.points)
                if (inclined) p.z = 0.25 * p.x - 3 * p.y;
            // Everything the other way round: seen from below, the left is still the left.
            for (Segment& s : boundary.segments)
                if (below) std::swap(s.a, s.b);

            const TriMesh mesh = triangulate(boundary, 0.2);
            const double side = below ? -1 : 1, area = inclined ? stretch : 1;
            checkMesh(boundary, mesh, 4 * area, 1,
                      inclined ? Point3{-0.25 * side / area, 3 * side / area, side / area}
                               : Point3{0, 0, side});
            expectAreas(areas(mesh), {{1, 2 * area}, {2, 2 * area}});
            for (std::size_t t = 0; t < mesh.triangles.size(); ++t) {
                double x = 0, y = 0;
                for (const int v : mesh.triangles[t]) {
                    x += mesh.points[v].x / 3;
                    y += mesh.points[v].y / 3;
                }
                ASSERT_EQ(mesh.matID[t], x < 0.5 + y / 2 ? 1 : 2);
            }
        }
}

TEST(Materials, SegmentThatIsSplit)
{
    // A second interface starts and ends on the first one, so what is above that one changes.
    Mesh1D boundary;
    addLoop(boundary, {{0, 0}, {4, 0}, {4, 2}, {4, 4}, {0, 4}, {0, 2}});
    boundary.segments.push_back({5, 2, 1, 0, 0, 1});
    addInterface(boundary, {{1, 2}, {2, 3}, {3, 2}}, 2, 3, false, 2);
    const TriMesh mesh = triangulate(boundary, 1);
    checkMesh(boundary, mesh, 16, 1);
    expectAreas(areas(mesh), {{1, 8}, {2, 7}, {3, 1}});
    std::map<double, std::pair<int, int>> pieces; // by the middle of the piece
    for (const Segment& s : mesh.segments)
        if (s.edge == 1)
            pieces[(mesh.points[s.a].x + mesh.points[s.b].x) / 2] = {s.matLeft, s.matRight};
    EXPECT_EQ(pieces,
              (std::map<double, std::pair<int, int>>{{0.5, {2, 1}}, {2, {3, 1}}, {3.5, {2, 1}}}));

    boundary.segments[6].matLeft = 2; // not true for the piece in the middle
    EXPECT_EQ(errorOf(boundary, 1).code(), ErrorCode::WrongMaterials);
}

TEST(Materials, ThousandsOfInsertionsAndFlips)
{
    // Grains with crooked sides. Every triangle must have the material of the grain that it is in.
    std::mt19937 random(21);
    std::uniform_real_distribution<double> u(-0.17, 0.17);
    const int nx = 5, ny = 6; // rows of bricks, each shifted by half a brick
    const auto vertex = [&](int j, int row) { return row * (2 * nx + 1) + j; };
    Mesh1D boundary;
    for (int row = 0; row <= ny; ++row)
        for (int j = 0; j <= 2 * nx; ++j) {
            Point3 p{0.5 * j, double(row)};
            if (j > 0 && j < 2 * nx) p.x += u(random);
            if (row > 0 && row < ny) p.y += u(random);
            boundary.points.push_back(p);
        }
    std::vector<std::vector<Point3>> grains{{}}; // material 1 is grains[1]
    for (int row = 0; row < ny; ++row)
        for (int left = -(row % 2); left < 2 * nx; left += 2) {
            const int from = std::max(left, 0), to = std::min(left + 2, 2 * nx);
            std::vector<int> corners;
            for (int j = from; j <= to; ++j) corners.push_back(vertex(j, row));
            for (int j = to; j >= from; --j) corners.push_back(vertex(j, row + 1));
            const int mat = int(grains.size());
            grains.emplace_back();
            for (std::size_t k = 0; k < corners.size(); ++k) {
                const int a = corners[k], b = corners[(k + 1) % corners.size()];
                boundary.segments.push_back({a, b, 0, 1, mat});
                grains.back().push_back(boundary.points[a]);
            }
        }

    const double h = 0.05;
    const TriMesh mesh = triangulate(splitLongSegments(boundary, h), h);
    checkMesh(mesh, nx * ny, 1);
    ASSERT_GT(mesh.triangles.size(), 20000u);
    EXPECT_GT(measure(mesh).minAngle, 20);
    const auto isInside = [](const std::vector<Point3>& polygon, double x, double y) {
        bool inside = false;
        for (std::size_t k = 0; k < polygon.size(); ++k) {
            const Point3 a = polygon[k], b = polygon[(k + 1) % polygon.size()];
            if ((a.y > y) != (b.y > y) && x < a.x + (b.x - a.x) * (y - a.y) / (b.y - a.y))
                inside = !inside;
        }
        return inside;
    };
    for (std::size_t t = 0; t < mesh.triangles.size(); ++t) {
        double x = 0, y = 0;
        for (const int v : mesh.triangles[t]) {
            x += mesh.points[v].x / 3;
            y += mesh.points[v].y / 3;
        }
        const int mat = mesh.matID[t];
        ASSERT_TRUE(mat >= 1 && mat < int(grains.size()));
        ASSERT_TRUE(isInside(grains[mat], x, y)) << "triangle " << t;
    }
}

TEST(Materials, RegionsThatDifferByRounding)
{
    // Three regions, each of them computed and divided on its own. Two have their common corner
    // on a slanted side of the third. Nothing may be left between them.
    std::mt19937 random(17);
    std::uniform_real_distribution<double> u(0, 1);
    for (int k = 0; k < 200; ++k) {
        SCOPED_TRACE(k);
        const double angle = 2 * PI * u(random), far = k % 2 ? 1000 : 0, p = 0.1 + 0.8 * u(random);
        const auto at = [&](double x, double y) -> Point3 {
            const double error = 1 + 1e-15 * (u(random) - 0.5);
            return {(far + x * std::cos(angle) - y * std::sin(angle)) * error,
                    (x * std::sin(angle) + y * std::cos(angle)) * error};
        };
        Mesh1D boundary;
        const auto addRegion = [&](const std::vector<Point3>& corners, int mat, double spacing) {
            Mesh1D region = loops({corners}, spacing);
            const int first = int(boundary.points.size());
            boundary.points.insert(boundary.points.end(), region.points.begin(),
                                   region.points.end());
            for (const Segment& s : region.segments)
                boundary.segments.push_back({first + s.a, first + s.b, 0, 1, mat});
        };
        addRegion({at(0, 0), at(1, 0.2), at(1, 1), at(0, 1)}, 1, 0.1);
        addRegion({at(0, -1), at(p, -1), at(p, 0.2 * p), at(0, 0)}, 2, 0.07);
        addRegion({at(p, -1), at(1, -1), at(1, 0.2), at(p, 0.2 * p)}, 3, 0.083);
        const TriMesh mesh = triangulate(boundary, 0.1);
        checkMesh(mesh, 2, 1);
        expectAreas(areas(mesh), {{1, 0.9}, {2, p + 0.1 * p * p}, {3, 1.1 - p - 0.1 * p * p}});
    }
}

TEST(Materials, SegmentsWithTheirOwnEnds)
{
    // Every segment comes with two points of its own, which differ from those of its neighbours
    // by rounding errors.
    std::mt19937 random(19);
    std::uniform_real_distribution<double> u(-0.5, 0.5);
    const double h = 0.05, outer = polygonArea(130, 1), inner = polygonArea(75, 0.6);
    Mesh1D shared, own;
    addLoop(shared, circle(3, 1, 1, 130, 0.1));
    addInterface(shared, circle(3, 1, 0.6, 75, 0.2), 1, 2, true);
    for (const Segment& s : shared.segments) {
        const int first = int(own.points.size());
        for (const int k : {s.a, s.b}) {
            const Point3 p = shared.points[k];
            own.points.push_back({p.x * (1 + 1e-15 * u(random)), p.y * (1 + 1e-15 * u(random))});
        }
        own.segments.push_back({first, first + 1, s.edge, s.side, s.matLeft, s.matRight});
    }
    const TriMesh mesh = triangulate(own, h);
    checkMesh(own, mesh, outer, 1);
    expectAreas(areas(mesh), {{1, inner}, {2, outer - inner}});
}

TEST(Materials, InterfaceThatEndsOnASlantedSide)
{
    // The outline has no points there, and the interface ends beside it by a rounding error.
    std::mt19937 random(18);
    std::uniform_real_distribution<double> u(0, 1);
    for (int k = 0; k < 200; ++k) {
        SCOPED_TRACE(k);
        const double angle = 2 * PI * u(random), from = 0.1 + 0.8 * u(random), to = 1 - from;
        const auto at = [&](double x, double y) -> Point3 {
            return {x * std::cos(angle) - y * std::sin(angle),
                    x * std::sin(angle) + y * std::cos(angle)};
        };
        Mesh1D boundary = loops({{at(0, 0), at(1, 0), at(1, 1), at(0, 1)}}, k % 2 ? 0.1 : 1);
        addInterface(boundary, {at(from, 0), at(to, 1)}, 1, 2);
        const TriMesh mesh = triangulate(splitLongSegments(boundary, 0.1), 0.1);
        checkMesh(mesh, 1, 1);
        expectAreas(areas(mesh), {{1, 0.5}, {2, 0.5}});
    }
}

TEST(Materials, SplitLongSegmentsKeepsThem)
{
    const Mesh1D coarse = twoMaterials(8, 9), fine = splitLongSegments(coarse, 0.3);
    int pieces = 0;
    for (const Segment& s : fine.segments) {
        EXPECT_EQ(std::pair(s.matLeft, s.matRight),
                  s.side == 0 ? std::pair(8, 9) : std::pair(0, 0));
        pieces += s.side == 0;
    }
    EXPECT_EQ(pieces, 8); // the interface is 2.236 long
}

TEST(MaterialsErrors, InterfaceHasAGap)
{
    // The interface ends just before the outline.
    Mesh1D boundary;
    addLoop(boundary, box(0, 0, 2, 2), 5);
    addInterface(boundary, {{1, 0.01}, {1, 1.99}}, 1, 2, false, 6);
    const Error e = errorOf(splitLongSegments(boundary, 0.2), 0.2);
    EXPECT_EQ(e.code(), ErrorCode::WrongMaterials);
    EXPECT_EQ(e.edges(), (std::vector<int>{6, 6}));
    checkSegments(e, splitLongSegments(boundary, 0.2).segments);
    EXPECT_NE(std::string(e.what()).find("material 1"), std::string::npos) << e.what();
}

TEST(MaterialsErrors, NeighboursDisagree)
{
    // The outline says 3 where the interface says 2.
    Mesh1D boundary = twoMaterials(1, 2);
    boundary.segments[2].matLeft = 3;
    boundary.segments[2].edge = 4;
    const Error e = errorOf(boundary, 0.5);
    EXPECT_EQ(e.code(), ErrorCode::WrongMaterials);
    EXPECT_EQ(std::set<int>(e.segments().begin(), e.segments().end()), (std::set<int>{2, 6}));
    checkSegments(e, boundary.segments);
}

TEST(MaterialsErrors, MaterialOutsideTheDomain)
{
    Mesh1D boundary = twoMaterials(1, 2);
    boundary.segments[3].matRight = 9;
    EXPECT_EQ(errorOf(boundary, 0.5).code(), ErrorCode::WrongMaterials);

    // An interface that lies outside altogether.
    boundary = twoMaterials(1, 2);
    addInterface(boundary, circle(5, 5, 1, 8), 3, 1, true, 12);
    const Error e = errorOf(boundary, 0.5);
    EXPECT_EQ(e.code(), ErrorCode::WrongMaterials);
    EXPECT_EQ(e.edges(), std::vector<int>{12});
    checkSegments(e, boundary.segments);
    for (Segment& s : boundary.segments)
        if (s.edge == 12) s.matLeft = s.matRight = 0; // a line that names nothing is left out
    checkMesh(triangulate(boundary, 0.5), 4, 1);
}

TEST(MaterialsErrors, SegmentGivenTwiceDisagrees)
{
    Mesh1D boundary = twoMaterials(1, 2);
    boundary.segments.push_back({4, 1, 1, 0, 2, 1}); // the other way round: the same thing
    expectAreas(meshAreas(boundary, 0.5, 4), {{1, 2}, {2, 2}});
    boundary.segments.back() = {4, 1, 1, 0, 1, 2};
    const Error e = errorOf(boundary, 0.5);
    EXPECT_EQ(e.code(), ErrorCode::WrongMaterials);
    EXPECT_EQ(e.edges(), (std::vector<int>{1, 1}));
    EXPECT_EQ(e.segments(), (std::vector<int>{6, 7}));
}

TEST(MaterialsErrors, InclusionThatIsNotAnInterface)
{
    // With side = 1 the domain would be there twice.
    Mesh1D boundary;
    addLoop(boundary, box(0, 0, 3, 3));
    addLoop(boundary, box(1, 1, 2, 2), 1);
    const Error e = errorOf(boundary, 0.5);
    EXPECT_EQ(e.code(), ErrorCode::WrongLoops);
    EXPECT_NE(std::string(e.what()).find("side = 0"), std::string::npos) << e.what();
    ASSERT_EQ(e.segments().size(), 1u);
    EXPECT_GE(e.segments()[0], 4); // of the inner loop
    checkSegments(e, boundary.segments);
}

} // namespace
