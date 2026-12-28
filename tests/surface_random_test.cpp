// Random surfaces. See random_support.hpp for how to try more of them.
#include "random_support.hpp"
#include "surface_support.hpp"

using namespace adelaide;

namespace {

// ---- Known surfaces with any parameterization ----

/// A function that grows from 0 at 0 to 1 at 1, but not with the same speed everywhere.
class Warp {
public:
    explicit Warp(Random& random)
        : amount_(random.oneIn(2) ? 0 : random.number(-0.8, 0.8)), waves_(1 + random.below(2))
    {}
    double operator()(double t) const
    {
        return t + amount_ / (2 * PI * waves_) * std::sin(2 * PI * waves_ * t);
    }

private:
    double amount_;
    int waves_;
};

/// A part of a surface that is a rectangle in the (u, v) plane.
struct Piece {
    Surface surface;
    double u0, u1, v0, v1;
};

/// The same part with another parameterization: with other units, warped, with u and v exchanged,
/// or running backwards.
Patch anyPatch(const Piece& piece, Random& random, int matID = 1)
{
    const Warp warpU(random), warpV(random);
    const bool isBackward = random.oneIn(2), isExchanged = random.oneIn(2);
    const double width = random.oneIn(2) ? 1 : random.size(1e-6, 1e6),
                 height = random.oneIn(2) ? 1 : random.size(1e-6, 1e6);
    const auto function = [=](double x, double y) {
        double s = x / width, t = y / height;
        if (isExchanged) std::swap(s, t);
        s = isBackward ? 1 - warpU(s) : warpU(s);
        t = warpV(t);
        return piece.surface((1 - s) * piece.u0 + s * piece.u1, (1 - t) * piece.v0 + t * piece.v1)
            .p;
    };
    return {function, rectangle(0, width, 0, height), matID};
}

struct Example {
    std::string name;
    Piece piece;
    int euler;
    bool isClosed;
    double area; ///< 0 if it is not known
    double size; ///< the radius of its sharpest bend, or half of the width where it is narrow
};

Example anyExample(Random& random)
{
    const double from = random.number(-3, 3), a = 2 * PI;
    const auto name = [](const char* what, double x) { return what + (" " + std::to_string(x)); };
    switch (random.below(9)) {
    case 0: return {"sphere", {sphere(), from, from + a, -PI / 2, PI / 2}, 2, true, 2 * a, 1};
    case 1: {
        const double v = random.number(-1.4, 1.4);
        const Piece cap{sphere(), from, from + a, v, PI / 2};
        return {name("cap from", v), cap, 1, false, a * (1 - std::sin(v)), std::cos(v)};
    }
    case 2: {
        const double v0 = random.number(-1.4, 0.8), v1 = v0 + random.number(0.1, 0.6),
                     width = random.number(0.5, 6), r = std::min(std::cos(v0), std::cos(v1));
        const Piece part{sphere(), from, from + width, v0, v1};
        return {name("part of a sphere from", v0),
                part,
                1,
                false,
                width * (std::sin(v1) - std::sin(v0)),
                std::min(r * std::min(width / 2, 1.0), (v1 - v0) / 2)};
    }
    case 3: {
        const double length = random.size(0.05, 20);
        const Piece pipe{cylinder(), from, from + a, 0, length};
        return {name("pipe", length), pipe, 0, false, a * length, std::min(length / 2, 1.0)};
    }
    case 4: {
        const double r = random.number(0.05, 0.8), start = random.number(0, a);
        const Piece ring{torus(1, r), from, from + a, start, start + a};
        return {name("torus", r), ring, 0, true, a * a * r, std::min(r, 1 - r)};
    }
    case 5: {
        const double slope = random.size(0.2, 5);
        const Piece all{cone(slope), from, from + a, 0, 1};
        return {name("cone", slope), all, 1, false, PI * slope * std::hypot(1, slope), slope};
    }
    case 6: {
        const double x = random.number(0.3, 1), y = random.number(0.3, 1);
        const auto ellipsoid = [=](double u, double v) {
            const Point3 p = sphere()(u, v).p;
            return Point3{x * p.x, y * p.y, p.z};
        };
        const Piece all{ellipsoid, from, from + a, -PI / 2, PI / 2};
        return {name("ellipsoid", std::min(x, y)), all, 2, true, 0, 0.09};
    }
    case 7: {
        const double height = random.number(0, 0.5), width = random.number(1, 6);
        const auto waves = [=](double x, double y) {
            return height * std::sin(1.5 * x) * std::cos(2 * y);
        };
        return {name("waves", height), {graph(waves), from, from + width, 0, 3}, 1, false, 0, 0.5};
    }
    default: {
        const double r = random.number(0.05, 0.3), length = random.number(1, 20);
        return {name("spring", r), {spring(1, r, 1), from, from + a, 0, length}, 0, false, 0, r};
    }
    }
}

TEST(RandomSurfaces, AnyParameterization)
{
    runCases(300, [](Random& random) {
        const Example example = anyExample(random);
        const Patch patch = anyPatch(example.piece, random);
        const double h = random.size(0.05, 1), share = h / example.size;
        SCOPED_TRACE(testing::Message() << example.name << ", h " << h);
        const TriMesh mesh = triangulate(patch, h);
        checkSurface(mesh, example.euler, example.isClosed);
        if (share > 0.6) return; // it is coarse
        EXPECT_GT(measure(mesh).minAngle, 10);
        EXPECT_NEAR(edgeLengths(mesh).mean, 1, 0.25);
        if (example.area > 0) {
            EXPECT_NEAR(areaOf(mesh) / example.area, 1, 0.3 * share * share + 1e-9);
        }
    });
}

/// Some numbers between two others, in order, with both ends.
std::vector<double> cuts(Random& random, double low, double high, int most)
{
    std::vector<double> all{low, high};
    for (int k = random.below(most); k > 0; --k)
        if (random.oneIn(8)) // very close to one of the others
            all.push_back(all.back() + (all.back() < 0.5 * (low + high) ? 1 : -1) *
                                           random.size(1e-12, 0.1) * (high - low));
        else
            all.push_back(random.number(low, high));
    std::sort(all.begin(), all.end());
    return all;
}

TEST(RandomSurfaces, Quilts)
{
    // The surface is cut into rows, and each row into patches. So the corner of a patch can be in
    // the middle of a side of another one.
    runCases(150, [](Random& random) {
        const Example example = anyExample(random);
        const Piece& all = example.piece;
        std::vector<Patch> patches;
        double least = 1; // the width of the narrowest one, compared to all of them
        const std::vector<double> v = cuts(random, all.v0, all.v1, 4);
        for (std::size_t i = 0; i + 1 < v.size(); ++i) {
            least = std::min(least, (v[i + 1] - v[i]) / (all.v1 - all.v0));
            const std::vector<double> u = cuts(random, all.u0, all.u1, 4);
            for (std::size_t j = 0; j + 1 < u.size(); ++j) {
                least = std::min(least, (u[j + 1] - u[j]) / (all.u1 - all.u0));
                patches.push_back(anyPatch({all.surface, u[j], u[j + 1], v[i], v[i + 1]}, random,
                                           int(patches.size()) + 1));
            }
        }
        random.shuffle(patches);
        const double h = random.size(0.05, 1);
        SCOPED_TRACE(testing::Message()
                     << example.name << ", " << patches.size() << " patches, h " << h);
        const TriMesh mesh = triangulate(patches, h);
        checkSurface(mesh, example.euler, example.isClosed);
        if (least > 1e-3) {
            EXPECT_EQ(areas(mesh).size(), patches.size());
        }
        const double share = h / example.size;
        if (example.area > 0 && share < 0.6) {
            EXPECT_NEAR(areaOf(mesh) / example.area, 1, 0.3 * share * share + 1e-9);
        }
    });
}

// ---- Holes, islands and lines ----

/// A star with corners at any distance from its middle, counter-clockwise.
std::vector<Point3> anyStar(Random& random, Point3 middle, double r)
{
    std::vector<Point3> star;
    const int corners = 3 + random.below(8);
    const double turn = random.number(0, 1);
    for (int k = 0; k < corners; ++k) {
        const double angle = 2 * PI * (k + turn) / corners, away = r * random.number(0.4, 1);
        star.push_back({middle.x + away * std::cos(angle), middle.y + away * std::sin(angle)});
    }
    return star;
}

/// A square with materials, holes, islands and lines.
struct Pattern {
    Mesh1D boundary;
    int holes = 0;
};

Pattern anyPattern(Random& random)
{
    Pattern pattern;
    Mesh1D& all = pattern.boundary;
    // Rows of cells. Between them there can be a line from side to side.
    const int rows = 1 + random.below(4), columns = 1 + random.below(4);
    int materials = 1, mat = 1, before = 0; // the left end of the line below the row
    all.points = {{0, 0}, {1, 0}};
    all.segments = {{0, 1, 1, 1, mat}};
    for (int row = 0; row < rows; ++row) {
        const bool isLast = row + 1 == rows;
        const int at = int(all.points.size()), next = random.oneIn(3) ? ++materials : mat;
        const double y = double(row + 1) / rows;
        all.points.insert(all.points.end(), {{0, y}, {1, y}});
        all.segments.push_back({before + 1, at + 1, 2, 1, mat});
        all.segments.push_back({at, before, 4, 1, mat});
        if (isLast)
            all.segments.push_back({at + 1, at, 3, 1, mat});
        else if (next != mat || random.oneIn(3))
            all.segments.push_back({at, at + 1, 5, 0, next, mat});
        for (int column = 0; column < columns; ++column) {
            const double r = 0.45 * random.number(0.2, 1) / std::max(rows, columns);
            const Point3 middle{(column + 0.5) / columns, (row + 0.5) / rows};
            std::vector<Point3> star = anyStar(random, middle, r);
            switch (random.below(5)) {
            case 0: // a hole
                std::reverse(star.begin(), star.end());
                addLoop(all, star, 6);
                ++pattern.holes;
                break;
            case 1: // an island, and perhaps a smaller one inside
                addInterface(all, star, ++materials, mat, true, 7);
                if (random.oneIn(2)) {
                    star = anyStar(random, middle, 0.1 * r);
                    addInterface(all, star, materials + 1, materials, true, 8);
                    ++materials;
                }
                break;
            case 2: // a line
                star.resize(2 + random.below(int(star.size()) - 1));
                addInterface(all, star, mat, mat, false, 9);
                break;
            default: break;
            }
        }
        mat = next;
        before = at;
    }
    return pattern;
}

TEST(RandomSurfaces, HolesIslandsAndLines)
{
    runCases(100, [](Random& random) {
        const Example example = anyExample(random);
        Patch patch = anyPatch(example.piece, random);
        const Point3 size = patch.boundary.points[2];
        const auto surface = [&](double x, double y) {
            return patch.surface(x * size.x, y * size.y).p;
        };
        const Pattern pattern = anyPattern(random);
        patch.boundary = pattern.boundary;
        for (Point3& p : patch.boundary.points) p = {p.x * size.x, p.y * size.y};

        // How large each material is, from a fine mesh of the square.
        std::map<int, double> expected;
        const TriMesh flat = triangulate(splitLongSegments(pattern.boundary, 0.03), 0.03);
        for (std::size_t k = 0; k < flat.triangles.size(); ++k) {
            const auto [a, b, c] = flat.triangles[k];
            const Point3 p = flat.points[a], q = flat.points[b], r = flat.points[c];
            const double x = (p.x + q.x + r.x) / 3, y = (p.y + q.y + r.y) / 3, step = 1e-5;
            const Point3 du = surface(x + step, y) - surface(x - step, y),
                         dv = surface(x, y + step) - surface(x, y - step);
            expected[flat.matID[k]] +=
                norm(cross(du, dv)) / (4 * step * step) * 0.5 * norm(cross(q - p, r - p));
        }

        const double h = random.size(0.05, 0.5);
        SCOPED_TRACE(testing::Message() << example.name << ", h " << h);
        const TriMesh mesh = triangulate(patch, h);
        checkSurface(mesh, example.euler - pattern.holes, example.isClosed && pattern.holes == 0);
        const std::map<int, double> found = areas(mesh);
        EXPECT_EQ(found.size(), expected.size());
        const double share = h / example.size;
        if (share > 0.3) return;
        double sum = 0;
        for (const auto& [mat, area] : expected) {
            SCOPED_TRACE(mat);
            sum += area;
            // Straight lines of the square are bent in space, most of all near a pole. So the area
            // between a line and its chords can be larger than that of a thin strip.
            EXPECT_NEAR(found.at(mat), area, 0.3 * area + 0.1 * h * h);
        }
        EXPECT_NEAR(areaOf(mesh) / sum, 1, 0.02 + 0.5 * share * share);
    });
}

// ---- Any function ----

TEST(RandomSurfaces, SteepGraphs)
{
    // z = f(x, y) never folds back, however steep it is.
    runCases(60, [](Random& random) {
        struct Wave {
            double x, y, start, height;
        };
        std::vector<Wave> waves;
        double steepness = 0;
        for (int k = 1 + random.below(4); k > 0; --k) {
            const double length = random.size(0.2, 3), angle = random.number(0, 2 * PI);
            waves.push_back({std::cos(angle) / length, std::sin(angle) / length,
                             random.number(0, 2 * PI), random.size(0.01, 10) * length});
            steepness += waves.back().height / length;
        }
        const auto f = [=](double x, double y) {
            double z = 0;
            for (const Wave& w : waves) z += w.height * std::sin(w.x * x + w.y * y + w.start);
            return z;
        };
        const double h = random.size(0.1, 1);
        SCOPED_TRACE(testing::Message() << "steepness " << steepness << ", h " << h);
        const TriMesh mesh = triangulate({graph(f), rectangle(0, 2, 0, 2)}, h);
        checkSurface(mesh, 1, false);
    });
}

TEST(RandomSurfaces, AnyFunction)
{
    // Many of them go through themselves, and some have places where they are folded or pinched.
    runCases(60, [](Random& random) {
        std::array<std::array<double, 5>, 9> waves;
        for (auto& [x, y, start, height, axis] : waves) {
            const double length = random.size(0.3, 3), angle = random.number(0, 2 * PI);
            x = std::cos(angle) / length;
            y = std::sin(angle) / length;
            start = random.number(0, 2 * PI);
            height = random.number(0, 1) * length;
            axis = random.below(3);
        }
        const auto f = [=](double u, double v) {
            std::array<double, 3> p{};
            for (const auto& [x, y, start, height, axis] : waves)
                p[std::size_t(axis)] += height * std::sin(x * u + y * v + start);
            return Point3{p[0], p[1], p[2]};
        };
        meshOrFlaw({f, rectangle(0, 2, 0, 2)}, {random.size(0.05, 1)}, 1, false);
    });
}

// ---- Sizes ----

TEST(RandomSurfaces, Sizes)
{
    runCases(100, [](Random& random) {
        const Example example = anyExample(random);
        const Piece& all = example.piece;
        const Patch patch = anyPatch(all, random);
        // It is small at some places on the surface, and grows from there.
        const double large = random.size(0.1, 1);
        std::vector<std::pair<Point3, double>> spots;
        for (int k = 1 + random.below(3); k > 0; --k)
            spots.push_back(
                {all.surface(random.number(all.u0, all.u1), random.number(all.v0, all.v1)).p,
                 large * random.size(0.01, 1)});
        const double growth = random.number(0.05, 0.5);
        const auto h = [=](Point3 p) {
            double least = large;
            for (const auto& [middle, size] : spots)
                least = std::min(least, size + growth * norm(p - middle));
            return least;
        };
        SCOPED_TRACE(testing::Message() << example.name << ", h up to " << large);
        const TriMesh mesh = triangulate(patch, h);
        checkSurface(mesh, example.euler, example.isClosed);
        for (std::size_t k = 0; k < mesh.points.size(); ++k)
            ASSERT_LE(mesh.h[k], h(mesh.points[k]) * (1 + 1e-9));
        if (example.size < 2 * large) return;
        const EdgeLengths lengths = edgeLengths(mesh);
        EXPECT_NEAR(lengths.mean, 1, 0.2);
        EXPECT_LT(lengths.most, 2.5);
        EXPECT_GT(measure(mesh).minAngle, 10);
    });
}

} // namespace
