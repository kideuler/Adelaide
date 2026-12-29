// Solids made of random numbers, see random_support.hpp.
#include "predicates3.hpp"
#include "random_support.hpp"
#include "solid_support.hpp"

#include <limits>

using namespace adelaide;
using detail::cross;
using detail::dot;
using detail::norm;

namespace {

constexpr double INF = std::numeric_limits<double>::infinity();

/// Where a solid is in space: turned, larger or smaller, and moved.
class Motion {
public:
    explicit Motion(Random& random) : scale(random.oneIn(2) ? 1 : random.size(1e-5, 1e5))
    {
        const auto any = [&] {
            const double x = random.number(-1, 1), y = random.number(-1, 1);
            return Point3{x, y, random.number(-1, 1)};
        };
        if (random.oneIn(2)) {
            const Point3 a = any(), b = any();
            x_ = 1 / norm(a) * a;
            z_ = 1 / norm(cross(a, b)) * cross(a, b);
            y_ = cross(z_, x_);
        }
        if (random.oneIn(2)) start_ = 10 * any();
    }

    Point3 operator()(Point3 p) const { return scale * (start_ + p.x * x_ + p.y * y_ + p.z * z_); }

    const double scale;

private:
    Point3 x_{1, 0, 0}, y_{0, 1, 0}, z_{0, 0, 1}, start_;
};

/// Several solids with common walls, anywhere.
Mesh2D anyCells(Random& random, int points)
{
    const Mesh2D surface = cells(random, 5 + random.below(points), 1 + random.below(4));
    return mapped(surface, Motion(random));
}

/// An h with which a solid gets about so many tetrahedra. If it is thin or has thin facets, it gets
/// fewer, so that splitLongEdges does not make too many facets.
double sizeFor(const Mesh2D& surface, double tets)
{
    double area = 0, edges = 0;
    for (const Facet& f : surface.facets) {
        const Point3 a = surface.points[f.a], b = surface.points[f.b], c = surface.points[f.c];
        area += 0.5 * norm(cross(b - a, c - a));
        edges += 0.5 * (length(a, b) + length(b, c) + length(c, a));
    }
    return std::max(
        {std::cbrt(8.5 * volumeOf(surface) / tets), std::sqrt(area / 1000), edges / 1500});
}

/// Sometimes adds points that belong to no facet: anywhere, or close to the surface.
void addPoints(Random& random, Mesh2D& surface)
{
    if (!random.oneIn(3) || surface.facets.empty()) return;
    Point3 low{INF, INF, INF}, high = -1.0 * low;
    for (const Point3 p : surface.points) {
        low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
        high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
    }
    const std::vector<Point3> old = surface.points;
    const auto cornersOf = [&](const Facet& f) {
        return std::array<Point3, 3>{old[f.a], old[f.b], old[f.c]};
    };
    for (int k = random.below(random.oneIn(2) ? 4 : 50); k >= 0; --k) {
        const double x = random.number(0, 1), y = random.number(0, 1), z = random.number(0, 1);
        const Point3 size = high - low;
        Point3 p = low + Point3{x * size.x, y * size.y, z * size.z};
        if (random.oneIn(2)) { // beside a facet, one of its edges or a corner
            const auto [a, b, c] = cornersOf(random.oneOf(surface.facets));
            const double s = random.oneIn(3) ? 0 : random.number(0, 1),
                         t = random.oneIn(3) ? 0 : random.number(0, 1 - s);
            const Point3 on = a + s * (b - a) + t * (c - a);
            p = on + random.size(1e-14, 0.1) * (p - on);
        }
        // On a facet it would be an error.
        if (std::none_of(surface.facets.begin(), surface.facets.end(), [&](const Facet& f) {
                const auto [a, b, c] = cornersOf(f);
                return detail::orient(a, b, c, p) == 0;
            }))
            surface.points.push_back(p);
    }
}

/// The volume of every material is that inside of its facets.
void checkVolumes(const Mesh2D& surface, const TetMesh& mesh)
{
    const double volume = volumeOf(surface);
    std::set<int> materials;
    for (const Facet& f : surface.facets) materials.insert({f.matBehind, f.matFront});
    std::map<int, double> filled = volumes(mesh);
    for (const int mat : materials)
        if (mat != 0) {
            EXPECT_NEAR(filled[mat] / volume, volumeOf(surface, mat) / volume, 1e-9) << mat;
        }
}

TEST(RandomTetrahedra, SolidsThatShareWalls)
{
    runCases(100, [](Random& random) {
        Mesh2D surface = anyCells(random, 60);
        if (surface.facets.empty()) return;
        random.shuffle(surface.facets);
        const double h = sizeFor(surface, random.size(1, 10000));
        if (random.oneIn(3)) surface = splitLongEdges(surface, h);
        addPoints(random, surface);
        const TetMesh mesh = tetrahedralize(surface, h);
        checkSolid(surface, mesh, volumeOf(surface));
        checkVolumes(surface, mesh);
    });
}

TEST(RandomTetrahedra, SolidsWithTheirWholeSurface)
{
    // Walls between two of them are there twice, in opposite directions.
    runCases(50, [](Random& random) {
        const Mesh2D surface = anyCells(random, 60);
        if (surface.facets.empty()) return;
        Mesh2D each = surface;
        each.facets.clear();
        for (const Facet& f : surface.facets) {
            if (f.matBehind != 0) each.facets.push_back({f.a, f.b, f.c, f.face, 1, f.matBehind});
            if (f.matFront != 0) each.facets.push_back({f.a, f.c, f.b, f.face, 1, f.matFront});
        }
        random.shuffle(each.facets);
        const TetMesh mesh = tetrahedralize(each, sizeFor(surface, random.size(1, 1000)));
        checkSolid(mesh, volumeOf(surface));
        checkVolumes(surface, mesh);
        EXPECT_EQ(mesh.facets.size(), surface.facets.size());
    });
}

TEST(RandomTetrahedra, FacetsWithoutADirection)
{
    runCases(50, [](Random& random) {
        const Mesh2D surface = anyCells(random, 60);
        if (surface.facets.empty()) return;
        Mesh2D shuffled = surface;
        for (Facet& f : shuffled.facets) {
            if (random.oneIn(2)) {
                std::swap(f.b, f.c);
                std::swap(f.matBehind, f.matFront);
            }
            if (f.side != 0) f.side = random.oneIn(2) ? 1 : -1;
        }
        Options options;
        options.interior = Interior::EvenOdd;
        const TetMesh mesh =
            tetrahedralize(shuffled, sizeFor(surface, random.size(1, 1000)), options);
        checkSolid(mesh, volumeOf(surface));
        checkVolumes(surface, mesh);
    });
}

TEST(RandomTetrahedra, WallsThatEndInside)
{
    runCases(100, [](Random& random) {
        Mesh2D surface = anyCells(random, 60);
        if (surface.facets.empty()) return;
        const double volume = volumeOf(surface), keep = random.number(0, 1);
        surface = thinned(
            surface, [&](const Facet& f) { return f.side != 0 || random.number(0, 1) < keep; });
        for (Facet& f : surface.facets) f.matBehind = f.matFront = 0;
        const double h = sizeFor(surface, random.size(1, 3000));
        if (random.oneIn(3)) surface = splitLongEdges(surface, h);
        checkSolid(surface, tetrahedralize(surface, h), volume);
    });
}

/// A closed surface around the origin that reaches from low to 1.
Mesh2D anyShape(Random& random, double& low)
{
    if (random.oneIn(4)) {
        const int m = 5 + random.below(12);
        low = 0;
        return mapped(torus(3 * m, m), [](Point3 p) { return 1 / 1.35 * p; });
    }
    if (random.oneIn(4)) {
        low = 0.5;
        return splitLongEdges(block({-0.5, -0.5, -0.5}, {0.5, 0.5, 0.5}), random.size(0.1, 1));
    }
    if (random.oneIn(4)) {
        low = 0.3;
        const int n = 3 + random.below(12);
        const Mesh2D surface = prism(n, random.number(-0.5, 0.5) * PI / n, 1);
        return splitLongEdges(mapped(surface, [](Point3 p) { return p - Point3{0, 0, 0.5}; }),
                              random.size(0.15, 1));
    }
    low = 0.5;
    const double a = random.number(0, 0.25), b = random.number(1, 5);
    return mapped(sphere(1 + random.below(3)), [&](Point3 p) {
        return (1 - a - a * std::sin(b * p.x) * std::cos(b * p.y)) * p;
    });
}

TEST(RandomTetrahedra, ShapesWithGoodSurfaces)
{
    std::map<int, std::size_t> below;
    std::size_t count = 0;
    runCases(40, [&](Random& random) {
        double low = 0;
        Mesh2D surface = with(anyShape(random, low), wall(1, 1));
        if (low > 0.2) { // room for another one inside
            const double r = 0.6 * low;
            const Mesh2D inner = sphere(random.below(3), r);
            add(surface, random.oneIn(2) ? with(reversed(inner), wall(1, 1, 0))
                                         : with(inner, wall(0, 2, 1)));
            for (Facet& f : surface.facets)
                if (f.side == 1 && f.matFront != 0) std::swap(f.matBehind, f.matFront);
        }
        const Motion move(random);
        surface = mapped(surface, move);
        double edges = 0; // their mean length
        for (const Facet& f : surface.facets)
            edges +=
                length(surface.points[f.a], surface.points[f.b]) / double(surface.facets.size());
        const TetMesh mesh = tetrahedralize(surface, edges * random.size(0.6, 3));
        checkSolid(surface, mesh, volumeOf(surface));
        checkVolumes(surface, mesh);
        const SolidQuality q = measure(mesh);
        EXPECT_GT(q.minAngle, 1);
        for (const auto& [limit, n] : q.below) below[limit] += n;
        count += mesh.tets.size();
    });
    if (std::getenv("ADELAIDE_TEST_CASE")) return;
    EXPECT_LT(double(below[10]), 0.001 * double(count));
    EXPECT_LT(double(below[20]), 0.005 * double(count));
    EXPECT_LT(double(below[30]), 0.03 * double(count));
}

// Sixteen rings with several bad places each. All of them have to get better, not only some.
TEST(RandomTetrahedra, ManyEqualPlaces)
{
    std::size_t below = 0, count = 0;
    runCases(10, [&](Random& random) {
        const Motion move(random);
        Mesh2D surface;
        for (int k = 0; k < 16; ++k) {
            const Point3 at{3.0 * (k % 3), 3.0 * (k / 3 % 3), 3.0 * (k / 9)};
            add(surface, mapped(torus(24, 8), [&](Point3 p) { return move(at + p); }));
        }
        const TetMesh mesh = tetrahedralize(surface, 0.35 * move.scale);
        checkSolid(surface, mesh, volumeOf(surface));
        below += measure(mesh).below.at(30);
        ++count;
    });
    if (std::getenv("ADELAIDE_TEST_CASE")) return;
    EXPECT_LT(below, 3 * count);
}

TEST(RandomTetrahedra, ThinLayers)
{
    runCases(60, [](Random& random) {
        double low = 0;
        const Mesh2D shape = anyShape(random, low);
        const double thin = random.size(1e-9, 0.1);
        // A shell between two copies of the shape, and perhaps a solid inside of that
        const Mesh2D inner = mapped(shape, [&](Point3 p) { return low > 0 ? (1 - thin) * p : p; });
        if (!(low > 0)) return;
        Mesh2D surface = with(shape, wall(1, 1));
        add(surface,
            random.oneIn(2) ? with(inner, wall(0, 2, 1)) : with(reversed(inner), wall(1, 1)));
        for (int k = random.below(4); k > 0; --k) { // not everything is symmetric
            const std::size_t v = std::size_t(random.below(int(shape.points.size())));
            surface.points[v] = (1 + 0.5 * thin) * surface.points[v];
        }
        const TetMesh mesh = tetrahedralize(surface, random.size(0.2, 2));
        checkSource(surface, mesh);
        checkSolid(mesh, volumeOf(mesh)); // the difference of the volumes is not exact enough
        EXPECT_NEAR(volumeOf(mesh), volumeOf(surface), 1e-12);
    });
}

TEST(RandomTetrahedra, Sheets)
{
    runCases(100, [](Random& random) {
        Mesh2D surface = anySheet(random, 15);
        addPoints(random, surface);
        const TetMesh mesh = tetrahedralize(surface, random.size(0.05, 1));
        checkSource(surface, mesh);
        checkSolid(mesh, volumeOf(mesh));
        EXPECT_NEAR(volumeOf(mesh), volumeOf(surface), 1e-12);
    });
}

// Long needles at rounded edges. No tetrahedron there may be much flatter than it has to be.
TEST(RandomTetrahedra, RoundedBars)
{
    runCases(60, [](Random& random) {
        const int m = 2 + random.below(6);
        const double r = random.size(1e-3, 0.1);
        std::vector<double> levels{0};
        for (int k = random.below(3); k >= 0; --k)
            levels.push_back(levels.back() +
                             (random.oneIn(2) ? random.size(1, 30) : random.size(0.05, 0.5)));
        const Mesh2D surface = turned(
            bar(random.oneIn(2) ? roundedL(m, r) : roundedSquare(m, r), levels), random, 1e-9);
        const TetMesh mesh = tetrahedralize(surface, random.size(0.1, 1));
        checkSolid(surface, mesh, volumeOf(surface));
        // about that of the smallest triangles at the ends
        const double least = std::atan(r * (1 - std::cos(PI / 2 / m))) * 180 / PI;
        EXPECT_GT(measure(mesh).minAngle, 0.01 * least);
    });
}

/// Functions of all kinds. The solid has about the size 1 and is around the origin.
std::function<double(Point3)> anySize(Random& random, bool& isNoise)
{
    isNoise = false;
    const auto x = [&] { return random.number(-1, 1); };
    const Point3 c{x(), x(), x()}, d{x(), x(), x()}, n = 1 / norm(d) * d;
    const double slope = random.size(0.05, 1), h = random.size(0.1, 1),
                 low = std::max(0.12, h * random.size(0.05, 1));
    switch (random.below(6)) {
    case 0: return [=](Point3 p) { return std::min(h, low + slope * length(p, c)); };
    case 1: return [=](Point3 p) { return std::min(h, low + slope * std::abs(dot(p - c, n))); };
    case 2: return [=](Point3 p) { return length(p, c) < 0.3 ? low : h; };
    case 3: return [=](Point3 p) { return dot(p, n) < 0.3 ? low : INF; };
    case 4:
        return [=](Point3 p) {
            return h * std::pow(low / h, 0.5 + 0.5 * std::sin(6 * dot(p, n) / h));
        };
    default:
        isNoise = true;
        return [=](Point3 p) {
            return h * std::pow(low / h, 0.5 + 0.5 * std::sin(1e5 * dot(p, n) / h));
        };
    }
}

TEST(RandomTetrahedra, Sizes)
{
    runCases(24, [](Random& random) {
        double low = 0;
        const Mesh2D shape = anyShape(random, low);
        bool isNoise = false;
        SizeField h = anySize(random, isNoise);
        h.maxGrowth = random.oneOf<double>({1.15, 1.3, 1.6});
        const bool isCoarse = random.oneIn(4);
        Mesh2D surface = isCoarse ? shape : splitLongEdges(shape, h);
        const std::size_t old = surface.points.size();
        addPoints(random, surface);
        const TetMesh mesh = tetrahedralize(surface, h);
        checkSolid(surface, mesh, volumeOf(surface));
        // Between the places where it was asked for, nobody knows the size. And beside large
        // triangles it falls faster. With points there, many edges can be in such places.
        if (!isCoarse || surface.points.size() == old)
            checkGrowth(mesh, std::max(h.maxGrowth - 1, 0.3), isNoise || isCoarse ? 0.05 : 0.01);
    });
}

TEST(RandomTetrahedra, AdaptiveLoops)
{
    // Every mesh gets its sizes from the last one, with random changes.
    runCases(6, [](Random& random) {
        double low = 0;
        const Mesh2D shape = anyShape(random, low);
        const double first = random.size(0.2, 0.5);
        TetMesh mesh = tetrahedralize(splitLongEdges(shape, first), first);
        for (int step = 0; step < 3; ++step) {
            std::vector<double> h = mesh.h;
            const std::size_t some = std::size_t(random.below(int(h.size())));
            const int kind = random.below(4);
            for (std::size_t k = 0; k < h.size(); ++k) {
                if (kind == 0) h[k] *= random.size(0.5, 2);
                if (kind == 1 && k == some) h[k] *= random.size(0.1, 1);
                if (kind == 2 && k != some) h[k] = INF;
                if (kind == 3 && length(mesh.points[k], mesh.points[some]) < 0.2) h[k] *= 0.4;
                h[k] = std::max(h[k], 0.12);
            }
            SizeField sizes = interpolate(mesh, h);
            sizes.maxGrowth = random.oneOf<double>({1.15, 1.3, 1.6});
            Mesh2D surface = splitLongEdges(shape, sizes);
            addPoints(random, surface);
            mesh = tetrahedralize(surface, sizes);
            checkSolid(surface, mesh, volumeOf(surface));
        }
    });
}

TEST(RandomTetrahedra, AnyNumbers)
{
    // Solids of any size, at any distance from the origin, and any h. If they are too extreme there
    // is an error, but there is always an answer, and it comes soon.
    runCases(200, [](Random& random) {
        double low = 0;
        const Mesh2D shape = anyShape(random, low);
        const double size = random.size(1e-45, 1e32),
                     far = random.oneIn(3) ? 0 : size * random.size(1, 1e18),
                     thin = random.oneIn(2) ? 1 : random.size(1e-16, 1),
                     y = random.oneIn(2) ? 0 : far, z = random.oneIn(2) ? 0 : -far;
        const Mesh2D surface = mapped(shape, [&](Point3 p) {
            return Point3{far + size * p.x, y + size * p.y, z + size * thin * p.z};
        });
        const double most =
                         random.oneIn(4) ? random.size(1e-35, 1e35) : size * random.size(0.05, 5),
                     least = std::max(most, size / 8);
        const Point3 fine = surface.points[0];
        const std::vector<SizeField> sizes{
            least, [=](Point3) { return least; },
            [=](Point3 p) { return 0.3 * least + 0.3 * length(p, fine); }};
        const SizeField& h = random.oneOf(sizes);
        const bool mustWork =
            size > 1e-27 && far + size < 1e29 && far < 1e5 * size && thin > 1e-3 && least < 1e30;
        try {
            const TetMesh mesh = tetrahedralize(surface, h);
            if (!mustWork) return;
            checkSource(surface, mesh);
            checkSolid(mesh, volumeOf(mesh));
            EXPECT_NEAR(volumeOf(mesh) / volumeOf(surface), 1, 1e-6);
        } catch (const Error& e) {
            EXPECT_FALSE(mustWork) << e.what();
        }
    });
}

TEST(RandomTetrahedra, WrongInput)
{
    // A good surface with some errors. Either there is a message or a mesh of something else.
    int good = 0, bad = 0;
    runCases(1500, [&](Random& random) {
        double low = 0;
        Mesh2D surface = random.oneIn(3)   ? prism(3 + random.below(4), random.number(-2, 2))
                         : random.oneIn(2) ? cells(random, 10, 2)
                                           : anyShape(random, low);
        if (surface.facets.empty() || surface.facets.size() > 500) return;
        const auto facet = [&]() -> Facet& {
            return surface.facets[std::size_t(random.below(int(surface.facets.size())))];
        };
        const auto point = [&] { return random.below(int(surface.points.size())); };
        for (int k = 1 + random.below(3); k > 0; --k) {
            Facet& f = facet();
            Point3& p = surface.points[std::size_t(point())];
            const auto x = [&] { return random.number(-1, 1); };
            switch (random.below(11)) {
            case 0: std::swap(f.a, f.b); break;
            case 1: f.a = point(); break;
            case 2: f.side = random.below(4) - 2; break;
            case 3: f.matBehind = random.below(3); break;
            case 4: f.matFront = random.below(3); break;
            case 5: p = p + random.size(1e-17, 1) * Point3{x(), x(), x()}; break;
            case 6: p = surface.points[std::size_t(point())]; break;
            case 7: surface.facets.push_back(Facet(f)); break;
            case 8: std::swap(f, surface.facets.back()), surface.facets.pop_back(); break;
            case 9: surface.points.push_back({x(), x(), x()}); break;
            default:
                if (random.oneIn(4)) p.y = random.oneOf<double>({INF, -INF, INF - INF, 1e300});
                if (random.oneIn(4)) f.b = random.oneOf<int>({-1, 1 << 30, -(1 << 30)});
            }
            if (surface.facets.empty()) return;
        }
        Options options;
        if (random.oneIn(4)) options.interior = Interior::EvenOdd;
        try {
            const TetMesh mesh = tetrahedralize(surface, random.size(0.2, 5), options);
            checkSolid(mesh, volumeOf(mesh));
            ++good;
        } catch (const Error&) {
            ++bad;
        }
    });
    if (std::getenv("ADELAIDE_TEST_CASE")) return;
    EXPECT_GT(good, 200);
    EXPECT_GT(bad, 200);
}

} // namespace
