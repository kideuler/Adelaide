// What must work wherever the library runs: other rounding modes, traps, too little memory, a stop
// at any time, several threads, small stacks, and calls from within h.
#include "solid_support.hpp"
#include "support.hpp"
#include "surface_support.hpp"

#include <cfenv>
#include <limits>
#include <new>

#if defined(__unix__) || defined(__APPLE__)
#include <pthread.h>
#endif

using namespace adelaide;

namespace {

constexpr double INF = std::numeric_limits<double>::infinity();
constexpr double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();

Mesh1D square(double h) { return loops({box(0, 0, 1, 1)}, h); }

/// What a program may do with triangles.
std::vector<std::function<TriMesh()>> trianglesOfAllKinds()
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

/// What a program may do with tetrahedra.
std::vector<std::function<TetMesh()>> tetrahedraOfAllKinds()
{
    Random random(4);
    const Mesh2D twisted = prism(12, 0.4), shared = cells(random, 30, 3), cube = block();
    const Mesh2D rough = turned(stripBox(6), random, 1e-5);
    const auto turn = [](Point3 p) { return turned(p, 0.9, 2.2); };
    const Mesh2D fine = mapped(splitLongEdges(cube, 0.6), turn);
    Mesh2D soup; // every triangle has its own points and any direction, and there is a wall inside
    for (const Facet& f : fine.facets) {
        const int n = int(soup.points.size()), k = n % 2;
        for (const int v : {f.a, f.b, f.c}) soup.points.push_back(fine.points[v]);
        soup.facets.push_back({n, n + 1 + k, n + 2 - k});
    }
    add(soup,
        mapped({{{0.4, 0.4, 0.1}, {0.6, 0.3, 0.8}, {0.3, 0.6, 0.7}}, {{0, 1, 2, 0, 0}}}, turn));
    SizeField size = [](Point3 p) { return p.z < 0.1 ? 0.25 : INF; };
    size.maxGrowth = INF;
    return {
        [=] { return tetrahedralize(twisted, 0.5); }, // it needs points beside the surface
        [=] { return tetrahedralize(shared, 0.4); },
        [=] { return tetrahedralize(rough, 1); }, // its planes are full of thin triangles
        [=] {
            Options options;
            options.interior = Interior::EvenOdd;
            return tetrahedralize(soup, 0.5, options);
        },
        [=] { return tetrahedralize(splitLongEdges(cube, size), size); },
        [=] {
            const TetMesh coarse = tetrahedralize(cube, 0.6);
            const SizeField h = interpolate(coarse, std::vector<double>(coarse.points.size(), 0.4));
            return tetrahedralize(splitLongEdges(cube, h), h);
        },
        [=] { return tetrahedralize(triangulate(Patch{sphere(), wholeSphere()}, 0.7), 0.7); },
    };
}

template <class Check>
void forAll(const Check& check)
{
    for (const auto& use : trianglesOfAllKinds()) check(use);
    for (const auto& use : tetrahedraOfAllKinds()) check(use);
}

TEST(Environment, OtherRoundingModes)
{
    forAll([](const auto& use) {
        const auto expected = use();
        for (const int mode : {FE_UPWARD, FE_DOWNWARD, FE_TOWARDZERO}) {
            std::fesetround(mode);
            const auto mesh = use();
            EXPECT_THROW(triangulate(Mesh1D{}, 1), Error);
            EXPECT_THROW(tetrahedralize(Mesh2D{}, 1), Error);
            const int after = std::fegetround();
            std::fesetround(FE_TONEAREST);
            EXPECT_EQ(after, mode);
            EXPECT_TRUE(isSame(mesh, expected));
        }
    });
}

#ifdef __GLIBC__
TEST(Environment, FloatingPointTraps)
{
    // As in programs that call OSD::SetSignal of Open CASCADE.
    constexpr int TRAPS = FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW;
    if (feenableexcept(TRAPS) < 0) GTEST_SKIP() << "this processor cannot do that";
    fedisableexcept(TRAPS);
    forAll([&](const auto& use) {
        const auto expected = use();
        std::feclearexcept(FE_ALL_EXCEPT);
        feenableexcept(TRAPS);
        const auto mesh = use();
        for (const SizeField& h :
             {SizeField(NOT_A_NUMBER), SizeField([](Point3) { return NOT_A_NUMBER; })}) {
            EXPECT_THROW(triangulate(square(1), h), Error);
            EXPECT_THROW(tetrahedralize(block(), h), Error);
        }
        const int after = fedisableexcept(TRAPS);
        EXPECT_EQ(after, TRAPS);
        EXPECT_TRUE(isSame(mesh, expected));
    });
}
#endif

TEST(Environment, TooLittleMemory)
{
    // Whichever allocation fails, that is what the caller must be told, and nothing may leak.
    forAll([](const auto& use) {
        const auto expected = use();
        int failures = 0;
        for (long n = 0; n >= 0; n += 1 + n / 50) {
            allocationsLeft = n;
            try {
                const auto mesh = use();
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
    });
}

TEST(Environment, StoppedAtAnyTime)
{
    forAll([](const auto& use) { checkStops(use); });
}

TEST(Environment, SeveralThreads)
{
    forAll([](const auto& use) { checkThreads(use); }); // they share the input
}

#if defined(__unix__) || defined(__APPLE__)
TEST(Environment, SmallStack)
{
    // Threads get 512 KB on macOS and 128 KB with musl. However large the mesh is, about 50 KB are
    // enough.
    std::function<void()> run = [] {
        forAll([](const auto& use) { use(); });
        EXPECT_GT(triangulate(square(0.01), 0.01).triangles.size(), 20000);
        std::vector<Point3> star = circle(0, 0, 1, 5000);
        for (std::size_t k = 0; k < star.size(); k += 2) star[k] = {star[k].x / 9, star[k].y / 9};
        EXPECT_EQ(triangulate(loops({star}, 10), 10).triangles.size(), star.size() - 2);
        EXPECT_GT(tetrahedralize(sphere(4), 0.07).tets.size(), 20000);
        EXPECT_GT(tetrahedralize(prism(200, 0.01), 0.5).tets.size(), 500);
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

TEST(Environment, FunctionsThatMeshSomethingThemselves)
{
    const auto h = [](Point3 p) {
        const TriMesh triangles = triangulate(square(0.5), 0.5);
        const TetMesh tets = tetrahedralize(block(), 1);
        return triangles.triangles.empty() || tets.tets.empty() ? NOT_A_NUMBER : 0.4 + 0.2 * p.x;
    };
    const auto simple = [](Point3 p) { return 0.4 + 0.2 * p.x; };
    EXPECT_TRUE(isSame(triangulate(square(0.5), h), triangulate(square(0.5), simple)));
    EXPECT_TRUE(isSame(tetrahedralize(block(), h), tetrahedralize(block(), simple)));
}

} // namespace
