// The mesh of tetrahedra behind it all, and its changes.
#include "tets.hpp"

#include "random_support.hpp"
#include "solid_support.hpp"
#include "swaps.hpp"

#include <gtest/gtest.h>

#include <limits>
#include <map>
#include <numeric>

using namespace adelaide;
using namespace adelaide::detail;

namespace {

std::vector<Point3> distinct(const std::vector<Point3>& points)
{
    std::set<std::array<double, 3>> seen;
    std::vector<Point3> rest;
    for (const Point3& p : points)
        if (seen.insert({p.x, p.y, p.z}).second) rest.push_back(p);
    return rest;
}

/// Points in this many places.
std::vector<Point3> points(int n, const std::function<Point3(int)>& at)
{
    std::vector<Point3> all;
    for (int k = 0; k < n; ++k) all.push_back(at(k));
    return distinct(all);
}

bool isInBox(const Tets& m, int t) // whether it has a corner of the box
{
    const auto& v = m.T[t].v;
    return std::any_of(v.begin(), v.end(), [&](int k) { return m.V[k].kind == Kind::Box; });
}

/// No vertex is in the sphere of a tetrahedron beside it. If a vertex is on the sphere, the numbers
/// of the vertices decide.
void expectDelaunay(const Tets& m, bool withTies = true)
{
    for (int t = 0; t < int(m.T.size()); ++t) {
        if (!m.isUsed(t)) continue;
        const auto& [a, b, c, d] = m.T[t].v;
        for (const Link link : m.T[t].n) {
            if (link.isEnd()) continue;
            const int p = m.T[link.tet()].v[link.face()];
            if (m.V[p].kind == Kind::Box) continue; // it counts as infinitely far away
            if (withTies) {
                ASSERT_FALSE(m.isInSphere(t, p));
            }
            if (!isInBox(m, t)) {
                ASSERT_LE(insphere(m.at(a), m.at(b), m.at(c), m.at(d), m.at(p)), 0);
            }
        }
    }
}

/// The tetrahedra without corners of the box fill the convex hull of the points: where they end, no
/// point is beyond.
void expectHull(const Tets& m, std::size_t points)
{
    int faces = 0;
    for (int t = 0; t < int(m.T.size()); ++t) {
        if (!m.isUsed(t) || isInBox(m, t)) continue;
        for (int i = 0; i < 4; ++i) {
            if (!isInBox(m, m.T[t].n[i].tet())) continue;
            ++faces;
            for (int p = 0; p < int(points); ++p) ASSERT_GE(m.orient(m.T[t].face(i), p), 0);
        }
    }
    EXPECT_GE(faces, 4);
}

TEST(Tets, DelaunayMeshesOfAllKindsOfPoints)
{
    Random random(1);
    const auto x = [&] { return random.number(0, 1); };
    const std::vector<std::pair<std::string, std::vector<Point3>>> sets{
        {"two points", points(2, [](int k) { return Point3{0, 0, double(k)}; })},
        {"anywhere", points(3000, [&](int) { return Point3{x(), x(), x()}; })},
        // Most of these spheres go through eight points, and more.
        {"grid", points(1000,
                        [](int k) {
                            return Point3{double(k % 10), double(k / 10 % 10), double(k / 100)};
                        })},
        {"sphere", sphere(3).points},
        {"line", points(500, [&](int) { return Point3{x(), 0, 0}; })},
        {"slanted line", points(500, [](int k) { return Point3{0.1 * k, 0.2 * k, 0.3 * k}; })},
        {"plane", points(1000, [&](int) { return Point3{x(), x(), 0.5}; })},
        {"two lines",
         points(500, [&](int k) { return k % 2 ? Point3{x(), 0, 0} : Point3{0, x(), 1}; })},
        {"ever denser",
         points(1000, [&](int) { return random.size(1e-12, 1) * Point3{x(), x(), x()}; })},
        {"far away", points(1000, [&](int) { return Point3{1e15 + x(), 1e15 + x(), x()}; })},
        {"tiny", points(1000, [&](int) { return 1e-30 * Point3{x(), x(), x()}; })},
        {"huge", points(1000, [&](int) { return 1e30 * Point3{x(), x(), x()}; })}};
    for (const auto& [name, set] : sets)
        for (const std::uint64_t seed : {0, 1}) {
            SCOPED_TRACE(name);
            const Tets m = delaunay(set, seed);
            ASSERT_EQ(defects(m), "");
            expectDelaunay(m);
            if (HasFailure()) return;
            for (std::size_t v = 0; v < set.size(); ++v) {
                ASSERT_NE(m.V[v].tet, NONE);
                ASSERT_EQ(m.V[v].kind, Kind::Given);
                ASSERT_EQ(norm(m.at(int(v)) - set[v]), 0);
            }
        }
}

// The corners of the box were in the huge spheres of flat triangles once. So most of the triangles
// at the sides of a thin plate were missing.
TEST(Tets, ConvexHullIsInTheMesh)
{
    Random random(4);
    const auto x = [&] { return random.number(0, 1); };
    for (const double height : {1.0, 1e-3, 1e-6, 1e-12}) {
        const auto flat = [&](Point3 p) { return Point3{p.x, p.y, height * p.z}; };
        const std::vector<std::pair<std::string, std::vector<Point3>>> sets{
            {"anywhere", points(300, [&](int) { return flat({x(), x(), x()}); })},
            {"prism", mapped(prism(100, 0), flat).points},
            {"many points below, four above", mapped(plate(16, 1, 1), flat).points},
            {"bent", mapped(plate(12, 12, height), [](Point3 p) {
                         return Point3{std::sin(p.x) * (2 - p.z), p.y, std::cos(p.x) * (2 - p.z)};
                     }).points}};
        for (const auto& [name, set] : sets) {
            SCOPED_TRACE(name + ", " + std::to_string(height));
            const Tets m = delaunay(set);
            ASSERT_EQ(defects(m), "");
            expectDelaunay(m);
            expectHull(m, set.size());
            if (HasFailure()) return;
        }
    }
}

TEST(Tets, TidyKeepsTheMesh)
{
    Random random(2);
    Tets m = delaunay(sphere(2).points);
    std::vector<int> added;
    for (int k = 0; k < 500; ++k) {
        const auto x = [&] { return random.number(-0.5, 0.5); };
        const int v = m.addVertex({x(), x(), x()}, Kind::Volume);
        const int t = m.locate(v, m.V[0].tet, false);
        ASSERT_NE(t, NONE);
        ASSERT_TRUE(m.dig(v, t));
        m.fill(v);
        added.push_back(v);
    }
    const Tets before = m;
    const std::vector<int> old = m.tidy();
    ASSERT_EQ(defects(m), "");
    expectDelaunay(m, false); // the vertices have other numbers now
    EXPECT_EQ(m.count(), before.count());
    ASSERT_EQ(old.size(), m.V.size());
    for (std::size_t v = 0; v < old.size(); ++v) {
        EXPECT_EQ(norm(m.at(int(v)) - before.at(old[v])), 0);
        EXPECT_EQ(m.V[v].kind, before.V[old[v]].kind);
        if (m.V[v].kind == Kind::Given) {
            EXPECT_EQ(old[v], int(v)); // these keep their numbers
        }
    }
}

// The number of a tetrahedron and the corners that a replacement would have.
TEST(Tets, ReplaceRefusesWhatWouldBreakTheMesh)
{
    // Two tetrahedra that share a face. Three around the line from d to e fill the same space.
    const std::vector<Point3> points{{0, 0, 0}, {4, 0, 0},  {0, 4, 0},
                                     {1, 1, 1}, {1, 1, -1}, {9, 9, 1}};
    Tets m = delaunay(points);
    ASSERT_EQ(defects(m), "");
    const auto find = [&](Tets::Corners c) {
        for (int t = 0; t < int(m.T.size()); ++t)
            if (m.isUsed(t) && std::is_permutation(c.begin(), c.end(), m.T[t].v.begin())) return t;
        return NONE;
    };
    if (find({0, 1, 2, 3}) == NONE) { // then it starts with the three around the line
        FaceSwap swap(m, 0, 0);
        const int t = m.findEdge(3, 4);
        ASSERT_NE(t, NONE);
        ASSERT_TRUE(removeEdge(
            m, 3, 4, t, 1e300, [](int, int, int) { return 0.0; }, [](int, int) { return 0.0; },
            [](double a, double b) { return a + b; }));
    }
    const std::vector<int> two{find({0, 1, 2, 3}), find({0, 1, 2, 4})};
    ASSERT_NE(two[0], NONE);
    ASSERT_NE(two[1], NONE);
    const std::vector<Tets::Corners> three{{0, 1, 4, 3}, {1, 2, 4, 3}, {2, 0, 4, 3}};
    for (const Tets::Corners& c : three) ASSERT_GT(m.orient(c[0], c[1], c[2], c[3]), 0);

    const int clock = m.clock;
    const auto refuses = [&](const std::vector<int>& old, const std::vector<Tets::Corners>& fresh) {
        const bool isDone = m.replace(old, fresh);
        EXPECT_EQ(defects(m), "");
        EXPECT_EQ(m.clock, clock);
        return !isDone;
    };
    EXPECT_TRUE(refuses(two, {three[0], three[1]}));                       // one is missing
    EXPECT_TRUE(refuses(two, {three[0], three[1], three[2], three[2]}));   // one is there twice
    EXPECT_TRUE(refuses({two[0]}, three));                                 // more space than before
    EXPECT_TRUE(refuses(two, {three[0], three[1], {0, 2, 4, 3}}));         // one is turned over
    EXPECT_TRUE(refuses(two, {{0, 1, 5, 3}, {1, 2, 5, 3}, {2, 0, 5, 3}})); // to another corner
    EXPECT_TRUE(refuses({two[0]}, {}));

    // A locked face does not vanish, unless it may.
    int i = 0;
    while (m.T[two[0]].v[i] != 3) ++i;
    m.setLock(two[0], i, true);
    EXPECT_TRUE(refuses(two, three));
    m.setLock(two[0], i, false);
    EXPECT_TRUE(m.replace(two, three));
    EXPECT_EQ(defects(m), "");
    EXPECT_NE(m.findEdge(3, 4), NONE);
    EXPECT_EQ(m.findFace(0, 1, 2), NONE);
}

TEST(Tets, ClearMakesRoomForAVertex)
{
    Tets m = delaunay(block().points);
    const auto add = [&](Point3 p, Kind kind) {
        const int v = m.addVertex(p, kind);
        EXPECT_TRUE(m.dig(v, m.locate(v, m.V[0].tet, false)));
        m.fill(v);
        return v;
    };
    const auto clears = [&](const std::vector<int>& tets, int v, std::size_t most) {
        return m.clear(tets, [&](const Tets::Face& f) { return m.orient(f, v) > 0; }, most);
    };
    const int old = add({0.5, 0.5, 0.5}, Kind::Volume),
              fresh = m.addVertex({0.6, 0.5, 0.45}, Kind::Volume);
    const std::vector<int> star = m.star(old);
    // It sees all faces around the old one, which can vanish because of that.
    ASSERT_TRUE(clears(star, fresh, star.size()));
    EXPECT_EQ(m.cavity().size(), star.size());
    m.fill(fresh);
    EXPECT_EQ(defects(m), "");
    EXPECT_EQ(m.V[old].tet, NONE);
    EXPECT_NE(m.V[fresh].tet, NONE);

    // Points of the surface do not vanish.
    const int next = m.addVertex({0.1, 0.5, 0.45}, Kind::Volume);
    m.V[fresh].kind = Kind::Given;
    EXPECT_FALSE(clears(m.star(fresh), next, 1000));
    m.V[fresh].kind = Kind::Volume;

    // From farther away it takes many. A locked face stops that, and so does the limit.
    const std::vector<int> one{m.locate(next, m.V[fresh].tet, false)};
    m.move(next, {2, 0.4, 0.45});
    ASSERT_TRUE(clears(one, next, 1000));
    const std::size_t all = m.cavity().size();
    EXPECT_GT(all, 3u);
    EXPECT_TRUE(clears(one, next, all));
    EXPECT_FALSE(clears(one, next, all - 1));
    for (int i = 0; i < 4; ++i) m.setLock(one[0], i, true);
    EXPECT_FALSE(clears(one, next, 1000));
    m.popVertex();
    EXPECT_EQ(defects(m), "");
}

TEST(Tets, DigKeepsToTheRules)
{
    Tets m = delaunay(sphere(2).points);
    const int p = m.addVertex({0.3, 0.2, 0.1}, Kind::Volume), t = m.locate(p, 0, false);
    ASSERT_TRUE(m.dig(p, t));
    const std::size_t all = m.cavity().size();
    ASSERT_GT(all, 10u);
    double nearest = 1e300;
    for (const int u : m.cavity())
        for (const int v : m.T[u].v) nearest = std::min(nearest, length(m.at(v), m.at(p)));
    const auto digs = [&](const Tets::Rules& rules) { return m.dig(p, t, rules); };
    EXPECT_TRUE(digs({{}, all}));
    EXPECT_FALSE(digs({{}, all - 1}));
    EXPECT_TRUE(digs({{}, all, nullptr, 0.999 * nearest}));
    EXPECT_FALSE(digs({{}, all, nullptr, 1.001 * nearest}));

    // Not close to a locked face
    ASSERT_TRUE(m.dig(p, t));
    const auto [inner, side] = m.rim()[0];
    const Tets::Face f = m.T[inner].face(side);
    const Point3 a = m.at(f[0]), normal = cross(m.at(f[1]) - a, m.at(f[2]) - a);
    const double height = dot(normal, m.at(p) - a) / norm(normal);
    EXPECT_TRUE(digs({{}, all, nullptr, 0, 1.001 * height}));
    m.setLock(inner, side, true);
    EXPECT_TRUE(digs({{}, all, nullptr, 0, 0.999 * height}));
    EXPECT_FALSE(digs({{}, all, nullptr, 0, 1.001 * height}));
    m.setLock(inner, side, false);
    ASSERT_TRUE(m.dig(p, t));

    // Nothing that has a corner below the floor
    const Tets::Plane floor{{}, {0, 0, 0.1}, {0, 0, 1}, 0.05};
    std::vector<int> above;
    for (const int u : m.cavity()) {
        const Tets::Corners& c = m.T[u].v;
        if (std::none_of(c.begin(), c.end(), [&](int v) { return m.side(floor, v) < 0; }))
            above.push_back(u);
    }
    ASSERT_FALSE(above.empty());
    ASSERT_LT(above.size(), all);
    m.move(p, 0.25 * (m.at(m.T[above[0]].v[0]) + m.at(m.T[above[0]].v[1]) +
                      m.at(m.T[above[0]].v[2]) + m.at(m.T[above[0]].v[3])));
    ASSERT_TRUE(m.dig(p, above[0], {{}, all, &floor}));
    for (const int u : m.cavity())
        for (const int v : m.T[u].v) EXPECT_GE(m.side(floor, v), 0);
    m.fill(p);
    EXPECT_EQ(defects(m), "");

    const std::size_t around = m.star(p).size();
    EXPECT_EQ(m.star(p, around).size(), around);
    EXPECT_LT(m.star(p, around / 2).size(), around);
    EXPECT_GE(m.star(p, around / 2).size(), around / 2);
}

/// The corners of the two ends of a prism with n sides, turned.
std::vector<Point3> turnedPrism(int n)
{
    return mapped(prism(n, 0), [](Point3 p) { return turned(p, 0.7, 1.1); }).points;
}

/// The plane of its end at the height 0 or 1. The points are a little off it by rounding.
Tets::Plane endOf(int height)
{
    const Point3 normal = turned({0, 0, 1}, 0.7, 1.1);
    return {{}, double(height) * normal, normal, 1e-15};
}

// The Delaunay mesh of these points has lots of flat tetrahedra in the planes of the two ends. They
// do not make way for a point on one side of that. Flips once did not see to this, and an edge that
// was there vanished.
TEST(Tets, DigLeavesOutWhatIsInTheFloor)
{
    constexpr int n = 100;
    const Tets::Plane floor = endOf(0);
    Tets m = delaunay(turnedPrism(n));
    const auto isIn = [&](int t) {
        const Tets::Corners& c = m.T[t].v;
        return std::all_of(c.begin(), c.end(), [&](int v) { return m.side(floor, v) == 0; });
    };
    Random random(1);
    int without = 0;
    for (int k = 0; k < 200; ++k) {
        const double angle = random.number(0, 2 * PI), r = random.number(0, 0.9);
        const Point3 place{r * std::cos(angle), r * std::sin(angle), random.number(1e-6, 0.1)};
        const int p = m.addVertex(turned(place, 0.7, 1.1), Kind::Helper), t = m.locate(p, 0, false);
        ASSERT_TRUE(m.dig(p, t));
        without += std::any_of(m.cavity().begin(), m.cavity().end(), isIn);
        Tets::Rules rules;
        rules.floor = &floor;
        ASSERT_TRUE(m.dig(p, t, rules));
        for (const int u : m.cavity()) {
            EXPECT_FALSE(isIn(u));
            for (const int v : m.T[u].v) EXPECT_GE(m.side(floor, v), 0);
        }
        // Not even if it must
        for (int u = 0; u < int(m.T.size()) && rules.force.empty(); ++u)
            if (m.isUsed(u) && isIn(u)) rules.force = {u};
        EXPECT_FALSE(m.dig(p, t, rules));
        m.popVertex();
    }
    EXPECT_GT(without, 100);
}

// If something has to stay because it has the only faces at a vertex or a locked edge, this takes
// as little as possible. Otherwise, it could happen that not all that must go was left.
TEST(Tets, DigFindsRoomBesideLockedEdges)
{
    Random random(1);
    int count = 0;
    for (const double part : {0.0, 0.2, 0.6, 0.9})
        for (int k = 0; k < 4; ++k) {
            std::vector<Point3> points(60);
            for (Point3& p : points)
                p = {random.number(-1, 1), random.number(-1, 1), random.number(-1, 1)};
            Tets m = delaunay(points, k);
            std::map<std::array<int, 2>, int> open; // and one of the tetrahedra at each edge
            for (int t = 0; t < int(m.T.size()); ++t)
                for (const auto& [i, j] : EDGE)
                    if (m.isUsed(t) && m.V[m.T[t].v[i]].kind == Kind::Given &&
                        m.V[m.T[t].v[j]].kind == Kind::Given)
                        open.emplace(sorted(m.T[t].v[i], m.T[t].v[j]), t);
            for (auto it = open.begin(); it != open.end();)
                if (random.number(0, 1) < part) {
                    m.lockedEdges.add(it->first, 0);
                    it = open.erase(it);
                } else {
                    ++it;
                }
            // Everything around an edge has to make way for a point in the middle of it.
            Tets::Ring ring;
            for (const auto& [ends, t] : open) {
                const auto& [a, b] = ends;
                m.ring(a, b, t, ring);
                const int p = m.addVertex(0.5 * (m.at(a) + m.at(b)), Kind::Helper);
                const bool isDone = m.dig(p, t, {ring.tets});
                EXPECT_TRUE(isDone);
                count += isDone;
                m.popVertex();
            }
        }
    EXPECT_GT(count, 2000);
}

/// The number of tetrahedra that are flat, or would be without rounding errors.
int flatOnes(const Tets& m, const Tets::RoughPlanes& rough)
{
    Tets copy = m;
    copy.rough = rough;
    copy.isCareful = true;
    int count = 0;
    for (int t = 0; t < int(m.T.size()); ++t) count += m.isUsed(t) && copy.isFlat(m.T[t].v);
    return count;
}

TEST(Tets, NothingFlatInRoughPlanes)
{
    constexpr int n = 200;
    const std::vector<Point3> points = turnedPrism(n);
    Tets::RoughPlanes rough{{endOf(0), endOf(1)}, {}, {}};
    for (int v = 0; v < 2 * n; ++v) rough.at.push_back({v / n});
    for (const int seed : {0, 1, 2}) {
        Tets m = delaunay(points, seed, rough);
        ASSERT_EQ(defects(m), "");
        for (int v = 0; v < 2 * n; ++v) EXPECT_NE(m.V[v].tet, NONE);
        EXPECT_EQ(flatOnes(m, rough), 0);
        EXPECT_GT(flatOnes(delaunay(points, seed), rough), 100);

        // Nothing in one of the planes is on either side of any triangle there.
        m.isCareful = true;
        EXPECT_TRUE(m.isFlat({0, 1, 2, 3}) && m.isFlat({0, 2, 1, 3}));
        EXPECT_NE(m.isFlat({0, 1, 2, n}), m.isFlat({0, 2, 1, n}));
        EXPECT_EQ(m.roughPlane(0, 5), &m.rough.planes[0]);
        EXPECT_EQ(m.roughPlane(0, n), nullptr);
        EXPECT_EQ(m.roughPlane(2 * n, 0), nullptr); // a corner of the box

        // The tetrahedra on both sides of a triangle there either both make way for another point
        // of the plane, or none does. If only one did, there would be a flat one afterwards.
        Random random(seed);
        int count = 0;
        for (int t = 0; t < int(m.T.size()); ++t)
            for (int i = 0; m.isUsed(t) && i < 4; ++i) {
                const auto f = m.T[t].face(i);
                if (!std::all_of(f.begin(), f.end(), [](int v) { return v < n; })) continue;
                const int v = random.below(n);
                if (v == f[0] || v == f[1] || v == f[2]) continue;
                EXPECT_EQ(m.isInSphere(t, v), m.isInSphere(m.T[t].n[i].tet(), v));
                ++count;
            }
        EXPECT_GT(count, n);
    }
}

// Once, a helper below an edge of the upper end of a flat solid was below its lower end, too, and
// destroyed the triangles there.
TEST(Tets, HelpersDoNotGoThroughRoughPlanes)
{
    constexpr int n = 60;
    constexpr double height = 0.05;
    const auto turn = [](Point3 p) { return turned({p.x, p.y, height * p.z}, 0.7, 1.1); };
    const std::vector<Point3> points = mapped(prism(n, 0), turn).points;
    Tets::RoughPlanes rough{{endOf(0), endOf(1)}, {}, {}};
    rough.planes[1].middle = turn({0, 0, 1});
    for (int v = 0; v < 2 * n; ++v) rough.at.push_back({v / n});
    Tets m = delaunay(points, 0, rough);
    ASSERT_EQ(flatOnes(m, rough), 0);
    m.isCareful = true;
    int throughs = 0;
    for (int t = 0; t < int(m.T.size()); ++t) {
        const Tets::Corners& c = m.T[t].v;
        if (!m.isUsed(t) || std::any_of(c.begin(), c.end(), [&](int v) { return v >= 2 * n; }))
            continue;
        for (int i = 0; i < 4; ++i) {
            const auto f = m.T[t].face(i);
            if (std::any_of(f.begin(), f.end(), [&](int v) { return v < n; })) continue;
            const Point3 middle = 1.0 / 3 * (m.at(f[0]) + m.at(f[1]) + m.at(f[2]));
            const int p = m.addVertex(middle - 2 * height * rough.planes[1].normal, Kind::Helper);
            EXPECT_FALSE(m.dig(p, t));
            m.V[p].kind = Kind::Given; // the points of the surface may do that
            throughs += m.dig(p, t);
            m.popVertex();
        }
    }
    EXPECT_GT(throughs, 10);
}

// The same with points on straight edges between two planes. In a flat box, two opposite edges have
// flat tetrahedra between them right through the inside. Then some points may only fit after
// others, or not at all in some orders.
TEST(Tets, NothingFlatBetweenRoughPlanes)
{
    const std::array<double, 3> size{2, 1, 0.3};
    const Mesh2D box = mapped(stripBox(100), [&](Point3 p) {
        return Point3{size[0] * p.x, size[1] * p.y, size[2] * p.z};
    });
    for (const int k : {4, 14, 21}) {
        const auto turn = [k](Point3 p) { return turned(p, 0.7 + k, 1.1 + 2 * k); };
        const std::vector<Point3> points = mapped(box, turn).points;
        Tets::RoughPlanes rough;
        rough.at.resize(points.size());
        for (int i = 0; i < 3; ++i)
            for (const double end : {0.0, size[i]}) {
                const Point3 axis{double(i == 0), double(i == 1), double(i == 2)};
                for (std::size_t v = 0; v < points.size(); ++v)
                    if (dot(axis, box.points[v]) == end)
                        rough.at[v].push_back(int(rough.planes.size()));
                rough.planes.push_back({{}, turn(end * axis), turn(axis), 2e-15});
            }
        for (int seed = 0; seed < 10; ++seed) {
            const Tets m = delaunay(points, seed, rough);
            ASSERT_EQ(defects(m), "");
            for (std::size_t v = 0; v < points.size(); ++v) EXPECT_NE(m.V[v].tet, NONE);
            EXPECT_EQ(flatOnes(m, rough), 0);
        }
    }
}

/// Changes a mesh in all ways that there are, at random places.
class Tinker {
public:
    Tinker(Random& random, Tets& mesh, double side) : random_(random), m_(mesh), side_(side) {}

    void swapEdge()
    {
        const int t = any();
        const auto& [i, j] = EDGE[random_.below(6)];
        const int a = m_.T[t].v[i], b = m_.T[t].v[j];
        const auto cost = [&](int x, int y, int z) {
            return m_.orient(x, y, z, b) > 0 && m_.orient(x, z, y, a) > 0
                       ? random_.number(0, 1)
                       : std::numeric_limits<double>::infinity();
        };
        done += removeEdge(
            m_, a, b, t, std::numeric_limits<double>::infinity(), cost,
            [](int, int) { return 0.0; }, [](double p, double q) { return p + q; });
    }

    void swapFace()
    {
        FaceSwap swap(m_, any(), random_.below(4));
        if (swap.isPossible()) done += m_.replace(swap.old, swap.fresh);
    }

    void addPoint()
    {
        const auto x = [&] { return random_.number(0, side_); };
        const int v = m_.addVertex({x(), x(), x()}, Kind::Volume);
        const int t = m_.locate(v, any(), false);
        ASSERT_NE(t, NONE);
        for (int i = 0; i < 4; ++i) ASSERT_GE(m_.orient(m_.T[t].face(i), v), 0);
        if (m_.dig(v, t)) {
            m_.fill(v);
            ++done;
        } else {
            m_.popVertex();
        }
    }

    /// A new point takes the place of others.
    void clear()
    {
        const int t = any(), n = 1 + random_.below(10);
        const std::vector<int> tets =
            random_.oneIn(2) ? std::vector<int>{t} : m_.star(m_.T[t].v[random_.below(4)]);
        Point3 p;
        for (const int v : m_.T[t].v) p = p + random_.number(0, 0.4) * m_.at(v);
        const int v = m_.addVertex(p, Kind::Volume);
        const auto sees = [&](const Tets::Face& f) { return m_.orient(f, v) > 0; };
        std::set<int> before;
        if (m_.clear(tets, sees, std::size_t(20 * n))) {
            for (const int u : m_.cavity()) before.insert(m_.T[u].v.begin(), m_.T[u].v.end());
            m_.fill(v);
            for (const int u : before) {
                const bool isThere = m_.V[u].tet != NONE;
                ASSERT_TRUE(isThere || m_.V[u].kind == Kind::Volume);
                ASSERT_TRUE(!isThere || m_.T[m_.V[u].tet].has(u));
                vanished += !isThere;
            }
            ++done;
        } else {
            m_.popVertex();
        }
    }

    void removePoint()
    {
        const int v = m_.T[any()].v[random_.below(4)];
        if (!m_.V[v].isMovable()) return;
        Shell shell;
        shellOf(m_, v, shell);
        bool hasLock = false; // at v
        for (const int t : shell.tets)
            for (int i = 0; i < 4; ++i) hasLock |= m_.T[t].v[i] != v && m_.T[t].n[i].isLocked();
        const auto best = bestCorner(m_, shell.faces, fullness);
        if (best.v == NONE) return;
        std::vector<Tets::Corners> fresh;
        joinTo(best.v, shell.faces, fresh);
        const bool isDone = m_.replace(shell.tets, fresh);
        ASSERT_EQ(isDone, !hasLock);
        ASSERT_EQ(m_.V[v].tet == NONE, isDone);
        done += isDone;
    }

    void lock()
    {
        const int t = any(), i = random_.below(4);
        const Tets::Face f = m_.T[t].face(i);
        int ofBox = 0;
        for (const int v : f) ofBox += m_.V[v].kind == Kind::Box;
        if (ofBox > 1 || locked.size() >= 100 || m_.T[t].n[i].isLocked()) return;
        m_.setLock(t, i, true);
        locked.push_back(f);
    }

    void lockEdge()
    {
        const Tets::Corners& c = m_.T[any()].v;
        const auto& [i, j] = EDGE[random_.below(6)];
        const auto ends = sorted(c[i], c[j]);
        if (m_.V[c[i]].kind != Kind::Given || m_.V[c[j]].kind != Kind::Given ||
            lockedEdges.size() >= 100 || m_.lockedEdges[ends] != NONE)
            return;
        m_.lockedEdges.add(ends, int(lockedEdges.size()));
        lockedEdges.push_back(ends);
    }

    void look()
    {
        const int a = m_.T[any()].v[random_.below(4)], b = random_.below(int(m_.V.size()));
        if (a == b || m_.V[b].tet == NONE || m_.V[a].kind == Kind::Box) return;
        std::set<int> withBoth;
        for (const int t : m_.star(a))
            if (m_.T[t].has(b)) withBoth.insert(t);
        const int toward = m_.toward(a, b);
        ASSERT_NE(toward, NONE);
        for (int i = 0; i < 4; ++i)
            if (m_.T[toward].v[i] != a) {
                ASSERT_TRUE(m_.T[toward].has(b) || m_.orient(m_.T[toward].face(i), b) >= 0);
            }
        ASSERT_EQ(m_.findEdge(a, b) != NONE, !withBoth.empty());
        if (withBoth.empty()) return;
        Tets::Ring ring;
        m_.ring(a, b, *withBoth.begin(), ring);
        ASSERT_EQ(std::set<int>(ring.tets.begin(), ring.tets.end()), withBoth);
        if (!ring.isClosed) return;
        for (std::size_t k = 0; k < ring.v.size(); ++k) {
            const int c = ring.v[k], d = ring.v[(k + 1) % ring.v.size()];
            ASSERT_GT(m_.orient(a, b, c, d), 0);
            ASSERT_TRUE(m_.T[ring.tets[k]].has(c) && m_.T[ring.tets[k]].has(d));
        }
        ++looks;
    }

    void check()
    {
        ASSERT_EQ(defects(m_), "");
        for (const Tets::Face& f : locked) {
            const int t = m_.findFace(f[0], f[1], f[2]);
            ASSERT_NE(t, NONE) << "a locked face has vanished";
            for (int i = 0; i < 4; ++i)
                if (sorted(m_.T[t].face(i)) == sorted(f)) {
                    ASSERT_TRUE(m_.T[t].n[i].isLocked());
                }
        }
        for (const auto& [a, b] : lockedEdges)
            ASSERT_NE(m_.findEdge(a, b), NONE) << "a locked edge has vanished";
    }

    long done = 0, looks = 0, vanished = 0;
    std::vector<Tets::Face> locked;
    std::vector<std::array<int, 2>> lockedEdges;

private:
    int any()
    {
        int t;
        do t = random_.below(int(m_.T.size()));
        while (!m_.isUsed(t));
        return t;
    }

    Random& random_;
    Tets& m_;
    const double side_;
};

TEST(Tets, StayValidWhateverIsDoneToThem)
{
    runCases(12, [](Random& random) {
        const bool isGrid = random.oneIn(2);
        const Tets start = delaunay(points(300, [&](int) {
            const auto x = [&] { return isGrid ? random.below(6) : random.number(0, 5); };
            return Point3{double(x()), double(x()), double(x())};
        }));
        Tets mesh = start;
        Tinker tinker(random, mesh, 5);
        for (int step = 1; step <= 6000; ++step) {
            switch (random.below(8)) {
            case 0: tinker.swapEdge(); break;
            case 1: tinker.swapFace(); break;
            case 2: tinker.addPoint(); break;
            case 3: tinker.removePoint(); break;
            case 4: tinker.lock(); break;
            case 5: tinker.look(); break;
            case 6: tinker.clear(); break;
            case 7: tinker.lockEdge(); break;
            }
            if (step % 1000 == 0) tinker.check();
            if (testing::Test::HasFatalFailure()) return;
        }
        EXPECT_GT(tinker.done, 1000);
        EXPECT_GT(tinker.looks, 5);
        EXPECT_GT(tinker.vanished, 5);
    });
}

// Two exact points can be so close to each other that they round to the same place.
TEST(Tets, PointsInDifferentPlacesAreNeverAtDistanceZero)
{
    Tets m = delaunay(block().points);
    const ExactPoint p = meet(Point3{0.1, 0.2, 0.3}, Point3{0.7, 0.9, 0.4}, Point3{0.5, 0, 0},
                              Point3{0.4, 1, 0}, Point3{0.3, 0, 1});
    const int a = m.addVertex(p, Kind::Temp), b = m.addVertex(p + Point3{1e-40, 0, 0}, Kind::Temp);
    EXPECT_EQ(norm(m.at(a) - m.at(b)), 0);
    EXPECT_NEAR(m.distance(a, b), 1e-40, 1e-55);
    EXPECT_TRUE(m.hasExact());
    // For spheres, the rounded place is good enough.
    const int c = m.addVertex(m.at(a), Kind::Volume);
    int inside = 0;
    for (int t = 0; t < int(m.T.size()); ++t) {
        if (!m.isUsed(t)) continue;
        EXPECT_EQ(m.isInSphere(t, a), m.isInSphere(t, c));
        inside += m.isInSphere(t, a);
    }
    EXPECT_GT(inside, 0);
    m.popVertex();
    m.popVertex();
    m.popVertex();
    EXPECT_FALSE(m.hasExact());
}

} // namespace
