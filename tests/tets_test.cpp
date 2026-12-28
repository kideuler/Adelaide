// The mesh of tetrahedra behind it all, and its changes.
#include "tets.hpp"

#include "random_support.hpp"
#include "solid_support.hpp"
#include "swaps.hpp"

#include <gtest/gtest.h>

#include <limits>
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

// With the points of a turned polygon, the Delaunay mesh has lots of flat tetrahedra in its plane.
TEST(Tets, NothingFlatInRoughPlanes)
{
    constexpr int n = 200;
    std::vector<Point3> points;
    for (const Point3 p : prism(n, 0).points) points.push_back(turned(p, 0.7, 1.1));
    Tets::RoughPlanes rough;
    rough.at.resize(points.size());
    for (const int end : {0, 1}) {
        const Point3 normal = turned({0, 0, 1}, 0.7, 1.1), middle = double(end) * normal;
        rough.planes.push_back({{}, middle, normal, 1e-15});
        for (int i = 0; i < n; ++i) rough.at[end * n + i] = {end};
    }
    for (const int seed : {0, 1, 2}) {
        const auto flat = [&](const Tets& m) {
            int count = 0;
            for (int t = 0; t < int(m.T.size()); ++t) {
                if (!m.isUsed(t)) continue;
                const Tets::Corners& c = m.T[t].v;
                for (const int end : {0, 1})
                    count += std::all_of(c.begin(), c.end(),
                                         [&](int v) { return v >= end * n && v < (end + 1) * n; });
            }
            return count;
        };
        const Tets m = delaunay(points, seed, rough);
        ASSERT_EQ(defects(m), "");
        EXPECT_EQ(flat(m), 0);
        EXPECT_GT(flat(delaunay(points, seed)), 100);
        for (int v = 0; v < 2 * n; ++v) EXPECT_NE(m.V[v].tet, NONE);
        // One of the planes is that of the triangle 0, 1, 2, in which all are but those above.
        Tets careful = m;
        careful.isCareful = true;
        EXPECT_TRUE(careful.isFlat({0, 1, 2, 3}) && careful.isFlat({0, 2, 1, 3}));
        EXPECT_NE(careful.isFlat({0, 1, 2, n}), careful.isFlat({0, 2, 1, n}));
        EXPECT_EQ(careful.roughPlane(0, 5), &careful.rough.planes[0]);
        EXPECT_EQ(careful.roughPlane(0, n), nullptr);
        EXPECT_EQ(careful.roughPlane(2 * n, 0), nullptr); // a corner of the box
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
    }

    long done = 0, looks = 0, vanished = 0;
    std::vector<Tets::Face> locked;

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
            switch (random.below(7)) {
            case 0: tinker.swapEdge(); break;
            case 1: tinker.swapFace(); break;
            case 2: tinker.addPoint(); break;
            case 3: tinker.removePoint(); break;
            case 4: tinker.lock(); break;
            case 5: tinker.look(); break;
            case 6: tinker.clear(); break;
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
    EXPECT_FALSE(m.isInSphere(0, a)); // nothing is known about spheres then
    m.popVertex();
    m.popVertex();
    EXPECT_FALSE(m.hasExact());
}

} // namespace
