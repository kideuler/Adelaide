// Random 1D meshes. See random_support.hpp for how to try more of them.
#include "random_support.hpp"

#include <limits>
#include <tuple>

using namespace adelaide;

namespace {

// ---- Loops through the points of a small grid, for which everything can be computed exactly ----

struct Dot {
    int x, y;
    bool operator==(Dot o) const { return x == o.x && y == o.y; }
    bool operator<(Dot o) const { return std::tie(x, y) < std::tie(o.x, o.y); }
};

struct Line {
    Dot a, b;
    int side, edge;
};

/// Twice the area of a triangle: > 0 if it turns to the left, 0 if it is flat.
int turn(Dot a, Dot b, Dot c) { return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x); }

bool isOn(Dot p, Dot a, Dot b)
{
    return turn(a, b, p) == 0 && (p.x - a.x) * (p.x - b.x) <= 0 && (p.y - a.y) * (p.y - b.y) <= 0;
}

/// Whether c and d are on different sides of the line through a and b.
bool isDivided(Dot c, Dot d, Dot a, Dot b)
{
    const int left = turn(a, b, c), right = turn(a, b, d);
    return (left > 0 && right < 0) || (left < 0 && right > 0);
}

/// Whether two lines cross, or run in the same place for a while.
bool doCross(const Line& s, const Line& t)
{
    if (isDivided(s.a, s.b, t.a, t.b) && isDivided(t.a, t.b, s.a, s.b)) return true;
    return turn(s.a, s.b, t.a) == 0 && turn(s.a, s.b, t.b) == 0 &&
           std::max(std::min(s.a, s.b), std::min(t.a, t.b)) <
               std::min(std::max(s.a, s.b), std::max(t.a, t.b));
}

/// What the library must make of the lines: a mesh, or one of these errors.
struct Answer {
    std::set<ErrorCode> errors;
    std::set<std::pair<int, int>> crossings; ///< between which edges
    int area = 0;                            ///< twice that of the mesh
    std::size_t segments = 0;
    bool isClockwise = false;
};

Answer answerTo(const std::vector<Line>& lines, const std::vector<Dot>& points, bool isEvenOdd)
{
    Answer answer;
    std::map<Dot, int> balance; // of the loops that start and end in a point
    std::set<Dot> dots(points.begin(), points.end());
    int doubled = 0; // the area within the loops, if they do not overlap
    for (const Line& s : lines) {
        dots.insert({s.a, s.b});
        balance[s.a] += s.side;
        balance[s.b] -= s.side;
        doubled += s.side * (s.a.x * s.b.y - s.a.y * s.b.x);
    }
    answer.isClockwise = !isEvenOdd && doubled < 0;
    for (const auto& [p, sum] : balance)
        if (isEvenOdd ? sum % 2 != 0 : sum != 0) answer.errors.insert(ErrorCode::OpenBoundary);
    if (!answer.errors.empty()) return answer;

    // The points divide the lines into pieces. Here is each of them once.
    struct Use {
        int side = 0;
        std::set<int> edges;
    };
    std::map<std::pair<Dot, Dot>, Use> pieces;
    for (const Line& s : lines) {
        Dot last = std::min(s.a, s.b);
        for (const Dot p : dots) {
            if (!isOn(p, s.a, s.b) || p == last) continue;
            Use& use = pieces[{last, p}];
            use.side += s.a < s.b ? s.side : -s.side;
            use.edges.insert(s.edge);
            last = p;
        }
    }
    bool isLine = true; // all of them on the same one
    for (const auto& [s, use] : pieces)
        for (const auto& [t, other] : pieces) {
            isLine = isLine && turn(s.first, s.second, t.first) == 0;
            const bool isSame = s == t;
            if (!isSame && !(isDivided(s.first, s.second, t.first, t.second) &&
                             isDivided(t.first, t.second, s.first, s.second)))
                continue;
            for (const int a : use.edges)
                for (const int b : other.edges)
                    if (!isSame || a != b) answer.crossings.insert(std::minmax(a, b));
        }
    if (!answer.crossings.empty()) answer.errors.insert(ErrorCode::Crossing);
    if (isLine || (!isEvenOdd && doubled == 0)) answer.errors.insert(ErrorCode::WrongLoops);
    if (!answer.errors.empty()) return answer;

    // How often the loops run around a place right beside a piece, to its left (1) or right (-1).
    // Everything else is farther away from there.
    const auto windingAt = [&](Dot a, Dot b, int side) {
        const Dot x{500 * (a.x + b.x) - side * (b.y - a.y), 500 * (a.y + b.y) + side * (b.x - a.x)};
        int sum = 0;
        for (const auto& [ends, use] : pieces) {
            const Dot p{1000 * ends.first.x, 1000 * ends.first.y},
                q{1000 * ends.second.x, 1000 * ends.second.y};
            if ((p.y > x.y) == (q.y > x.y)) continue;
            if (q.y > p.y && turn(p, q, x) > 0) sum += use.side;
            if (q.y < p.y && turn(p, q, x) < 0) sum -= use.side;
        }
        return isEvenOdd ? std::abs(sum % 2) : answer.isClockwise ? -sum : sum;
    };
    for (const auto& [ends, use] : pieces) {
        const auto [a, b] = ends;
        const int left = windingAt(a, b, 1), right = windingAt(a, b, -1);
        if (std::min(left, right) < 0 || std::max(left, right) > 1)
            answer.errors.insert(ErrorCode::WrongLoops);
        answer.area += (left - right) * (a.x * b.y - a.y * b.x);
        answer.segments += left + right > 0;
    }
    if (answer.area == 0) answer.errors.insert(ErrorCode::WrongLoops);
    return answer;
}

TEST(Random, LoopsOnAGrid)
{
    runCases(4000, [](Random& random) {
        const int n = 2 + random.below(5), edges = random.oneIn(2) ? 1 : 3;
        const auto dot = [&] { return Dot{random.below(n + 1), random.below(n + 1)}; };
        std::vector<Line> lines;
        for (int loop = random.below(4); loop >= 0; --loop) {
            std::vector<Dot> dots;
            for (int k = 3 + random.below(4); k > 0; --k) dots.push_back(dot());
            const Dot o = dots[0], p = dots[1];
            if (random.oneIn(2)) // around some place
                std::sort(dots.begin() + 1, dots.end(), [&](Dot a, Dot b) {
                    return std::atan2(a.y - o.y, a.x - o.x) < std::atan2(b.y - o.y, b.x - o.x);
                });
            else if (random.oneIn(2))
                dots = {o, {p.x, o.y}, p, {o.x, p.y}};
            const int side = random.oneIn(10) ? random.below(2) - 1 : 1, edge = random.below(edges);
            for (std::size_t k = 0; k < dots.size(); ++k)
                lines.push_back({dots[k], dots[(k + 1) % dots.size()], side, edge});
        }
        if (random.oneIn(15)) lines.pop_back();
        for (int k = random.below(4); k > 0; --k)
            lines.push_back({dot(), dot(), 0, random.below(edges)});
        random.shuffle(lines);
        std::vector<Dot> points;
        for (int k = random.below(5); k > 0; --k) points.push_back(dot());

        // Every line gets points of its own, or they share them.
        const Placement place(random);
        const bool areShared = random.oneIn(2);
        std::map<Dot, int> numbers;
        Mesh1D boundary;
        const auto add = [&](Dot p) {
            const auto [it, isNew] = numbers.emplace(p, int(boundary.points.size()));
            if (areShared && !isNew) return it->second;
            boundary.points.push_back(place(p.x, p.y));
            return int(boundary.points.size()) - 1;
        };
        for (const Line& s : lines)
            boundary.segments.push_back({add(s.a), add(s.b), s.edge, s.side});
        for (const Dot p : points) add(p);

        Options options;
        if (random.oneIn(3)) {
            options.interior = Interior::EvenOdd;
            options.normal = place.normal();
        }
        const Answer answer = answerTo(lines, points, options.interior == Interior::EvenOdd);
        Point3 normal = place.normal();
        if (answer.isClockwise) normal = {-normal.x, -normal.y, -normal.z};
        try {
            const double h = place.scale * random.size(0.3, 100);
            const TriMesh mesh = triangulate(boundary, h, options);
            EXPECT_TRUE(answer.errors.empty()) << "there should be an error";
            checkMesh(boundary, mesh, 0.5 * answer.area * place.scale * place.scale, ANY, normal);
            EXPECT_EQ(mesh.segments.size(), answer.segments);
        } catch (const Error& e) {
            EXPECT_EQ(answer.errors.count(e.code()), 1u) << e.what();
            checkSegments(e, boundary.segments);
            if (e.code() != ErrorCode::Crossing) return;
            std::set<std::pair<int, int>> crossings;
            for (std::size_t k = 1; k < e.edges().size(); k += 2) {
                crossings.insert(std::minmax(e.edges()[k - 1], e.edges()[k]));
                EXPECT_TRUE(doCross(lines[e.segments()[k - 1]], lines[e.segments()[k]]));
            }
            EXPECT_EQ(crossings, answer.crossings);
        }
    });
}

TEST(Random, SegmentsThatDoNotCross)
{
    // The triangulation alone: everything about it is checked with exact arithmetic.
    using namespace adelaide::detail;
    runCases(150, [](Random& random) {
        const int n = 3 + random.below(random.oneIn(10) ? 300 : 30), kind = random.below(6),
                  grid = 2 + random.below(12);
        const auto coordinates = [&](int k) -> Vec2 {
            const double angle = PI * k / n;
            switch (kind) {
            case 0: return {random.number(0, 1), random.number(0, 1)};
            case 1: return {double(random.below(grid)), double(random.below(grid))};
            case 2: return {0.1 * random.below(grid), 0.1 * random.below(grid) + 1e-12 * (k % 3)};
            case 3: return {random.number(0, 1), 1e-9 * random.number(0, 1)};
            case 4: return {std::cos(angle), std::sin(angle) * (k % 2 ? 1 : -0.3)};
            default:
                return {std::ldexp(1, -random.below(40)), std::ldexp(k % 3, -random.below(40))};
            }
        };
        std::vector<Vec2> points;
        for (int k = 0; k < n; ++k) points.push_back(coordinates(k));
        const auto isFirst = [&](Vec2 p) { return p.x == points[0].x && p.y == points[0].y; };
        if (std::all_of(points.begin(), points.end(), isFirst)) return; // there is no extent
        std::vector<Segment> segments;
        for (int k = random.below(2 * n); k > 0; --k) {
            segments.push_back({random.below(n), random.below(n), k});
            try {
                const Cdt mesh(points, segments);
                EXPECT_EQ(defects(mesh), "");
                std::set<int> used;
                for (const Triangle& t : mesh.T) used.insert(t.v.begin(), t.v.end());
                EXPECT_EQ(mesh.T.size(), 2 * (used.size() - 3) + 1);
                for (const Segment& s : mesh.S) {
                    if (s.a == s.b) continue;
                    const Side e = mesh.findEdge(s.a, s.b);
                    ASSERT_NE(e.t, NONE) << "a segment is missing";
                    EXPECT_NE(mesh.T[e.t].s[e.i], NONE);
                }
            } catch (const Error& e) {
                EXPECT_EQ(e.code(), ErrorCode::Crossing) << e.what();
                segments.pop_back();
            }
        }
    });
}

TEST(Random, SpaceBesideASegment)
{
    // Points at the ends of legs that stand on a line and do not cross each other.
    using namespace adelaide::detail;
    runCases(3000, [](Random& random) {
        const int n = 1 + random.below(random.oneIn(10) ? 40 : 10);
        const bool isGrid = random.oneIn(2);
        std::vector<Vec2> feet, chain{{0, 0}}; // foot k belongs to point k + 1
        Vec2 foot{0, 0};
        const auto isSame = [](Vec2 p, Vec2 q) { return p.x == q.x && p.y == q.y; };
        const auto canStandAt = [&](Vec2 p) {
            if (isSame(p, chain.back())) return false;
            for (std::size_t k = 0; k < feet.size(); ++k) {
                const Vec2 q = chain[k + 1];
                const bool isRight = orient(feet[k], q, p) < 0, // of the older leg
                    isLeft = isSame(p, q) || orient(foot, p, q) > 0;
                if (!isRight && !(isLeft && feet[k].x < foot.x)) return false;
            }
            return true;
        };
        for (int k = 0; k < n; ++k) {
            foot.x += isGrid ? random.below(2) + (k == 0) : random.number(0.01, 1);
            for (int tries = 0; tries < 20; ++tries) {
                Vec2 p{foot.x + random.number(-5, 5), random.number(0.01, 5)};
                if (isGrid) p = {foot.x + random.below(2 * n) - n, 1.0 + random.below(n + 2)};
                if (k > 1 && random.oneIn(4)) p = random.oneOf(chain);
                if (!(p.y > 0 && canStandAt(p))) continue;
                feet.push_back(foot);
                chain.push_back(p);
                break;
            }
        }
        chain.push_back({foot.x + 1, 0});
        const Cdt mesh(chain);
        EXPECT_EQ(defects(mesh), "");
        EXPECT_EQ(mesh.T.size(), chain.size() - 2);
    });
}

// ---- Other shapes ----

TEST(Random, RegionsOfAnyShape)
{
    // Triangles with random materials. What is between two of them becomes an interface.
    runCases(300, [](Random& random) {
        const Placement place(random);
        Mesh1D frame;
        addLoop(frame, {place(0, 0), place(1, 0), place(1, 1), place(0, 1)});
        for (int k = random.below(40); k > 0; --k)
            frame.points.push_back(place(random.number(0, 1), random.number(0, 1)));
        TriMesh parts = triangulate(frame, 1e3 * place.scale);
        const int materials = 1 + random.below(4);
        for (int& mat : parts.matID) mat = random.below(materials + 1);
        parts.matID[0] = 1; // 0 is outside

        std::map<std::pair<int, int>, int> matAt; // to the left of each edge
        for (std::size_t t = 0; t < parts.triangles.size(); ++t)
            for (int i = 0; i < 3; ++i)
                matAt[{parts.triangles[t][i], parts.triangles[t][(i + 1) % 3]}] = parts.matID[t];
        Mesh1D boundary;
        boundary.points = parts.points;
        for (const auto& [ends, left] : matAt) {
            const auto [a, b] = ends;
            const auto other = matAt.find({b, a});
            const int right = other == matAt.end() ? 0 : other->second;
            const bool isLine = left == right && left != 0 && random.oneIn(10);
            if ((other != matAt.end() && a > b) || (left == right && !isLine)) continue;
            Segment s{a, b, random.below(3), (left != 0) - (right != 0), left, right};
            if (random.oneIn(2)) s = {b, a, s.edge, -s.side, right, left};
            boundary.segments.push_back(s);
        }
        random.shuffle(boundary.segments);

        std::map<int, double> expected = areas(parts);
        expected.erase(0);
        double total = 0;
        for (const auto& [mat, area] : expected) total += area;
        const TriMesh mesh = triangulate(boundary, place.scale * random.size(0.04, 3));
        checkMesh(boundary, mesh, total, ANY, place.normal());
        checkConformity(boundary, mesh);
        const std::map<int, double> found = areas(mesh);
        ASSERT_EQ(found.size(), expected.size());
        for (const auto& [mat, area] : expected) EXPECT_NEAR(found.at(mat), area, 1e-9 * total);
    });
}

TEST(Random, StarsWithNeedles)
{
    runCases(400, [](Random& random) {
        std::vector<double> angles;
        for (int n = 5 + random.below(30), k = 0; k < n; ++k) {
            angles.push_back(2 * PI * (k + random.number(-0.4, 0.4)) / n);
            if (random.oneIn(3)) angles.push_back(angles.back() + random.size(1e-6, 1e-3));
        }
        std::sort(angles.begin(), angles.end());
        const Placement place(random);
        const double least = random.size(1e-3, 1);
        std::vector<Point3> flat, corners;
        for (const double a : angles) {
            const double r = random.size(least, 1);
            flat.push_back({r * std::cos(a), r * std::sin(a)});
            corners.push_back(place(flat.back()));
        }
        double area = 0;
        for (std::size_t k = 0; k < flat.size(); ++k) {
            const Point3 a = flat[k], b = flat[(k + 1) % flat.size()];
            area += 0.5 * place.scale * place.scale * (a.x * b.y - a.y * b.x);
        }
        const double h = place.scale * random.size(0.02, 10);
        Mesh1D boundary;
        addLoop(boundary, corners);
        if (random.oneIn(2)) boundary = splitLongSegments(boundary, h);
        Options options;
        options.smoothingSweeps = random.below(4);
        checkMesh(boundary, triangulate(boundary, h, options), area, 1, place.normal());
    });
}

TEST(Random, AnyNumbers)
{
    // Shapes of any size, at any distance from the origin, and any h. If they are too extreme there
    // is an error, but there is always an answer, and it comes soon.
    runCases(1000, [](Random& random) {
        const bool isTilted = random.oneIn(2);
        const double size = random.size(1e-45, 1e32),
                     far = random.oneIn(3) ? 0 : size * random.size(1, 1e18),
                     thin = random.oneIn(2) ? 1 : random.size(1e-16, 1),
                     x = far * random.number(-1, 1), y = random.oneIn(2) ? 0 : far,
                     turn = random.oneIn(2) ? 0 : random.number(0, 2 * PI);
        const auto place = [&](double u, double v) {
            const double s = std::sin(turn), c = std::cos(turn);
            const Point3 p{x + size * (c * u - s * thin * v), y + size * (s * u + c * thin * v)};
            return isTilted ? tilt(p) : p;
        };
        std::vector<Point3> flat, corners, inner;
        for (int n = 3 + random.below(20), k = 0; k < n; ++k) {
            const double r = random.number(0.3, 1), angle = 2 * PI * k / n;
            flat.push_back({r * std::cos(angle), r * std::sin(angle)});
            corners.push_back(place(flat.back().x, flat.back().y));
            inner.push_back(place(0.1 * flat.back().x, 0.1 * flat.back().y));
        }
        double area = 0;
        for (std::size_t k = 0; k < flat.size(); ++k) {
            const Point3 a = flat[k], b = flat[(k + 1) % flat.size()];
            area += 0.5 * size * size * thin * (a.x * b.y - a.y * b.x);
        }
        Mesh1D boundary;
        addLoop(boundary, corners);
        const bool haveHole = random.oneIn(3);
        if (haveHole) {
            addLoop(boundary, reversed(inner), 1);
            area *= 0.99;
        } else if (random.oneIn(2)) {
            addInterface(boundary, inner, 2, 1, true);
        }
        for (int k = random.below(4); k-- > 0;)
            boundary.points.push_back(place(random.number(-1, 1), random.number(-1, 1)));

        const double most =
                         random.oneIn(4) ? random.size(1e-35, 1e35) : size * random.size(0.05, 5),
                     least = std::max(most, size / 30);
        const Point3 fine = corners[0];
        const std::vector<SizeField> sizes{
            least, [=](Point3) { return least; },
            [=](Point3 p) { return 0.1 * least + 0.3 * length(p, fine); }};
        const SizeField& h = random.oneOf(sizes);
        const double largest = far + size;
        const bool mustWork =
            size > 1e-27 && largest < 1e29 && size * thin > 1e-6 * largest && least < 1e30;
        try {
            if (random.oneIn(2)) boundary = splitLongSegments(boundary, h);
            TriMesh mesh = triangulate(boundary, h);
            if (random.oneIn(3)) mesh = triangulate(boundary, interpolate(mesh, mesh.h));
            if (!mustWork) return;
            const Point3 normal = isTilted ? TILTED : Point3{0, 0, 1};
            checkMesh(boundary, mesh, areaOf(mesh), 1 - haveHole, normal);
            EXPECT_NEAR(areaOf(mesh), area, 1e-3 * area);
        } catch (const Error& e) {
            EXPECT_FALSE(mustWork) << e.what();
        }
    });
}

TEST(Random, StairsWithRightAngles)
{
    // Many points on a circle or on a line, which rounding puts beside it.
    runCases(200, [](Random& random) {
        const Placement place(random);
        const int n = 1 + random.below(5);
        std::vector<Point3> corners{place(0, 0), place(3 * n, 0)};
        double area = 0;
        for (int k = n; k-- > 0;) {
            const int height = 1 + random.below(5);
            corners.push_back(place(3 * (k + 1), height));
            corners.push_back(place(3 * k, height));
            area += 3 * height * place.scale * place.scale;
        }
        const double part = random.oneOf<double>(
            {0.1, 0.25, 0.5, std::sqrt(0.5), 1, std::sqrt(2), std::sqrt(3), 2 / std::sqrt(3), 10});
        const double h = part * place.scale * (random.oneIn(3) ? random.number(0.8, 1.2) : 1);
        Mesh1D boundary;
        addLoop(boundary, corners);
        if (random.oneIn(2)) boundary = splitLongSegments(boundary, h * random.oneOf<int>({1, 3}));
        Options options;
        options.smoothingSweeps = random.below(4);
        checkMesh(boundary, triangulate(boundary, h, options), area, 1, place.normal());
    });
}

TEST(Random, FineDetailsAreNotSlow)
{
    // Up to thousands of points in places that are far smaller than the triangles.
    runCases(60, [](Random& random) {
        Mesh1D boundary = loops({box(-1, -1, 1, 1)}, random.oneIn(2) ? 1 : 1e-3);
        for (int place = random.below(9); place < 9; place += 1 + random.below(5)) {
            const double x = 0.6 * (place % 3 - 1), y = 0.6 * (place / 3 - 1),
                         size = random.size(1e-5, 0.25);
            const int n = int(random.size(3, 5000));
            const std::vector<Point3> ring = circle(x, y, size, n);
            const int kind = random.below(5);
            if (kind == 0) addLoop(boundary, reversed(ring));
            if (kind == 1) addInterface(boundary, ring, 0, 0);
            if (kind == 2)
                addInterface(boundary, {{x - size, y}, {x, y - 1e-6 * size}, {x, y}}, 0, 0);
            const int hub = int(boundary.points.size());
            if (kind == 3) boundary.points.push_back({x, y});
            for (int k = 0; k < n && kind >= 2; ++k) {
                boundary.points.push_back(ring[k]);
                if (kind == 3) boundary.segments.push_back({hub, hub + 1 + k, 0, 0});
                if (kind == 4) boundary.points.back().x += random.number(-size, size) / 9;
            }
        }
        Options options;
        options.smoothingSweeps = random.below(4);
        const double h = random.size(0.02, 30);
        std::size_t n = boundary.points.size();
        const double seconds =
            secondsOf([&] { n += triangulate(boundary, h, options).triangles.size(); });
        EXPECT_LT(seconds, PATIENCE * (0.01 + 1e-5 * double(n))) << n;
    });
}

// ---- Sizes that depend on the position ----

/// A star with a hole in the middle. It reaches out from 0.4 to 1.
struct Ring {
    const Placement place;
    Mesh1D boundary;
    double area = -polygonArea(12, 0.1);

    explicit Ring(Random& random) : place(random)
    {
        const int n = 4 + random.below(9);
        std::vector<Point3> corners, hole = reversed(circle(0, 0, 0.1, 12));
        for (const Point3& p : circle(0, 0, 1, n)) {
            const double r = random.number(0.4, 1);
            corners.push_back({r * p.x, r * p.y});
        }
        for (int k = 0; k < n; ++k) {
            const Point3 a = corners[k], b = corners[(k + 1) % n];
            area += 0.5 * (a.x * b.y - a.y * b.x);
        }
        area *= place.scale * place.scale;
        for (Point3& p : corners) p = place(p);
        for (Point3& p : hole) p = place(p);
        addLoop(boundary, corners);
        addLoop(boundary, hole, 1);
    }

    /// Triangulates it with this function, and checks the mesh.
    template <class Function>
    TriMesh mesh(const Function& h, double maxGrowth, double tolerance) const
    {
        SizeField size = h;
        size.maxGrowth = maxGrowth;
        const Mesh1D fine = splitLongSegments(boundary, size);
        TriMesh mesh = triangulate(fine, size);
        checkMesh(fine, mesh, area, 0, place.normal());
        checkGrowth(mesh, maxGrowth - 1, tolerance);
        for (std::size_t v = 0; v < mesh.points.size(); ++v)
            EXPECT_LE(mesh.h[v], h(mesh.points[v]) * (1 + 1e-9));
        return mesh;
    }
};

TEST(Random, Sizes)
{
    runCases(100, [](Random& random) {
        const Ring ring(random);
        const Placement& place = ring.place;
        const double angle = random.number(0, 2 * PI), slope = random.size(0.03, 1),
                     h = place.scale * random.size(0.1, 1), low = h * random.size(0.05, 1);
        const Point3 o = place(0, 0), c = place(random.number(-1, 1), random.number(-1, 1)),
                     x = place(std::cos(angle), std::sin(angle));
        const auto along = [&](Point3 p) { // from c in the direction from o to x
            return ((p.x - c.x) * (x.x - o.x) + (p.y - c.y) * (x.y - o.y) +
                    (p.z - c.z) * (x.z - o.z)) /
                   length(o, x);
        };
        const int kind = random.below(6);
        const auto waves = [&](Point3 p, double shortness) {
            return h * std::pow(low / h, 0.5 + 0.5 * std::sin(shortness * along(p) / h));
        };
        const auto size = [&](Point3 p) {
            switch (kind) {
            case 0: return std::min(h, low + slope * length(p, c));       // a point
            case 1: return std::min(h, low + slope * std::abs(along(p))); // a line
            case 2: return length(p, c) < h ? low : h;                    // a spot
            case 3: return along(p) < 0 ? low : h;                        // two halves
            case 4: return waves(p, 2);
            default: return waves(p, 1e5); // nothing but noise
            }
        };
        // It is not asked for everywhere, so it can be larger there than it seems.
        const double tolerance = kind < 5 ? 1.5 : std::numeric_limits<double>::infinity();
        ring.mesh(size, random.oneOf<double>({1.1, 1.3, 1.6}), tolerance);
    });
}

TEST(Random, AdaptiveLoops)
{
    // Every mesh gets its sizes from the last one, with random changes.
    runCases(30, [](Random& random) {
        const Ring ring(random);
        const double first = ring.place.scale * random.size(0.05, 0.5);
        TriMesh mesh = ring.mesh([&](Point3) { return first; }, 1.3, 1);
        for (int step = 0; step < 4; ++step) {
            std::vector<double> h = mesh.h;
            const std::size_t some = std::size_t(random.below(int(h.size())));
            const int kind = random.below(4);
            for (std::size_t k = 0; k < h.size(); ++k) {
                if (kind == 0) h[k] *= random.size(0.5, 2);
                if (kind == 1 && k == some) h[k] *= random.size(0.05, 1);
                if (kind == 2 && k != some) h[k] = std::numeric_limits<double>::infinity();
                if (kind == 3 && length(mesh.points[k], mesh.points[some]) < 0.2 * ring.place.scale)
                    h[k] *= 0.4;
                h[k] = std::max(h[k], 0.01 * ring.place.scale);
            }
            mesh = ring.mesh(interpolate(mesh, h), random.oneOf<double>({1.1, 1.3, 1.6}), 1);
        }
    });
}

} // namespace
