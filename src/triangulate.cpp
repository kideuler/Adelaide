// 1D mesh in, triangles out: projection to the plane and back (docs/algorithm.md, sections 4
// and 9) around the steps in cdt.hpp, front.hpp and smooth.hpp.
#include "triangulate.hpp"
#include "cdt.hpp"
#include "environment.hpp"
#include "front.hpp"
#include "smooth.hpp"
#include "stop.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numeric>
#include <optional>
#include <tuple>

namespace adelaide {
namespace {

using namespace detail; // vector arithmetic

std::string describe(const Mesh1D& mesh, int k)
{
    const Point3 p = mesh.points[k];
    char text[120];
    std::snprintf(text, sizeof text, "point %d (%.6g, %.6g, %.6g)", k, p.x, p.y, p.z);
    return text;
}

std::string rounded(double x)
{
    char text[40];
    std::snprintf(text, sizeof text, "%.2g", x);
    return text;
}

Point3 unit(Point3 a) { return {a.x / norm(a), a.y / norm(a), a.z / norm(a)}; } // exact for axes

/// The same direction with numbers up to 1, so that nothing overflows.
Point3 scaled(Point3 a)
{
    const double largest = std::max({std::abs(a.x), std::abs(a.y), std::abs(a.z)});
    return largest > 0 ? Point3{a.x / largest, a.y / largest, a.z / largest} : a;
}

/// A plane. u and v are unit vectors, u x v is the normal, and o is the point closest to the
/// origin. In a coordinate plane such as z = 5 the projection only drops one coordinate, so nothing
/// is rounded: what holds for the flat mesh holds for the result.
struct Frame {
    Point3 o, u, v;

    Vec2 project(Point3 p) const
    {
        const auto clean = [](double x) { return std::abs(x) < 1e-40 ? 0 : x; };
        return {clean(dot(p - o, u)), clean(dot(p - o, v))};
    }
    Point3 lift(Vec2 p) const { return o + (p.x * u + p.y * v); }
};

/// The plane of the mesh. `h` is the size at each point.
Frame fitPlane(const Mesh1D& mesh, const std::vector<double>& h, const Options& options)
{
    const std::vector<Point3>& points = mesh.points;
    const Point3 start = points[mesh.segments[0].a];
    Point3 middle, far; // the middle and the farthest of all points, relative to start
    for (const Point3& p : points) {
        middle = middle + 1.0 / double(points.size()) * (p - start);
        if (norm(p - start) > norm(far)) far = p - start;
    }

    if (norm(far) < 1 / HUGE_LENGTH)
        throw Error(ErrorCode::WrongLoops, "the boundary encloses no area: it is a point");
    Point3 normal; // of any length
    for (const Point3& p : points)
        if (const Point3 c = cross(far, p - start); norm(c) > norm(normal)) normal = c;
    const double tiny = 1e-12 * dot(far, far);
    if (norm(normal) <= tiny)
        throw Error(ErrorCode::WrongLoops, "the boundary encloses no area: it is a line");

    // Which side is it to be on?
    const Point3 wanted = scaled(options.normal);
    if (norm(wanted) > 0 && std::abs(dot(unit(normal), wanted)) < 1e-3)
        throw Error(ErrorCode::InvalidInput, "Options::normal lies in the plane of the mesh");
    Point3 area; // the way the loops run
    if (options.interior == Interior::Oriented)
        for (const Segment& s : mesh.segments)
            area = area + 0.5 * s.side * cross(points[s.a] - start, points[s.b] - start);
    if (norm(area) > tiny) {
        if (dot(area, wanted) < 0)
            throw Error(ErrorCode::WrongLoops, "the loops run the wrong way about the normal");
        if (dot(area, normal) < 0) normal = -1.0 * normal;
        if (norm(area) > 1e-3 * norm(normal)) normal = area; // the mean of all points
    } else {
        // The loops have no direction or cancel each other. Then something is wrong with them, and
        // what that is will show in the plane.
        const double small = 1e-9 * norm(normal);
        const double up = norm(wanted) > 0             ? dot(normal, wanted)
                          : std::abs(normal.z) > small ? normal.z
                          : std::abs(normal.y) > small ? normal.y
                                                       : normal.x;
        if (up < 0) normal = -1.0 * normal;
    }

    const Point3 n = unit(normal);
    // The new points are rounded, and in a tilted plane the given ones, too. In a coordinate plane
    // it does not matter how far that is from the origin.
    const bool isTilted = (n.x != 0) + (n.y != 0) + (n.z != 0) > 1;
    double largest = 0; // coordinate
    for (const Point3& p : points) {
        const Point3 q = isTilted ? p : p - dot(p, n) * n;
        largest = std::max({largest, std::abs(q.x), std::abs(q.y), std::abs(q.z)});
    }
    requireExact(largest, *std::min_element(h.begin(), h.end()), isTilted ? 1e-12 : 2e-15);
    for (std::size_t k = 0; k < points.size(); ++k)
        if (!(std::abs(dot(points[k] - start - middle, n)) <=
              options.planeTolerance * std::min(h[k], norm(far))))
            throw Error(ErrorCode::NotPlanar, describe(mesh, int(k)) + " is not in the plane");

    // Start from the axis that is farthest from the normal.
    const double nx = std::abs(n.x), ny = std::abs(n.y), nz = std::abs(n.z);
    const Point3 axis = nx <= ny && nx <= nz ? Point3{1, 0, 0}
                        : ny <= nz           ? Point3{0, 1, 0}
                                             : Point3{0, 0, 1};
    const Point3 u = unit(axis - dot(axis, n) * n);
    return {dot(start + middle, n) * n, u, cross(n, u)};
}

/// A domain in its plane. The mesh has the points of the boundary, in the same order, and more once
/// it is filled. Those in the same place all have the position of the first one there.
struct Domain {
    const std::vector<Point3>& points;
    Frame frame;
    std::vector<int> first;
    Cdt mesh;

    /// Where the triangles are.
    std::vector<std::array<Point3, 3>> triangles() const
    {
        const auto placeOf = [&](int v) {
            return v < int(first.size()) ? points[first[v]] : frame.lift(mesh.P[v]);
        };
        std::vector<std::array<Point3, 3>> places;
        places.reserve(mesh.T.size());
        for (const Triangle& t : mesh.T)
            places.push_back({placeOf(t.v[0]), placeOf(t.v[1]), placeOf(t.v[2])});
        return places;
    }
};

Domain enclose(const Mesh1D& boundary, const Sizes& sizes, const Options& options,
               std::optional<double> cadTolerance)
{
    validate(boundary);
    detail::validate(options);
    if (sizes.isUniform() && options.interior == Interior::Oriented) {
        // If h is far too small, there may be millions of segments. Then this saves a long wait.
        Point3 area;
        const Point3 start = boundary.points[boundary.segments[0].a];
        for (const Segment& s : boundary.segments)
            area = area +
                   0.5 * s.side * cross(boundary.points[s.a] - start, boundary.points[s.b] - start);
        requireFew(countTriangles(norm(area), sizes({})));
    }
    // A point without segments may be outside, where nobody has to know the size.
    std::vector<double> h(boundary.points.size(), 0);
    double least = HUGE_LENGTH, most = 0;
    for (const Segment& s : boundary.segments)
        for (const int k : {s.a, s.b}) {
            if (h[k] == 0) h[k] = sizes(boundary.points[k]);
            least = std::min(least, h[k]);
            most = std::max(most, h[k]);
        }
    for (double& size : h)
        if (size == 0) size = most;

    double largest = 0;
    for (const Point3& p : boundary.points)
        largest = std::max({largest, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
    const double tolerance = cadTolerance ? *cadTolerance : samePlace(largest, least);

    // From here on, points in the same place have the same position.
    std::vector<int> first = weld(boundary.points, tolerance);
    Mesh1D welded{{}, boundary.segments};
    for (const int k : first) welded.points.push_back(boundary.points[k]);
    for (Segment& s : welded.segments) {
        s.a = first[s.a];
        s.b = first[s.b];
    }
    requireClosedLoops(welded, options.interior);
    const Frame frame = fitPlane(welded, h, options);

    std::vector<Vec2> points;
    points.reserve(welded.points.size());
    for (const Point3& p : welded.points) points.push_back(frame.project(p));
    Cdt mesh(std::move(points), std::move(welded.segments), tolerance, cadTolerance.has_value());
    mesh.carve(options.interior);
    return {boundary.points, frame, std::move(first), std::move(mesh)};
}

/// Triangles that fill the domain. None if something is wrong with its boundary: that will show
/// when it is to be triangulated.
std::vector<std::array<Point3, 3>> trianglesIfPossible(const Mesh1D& boundary, const Sizes& sizes,
                                                       const Options& options)
{
    try {
        return trianglesIn(boundary, sizes, options);
    } catch (const Error& e) {
        if (isFinal(e)) throw;
        return {};
    }
}

/// h as it can be used in this domain, see Sizes.
Sizes limitSizes(const Mesh1D& boundary, const SizeField& h, const Options& options)
{
    const Sizes wanted(h);
    if (wanted.isUniform()) return wanted;
    const auto triangles = trianglesIfPossible(boundary, wanted, options);
    return triangles.empty() ? wanted : Sizes(h, triangles);
}

} // namespace

Mesh1D detail::cutSegments(const Mesh1D& boundary, const Sizes& sizes,
                           std::vector<Sample>& surprises)
{
    Mesh1D out{boundary.points, {}};
    double expected = 0; // pieces
    if (sizes.isUniform())
        for (const Segment& s : boundary.segments)
            expected += norm(boundary.points[s.b] - boundary.points[s.a]) / sizes({});
    if (expected > 1e9)
        throw Error(ErrorCode::InvalidInput, "h is too small: the boundary would have about " +
                                                 rounded(expected) + " segments");

    for (int index = 0; index < int(boundary.segments.size()); ++index) {
        checkStop();
        const Segment& s = boundary.segments[index];
        // A line that is used in both directions must get the same points twice.
        Point3 p = boundary.points[s.a], q = boundary.points[s.b];
        const bool backward = before(q, p);
        if (backward) std::swap(p, q);

        const double length = norm(q - p);
        const auto at = [&](double t) { return p + t * (q - p); };
        const auto sizeAt = [&](double t) { return sizes(at(t)) / length; };
        std::vector<double> jumps;
        const std::vector<double> ends = sizes.isUniform()
                                             ? divide(0, 1, sizeAt(0))
                                             : divide(0, 1, sizeAt, sizes.slope(), jumps);
        for (const double t : jumps) surprises.push_back({at(t), sizes(at(t))});
        if (ends.empty())
            throw Error(ErrorCode::InvalidInput,
                        "h is too small: a segment would be cut into "
                        "more than 10 million pieces",
                        {s.edge}, {index});
        const int n = int(ends.size());
        Segment piece = s;
        for (int k = 1; k < n; ++k) {
            piece.b = int(out.points.size());
            out.points.push_back(at(ends[(backward ? n - k : k) - 1]));
            out.segments.push_back(piece);
            piece.a = piece.b;
        }
        piece.b = s.b;
        out.segments.push_back(piece);
    }
    return out;
}

void detail::validate(const Mesh1D& mesh)
{
    const auto fail = [](const std::string& what) { throw Error(ErrorCode::InvalidInput, what); };
    if (mesh.segments.empty()) fail("the 1D mesh has no segments");
    const int n = int(mesh.points.size());
    for (int k = 0; k < n; ++k) {
        const Point3 p = mesh.points[k];
        for (const double x : {p.x, p.y, p.z})
            if (!(std::abs(x) <= HUGE_LENGTH))
                fail(describe(mesh, k) + " has a coordinate that is not a number up to 1e30");
    }
    for (int k = 0; k < int(mesh.segments.size()); ++k) {
        const Segment& s = mesh.segments[k];
        const auto failHere = [&](const char* what) {
            throw Error(ErrorCode::InvalidInput, "segment " + std::to_string(k) + what, {s.edge},
                        {k});
        };
        if (s.a < 0 || s.a >= n || s.b < 0 || s.b >= n)
            failHere(" refers to a point that does not exist");
        if (s.side < -1 || s.side > 1) failHere(" has a side that is not -1, 0 or 1");
    }
}

void detail::validate(const Options& options)
{
    const Point3 n = options.normal;
    if (!std::isfinite(n.x) || !std::isfinite(n.y) || !std::isfinite(n.z))
        throw Error(ErrorCode::InvalidInput, "Options::normal is not finite");
    if (!(options.planeTolerance >= 0))
        throw Error(ErrorCode::InvalidInput, "Options::planeTolerance must be 0 or more");
    if (!(options.maxTurn > 0))
        throw Error(ErrorCode::InvalidInput, "Options::maxTurn must be more than 0");
}

void detail::requireExact(double largest, double h, double part)
{
    if (h < part * largest)
        throw Error(ErrorCode::InvalidInput, "h is too small for coordinates as large as these");
}

void detail::failTooMany(double count, const std::string& cause, const std::string& ofWhat)
{
    throw Error(ErrorCode::InvalidInput, cause + " is too small: the mesh would have about " +
                                             rounded(count) + " " + ofWhat);
}

void detail::requireFew(double triangles, const std::string& cause)
{
    if (triangles > 1e9) failTooMany(triangles, cause);
}

std::vector<int> detail::weld(const std::vector<Point3>& points, double tolerance)
{
    std::vector<int> order(points.size()), first(points.size());
    std::iota(order.begin(), order.end(), 0);
    const BoxTree tree(order, [&](int k) { return Box{points[k], points[k]}; });
    for (int i = 0; i < int(order.size()); ++i) {
        checkStop();
        const int k = first[order[i]] = order[i];
        double reach = std::max(2 * tolerance, 1e-300);
        tree.search(points[k], reach, [&](int j) {
            if (j >= i || !(norm(points[order[j]] - points[k]) <= tolerance)) return;
            const int candidate = first[order[j]];
            if (norm(points[candidate] - points[k]) > 2 * tolerance) return; // else a long chain of
            first[k] = candidate; // points that are close to each other would become one
            reach = 0;            // this one will do
        });
    }
    // The one with the lowest index stands for all.
    std::vector<int> lowest(points.size(), NONE);
    for (int k = 0; k < int(points.size()); ++k)
        if (lowest[first[k]] == NONE) lowest[first[k]] = k;
    for (int& k : first) k = lowest[k];
    return first;
}

void detail::requireClosedLoops(const Mesh1D& mesh, Interior rule)
{
    std::vector<int> balance(mesh.points.size(), 0);
    for (const Segment& s : mesh.segments) {
        balance[s.a] += s.side;
        balance[s.b] -= s.side;
    }
    for (int k = 0; k < int(balance.size()); ++k) {
        if (rule == Interior::EvenOdd ? balance[k] % 2 == 0 : balance[k] == 0) continue;
        std::string what = "the boundary is not closed at " + describe(mesh, k);
        if (rule == Interior::Oriented && balance[k] % 2 == 0)
            what += ", or its segments change direction there (then use Interior::EvenOdd)";
        std::vector<int> edges, segments; // those that end there
        for (int i = 0; i < int(mesh.segments.size()); ++i) {
            const Segment& s = mesh.segments[i];
            if (s.side == 0 || (s.a == k) == (s.b == k)) continue;
            edges.push_back(s.edge);
            segments.push_back(i);
        }
        throw Error(ErrorCode::OpenBoundary, what, std::move(edges), std::move(segments));
    }
}

std::vector<std::array<Point3, 3>> detail::trianglesIn(const Mesh1D& boundary, const Sizes& sizes,
                                                       const Options& options,
                                                       std::optional<double> cadTolerance)
{
    return enclose(boundary, sizes, options, cadTolerance).triangles();
}

TriMesh detail::triangulate(const Mesh1D& boundary, const Sizes& sizes, const Options& options,
                            std::optional<double> cadTolerance, std::optional<double> count)
{
    Domain domain = enclose(boundary, sizes, options, cadTolerance);
    const Frame& frame = domain.frame;
    Cdt& mesh = domain.mesh;
    const auto sizeAt = [&](Vec2 p) { return sizes(frame.lift(p)); };

    double expected = double(mesh.T.size()) + count.value_or(sizes.expected());
    if (sizes.isUniform() && !count) {
        double area = 0;
        for (const Triangle& t : mesh.T)
            area += 0.5 * cross(mesh.P[t.v[1]] - mesh.P[t.v[0]], mesh.P[t.v[2]] - mesh.P[t.v[0]]);
        expected += countTriangles(area, sizeAt({}));
    }
    requireFew(expected);
    mesh.T.reserve(std::size_t(expected));
    mesh.P.reserve(mesh.P.size() + std::size_t(expected / 2));

    // In a small place h can be much smaller than anywhere that has been looked at. If the front
    // gets there, it could go on almost for ever. But what it has done until then shows the place.
    const double most =
        sizes.isUniform() ? std::numeric_limits<double>::infinity() : 2 * expected + 1e4;
    if (!Front(mesh, sizeAt).run(most)) {
        Sizes better = sizes;
        better.lookAgain(domain.triangles());
        return triangulate(boundary, better, options, cadTolerance);
    }
    const int old = int(boundary.points.size());
    mesh.sort(old);
    smooth(mesh, old, options.smoothingSweeps);

    TriMesh out;
    std::vector<int> index(mesh.P.size(), NONE);
    const auto add = [&](int v, Point3 p, int source) {
        index[v] = int(out.points.size());
        out.points.push_back(p);
        out.source.push_back(source);
        out.h.push_back(sizes(p));
    };
    std::vector<int> vertexAt(old, NONE);
    for (int v = 0; v < old; ++v)
        if (mesh.v2t[v] != NONE) vertexAt[domain.first[v]] = v;
    for (int k = 0; k < old; ++k)
        if (vertexAt[k] != NONE) add(vertexAt[k], boundary.points[k], k);
    for (int v = old; v < int(mesh.P.size()); ++v) add(v, frame.lift(mesh.P[v]), -1);
    std::vector<bool> used(mesh.S.size(), false);
    out.triangles.reserve(mesh.T.size());
    out.matID.reserve(mesh.T.size());
    for (const Triangle& t : mesh.T) {
        out.triangles.push_back({index[t.v[0]], index[t.v[1]], index[t.v[2]]});
        out.matID.push_back(t.mat);
        for (const int s : t.s)
            if (s != NONE) used[s] = true;
    }
    for (std::size_t s = 0; s < mesh.S.size(); ++s) {
        if (!used[s]) continue;
        out.segments.push_back(mesh.S[s]);
        out.segments.back().a = index[mesh.S[s].a];
        out.segments.back().b = index[mesh.S[s].b];
    }
    return out;
}

TriMesh triangulate(const Mesh1D& boundary, const SizeField& h, const Options& options)
{
    const PlainArithmetic plain;
    const StopGuard guard(options.shouldStop);
    return detail::triangulate(boundary, limitSizes(boundary, h, options), options);
}

Mesh1D splitLongSegments(const Mesh1D& boundary, const SizeField& h, const Options& options)
{
    const PlainArithmetic plain;
    const StopGuard guard(options.shouldStop);
    validate(boundary);
    // How long a segment may be also depends on how small the triangles near it are.
    Options loose;
    loose.interior = Interior::EvenOdd; // so the direction of the segments does not matter
    loose.planeTolerance = std::numeric_limits<double>::infinity();
    Sizes sizes = limitSizes(boundary, h, loose);
    for (int round = 0;; ++round) {
        std::vector<Sample> surprises;
        Mesh1D fine = cutSegments(boundary, sizes, surprises);
        if (surprises.empty() || round == MOST_ROUNDS) return fine;
        sizes.lookAgain(trianglesIfPossible(fine, sizes, loose), std::move(surprises));
    }
}

} // namespace adelaide
