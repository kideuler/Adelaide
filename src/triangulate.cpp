// 1D mesh in, triangles out: projection to the plane and back (docs/algorithm.md, sections 4
// and 9) around the steps in cdt.hpp, front.hpp and smooth.hpp.
#include "adelaide/adelaide.hpp"
#include "cdt.hpp"
#include "front.hpp"
#include "smooth.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <tuple>

namespace adelaide {
namespace {

using detail::NONE;
using detail::Vec2;

Point3 operator+(Point3 a, Point3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
Point3 operator-(Point3 a, Point3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
Point3 operator*(double s, Point3 a) { return {s * a.x, s * a.y, s * a.z}; }
double dot(Point3 a, Point3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
double norm(Point3 a) { return std::sqrt(dot(a, a)); }
Point3 unit(Point3 a) { return {a.x / norm(a), a.y / norm(a), a.z / norm(a)}; } // exact for axes
Point3 cross(Point3 a, Point3 b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

/// The predicates are exact for coordinates between 1e-42 and 1e60. This is well within that.
constexpr double HUGE_LENGTH = 1e30;

bool before(Point3 a, Point3 b) { return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z); }

std::string describe(const Mesh1D& mesh, int k)
{
    const Point3 p = mesh.points[k];
    char text[120];
    std::snprintf(text, sizeof text, "point %d (%.6g, %.6g, %.6g)", k, p.x, p.y, p.z);
    return text;
}

void validate(const Mesh1D& mesh, double h)
{
    const auto fail = [](const std::string& what) { throw Error(ErrorCode::InvalidInput, what); };
    if (!(h >= 1 / HUGE_LENGTH && h <= HUGE_LENGTH)) fail("h must be positive and finite");
    if (mesh.segments.empty()) fail("the 1D mesh has no segments");
    const int n = int(mesh.points.size());
    for (int k = 0; k < n; ++k) {
        const Point3 p = mesh.points[k];
        for (const double x : {p.x, p.y, p.z})
            if (!(std::abs(x) <= HUGE_LENGTH))
                fail("point " + std::to_string(k) + " has a coordinate that is not finite");
    }
    for (std::size_t s = 0; s < mesh.segments.size(); ++s) {
        const Segment& seg = mesh.segments[s];
        if (seg.a < 0 || seg.a >= n || seg.b < 0 || seg.b >= n)
            fail("segment " + std::to_string(s) + " refers to a point that does not exist");
        if (seg.w < -1 || seg.w > 1) fail("segment " + std::to_string(s) + " has w outside -1..1");
    }
}

/// The segments, with points in the same place replaced by one of them.
std::vector<Segment> weld(const Mesh1D& mesh, double tolerance)
{
    // Such points follow each other along any direction. This one is hardly ever perpendicular to
    // a side of the domain, whose points would all be in one place too.
    constexpr Point3 ALONG{0.4811, 0.6337, 0.6057};
    std::vector<std::pair<double, int>> order;
    for (const Point3& p : mesh.points) order.emplace_back(dot(p, ALONG), int(order.size()));
    std::sort(order.begin(), order.end());

    std::vector<int> first(order.size());
    for (std::size_t k = 0; k < order.size(); ++k) {
        const auto [place, i] = order[k];
        first[i] = i;
        for (std::size_t j = k; j-- > 0 && place - order[j].first <= 2 * tolerance;)
            if (norm(mesh.points[i] - mesh.points[order[j].second]) <= tolerance) {
                first[i] = first[order[j].second];
                break;
            }
    }
    std::vector<Segment> segments = mesh.segments;
    for (Segment& s : segments) {
        s.a = first[s.a];
        s.b = first[s.b];
    }
    return segments;
}

void requireClosedLoops(const Mesh1D& mesh, const std::vector<Segment>& segments, Interior rule)
{
    std::vector<int> balance(mesh.points.size(), 0);
    for (const Segment& s : segments) {
        balance[s.a] += s.w;
        balance[s.b] -= s.w;
    }
    for (std::size_t k = 0; k < balance.size(); ++k) {
        if (rule == Interior::EvenOdd ? balance[k] % 2 == 0 : balance[k] == 0) continue;
        std::string what = "the boundary is not closed at " + describe(mesh, int(k));
        if (rule == Interior::Left && balance[k] % 2 == 0)
            what += ", or its segments change direction there (then use Interior::EvenOdd)";
        throw Error(ErrorCode::OpenBoundary, what);
    }
}

/// The plane of the mesh. u and v are unit vectors, u x v is the normal, and o is the point
/// closest to the origin. In a coordinate plane such as z = 5 the projection only drops one
/// coordinate, so nothing is rounded: what holds for the flat mesh holds for the result.
struct Frame {
    Point3 o, u, v;

    Vec2 project(Point3 p) const
    {
        const auto clean = [](double x) { return std::abs(x) < 1e-40 ? 0 : x; };
        return {clean(dot(p - o, u)), clean(dot(p - o, v))};
    }
    Point3 lift(Vec2 p) const { return o + (p.x * u + p.y * v); }
};

Frame fitPlane(const Mesh1D& mesh, const std::vector<Segment>& segments, double h,
               const Options& options)
{
    const std::vector<Point3>& points = mesh.points;
    const auto fail = [](const std::string& what) { throw Error(ErrorCode::WrongLoops, what); };

    const Point3 start = points[segments[0].a];
    Point3 middle, far; // the middle and the farthest of all points, relative to start
    for (const Point3& p : points) {
        middle = middle + 1.0 / double(points.size()) * (p - start);
        if (norm(p - start) > norm(far)) far = p - start;
    }

    Point3 area; // parallel to the normal
    if (options.interior == Interior::Left) {
        for (const Segment& s : segments)
            area = area + 0.5 * s.w * cross(points[s.a] - start, points[s.b] - start);
        if (dot(area, options.normal) < 0) fail("the loops run the wrong way about the normal");
    } else {
        for (const Point3& p : points)
            if (const Point3 c = cross(far, p - start); norm(c) > norm(area)) area = c;
        const double tiny = 1e-9 * norm(area);
        const double along = dot(area, options.normal);
        const double up = along != 0                ? along
                          : std::abs(area.z) > tiny ? area.z
                          : std::abs(area.y) > tiny ? area.y
                                                    : area.x;
        if (up < 0) area = -1.0 * area;
    }
    if (norm(area) <= 1e-12 * dot(far, far)) fail("the boundary encloses no area");

    const Point3 n = unit(area);
    const double tolerance = options.planeTolerance * std::min(h, norm(far));
    for (std::size_t k = 0; k < points.size(); ++k)
        if (!(std::abs(dot(points[k] - start - middle, n)) <= tolerance))
            throw Error(ErrorCode::NotPlanar, describe(mesh, int(k)) + " is not in the plane");

    // Start from the axis that is farthest from the normal.
    const double nx = std::abs(n.x), ny = std::abs(n.y), nz = std::abs(n.z);
    const Point3 axis = nx <= ny && nx <= nz ? Point3{1, 0, 0}
                        : ny <= nz           ? Point3{0, 1, 0}
                                             : Point3{0, 0, 1};
    const Point3 u = unit(axis - dot(axis, n) * n);
    return {dot(start + middle, n) * n, u, cross(n, u)};
}

} // namespace

TriMesh triangulate(const Mesh1D& boundary, double h, const Options& options)
{
    validate(boundary, h);
    // Points that are closer than this to each other differ by rounding errors.
    double tolerance = 0;
    for (const Point3& p : boundary.points)
        tolerance = std::max({tolerance, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
    tolerance = std::min(1e-12 * tolerance, 1e-3 * h);

    std::vector<Segment> segments = weld(boundary, tolerance);
    requireClosedLoops(boundary, segments, options.interior);
    const Frame frame = fitPlane(boundary, segments, h, options);

    std::vector<Vec2> points;
    points.reserve(boundary.points.size());
    for (const Point3& p : boundary.points) points.push_back(frame.project(p));
    detail::Cdt mesh(std::move(points), std::move(segments), tolerance);
    mesh.carve(options.interior);

    double area = 0;
    for (const detail::Triangle& t : mesh.T)
        area += 0.5 * cross(mesh.P[t.v[1]] - mesh.P[t.v[0]], mesh.P[t.v[2]] - mesh.P[t.v[0]]);
    // An equilateral triangle has area 0.43.
    const double expected = double(mesh.T.size()) + 2.4 * area / h / h;
    if (expected > 1e9)
        throw Error(ErrorCode::InvalidInput, "h is too small: the mesh would have about " +
                                                 std::to_string(std::int64_t(expected)) +
                                                 " triangles");
    mesh.T.reserve(std::size_t(expected));
    mesh.P.reserve(mesh.P.size() + std::size_t(expected / 2));

    detail::Front(mesh, h).run();
    const int first = int(boundary.points.size());
    detail::smooth(mesh, first, options.smoothingSweeps);

    TriMesh out;
    std::vector<int> index(mesh.P.size(), NONE);
    for (int v = 0; v < int(mesh.P.size()); ++v) {
        if (mesh.v2t[v] == NONE) continue;
        index[v] = int(out.points.size());
        out.points.push_back(v < first ? boundary.points[v] : frame.lift(mesh.P[v]));
        out.source.push_back(v < first ? v : -1);
    }
    std::vector<bool> used(mesh.S.size(), false);
    out.triangles.reserve(mesh.T.size());
    out.matID.reserve(mesh.T.size());
    for (const detail::Triangle& t : mesh.T) {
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

Mesh1D splitLongSegments(const Mesh1D& boundary, double h)
{
    validate(boundary, h);
    Mesh1D out{boundary.points, {}};
    for (const Segment& s : boundary.segments) {
        // A line that is used in both directions must get the same points twice.
        Point3 p = boundary.points[s.a], q = boundary.points[s.b];
        const bool backward = before(q, p);
        if (backward) std::swap(p, q);

        const double pieces = std::max(1.0, std::ceil(norm(q - p) / h - 1e-6));
        if (pieces > 1e7) throw Error(ErrorCode::InvalidInput, "h is too small for this boundary");
        const int n = int(pieces);
        Segment piece = s;
        for (int k = 1; k < n; ++k) {
            piece.b = int(out.points.size());
            out.points.push_back(p + double(backward ? n - k : k) / n * (q - p));
            out.segments.push_back(piece);
            piece.a = piece.b;
        }
        piece.b = s.b;
        out.segments.push_back(piece);
    }
    return out;
}

} // namespace adelaide
