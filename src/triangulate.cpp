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
#include <numeric>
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
Point3 cross(Point3 a, Point3 b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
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
    if (!(h > 0) || !std::isfinite(h)) fail("h must be positive and finite");
    if (mesh.segments.empty()) fail("the 1D mesh has no segments");
    const int n = int(mesh.points.size());
    for (int k = 0; k < n; ++k) {
        const Point3 p = mesh.points[k];
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
            fail("point " + std::to_string(k) + " is not finite");
    }
    for (std::size_t s = 0; s < mesh.segments.size(); ++s) {
        const Segment& seg = mesh.segments[s];
        if (seg.a < 0 || seg.a >= n || seg.b < 0 || seg.b >= n)
            fail("segment " + std::to_string(s) + " refers to a point that does not exist");
        if (seg.w < -1 || seg.w > 1) fail("segment " + std::to_string(s) + " has w outside -1..1");
    }
}

/// The segments, with points in exactly the same place replaced by one of them.
std::vector<Segment> weld(const Mesh1D& mesh)
{
    std::vector<int> order(mesh.points.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int i, int j) {
        const Point3 &p = mesh.points[i], &q = mesh.points[j];
        return before(p, q) || (!before(q, p) && i < j);
    });
    std::vector<int> first(order.size());
    for (std::size_t k = 0; k < order.size(); ++k) {
        const bool same = k > 0 && !before(mesh.points[order[k - 1]], mesh.points[order[k]]);
        first[order[k]] = same ? first[order[k - 1]] : order[k];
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

/// The plane of the mesh: u x v is the normal, and h the unit of length within the plane.
struct Frame {
    Point3 o, u, v;
    double h;

    Vec2 project(Point3 p) const { return {dot(p - o, u) / h, dot(p - o, v) / h}; }
    Point3 lift(Vec2 p) const { return o + h * (p.x * u + p.y * v); }
};

Frame fitPlane(const Mesh1D& mesh, const std::vector<Segment>& segments, double h,
               const Options& options)
{
    const std::vector<Point3>& points = mesh.points;
    const auto fail = [&](const std::string& what) {
        std::vector<int> edges;
        for (const Segment& s : segments) edges.push_back(s.edge);
        std::sort(edges.begin(), edges.end());
        edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
        throw Error(ErrorCode::BoundaryConflict, what, std::move(edges));
    };

    Point3 o;
    for (const Point3& p : points) o = o + 1.0 / double(points.size()) * p;
    Point3 far; // the point farthest from o, relative to it
    for (const Point3& p : points)
        if (norm(p - o) > norm(far)) far = p - o;

    Point3 area; // parallel to the normal
    if (options.interior == Interior::Left) {
        for (const Segment& s : segments)
            area = area + 0.5 * s.w * cross(points[s.a] - o, points[s.b] - o);
        if (dot(area, options.normal) < 0) fail("the loops run the wrong way about the normal");
    } else {
        for (const Point3& p : points)
            if (const Point3 c = cross(far, p - o); norm(c) > norm(area)) area = c;
        const double tiny = 1e-9 * norm(area);
        const double along = dot(area, options.normal);
        const double up = along != 0                ? along
                          : std::abs(area.z) > tiny ? area.z
                          : std::abs(area.y) > tiny ? area.y
                                                    : area.x;
        if (up < 0) area = -1.0 * area;
    }
    if (norm(area) <= 1e-12 * dot(far, far)) fail("the boundary encloses no area");

    const Point3 n = 1 / norm(area) * area;
    for (std::size_t k = 0; k < points.size(); ++k)
        if (!(std::abs(dot(points[k] - o, n)) <= options.planeTolerance * h))
            throw Error(ErrorCode::NotPlanar, describe(mesh, int(k)) + " is not in the plane");

    // Start from the axis that is farthest from the normal.
    const double nx = std::abs(n.x), ny = std::abs(n.y), nz = std::abs(n.z);
    const Point3 axis = nx <= ny && nx <= nz ? Point3{1, 0, 0}
                        : ny <= nz           ? Point3{0, 1, 0}
                                             : Point3{0, 0, 1};
    const Point3 inPlane = axis - dot(axis, n) * n;
    const Point3 u = 1 / norm(inPlane) * inPlane;
    return {o, u, cross(n, u), h};
}

} // namespace

TriMesh triangulate(const Mesh1D& boundary, double h, const Options& options)
{
    validate(boundary, h);
    std::vector<Segment> segments = weld(boundary);
    requireClosedLoops(boundary, segments, options.interior);
    const Frame frame = fitPlane(boundary, segments, h, options);

    std::vector<Vec2> points;
    points.reserve(boundary.points.size());
    for (const Point3& p : boundary.points) points.push_back(frame.project(p));
    detail::Cdt mesh(std::move(points), std::move(segments));
    mesh.carve(options.interior);

    double area = 0; // in units of h^2
    for (const detail::Triangle& t : mesh.T)
        area += 0.5 * cross(mesh.P[t.v[1]] - mesh.P[t.v[0]], mesh.P[t.v[2]] - mesh.P[t.v[0]]);
    // An equilateral triangle has area 0.43.
    const double expected = double(mesh.T.size()) + 2.4 * area;
    if (expected > 1e9)
        throw Error(ErrorCode::InvalidInput, "h is too small: the mesh would have about " +
                                                 std::to_string(std::int64_t(expected)) +
                                                 " triangles");
    mesh.T.reserve(std::size_t(expected));
    mesh.P.reserve(mesh.P.size() + std::size_t(expected / 2));

    detail::Front(mesh).run();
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
    for (const detail::Triangle& t : mesh.T) {
        out.triangles.push_back({index[t.v[0]], index[t.v[1]], index[t.v[2]]});
        for (const int s : t.s)
            if (s != NONE) used[s] = true;
    }
    for (std::size_t s = 0; s < mesh.S.size(); ++s) {
        const Segment& seg = mesh.S[s];
        if (used[s]) out.segments.push_back({index[seg.a], index[seg.b], seg.edge, seg.w});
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
        int last = s.a;
        for (int k = 1; k < n; ++k) {
            out.points.push_back(p + double(backward ? n - k : k) / n * (q - p));
            const int added = int(out.points.size()) - 1;
            out.segments.push_back({last, added, s.edge, s.w});
            last = added;
        }
        out.segments.push_back({last, s.b, s.edge, s.w});
    }
    return out;
}

} // namespace adelaide
