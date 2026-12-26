// Surfaces for the tests, and what must hold for any mesh of them.
#pragma once

#include "support.hpp"

#include <optional>

namespace adelaide {

inline Point3 operator+(Point3 a, Point3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Point3 operator-(Point3 a, Point3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Point3 operator*(double s, Point3 a) { return {s * a.x, s * a.y, s * a.z}; }
inline double dot(Point3 a, Point3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Point3 cross(Point3 a, Point3 b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double norm(Point3 a) { return std::hypot(a.x, a.y, a.z); }

// ---- Surfaces ----

inline Surface sphere(double r = 1, Point3 middle = {})
{
    return [=](double u, double v) {
        return middle +
               r * Point3{std::cos(v) * std::cos(u), std::cos(v) * std::sin(u), std::sin(v)};
    };
}
inline Mesh1D wholeSphere() { return rectangle(0, 2 * PI, -PI / 2, PI / 2); }

inline Surface cylinder(double r = 1)
{
    return [=](double u, double v) { return Point3{r * std::cos(u), r * std::sin(u), v}; };
}

/// It gets wider by this much per unit of its height.
inline Surface cone(double slope)
{
    return [=](double u, double v) {
        return Point3{slope * v * std::cos(u), slope * v * std::sin(u), v};
    };
}

inline Surface torus(double R, double r)
{
    return [=](double u, double v) {
        const double away = R + r * std::cos(v);
        return Point3{away * std::cos(u), away * std::sin(u), r * std::sin(v)};
    };
}

/// A plane at this height. v is the distance from the axis.
inline Surface disk(double z = 0)
{
    return [=](double u, double v) { return Point3{v * std::cos(u), v * std::sin(u), z}; };
}

/// z = f(x, y)
template <class Function>
Surface graph(Function f)
{
    return [=](double x, double y) { return Point3{x, y, double(f(x, y))}; };
}

/// One pipe that is wound up like a spring, with one turn every 2 pi in v.
inline Surface spring(double R, double r, double rise)
{
    return [=](double u, double v) {
        const double c = rise / (2 * PI), n = std::hypot(R, c), x = r * std::cos(u),
                     y = r * std::sin(u);
        return Point3{(R - x) * std::cos(v) + y * c / n * std::sin(v),
                      (R - x) * std::sin(v) - y * c / n * std::cos(v), c * v + y * R / n};
    };
}

/// Adds another closed loop to a boundary.
inline Mesh1D plus(Mesh1D boundary, const std::vector<Point3>& loop, int edge = 9)
{
    addLoop(boundary, loop, edge);
    return boundary;
}

/// Adds a line that the triangles have to follow, with these materials on either side.
inline Mesh1D withLine(Mesh1D boundary, const std::vector<Point3>& points, int matLeft = 0,
                       int matRight = 0)
{
    addInterface(boundary, points, matLeft, matRight, false, 9);
    return boundary;
}

/// A surface, and what is known about it.
struct Shape {
    std::string name;
    std::vector<Patch> patches;
    int euler = 1; ///< V - E + T: 2 for a sphere, 1 for a disk, 0 for a torus or a tube
    bool isClosed = false;
    double area = 0;                      ///< or 0 if nobody knows
    double volume = 0;                    ///< that it encloses, or 0
    std::function<double(Point3)> away{}; ///< how far a point is from it, if somebody knows
    double minAngle = 25;                 ///< of its triangles
};

// ---- Checks ----

/// Everything that must hold for any mesh of a surface.
inline void checkSurface(const TriMesh& mesh, int euler, bool isClosed,
                         const std::function<double(Point3)>& away = {})
{
    SCOPED_TRACE("checkSurface");
    const int count = int(mesh.points.size());
    ASSERT_FALSE(mesh.triangles.empty());
    ASSERT_EQ(mesh.matID.size(), mesh.triangles.size());
    ASSERT_EQ(mesh.source.size(), mesh.points.size());
    ASSERT_EQ(mesh.h.size(), mesh.points.size());

    std::map<std::pair<int, int>, std::vector<int>> matsAt; // on the left of each directed edge
    std::set<std::pair<int, int>> edges;
    std::vector<bool> isUsed(mesh.points.size(), false);
    for (std::size_t k = 0; k < mesh.triangles.size(); ++k) {
        const std::array<int, 3>& t = mesh.triangles[k];
        ASSERT_TRUE(t[0] != t[1] && t[1] != t[2] && t[2] != t[0]) << "triangle " << k;
        for (int i = 0; i < 3; ++i) {
            ASSERT_TRUE(t[i] >= 0 && t[i] < count);
            isUsed[t[i]] = true;
            matsAt[{t[i], t[(i + 1) % 3]}].push_back(mesh.matID[k]);
            edges.insert(std::minmax(t[i], t[(i + 1) % 3]));
        }
    }
    EXPECT_EQ(std::count(isUsed.begin(), isUsed.end(), false), 0) << "there are unused points";
    if (euler != ANY) {
        EXPECT_EQ(count - int(edges.size()) + int(mesh.triangles.size()), euler);
    }

    // An edge has one triangle on either side. If it is a segment, one can be missing, or there can
    // be more of them.
    std::set<std::pair<int, int>> segments;
    for (const Segment& s : mesh.segments) {
        const auto left = matsAt.find({s.a, s.b}), right = matsAt.find({s.b, s.a});
        ASSERT_TRUE(left != matsAt.end() || right != matsAt.end()) << "a segment is not an edge";
        segments.insert(std::minmax(s.a, s.b));
        for (const auto& [side, mat] : {std::pair{left, s.matLeft}, {right, s.matRight}}) {
            if (side == matsAt.end()) {
                EXPECT_EQ(mat, 0);
            } else if (mat != 0) {
                EXPECT_EQ(std::count(side->second.begin(), side->second.end(), mat), 1);
            }
        }
    }
    int open = 0;
    for (const auto& [a, b] : edges) {
        const auto left = matsAt.find({a, b}), right = matsAt.find({b, a});
        const std::size_t leftCount = left == matsAt.end() ? 0 : left->second.size(),
                          rightCount = right == matsAt.end() ? 0 : right->second.size();
        open += leftCount + rightCount == 1;
        if (segments.count({a, b})) continue;
        ASSERT_TRUE(leftCount == 1 && rightCount == 1) << leftCount << " and " << rightCount;
        ASSERT_EQ(left->second[0], right->second[0]) << "an interface has a gap";
    }
    EXPECT_EQ(open == 0, isClosed) << open << " edges with one triangle";

    if (!away) return;
    double farthest = 0, size = 0;
    for (const Point3 p : mesh.points) {
        farthest = std::max(farthest, std::abs(away(p)));
        size = std::max(size, norm(p));
    }
    EXPECT_LE(farthest, 1e-14 * size);
}

inline void checkSurface(const TriMesh& mesh, const Shape& shape)
{
    checkSurface(mesh, shape.euler, shape.isClosed, shape.away);
}

/// For surfaces that no mesh can follow in one place. If the vertices happen to be in the right
/// places there is a mesh all the same, which is checked. Else there must be an Error that says
/// where. Returns the number of errors.
inline int meshOrFlaw(const Patch& patch, const std::vector<double>& sizes, int euler,
                      bool isClosed)
{
    int errors = 0;
    for (const double h : sizes) {
        SCOPED_TRACE(h);
        try {
            checkSurface(triangulate(patch, h), euler, isClosed);
        } catch (const Error& error) {
            ++errors;
            const std::string text = error.what();
            EXPECT_TRUE(error.code() == ErrorCode::SamplingFailed ||
                        error.code() == ErrorCode::TooCoarse);
            EXPECT_NE(text.find(" near ("), std::string::npos) << text;
        }
    }
    return errors;
}

/// How long the edges are, compared to mesh.h.
struct EdgeLengths {
    double mean = 0, deviation = 0, least = 0, most = 0;
};

inline EdgeLengths edgeLengths(const TriMesh& mesh)
{
    std::set<std::pair<int, int>> edges;
    for (const auto& t : mesh.triangles)
        for (int i = 0; i < 3; ++i) edges.insert(std::minmax(t[i], t[(i + 1) % 3]));
    EdgeLengths e;
    e.least = std::numeric_limits<double>::infinity();
    double squares = 0;
    for (const auto& [a, b] : edges) {
        const double l = length(mesh.points[a], mesh.points[b]) / (0.5 * (mesh.h[a] + mesh.h[b]));
        e.mean += l / double(edges.size());
        squares += l * l / double(edges.size());
        e.least = std::min(e.least, l);
        e.most = std::max(e.most, l);
    }
    e.deviation = std::sqrt(std::max(squares - e.mean * e.mean, 0.0));
    return e;
}

/// The normal of a triangle, as long as its area.
inline Point3 normalOf(const TriMesh& mesh, const std::array<int, 3>& t)
{
    const Point3 a = mesh.points[t[0]], b = mesh.points[t[1]], c = mesh.points[t[2]];
    return 0.5 * cross(b - a, c - a);
}

/// The volume that a closed mesh encloses. Negative if its triangles face the inside.
inline double volumeOf(const TriMesh& mesh)
{
    double sum = 0;
    for (const auto& t : mesh.triangles)
        sum += dot(mesh.points[t[0]], cross(mesh.points[t[1]], mesh.points[t[2]])) / 6;
    return sum;
}

} // namespace adelaide
