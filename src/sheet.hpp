// The advancing front on a curved surface (docs/algorithm.md, section 11).
#pragma once

#include "cdt.hpp"
#include "front.hpp"
#include "point3.hpp"

#include <array>
#include <functional>
#include <limits>
#include <optional>
#include <queue>
#include <utility>
#include <vector>

namespace adelaide::detail {

/// Lengths near a place on a surface: a step d in the flat mesh is sqrt(of(d)) long there.
struct Metric {
    double E = 0, F = 0, G = 0;

    Metric() = default;
    Metric(double e, double f, double g) : E(e), F(f), G(g) {}
    Metric(Point3 du, Point3 dv) : E(dot(du, du)), F(dot(du, dv)), G(dot(dv, dv)) {}
    double of(Vec2 d) const { return E * d.x * d.x + 2 * F * d.x * d.y + G * d.y * d.y; }
};
inline Metric operator+(Metric a, Metric b) { return {a.E + b.E, a.F + b.F, a.G + b.G}; }
inline Metric operator*(double s, Metric a) { return {s * a.E, s * a.F, s * a.G}; }

/// A place in a flat mesh as it is on the surface.
struct Spot {
    Point3 p;            ///< where it is in space
    Point3 du, dv;       ///< the derivatives of that by the coordinates in the flat mesh
    Point3 normal;       ///< a unit vector, or 0 where there is none
    Metric metric;       ///< of du and dv
    double h = 0;        ///< the wanted edge length there
    int place = NONE;    ///< the number of p: several vertices can be in one place in space
    bool isPole = false; ///< a whole line of the flat mesh is in this place
    bool isTip = false;  ///< and the surface is not smooth there: it is the tip of a cone

    Spot() = default;
    explicit Spot(const SurfacePoint& s);
};

inline bool isSamePlace(const Spot& a, const Spot& b)
{
    return a.place != NONE && a.place == b.place;
}

/// 1 for an equilateral triangle, 0 for a flat one. Negative if it is turned over, or if two of its
/// corners are in one place.
double quality(const Spot& a, const Spot& b, const Spot& c);

/// A mesh of a surface: a flat one, and what its vertices are in space.
struct SurfaceMesh {
    Cdt flat;
    std::vector<Spot> spots;    ///< the vertices
    std::vector<bool> isAtPole; ///< for each segment whether all of it is in one place in space

    /// Whether side i of triangle t is at a pole.
    bool isPoleAt(int t, int i) const;
    /// A side of triangle t that is at a pole, so that the triangle is only a line in space. NONE
    /// if there is none.
    int poleSideOf(int t) const;
    /// Where the corners of triangle t are in space.
    std::array<Point3, 3> cornersOf(int t) const;
};

/// The surface at x, a place in the flat mesh. x + s * b and x + s * c are in the domain too, if
/// 0 <= s <= 1.
using Shape = std::function<SurfacePoint(Vec2 x, Vec2 b, Vec2 c)>;

/// How far one can go from a place in the directions of the axes.
struct Room {
    static constexpr double FAR = std::numeric_limits<double>::infinity();
    double left = FAR, right = FAR, down = FAR, up = FAR;

    /// Stops at a line in this direction. The place is to the left of it or on it, and `area2` is
    /// twice the area of the triangle between the two.
    void stopAt(Vec2 line, double area2);
    /// A way along the first axis and one along the second one, to the side with more room.
    Vec2 alongX() const { return {left > right ? -left : right, 0}; }
    Vec2 alongY() const { return {0, down > up ? -down : up}; }
};

/// What is known about the flat mesh around a place x: some triangles that have x inside, on a side
/// or at a corner. There one can look at the surface to see how it changes.
class Surroundings {
public:
    explicit Surroundings(Vec2 x) : x_(x) {}

    void add(const std::array<Vec2, 3>& corners);
    /// The surface at x.
    Spot look(const Shape& shape) const;

private:
    Vec2 x_, b_, c_;    // two ways inside of a triangle
    double height_ = 0; // of the triangle between them
    Room room_{0, 0, 0, 0};
};

/// The surface at x, which is inside of a triangle with these corners or on a side of it.
Spot look(const Shape& shape, Vec2 x, const std::array<Vec2, 3>& corners);

/// A slender tip, as that of a cone. Around it there is so little space that a ring needs some
/// distance to have at least three points.
struct Tip {
    struct Ring {
        double distance; ///< from the tip
        double length;   ///< on the surface
    };

    int place;
    Point3 p;
    std::vector<Ring> rings; ///< by distance

    /// How long a ring around the tip is that goes through q.
    double around(Point3 q) const { return lengthOf(rings, norm(q - p)); }
    /// How long a ring at this distance is.
    static double lengthOf(const std::vector<Ring>& rings, double distance);
};

/// Fills a surface with good triangles. In the flat mesh every triangle keeps its orientation,
/// always.
class Sheet {
public:
    /// The mesh is one of the domain that has only points on the boundary. h(p) is the wanted edge
    /// length at p.
    Sheet(SurfaceMesh& mesh, const Shape& shape, std::function<double(Point3)> h,
          std::vector<Tip> tips = {});

    /// Handles one triangle at the front. Returns false when there is none left.
    bool step();
    /// Handles them all. Stops and returns false if the mesh gets more than `most` triangles, or if
    /// it is lost.
    bool run(double most = std::numeric_limits<double>::infinity());
    /// Whether the ways to new points were so long that this would hardly ever end. In a smooth
    /// surface they are short.
    bool isLost() const;

    /// Moves the vertices from `first` on towards the middle of their neighbours, along the
    /// surface, and flips edges. Both only where that improves the worst triangle.
    void smooth(int first, int sweeps);

    State state(int t) const { return state_[t]; }
    double radius(int t) const { return radius_[t]; } ///< of the circumcircle, in units of its h
    bool isFront(int t, int i) const;

private:
    /// A place for a new point, and the triangle that it is in.
    struct Candidate {
        Vec2 x;
        int t;
        Spot spot;
    };

    std::array<Vec2, 3> cornersOf(int t) const;
    double badness(int a, int b, int c) const;
    bool isBetterDiagonal(int a, int b, int c, int d) const;
    bool isWorstBetterDiagonal(int a, int b, int c, int d, std::array<bool, 4> isAtPole) const;
    bool haveTwin(int a, int b, bool inSpace) const;
    bool isBetterFlipped(int t, int i, bool inSpace) const;
    void flipAll(bool inSpace);
    bool flipFan(int t, int side, bool inSpace);
    double radiusOf(int t) const;
    void classify(int t);
    void enqueueIfFront(int t);
    void wake(int t);
    int find(int t, int i, Vec2 x) const;
    std::optional<Candidate> idealPoint(int t, int i) const;
    bool correct(Candidate& c, Point3 a, Point3 b, double length, double h, int t, int i) const;
    int insert(const Candidate& candidate);
    void seed();
    int insertAt(int t, int i);
    int advance(int t);

    SurfaceMesh& all_;
    Cdt& mesh_;                // of all_
    std::vector<Spot>& spots_; // of all_
    const Shape& shape_;
    std::function<double(Point3)> h_;
    std::vector<Tip> tips_;
    std::vector<int> copy_; // for each vertex on the boundary the next one in the same place
    std::vector<State> state_;
    std::vector<double> radius_;
    std::priority_queue<std::pair<double, int>> queue_;
    std::size_t before_;       // the triangles at the start
    mutable double steps_ = 0; // from one triangle to the next on the ways to new points
};

} // namespace adelaide::detail
