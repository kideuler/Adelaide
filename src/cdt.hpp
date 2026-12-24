// Constrained Delaunay triangulation of a 1D mesh (docs/algorithm.md, sections 2, 5 and 6).
#pragma once

#include "adelaide/adelaide.hpp"
#include "predicates.hpp"

#include <array>
#include <string>
#include <utility>
#include <vector>

namespace adelaide::detail {

constexpr int NONE = -1;

constexpr int next(int i) { return i < 2 ? i + 1 : 0; }
constexpr int prev(int i) { return i > 0 ? i - 1 : 2; }

/// Edge i is opposite v[i]. It runs from v[i+1] to v[i+2], with the triangle on its left.
struct Triangle {
    std::array<int, 3> v{NONE, NONE, NONE}; ///< vertices, counter-clockwise
    std::array<int, 3> n{NONE, NONE, NONE}; ///< neighbour across edge i
    std::array<int, 3> s{NONE, NONE, NONE}; ///< segment on edge i
    int mat = 0;                            ///< material, the same up to the next segments
};

/// Edge i of triangle t.
struct Side {
    int t = NONE, i = 0;
};

class Cdt {
public:
    /// Triangulates the points and makes every segment an edge. Points in the same place become
    /// one vertex, and a segment through a vertex is split there; both with this tolerance. The
    /// triangles still fill a large triangle around the points.
    /// Throws Crossing if segments cross, or if segments of different edges overlap.
    Cdt(std::vector<Vec2> points, std::vector<Segment> segments, double tolerance = 0);

    /// Deletes the triangles outside the domain and gives the others their material.
    /// Throws WrongLoops if the loops do not enclose a domain, and WrongMaterials if the segments
    /// around a region name different ones.
    void carve(Interior rule);

    /// Adds a point inside the circumcircle of triangle `seed` and returns its vertex.
    /// Returns NONE and changes nothing if a segment hides the point from `seed`.
    int insert(Vec2 x, int seed) { return insert(x, seed, NONE); }

    /// The triangles around the last inserted vertex.
    const std::vector<int>& created() const { return cavity_; }

    /// Flips edges until the triangulation is Delaunay again after vertices have moved.
    void restoreDelaunay();

    /// The triangle that x is in, or NONE if a segment is on the way there from triangle t.
    int locate(Vec2 x, int t) const;

    /// The edge between a and b, in either direction.
    Side findEdge(int a, int b) const;

    int apex(Side e) const; ///< The vertex across the edge.

    std::vector<Vec2> P;     ///< vertex positions
    std::vector<int> v2t;    ///< a triangle at each vertex, NONE if the vertex is not used
    std::vector<Triangle> T; ///< no gaps: every entry is a triangle of the mesh
    std::vector<Segment> S;  ///< a segment that no triangle refers to is not in use

private:
    struct Edge { // edge i of triangle t, which ran p -> q when it was recorded
        int t, i, p, q;
    };
    struct RimEdge {
        int a, b, u, s;
    };

    int insert(Vec2 x, int seed, int id);
    void recover(int s);
    void setSegment(Side e, int s);
    void mergeSegments(int old, int s);
    void spreadMaterials(const std::vector<int>& wind);
    void flip(int t, int i);
    void lawson(std::vector<Edge>& stack);
    Edge edge(int t, int i) const { return {t, i, T[t].v[next(i)], T[t].v[prev(i)]}; }
    double inCircumcircle(int t, Vec2 x) const;
    std::string name(int s) const;
    [[noreturn]] void reportCrossings() const;

    double tolerance_;
    std::vector<std::pair<int, int>> crossings_; // pairs of segments

    // Work space of insert().
    std::vector<int> cavity_;
    std::vector<RimEdge> rim_;
    std::vector<int> mark_; // per triangle: the last insertion that put it into the cavity
    std::vector<int> from_; // per vertex: the new triangle whose rim edge starts there
    int stamp_ = 0;
};

} // namespace adelaide::detail
