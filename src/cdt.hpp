// Constrained Delaunay triangulation of a 1D mesh (docs/algorithm.md, sections 2, 5 and 6).
#pragma once

#include "adelaide/adelaide.hpp"
#include "index.hpp"
#include "predicates.hpp"

#include <array>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace adelaide::detail {

constexpr int next(int i) { return i < 2 ? i + 1 : 0; }
constexpr int prev(int i) { return i > 0 ? i - 1 : 2; }

/// Edge i is opposite v[i]. It runs from v[i+1] to v[i+2], with the triangle on its left.
struct Triangle {
    std::array<int, 3> v{NONE, NONE, NONE}; ///< vertices, counter-clockwise
    std::array<int, 3> n{NONE, NONE, NONE}; ///< neighbour across edge i
    std::array<int, 3> s{NONE, NONE, NONE}; ///< segment on edge i
    int mat = 0;                            ///< material, the same up to the next segments

    int indexOf(int vertex) const { return v[0] == vertex ? 0 : v[1] == vertex ? 1 : 2; }
};

/// Edge i of triangle t.
struct Side {
    int t = NONE, i = 0;
};

class Cdt {
public:
    /// Triangulates the points, which must not all be in one place, and makes every segment an
    /// edge. Points in the same place become one vertex, and a segment through a vertex is split
    /// there; both with this tolerance. So what is thinner than that vanishes. The triangles still
    /// fill a large triangle around the points.
    ///
    /// Throws Crossing if segments cross, or if segments of different edges overlap, unless there
    /// is a layer of some material between them that is only too thin there. With `zeroIsOutside`
    /// that may also be a gap: then the domain ends where a segment names no material.
    Cdt(std::vector<Vec2> points, std::vector<Segment> segments, double tolerance = 0,
        bool zeroIsOutside = false);

    /// Triangulates the space between a chain of points, at least three, and the straight line that
    /// joins its ends.
    /// Seen from the first point on the way to the last one, the others are on the left. From
    /// places on the line that follow each other in the same order, one must be able to go straight
    /// to each of them without crossing the ways to the others.
    explicit Cdt(std::vector<Vec2> chain);

    /// Deletes the triangles outside the domain and gives the others their material.
    /// Throws WrongLoops if the loops do not enclose a domain, and WrongMaterials if the segments
    /// around a region name different ones.
    void carve(Interior rule);

    /// Triangulates the domain again after the axes were scaled, so that it is Delaunay. Vertices
    /// and segments keep their numbers, and the triangles become others. With flips alone that can
    /// take quadratic time.
    void rebuild();

    /// Adds a point inside the circumcircle of triangle `seed` and returns its vertex.
    /// Returns NONE and changes nothing if a segment hides the point from `seed`.
    int insert(Vec2 x, int seed);

    /// The same for a mesh that need not be Delaunay. The point is in triangle t. That makes way
    /// for it, and so do others around it if isInTheWay(u) says so, as far as the mesh stays valid.
    /// Returns NONE and changes nothing if the point is on a segment, or if isTooClose(a, b, s) is
    /// true for an edge around it. That runs from a to b, and s is its segment or NONE.
    int insert(Vec2 x, int t, const std::function<bool(int)>& isInTheWay,
               const std::function<bool(int, int, int)>& isTooClose);

    /// The triangles around the last inserted vertex.
    const std::vector<int>& created() const { return cavity_; }

    /// Flips edges until the triangulation is Delaunay again after vertices have moved.
    void restoreDelaunay();

    /// Whether to flip edge i of triangle t. It must not be so if one of the two new triangles
    /// would be flat or turned over, and there must be an end to it.
    using Test = std::function<bool(int t, int i)>;
    /// Flips edges as long as there is one to flip.
    void flipAll(const Test& shouldFlip);
    /// The same for the edges of the triangles around the last inserted vertex, and then around
    /// what this changes. After that, created() has all triangles that are new.
    void flipCreated(const Test& shouldFlip);

    /// The same for a single edge, which must not be a segment.
    void flip(Side e) { flip(e.t, e.i); }

    /// Gives new numbers to the triangles, and to the vertices from `first` on, which must all be
    /// in use: what is close to each other gets similar numbers. That makes it much faster to go
    /// through a large mesh, since less of the memory is needed at a time. Returns the old number
    /// of each vertex.
    std::vector<int> sort(int first);

    /// The edge between a and b, in either direction. Does not take long if there are very many
    /// triangles around only one of them.
    Side findEdge(int a, int b) const;

    Side across(Side e) const; ///< The same edge in the neighbour.

    std::vector<Vec2> P;     ///< vertex positions
    std::vector<int> v2t;    ///< a triangle at each vertex, NONE if the vertex is not used
    std::vector<Triangle> T; ///< no gaps: every entry is a triangle of the mesh
    std::vector<Segment> S;  ///< a segment that no triangle refers to is not in use
    std::vector<int> given;  ///< for each segment the index of the one that it is a part of

private:
    struct Edge { // edge i of triangle t, which ran p -> q when it was recorded
        int t, i, p, q;
    };
    struct RimEdge {
        int a, b, u, s;
    };
    /// Vertices on one side of a segment. beyond[k] tells what is on the other side of the edge
    /// from v[k] to v[k + 1]: a triangle and a segment.
    struct Chain {
        std::vector<int> v;
        std::vector<std::pair<int, int>> beyond;

        void add(const Triangle& t, int vertex, int edge)
        {
            v.push_back(t.v[vertex]);
            beyond.emplace_back(t.n[edge], t.s[edge]);
        }
    };

    /// A layer of material `mat` between two segments, or a gap if that is 0, which is too thin to
    /// see. Segment s is there.
    struct Layer {
        int s, mat;
        std::array<int, 2> sides;
    };

    bool dig(Vec2 x, int seed);
    void plant(int id, int mat);
    int locate(Vec2 x, int t) const;
    int locate(Vec2 x, int t, int a) const;
    bool isBusier(int a, int b) const;
    bool isOn(int m, int a, int b, double side) const;
    int vertexOn(int s, Side e) const;
    bool setIfEdge(int s);
    bool recover(int s);
    void joinLayers();
    void requireLayers(const std::vector<int>& wind) const;
    void fill(const std::vector<int>& crossed, const std::array<Chain, 2>& chains, int s);
    void setSegment(Side e, int s);
    void mergeSegments(int old, int s);
    void spreadMaterials(const std::vector<int>& wind);
    void remove(int t);
    void flip(int t, int i);
    template <class ShouldFlip>
    void flipEdges(std::vector<Edge>& stack, const ShouldFlip& shouldFlip,
                   std::vector<int>* changed = nullptr);
    template <class ShouldFlip>
    void flipAllEdges(const ShouldFlip& shouldFlip);
    bool isDelaunay(int t, int i) const;
    Edge edge(int t, int i) const { return {t, i, T[t].v[next(i)], T[t].v[prev(i)]}; }
    double inCircumcircle(int t, Vec2 x) const;
    std::string name(int s) const;
    [[noreturn]] void fail(ErrorCode code, const std::string& what,
                           std::vector<int> segments) const;
    bool doCross(int s, int t) const;
    [[noreturn]] void reportCrossings();

    double tolerance_;
    bool zeroIsOutside_;
    std::vector<std::pair<int, int>> crossings_; // pairs of segments
    std::vector<std::pair<int, int>> covered_;   // the same for two of different edges in one place
    std::vector<Layer> layers_;

    // Work space of insert().
    std::vector<int> cavity_;
    std::vector<RimEdge> rim_;
    std::vector<int> mark_; // per triangle: the last insertion that put it into the cavity
    std::vector<int> from_; // per vertex: the new triangle whose rim edge starts there
    int stamp_ = 0;
};

} // namespace adelaide::detail
