// The advancing front (docs/algorithm.md, section 7).
#pragma once

#include "cdt.hpp"
#include "striptree.hpp"

#include <cstdint>
#include <functional>
#include <limits>
#include <queue>
#include <utility>
#include <vector>

namespace adelaide::detail {

/// Largest circumradius of a finished triangle, in units of the wanted edge length h.
constexpr double R_LIM = 0.70710678118654752440; // sqrt(1/2)

/// How close a new point may come to a segment, in units of h. This only matters where segments are
/// longer than h: others keep points farther away by themselves.
constexpr double CLEARANCE = 0.4;

enum class State : std::uint8_t {
    Open,   ///< too large, still needs a point
    Done,   ///< small enough
    Frozen, ///< too large, but there is no room for a point
};

/// Adds points to a carved triangulation until no triangle is open. The front is not stored: it
/// is the set of edges between open triangles and everything else.
class Front {
public:
    /// h(x) is the wanted edge length at x.
    Front(Cdt& mesh, std::function<double(Vec2)> h);
    Front(Cdt& mesh, double h) : Front(mesh, [h](Vec2) { return h; }) {}

    /// Handles one triangle at the front. Returns false when there is none left.
    bool step();
    /// Handles them all. Stops and returns false if the mesh gets more than `most` triangles.
    bool run(double most = std::numeric_limits<double>::infinity())
    {
        while (step())
            if (double(mesh_.T.size()) > most) return false;
        return true;
    }

    State state(int t) const { return state_[t]; }
    bool isFront(int t, int i) const;
    /// Whether no segment is between x and the middle of edge i of triangle t. x must be on the
    /// same side of that edge as t.
    bool sees(int t, int i, Vec2 x);
    /// Whether a segment is closer to x than this limit. No vertex that x can see is closer than
    /// `spacing`.
    bool isNearSegment(Vec2 x, double limit, double spacing = 0);

private:
    void classify(int t);
    void enqueueIfFront(int t);
    void wake(int t);
    void findWalls();
    int insertAt(int t, int i);
    int advance(int t);

    Cdt& mesh_;
    std::function<double(Vec2)> h_;
    std::vector<double> size_; // h at every point
    std::vector<State> state_;
    std::vector<double> radius_; // circumradius of each triangle, in units of its h
    std::priority_queue<std::pair<double, int>> queue_;
    std::vector<std::pair<int, int>> walls_; // the ends of all segments, once they are needed
    StripTree tree_;                         // of the walls
};

} // namespace adelaide::detail
