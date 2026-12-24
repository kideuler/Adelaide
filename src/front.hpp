// The advancing front (docs/algorithm.md, section 7).
#pragma once

#include "cdt.hpp"

#include <cstdint>
#include <functional>
#include <queue>
#include <utility>
#include <vector>

namespace adelaide::detail {

/// Largest circumradius of a finished triangle, in units of the wanted edge length h.
constexpr double R_LIM = 0.70710678118654752440; // sqrt(1/2)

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
    void run()
    {
        while (step()) continue;
    }

    State state(int t) const { return state_[t]; }
    bool isFront(int t, int i) const;

private:
    void classify(int t);
    void enqueueIfFront(int t);
    void wake(int t);
    bool idealPoint(int t, int i, Vec2& x) const;
    int advance(int t);

    Cdt& mesh_;
    std::function<double(Vec2)> h_;
    std::vector<double> size_; // h at every point
    std::vector<State> state_;
    std::vector<double> radius_; // circumradius of each triangle, in units of its h
    std::priority_queue<std::pair<double, int>> queue_;
};

} // namespace adelaide::detail
