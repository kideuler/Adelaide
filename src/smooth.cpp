#include "smooth.hpp"
#include "stop.hpp"

#include <algorithm>
#include <vector>

namespace adelaide::detail {

void smooth(Cdt& mesh, int first, int sweeps)
{
    std::vector<Vec2> ring; // the neighbours of a vertex, counter-clockwise
    const auto worst = [&ring](Vec2 v) {
        double q = quality(v, ring.back(), ring.front());
        for (std::size_t k = 1; k < ring.size(); ++k)
            q = std::min(q, quality(v, ring[k - 1], ring[k]));
        return q;
    };

    // It takes 10 or 20 sweeps until nothing moves far any more.
    bool isDone = false;
    for (int sweep = 0; sweep < std::min(sweeps, 100) && !isDone; ++sweep) {
        isDone = true;
        for (int v = first; v < int(mesh.P.size()); ++v) {
            checkStop();
            ring.clear();
            Vec2 sum;
            int t = mesh.v2t[v];
            do {
                const Triangle& tri = mesh.T[t];
                const int k = tri.indexOf(v);
                ring.push_back(mesh.P[tri.v[next(k)]]);
                sum = sum + ring.back();
                t = tri.n[next(k)];
            } while (t != mesh.v2t[v]);

            const Vec2 old = mesh.P[v];
            const Vec2 step = 1.0 / double(ring.size()) * sum - old;
            // Not just 0: the quality is rounded, and a triangle must never turn over.
            const double before = std::max(worst(old), 1e-10);
            for (const double fraction : {1.0, 0.5, 0.25}) {
                const Vec2 moved = old + fraction * step;
                if (worst(moved) > before) {
                    mesh.P[v] = moved;
                    const Vec2 toRing = ring[0] - moved;
                    if (fraction * fraction * dot(step, step) > 1e-4 * dot(toRing, toRing))
                        isDone = false; // more than a hundredth of the way to a neighbour
                    break;
                }
            }
        }
        mesh.restoreDelaunay();
    }
}

} // namespace adelaide::detail
