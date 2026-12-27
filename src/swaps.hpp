// How good a tetrahedron is, and the ways to replace a few of them by others
// (docs/algorithm.md, section 12).
#pragma once

#include "tets.hpp"

#include <array>
#include <limits>
#include <vector>

namespace adelaide::detail {

/// The smallest squared sine of the six angles between two faces. For blunt angles only half of it
/// counts. A regular tetrahedron has 0.889. 0 if the corners are not in a positive order.
double quality(Point3 a, Point3 b, Point3 c, Point3 d);
/// The volume compared to the length of the edges: 1 if it is regular, 0 if it is flat. This too
/// has the sign of the order.
double fullness(Point3 a, Point3 b, Point3 c, Point3 d);

inline double quality(const Tets& mesh, const Tets::Corners& c)
{
    return quality(mesh.at(c[0]), mesh.at(c[1]), mesh.at(c[2]), mesh.at(c[3]));
}
inline double fullness(const Tets& mesh, const Tets::Corners& c)
{
    return fullness(mesh.at(c[0]), mesh.at(c[1]), mesh.at(c[2]), mesh.at(c[3]));
}

/// A larger ring is not cut any more. That would take too long and hardly ever helps.
constexpr int LARGEST_RING = 14;

/// Swaps the edge ab away, which must not be locked. `ring` is what is around it, as Tets::ring
/// tells. The corners there get joined by triangles, and each triangle becomes two tetrahedra: one
/// with a and one with b. Of all ways to do that this takes the one with the lowest cost.
///
/// triangle(p, q, s) is the cost of the tetrahedra p, q, s, b and p, s, q, a, infinite if one is
/// not positive. diagonal(p, q) is the cost of a new edge. No cost is negative. join(x, y) tells
/// what two costs are together. If the cost is not below `limit`, this changes nothing and returns
/// false.
template <class Triangle, class Diagonal, class Join>
bool fillRing(Tets& mesh, const Tets::Ring& ring, int a, int b, double limit,
              const Triangle& triangle, const Diagonal& diagonal, const Join& join)
{
    const int n = int(ring.v.size());
    const std::vector<int>& r = ring.v;
    // The lowest cost to cut off the corners between i and j, and the third corner that has it
    std::array<std::array<double, LARGEST_RING>, LARGEST_RING> best;
    std::array<std::array<int, LARGEST_RING>, LARGEST_RING> via;
    for (int i = 0; i + 1 < n; ++i) best[i][i + 1] = 0;
    for (int gap = 2; gap < n; ++gap)
        for (int i = 0; i + gap < n; ++i) {
            const int j = i + gap;
            double& low = best[i][j];
            low = std::numeric_limits<double>::infinity();
            double edge = gap < n - 1 ? -1 : 0; // not known yet
            for (int k = i + 1; k < j; ++k) {
                double cost = join(best[i][k], best[k][j]);
                if (!(cost < std::min(low, limit))) continue;
                if (edge < 0) edge = diagonal(r[i], r[j]);
                cost = join(cost, edge);
                if (!(cost < std::min(low, limit))) continue;
                cost = join(cost, triangle(r[i], r[k], r[j]));
                if (!(cost < low)) continue;
                low = cost;
                via[i][j] = k;
            }
        }
    if (!(best[0][n - 1] < limit)) return false;

    static thread_local std::vector<Tets::Corners> fresh;
    fresh.clear();
    std::array<std::array<int, 2>, LARGEST_RING> todo;
    int waiting = 0;
    todo[waiting++] = {0, n - 1};
    while (waiting > 0) {
        const auto [i, j] = todo[--waiting];
        if (j - i < 2) continue;
        const int k = via[i][j];
        todo[waiting++] = {i, k};
        todo[waiting++] = {k, j};
        fresh.push_back({r[i], r[k], r[j], b});
        fresh.push_back({r[i], r[j], r[k], a});
    }
    return mesh.replace(ring.tets, fresh);
}

/// The same for an edge of tetrahedron t. Also returns false if something locked is in the way.
template <class Triangle, class Diagonal, class Join>
bool removeEdge(Tets& mesh, int a, int b, int t, double limit, const Triangle& triangle,
                const Diagonal& diagonal, const Join& join)
{
    static thread_local Tets::Ring ring;
    if (mesh.lockedEdges[sorted(a, b)] != NONE) return false;
    mesh.ring(a, b, t, ring, LARGEST_RING);
    return ring.isClosed && !ring.isLocked &&
           fillRing(mesh, ring, a, b, limit, triangle, diagonal, join);
}

/// The two tetrahedra at face i of tetrahedron t, and the three that can take their place, around a
/// new edge. Those may be not positive.
struct FaceSwap {
    std::vector<int> old;
    std::vector<Tets::Corners> fresh;

    FaceSwap(const Tets& mesh, int t, int i);
    /// Whether there are two at the face, and it is not locked.
    bool isPossible() const { return !old.empty(); }
};

/// Changes connections around tetrahedron t so that the worst of those that are involved gets
/// better. Returns false if that is not possible.
bool swapBad(Tets& mesh, int t);

/// The faces around a vertex that is not on the surface, with the vertex on the side from which
/// their corners run counter-clockwise, and the tetrahedra between.
struct Shell {
    std::vector<int> tets;
    std::vector<Tets::Face> faces;
};
void shellOf(Tets& mesh, int v, Shell& shell);

std::vector<int> cornersOf(const std::vector<Tets::Face>& faces);

/// Whether vertex v, or if that is one of their corners, all faces but those there, can be seen
/// from inside.
bool seesAll(const Tets& mesh, const std::vector<Tets::Face>& faces, int v);

/// Of the corners that see all of a shell, the one with which the worst tetrahedron is best if all
/// faces are joined to it. The corner is NONE if there is none.
struct Corner {
    double worst = -std::numeric_limits<double>::infinity();
    int v = NONE;
};
using Measure = double (*)(Point3, Point3, Point3, Point3);
/// It has to be better than `least`.
Corner bestCorner(const Tets& mesh, const std::vector<Tets::Face>& faces, Measure measure,
                  double least = -std::numeric_limits<double>::infinity());

/// The tetrahedra between v and the faces that do not have it.
void joinTo(int v, const std::vector<Tets::Face>& faces, std::vector<Tets::Corners>& fresh);

} // namespace adelaide::detail
