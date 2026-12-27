// Better shapes for the tetrahedra in a solid (docs/algorithm.md, section 12).
#pragma once

#include "regions.hpp"
#include "swaps.hpp"
#include "tets.hpp"

#include <vector>

namespace adelaide::detail {

/// Moves the points inside, swaps connections, and deletes or adds points, so that the worst
/// tetrahedra get better. The surface stays as it is.
class Improver {
public:
    /// `h` has the size at every vertex, and gets those of new ones.
    Improver(Tets& mesh, const std::vector<Region>& regions, std::vector<double>& h);

    void run(int rounds);

private:
    bool isInside(int t) const { return regions_[mesh_.T[t].region].isInside; }
    double qualityOf(int t) const { return quality(mesh_, mesh_.T[t].v); }
    std::vector<int> worstFirst(double limit) const;

    enum class Goal {
        Mean, ///< a mean in which bad ones count most, but the worst may not get worse
        Worst,
    };
    bool smooth(int v, int tries, Goal goal);
    bool deleteVertex(int v, double slack);
    bool addVertex(int t);
    double nearest(int v);

    Tets& mesh_;
    const std::vector<Region>& regions_;
    std::vector<double>& h_;
    Shell shell_;
    std::vector<Tets::Corners> fresh_;
};

} // namespace adelaide::detail
