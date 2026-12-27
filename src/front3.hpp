// The advancing front in a solid (docs/algorithm.md, section 12).
#pragma once

#include "regions.hpp"
#include "sizes.hpp"
#include "tets.hpp"

#include <vector>

namespace adelaide::detail {

/// Adds points to a mesh of tetrahedra, layer by layer from the locked faces inwards, until the
/// edges are as long as they are to be.
class Front3 {
public:
    /// `h` has the size at every vertex, and gets those of the new ones.
    Front3(Tets& mesh, const std::vector<Region3>& regions, const Sizes& sizes,
           std::vector<double>& h);

    /// Returns false if there are more than `most` tetrahedra. Then it stops.
    bool run(double most);

private:
    struct Side {
        int t, i;
    };

    bool isInside(int t) const { return regions_[mesh_.T[t].region].isInside; }
    bool isFinished(int t) const;
    void noteCreated();
    void open(int t, std::vector<Side>& front) const;
    bool buildOn(const Side& side);
    bool insert(int v, int home, double h);
    bool tryPoint(Point3 p, int near);
    bool advance(double most);
    bool fillLarge(double most);

    Tets& mesh_;
    const std::vector<Region3>& regions_;
    const Sizes& sizes_;
    std::vector<double>& h_;
    std::vector<bool> isDone_; // for each tetrahedron, whether the front has passed it
    std::vector<int> born_;    // and the layer that made it
    int layer_ = 0;
    std::vector<int> created_; // in this layer
};

} // namespace adelaide::detail
