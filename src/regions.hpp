// Which parts of a mesh of tetrahedra are inside of a solid, and what they are made of
// (docs/algorithm.md, section 12).
#pragma once

#include "skin.hpp"
#include "tets.hpp"

#include <vector>

namespace adelaide::detail {

struct Region3 {
    bool isInside = false;
    int matID = 0;
};

/// Numbers the parts into which the facets divide the mesh, see Tet::region. Number 0 is around
/// everything. The facets are the locked faces, all of them, and closed surfaces.
///
/// Gives the facets the materials that are on either side, and for Interior::EvenOdd a direction.
/// Those with nothing inside on either side vanish. Throws WrongLoops or WrongMaterials if what the
/// facets say makes no sense.
std::vector<Region3> findRegions(Tets& mesh, Skin& skin, Interior rule);

} // namespace adelaide::detail
