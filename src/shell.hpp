// Meshes of CAD faces that are not in one plane (docs/algorithm.md, section 11).
#pragma once

#include "adelaide/occt.hpp"

#include <vector>

namespace adelaide::detail {

/// Fills faces, curved or not, with one mesh. They are joined where they share edges.
TriMesh triangulateShell(const std::vector<MaterialFace>& faces, const SizeField& h,
                         const Options& options);

} // namespace adelaide::detail
