// Finds the places where a surface is so curved that it needs edges shorter than h
// (docs/algorithm.md, section 12).
#pragma once

#include "sheet.hpp"
#include "sizes.hpp"

namespace adelaide::detail {

/// What a surface is like.
struct Survey {
    std::vector<std::array<Point3, 3>> triangles; ///< flat ones that follow the surface
    std::vector<Bend> bends;
    /// Otherwise some bends are so sharp that they were left out.
    bool isComplete = true;
};

struct SurveyRules {
    /// From one end of an edge to the other a surface may turn by this angle, in radians.
    double maxTurn;
    /// Bends with a radius of less than so many times h are left out, as if they were creases.
    double leastRadius = 0.1;
    /// The box around the domain is divided in so many parts at least, in both directions.
    double width = 8, height = 8;
    /// Two looks at the same place can be so far from each other.
    double noise = 0;
};

/// Throws an Error that tells where something is wrong.
[[noreturn]] void failAt(ErrorCode code, const char* what, Point3 p);

/// Looks all over the surface of a mesh.
Survey survey(const SurfaceMesh& mesh, const Shape& shape, const Sizes& sizes,
              const SurveyRules& rules);

} // namespace adelaide::detail
