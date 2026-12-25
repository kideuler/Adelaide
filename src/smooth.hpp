// Smoothing (docs/algorithm.md, section 8).
#pragma once

#include "cdt.hpp"

namespace adelaide::detail {

/// 1 for an equilateral triangle, 0 for a flat one, negative if it is clockwise.
inline double quality(Vec2 a, Vec2 b, Vec2 c)
{
    constexpr double SQRT12 = 3.46410161513775458705;
    const Vec2 ab = b - a, bc = c - b, ca = a - c;
    return SQRT12 * cross(ab, bc) / (dot(ab, ab) + dot(bc, bc) + dot(ca, ca));
}

/// Moves the vertices from `first` on towards the middle of their neighbours, where that improves
/// the worst triangle around them, and restores the Delaunay property. Ends before all sweeps are
/// done if they do not change much any more.
void smooth(Cdt& mesh, int first, int sweeps);

} // namespace adelaide::detail
