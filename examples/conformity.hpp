// Checks that a mesh follows its interfaces and its boundary, looking only at the triangles.
#pragma once

#include <adelaide/adelaide.hpp>

#include <cmath>
#include <iostream>
#include <map>
#include <set>
#include <tuple>
#include <utility>

/// Every segment of the 1D mesh must be an edge of the triangles, with the right material on
/// either side. No other edge may lie on the boundary or between two materials.
/// Prints what it finds.
inline bool checkConformity(const adelaide::TriMesh& mesh, const adelaide::Mesh1D& input)
{
    // Every triangle has three edges, counter-clockwise. Its material is on their left.
    std::map<std::pair<int, int>, int> matOnLeft;
    std::map<int, std::pair<int, double>> materials; // number of triangles, area
    for (std::size_t t = 0; t < mesh.triangles.size(); ++t) {
        const auto [a, b, c] = mesh.triangles[t];
        const int mat = mesh.matID[t];
        matOnLeft[{a, b}] = matOnLeft[{b, c}] = matOnLeft[{c, a}] = mat;
        const auto &p = mesh.points[a], &q = mesh.points[b], &r = mesh.points[c];
        auto& [count, area] = materials[mat];
        ++count;
        area += 0.5 * std::hypot((q.y - p.y) * (r.z - p.z) - (q.z - p.z) * (r.y - p.y),
                                 (q.z - p.z) * (r.x - p.x) - (q.x - p.x) * (r.z - p.z),
                                 (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x));
    }
    for (const auto& [mat, m] : materials)
        std::cout << "matID " << mat << ": " << m.first << " triangles, area " << m.second << '\n';

    std::map<std::tuple<double, double, double>, int> numberOf; // of the point in the mesh
    for (std::size_t k = 0; k < mesh.points.size(); ++k)
        numberOf[{mesh.points[k].x, mesh.points[k].y, mesh.points[k].z}] = int(k);

    int wrong = 0;
    std::set<std::pair<int, int>> interfaces, boundary;
    for (const adelaide::Segment& s : input.segments) {
        const auto &p = input.points[s.a], &q = input.points[s.b];
        const auto a = numberOf.find({p.x, p.y, p.z}), b = numberOf.find({q.x, q.y, q.z});
        if (a == numberOf.end() || b == numberOf.end()) {
            ++wrong;
            continue;
        }
        const std::pair edge(a->second, b->second), back(b->second, a->second);
        const auto left = matOnLeft.find(edge), right = matOnLeft.find(back),
                   none = matOnLeft.end();
        const auto isWrong = [&](auto side, int mat) { // the segment can leave its material open: 0
            return side == none || (mat != 0 && side->second != mat);
        };
        if (s.side >= 0 && isWrong(left, s.matLeft)) ++wrong;
        if (s.side <= 0 && isWrong(right, s.matRight)) ++wrong;
        (left != none && right != none ? interfaces : boundary).insert(std::min(edge, back));
    }
    for (const auto& [edge, mat] : matOnLeft) {
        const std::pair back(edge.second, edge.first);
        const auto other = matOnLeft.find(back);
        if (other == matOnLeft.end()
                ? !boundary.count(std::min(edge, back))
                : other->second != mat && !interfaces.count(std::min(edge, back)))
            ++wrong;
    }
    std::cout << interfaces.size() << " segments on interfaces, " << boundary.size()
              << " on the boundary, " << wrong << " do not conform\n";
    return wrong == 0;
}
