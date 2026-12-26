// Surfaces that are given as functions: a steel tank with two copper domes and a round window.
//   tank [h]
#include "conformity.hpp"
#include "vtk.hpp"

#include <algorithm>
#include <iostream>

namespace {

enum Material { STEEL = 1, COPPER, GLASS };

const double PI = std::acos(-1.0), LENGTH = 3;

adelaide::Point3 wall(double u, double v) { return {std::cos(u), std::sin(u), v}; }

/// Half an ellipsoid. The rim is at v = 0, and at v = 90 degrees all u are in one point.
adelaide::Surface dome(double z, double height)
{
    return [=](double u, double v) {
        return adelaide::Point3{std::cos(u) * std::cos(v), std::sin(u) * std::cos(v),
                                z + height * std::sin(v)};
    };
}

/// The wall in the (u, v) plane, with a circle in it that has glass on its left and steel on its
/// right.
adelaide::Mesh1D wallWithWindow()
{
    adelaide::Mesh1D boundary = adelaide::rectangle(0, 2 * PI, 0, LENGTH);
    constexpr int SEGMENTS = 100;
    for (int k = 0; k < SEGMENTS; ++k) {
        const double angle = 2 * PI * k / SEGMENTS;
        boundary.points.push_back({PI + 0.6 * std::cos(angle), 1.8 + 0.6 * std::sin(angle)});
        boundary.segments.push_back({4 + k, 4 + (k + 1) % SEGMENTS, 5, 0, GLASS, STEEL});
    }
    return boundary;
}

/// Whether every edge has a triangle on both sides, so that there is no hole anywhere.
bool isClosed(const adelaide::TriMesh& mesh)
{
    std::set<std::pair<int, int>> edges;
    for (const auto& [a, b, c] : mesh.triangles) edges.insert({{a, b}, {b, c}, {c, a}});
    return std::all_of(edges.begin(), edges.end(),
                       [&](const auto& e) { return edges.count({e.second, e.first}) == 1; });
}

} // namespace

int main(int argc, char** argv)
try {
    const double coarse = argc > 1 ? std::stod(argv[1]) : 0.2;
    const auto h = [=](adelaide::Point3 p) { // small at the window
        const adelaide::Point3 center = wall(PI, 1.8);
        const double away = std::hypot(p.x - center.x, p.y - center.y, p.z - center.z);
        return std::min(coarse, 0.2 * coarse + 0.3 * std::max(away - 0.6, 0.0));
    };

    // The sides that meet in space are joined, so this is one closed mesh. The triangles face
    // outwards because the boundaries run counter-clockwise, seen from there.
    const adelaide::TriMesh mesh = adelaide::triangulate(
        {{wall, wallWithWindow(), STEEL},
         {dome(LENGTH, 0.5), adelaide::rectangle(0, 2 * PI, 0, PI / 2), COPPER},
         {dome(0, 0.5), adelaide::rectangle(0, 2 * PI, -PI / 2, 0), COPPER}},
        h);
    writeVtk("tank.vtk", mesh);
    std::cout << mesh.triangles.size() << " triangles written to tank.vtk\n";

    const bool isConforming = checkConformity(mesh, {mesh.points, mesh.segments});
    std::cout << (isClosed(mesh) ? "closed\n" : "not closed\n");
    return isConforming && isClosed(mesh) ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
