// Tetrahedra for a solid of several materials: a block of resin with coated glass balls and a void.
// They start from the triangles of all surfaces, those between two materials too.
//   composite [h]
#include "vtk.hpp"

#include <adelaide/adelaide.hpp>

#include <cmath>
#include <iostream>
#include <map>

namespace {

enum Material { OUTSIDE, RESIN, COATING, GLASS };

using adelaide::Point3;

/// The surface of a block from the origin to (1, 1, 1). It faces outwards.
adelaide::Mesh2D block()
{
    adelaide::Mesh2D surface;
    surface.points = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                      {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
    constexpr int SIDES[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4},
                                 {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}};
    for (const auto& [a, b, c, d] : SIDES) {
        surface.facets.push_back({a, b, c});
        surface.facets.push_back({a, c, d});
    }
    return surface;
}

/// The surface of a ball. It faces outwards, too.
adelaide::Mesh2D ball(Point3 middle, double r, double h)
{
    const double pi = std::acos(-1.0);
    const auto surface = [=](double u, double v) {
        return Point3{middle.x + r * std::cos(u) * std::cos(v),
                      middle.y + r * std::sin(u) * std::cos(v), middle.z + r * std::sin(v)};
    };
    const adelaide::Patch all{surface, adelaide::rectangle(0, 2 * pi, -pi / 2, pi / 2)};
    return adelaide::triangulate(all, h);
}

/// Adds a surface that has one material behind it and another one in front of it.
void add(adelaide::Mesh2D& all, const adelaide::Mesh2D& surface, Material behind, Material front)
{
    const int first = int(all.points.size());
    const int w = (behind != OUTSIDE) - (front != OUTSIDE); // 0: there is something on both sides
    all.points.insert(all.points.end(), surface.points.begin(), surface.points.end());
    for (const adelaide::Facet& f : surface.facets)
        all.facets.push_back({first + f.a, first + f.b, first + f.c, f.face, w, behind, front});
}

/// The volume of a tetrahedron. Positive if a, b, c run counter-clockwise seen from d.
double volume(Point3 a, Point3 b, Point3 c, Point3 d)
{
    const Point3 p{a.x - d.x, a.y - d.y, a.z - d.z}, q{b.x - d.x, b.y - d.y, b.z - d.z},
        r{c.x - d.x, c.y - d.y, c.z - d.z};
    return (p.x * (q.z * r.y - q.y * r.z) + p.y * (q.x * r.z - q.z * r.x) +
            p.z * (q.y * r.x - q.x * r.y)) /
           6;
}

/// Whether the tetrahedra of every material fill exactly the space between its surfaces.
bool checkVolumes(const adelaide::TetMesh& mesh, const adelaide::Mesh2D& surface)
{
    std::map<int, double> filled, enclosed;
    for (std::size_t t = 0; t < mesh.tets.size(); ++t) {
        const auto [a, b, c, d] = mesh.tets[t];
        const double part = volume(mesh.points[a], mesh.points[b], mesh.points[c], mesh.points[d]);
        if (!(part > 0)) return false;
        filled[mesh.matID[t]] += part;
    }
    for (const adelaide::Facet& f : surface.facets) {
        const auto& p = surface.points;
        const double part = volume(p[f.c], p[f.b], p[f.a], {});
        enclosed[f.matBehind] += part;
        enclosed[f.matFront] -= part;
    }
    bool isRight = true;
    for (const auto& [mat, all] : filled) {
        std::cout << "matID " << mat << ": volume " << all << '\n';
        isRight = isRight && std::abs(all - enclosed[mat]) < 1e-9;
    }
    return isRight;
}

} // namespace

int main(int argc, char** argv)
try {
    const double h = argc > 1 ? std::stod(argv[1]) : 0.07;

    adelaide::Mesh2D surface;
    add(surface, adelaide::splitLongEdges(block(), h), RESIN, OUTSIDE);
    for (const Point3 middle : {Point3{0.3, 0.3, 0.3}, {0.72, 0.7, 0.32}, {0.32, 0.68, 0.72}}) {
        add(surface, ball(middle, 0.23, h), COATING, RESIN);
        add(surface, ball(middle, 0.2, h), GLASS, COATING);
    }
    add(surface, ball({0.7, 0.3, 0.7}, 0.2, h), OUTSIDE, RESIN);

    const adelaide::TetMesh mesh = adelaide::tetrahedralize(surface, h);
    writeVtk("composite.vtk", mesh);
    std::cout << mesh.tets.size() << " tetrahedra written to composite.vtk\n";
    return checkVolumes(mesh, surface) ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
