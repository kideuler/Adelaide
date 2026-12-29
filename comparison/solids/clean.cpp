// Only solids with a sound surface can be meshed, whoever does it. This passes those lines of
// SOLIDS.txt on whose surface is closed and does not cross itself, by the exact tests of CGAL:
//
//     clean < ALL.txt > SOLIDS.txt
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Polygon_mesh_processing/polygon_soup_to_polygon_mesh.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/Surface_mesh.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using Point = CGAL::Exact_predicates_inexact_constructions_kernel::Point_3;
namespace PMP = CGAL::Polygon_mesh_processing;

bool isClean(const std::string& path)
{
    std::ifstream file(path);
    std::string word;
    std::size_t n = 0, m = 0, zero = 0;
    file >> word >> n >> m >> zero;
    std::vector<Point> points;
    std::vector<std::vector<std::size_t>> triangles;
    for (std::size_t i = 0; i < n; ++i) {
        std::string x, y, z; // stod reads all digits
        file >> x >> y >> z;
        points.emplace_back(std::stod(x), std::stod(y), std::stod(z));
    }
    for (std::size_t i = 0; i < m; ++i) {
        std::size_t three, a, b, c;
        file >> three >> a >> b >> c;
        if (CGAL::collinear(points[a], points[b], points[c])) return false;
        triangles.push_back({a, b, c});
    }
    if (!file || m == 0 || !PMP::is_polygon_soup_a_polygon_mesh(triangles)) return false;
    CGAL::Surface_mesh<Point> mesh;
    PMP::polygon_soup_to_polygon_mesh(points, triangles, mesh);
    return CGAL::is_closed(mesh) && !PMP::does_self_intersect(mesh);
}

int main()
{
    std::string line, set, name, path;
    while (std::getline(std::cin, line))
        if (std::istringstream(line) >> set >> name >> path && isClean(path))
            std::cout << line << std::endl;
}
