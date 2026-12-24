// Meshes a square with a round hole that is given as a 1D mesh.
//   mesh1d [h]
#include "obj.hpp"

#include <adelaide/adelaide.hpp>

#include <cmath>
#include <iostream>

int main(int argc, char** argv)
try {
    const double h = argc > 1 ? std::stod(argv[1]) : 0.1;

    adelaide::Mesh1D boundary;
    boundary.points = {{0, 0}, {2, 0}, {2, 2}, {0, 2}};
    boundary.segments = {{0, 1}, {1, 2}, {2, 3}, {3, 0}}; // the domain is on the left
    boundary = adelaide::splitLongSegments(boundary, h);

    const int first = int(boundary.points.size()), n = int(std::ceil(3.1416 / h));
    for (int k = 0; k < n; ++k) {
        const double angle = -2 * 3.14159265358979 * k / n; // clockwise: a hole
        boundary.points.push_back({1 + 0.5 * std::cos(angle), 1 + 0.5 * std::sin(angle)});
        boundary.segments.push_back({first + k, first + (k + 1) % n});
    }

    const adelaide::TriMesh mesh = adelaide::triangulate(boundary, h);
    ObjFile("mesh1d.obj").add(mesh);
    std::cout << mesh.triangles.size() << " triangles written to mesh1d.obj\n";
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
