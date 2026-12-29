// Several materials in a 1D mesh, first way: interfaces are lines inside the domain.
// Two wavy layers with coated fibres and a hole.
//   interfaces [h]
#include "conformity.hpp"
#include "vtk.hpp"

#include <adelaide/adelaide.hpp>

#include <cmath>
#include <iostream>

namespace {

enum Material { SUBSTRATE = 1, MATRIX, COATING, FIBRE };

/// Adds a circle of segments that are at most h long. It runs counter-clockwise, so the inside
/// is on the left.
void addCircle(adelaide::Mesh1D& mesh, double x, double y, double r, double h, int side, int inside,
               int outside)
{
    const int first = int(mesh.points.size()), n = int(std::ceil(6.2832 * r / h));
    for (int k = 0; k < n; ++k) {
        const double angle = 2 * 3.14159265358979 * k / n;
        mesh.points.push_back({x + r * std::cos(angle), y + r * std::sin(angle)});
        mesh.segments.push_back({first + k, first + (k + 1) % n, 0, side, inside, outside});
    }
}

} // namespace

int main(int argc, char** argv)
try {
    const double h = argc > 1 ? std::stod(argv[1]) : 0.05;

    // The outline has a point where the interface between the layers starts, and one where it ends.
    adelaide::Mesh1D boundary;
    boundary.points = {{0, 0}, {4, 0}, {4, 0.6}, {4, 2}, {0, 2}, {0, 0.6}};
    boundary.segments = {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}};

    int last = 5;
    const int n = int(std::ceil(4.5 / h));
    for (int k = 1; k <= n; ++k) { // from left to right, so the upper layer is on the left
        const double x = 4.0 * k / n;
        const int next = k < n ? int(boundary.points.size()) : 2;
        if (k < n) boundary.points.push_back({x, 0.6 + 0.15 * std::sin(3.14159265358979 * x)});
        boundary.segments.push_back({last, next, 0, 0, MATRIX, SUBSTRATE});
        last = next;
    }
    for (const double x : {0.6, 2.0, 3.4}) {
        addCircle(boundary, x, 1.35, 0.42, h, 0, COATING, MATRIX);
        addCircle(boundary, x, 1.35, 0.36, h, 0, FIBRE, COATING);
    }
    addCircle(boundary, 2.5, 0.35, 0.2, h, -1, 0, 0); // -1: the domain is on the right

    boundary = adelaide::splitLongSegments(boundary, h);
    const adelaide::TriMesh mesh = adelaide::triangulate(boundary, h);
    writeVtk("interfaces.vtk", mesh);
    std::cout << mesh.triangles.size() << " triangles written to interfaces.vtk\n";
    return checkConformity(mesh, boundary) ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
