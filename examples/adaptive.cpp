// Adaptive refinement: each mesh tells where the next one has to be finer, and where it can be
// coarser, until the error is small enough everywhere.
//   adaptive [tolerance]
#include "conformity.hpp"
#include "vtk.hpp"

#include <adelaide/adelaide.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

namespace {

/// Stands for the result of a simulation. It rises steeply along a circle.
double solution(adelaide::Point3 p) { return std::atan(60 * (std::hypot(p.x, p.y) - 0.7)); }

/// The error if the solution is only known at the corners of a triangle and linear in between.
double errorIn(const adelaide::TriMesh& mesh, const std::array<int, 3>& triangle)
{
    double largest = 0;
    for (int i = 0; i < 3; ++i) {
        const auto &a = mesh.points[triangle[i]], &b = mesh.points[triangle[(i + 1) % 3]];
        const double middle = solution({(a.x + b.x) / 2, (a.y + b.y) / 2});
        largest = std::max(largest, std::abs(middle - (solution(a) + solution(b)) / 2));
    }
    return largest;
}

} // namespace

int main(int argc, char** argv)
try {
    const double tolerance = argc > 1 ? std::stod(argv[1]) : 0.01;

    // A square of two materials.
    adelaide::Mesh1D outline;
    outline.points = {{0, 0}, {0.3, 0}, {1, 0}, {1, 1}, {0.6, 1}, {0, 1}};
    outline.segments = {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {1, 4, 0, 0, 1, 2}};

    const double coarsest = 0.1;
    adelaide::SizeField h = coarsest;
    for (int step = 0; step < 20; ++step) {
        const adelaide::Mesh1D boundary = adelaide::splitLongSegments(outline, h);
        const adelaide::TriMesh mesh = adelaide::triangulate(boundary, h);
        const std::string file = "adaptive" + std::to_string(step) + ".vtk";
        writeVtk(file, mesh);

        // The error grows with the square of h. So this is the h that each triangle needs, with
        // some margin. A point gets the smallest one of the triangles around it.
        std::vector<double> size(mesh.points.size(), coarsest);
        double largest = 0;
        for (const auto& triangle : mesh.triangles) {
            const double error = errorIn(mesh, triangle);
            const double factor = std::clamp(0.7 * std::sqrt(tolerance / error), 0.5, 2.0);
            for (const int v : triangle) size[v] = std::min(size[v], factor * mesh.h[v]);
            largest = std::max(largest, error);
        }
        std::cout << file << ": " << mesh.triangles.size() << " triangles, error " << largest
                  << '\n';
        if (largest <= tolerance) return checkConformity(mesh, boundary) ? 0 : 1;
        h = adelaide::interpolate(mesh, size);
    }
    std::cerr << "the error is still too large\n";
    return 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
