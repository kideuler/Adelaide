// Several materials in a 1D mesh, second way: every region is a closed loop of its own.
// Grains of three phases that meet in triple points.
//   grains [h]
#include "conformity.hpp"
#include "vtk.hpp"

#include <adelaide/adelaide.hpp>

#include <iostream>
#include <map>
#include <random>
#include <vector>

int main(int argc, char** argv)
try {
    const double h = argc > 1 ? std::stod(argv[1]) : 0.1;
    constexpr int ROWS = 5, COLUMNS = 8;

    // Bricks, each row shifted by half a brick, whose corners are moved a little. A corner has a
    // number (x, y), and all grains around it use the same point.
    adelaide::Mesh1D boundary;
    std::mt19937 random(7);
    std::uniform_real_distribution<double> shift(-0.13, 0.13);
    std::map<std::pair<int, int>, int> corners;
    const auto corner = [&](int x, int y) {
        const auto [it, isNew] = corners.emplace(std::pair(x, y), int(boundary.points.size()));
        if (isNew) {
            const bool isFree = x > 0 && x < 2 * COLUMNS && y > 0 && y < ROWS;
            const double up = (x + y) % 2 ? -0.12 : 0.12; // makes the bricks hexagons
            boundary.points.push_back({0.5 * x + (isFree ? shift(random) : 0),
                                       0.9 * y + (isFree ? up + shift(random) : 0)});
        }
        return it->second;
    };
    for (int y = 0; y < ROWS; ++y)
        for (int left = -(y % 2); left < 2 * COLUMNS; left += 2) {
            std::vector<int> loop; // counter-clockwise
            for (int x = left; x <= left + 2; ++x)
                if (x >= 0 && x <= 2 * COLUMNS) loop.push_back(corner(x, y));
            for (int x = left + 2; x >= left; --x)
                if (x >= 0 && x <= 2 * COLUMNS) loop.push_back(corner(x, y + 1));
            const int phase = 1 + (left + 3 * (y % 2)) / 2 % 3; // neighbours differ
            for (std::size_t k = 0; k < loop.size(); ++k)
                boundary.segments.push_back({loop[k], loop[(k + 1) % loop.size()], 0, 1, phase});
        }

    // Two grains use the segment between them, in opposite directions. It gets the same points.
    boundary = adelaide::splitLongSegments(boundary, h);
    const adelaide::TriMesh mesh = adelaide::triangulate(boundary, h);
    writeVtk("grains.vtk", mesh);
    std::cout << mesh.triangles.size() << " triangles written to grains.vtk\n";
    return checkConformity(mesh, boundary) ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
