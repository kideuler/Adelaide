// The flags of this program must not harm the library in it, see CMakeLists.txt.
#include "adelaide/adelaide.hpp"

#include <cstdint>
#include <cstdio>
#include <cstring>

namespace {

bool isBetween(const char* what, std::size_t count, std::size_t least, std::size_t most)
{
    if (count >= least && count <= most) return true;
    std::printf("%zu %s\n", count, what);
    return false;
}

/// Whether this throws an Error.
template <class Run>
bool fails(const Run& run)
{
    try {
        run();
    } catch (const adelaide::Error&) {
        return true;
    }
    std::printf("no error if a coordinate is not a number\n");
    return false;
}

} // namespace

int main()
{
    // Two squares with a strip between them that has no room for points.
    adelaide::Mesh1D boundary;
    boundary.points = {{0, 0}, {1, 0}, {1, 0.5},  {3, 0.5},  {3, 0}, {4, 0},
                       {4, 1}, {3, 1}, {3, 0.55}, {1, 0.55}, {1, 1}, {0, 1}};
    const int n = int(boundary.points.size());
    for (int k = 0; k < n; ++k) boundary.segments.push_back({k, (k + 1) % n});

    // A cube.
    adelaide::Mesh2D surface;
    surface.points = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                      {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
    surface.facets = {{0, 3, 2}, {0, 2, 1}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
                      {1, 2, 6}, {1, 6, 5}, {2, 3, 7}, {2, 7, 6}, {3, 0, 4}, {3, 4, 7}};
    const adelaide::Mesh2D fine = adelaide::splitLongEdges(surface, 0.2);

    if (!isBetween("triangles", adelaide::triangulate(boundary, 0.3).triangles.size(), 40, 80) ||
        !isBetween("tetrahedra", adelaide::tetrahedralize(fine, 0.2).tets.size(), 1000, 2000))
        return 1;

    // Not a number. Only its bits, because here the compiler may drop any double that is not one.
    const std::uint64_t bits = 0x7ff8000000000000;
    std::memcpy(&boundary.points[0].x, &bits, sizeof bits);
    std::memcpy(&surface.points[0].x, &bits, sizeof bits);
    return fails([&] { adelaide::triangulate(boundary, 0.3); }) &&
                   fails([&] { adelaide::tetrahedralize(surface, 0.3); })
               ? 0
               : 1;
}
