// The flags of this program must not harm the library in it, see CMakeLists.txt.
#include "adelaide/adelaide.hpp"

#include <cstdio>
#include <limits>

int main()
{
    // Two squares with a strip between them that has no room for points.
    adelaide::Mesh1D boundary;
    boundary.points = {{0, 0}, {1, 0}, {1, 0.5},  {3, 0.5},  {3, 0}, {4, 0},
                       {4, 1}, {3, 1}, {3, 0.55}, {1, 0.55}, {1, 1}, {0, 1}};
    const int n = int(boundary.points.size());
    for (int k = 0; k < n; ++k) boundary.segments.push_back({k, (k + 1) % n});
    const std::size_t triangles = adelaide::triangulate(boundary, 0.3).triangles.size();
    if (triangles < 40 || triangles > 80) {
        std::printf("%zu triangles\n", triangles);
        return 1;
    }
    try {
        adelaide::triangulate(boundary, std::numeric_limits<double>::quiet_NaN());
        std::printf("no error if h is not a number\n");
        return 1;
    } catch (const adelaide::Error&) {
        return 0;
    }
}
