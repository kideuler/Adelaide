// Made-up solids that are hard for meshers of tetrahedra, mostly from Adelaide's own tests:
//
//     made FOLDER > ALL.txt
//
// The program `clean` has to go over ALL.txt, because not all of the random ones are sound.
#include "random_support.hpp"
#include "solid_support.hpp"

#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

using namespace adelaide;
using detail::cross;
using detail::dot;
using detail::norm;

namespace {

std::string folder;

template <class... Values>
std::string text(const char* format, Values... values)
{
    char buffer[100];
    std::snprintf(buffer, sizeof buffer, format, values...);
    return buffer;
}

void save(const Mesh2D& s, const std::string& name)
{
    const std::string path = folder + "/" + name + ".off";
    std::FILE* file = std::fopen(path.c_str(), "w");
    std::fprintf(file, "OFF\n%zu %zu 0\n", s.points.size(), s.facets.size());
    for (const Point3& p : s.points) std::fprintf(file, "%.17g %.17g %.17g\n", p.x, p.y, p.z);
    for (const Facet& f : s.facets) std::fprintf(file, "3 %d %d %d\n", f.a, f.b, f.c);
    std::fclose(file);
    double area = 0;
    for (const Facet& f : s.facets)
        area += 0.5 * norm(cross(s.points[f.b] - s.points[f.a], s.points[f.c] - s.points[f.a]));
    std::printf("hard %s %s %.17g\n", name.c_str(), path.c_str(), std::sqrt(area / (0.433 * 3000)));
}

/// As it is, and turned, so that the points of its planes are a little off.
void saveBoth(const Mesh2D& s, const std::string& name, Random& random)
{
    save(s, name);
    save(turned(s, random, 0), name + "-turned");
}

/// The part with the largest volume.
Mesh2D largest(Mesh2D s)
{
    for (Facet& f : s.facets)
        if (f.side < 0) std::swap(f.b, f.c), f.side = 1;
    std::vector<int> next(s.points.size());
    std::iota(next.begin(), next.end(), 0);
    const std::function<int(int)> root = [&](int v) {
        return next[v] == v ? v : next[v] = root(next[v]);
    };
    for (const Facet& f : s.facets) next[root(f.a)] = next[root(f.b)] = root(f.c);
    std::map<int, double> volumes;
    for (const Facet& f : s.facets)
        volumes[root(f.a)] += dot(s.points[f.a], cross(s.points[f.b], s.points[f.c]));
    const auto best = std::max_element(volumes.begin(), volumes.end(),
                                       [](auto& a, auto& b) { return a.second < b.second; });
    return thinned(s, [&](const Facet& f) { return root(f.a) == best->first; });
}

/// The edge from corner i of facet f to the next one gets a point, at a share of its length.
Mesh2D withPoint(Mesh2D s, int f, int i, double share)
{
    const std::array corners{s.facets[f].a, s.facets[f].b, s.facets[f].c};
    const int a = corners[i], b = corners[(i + 1) % 3], v = int(s.points.size());
    s.points.push_back(s.points[a] + share * (s.points[b] - s.points[a]));
    for (const Facet& q : std::exchange(s.facets, {})) {
        const auto has = [&](int k) { return q.a == k || q.b == k || q.c == k; };
        if (!has(a) || !has(b)) {
            s.facets.push_back(q);
            continue;
        }
        for (const int k : {a, b}) {
            Facet& r = s.facets.emplace_back(q);
            (r.a == k ? r.a : r.b == k ? r.b : r.c) = v;
        }
    }
    return s;
}

/// None of its diagonals is inside.
Mesh2D jessen()
{
    Mesh2D s;
    s.points = {{-2, -1, 0}, {0, -2, -1}, {-1, 0, -2}, {-2, 1, 0}, {0, -2, 1}, {1, 0, -2},
                {2, -1, 0},  {0, 2, -1},  {-1, 0, 2},  {2, 1, 0},  {0, 2, 1},  {1, 0, 2}};
    s.facets = {{0, 2, 1},   {0, 4, 8},  {3, 7, 2},  {3, 8, 10}, {6, 1, 5},  {6, 11, 4}, {9, 5, 7},
                {9, 10, 11}, {3, 2, 0},  {4, 0, 1},  {5, 1, 2},  {3, 0, 8},  {4, 1, 6},  {5, 2, 7},
                {9, 6, 5},   {10, 7, 3}, {11, 8, 4}, {9, 11, 6}, {10, 9, 7}, {11, 10, 8}};
    return s;
}

} // namespace

int main(int, char** argv)
{
    folder = argv[1];
    // Twisted prisms. With 3 sides this is the polyhedron of Schönhardt.
    for (const int n : {3, 4, 5, 6, 8, 12, 20})
        for (const double part : {0.5, 0.9, 0.99})
            save(prism(n, part * PI / n), text("prism-%d-twist-%g", n, part));
    // Blocks with notches from two sides that nearly meet, after Chazelle
    for (const int n : {2, 4, 6, 9})
        for (const double gap : {1e-1, 1e-2, 1e-4})
            save(notchedBlock(n, gap, 0.03), text("notches-%d-gap-%g", n, gap));
    // Plates that are coarse above and fine below
    for (const int m : {1, 5})
        for (const double t : {0.1, 1e-2, 1e-3, 1e-4})
            save(plate(40, m, t), text("plate-40-%d-thickness-%g", m, t));
    // Planes full of needles
    Random random(5);
    for (const int n : {50, 200, 1000}) saveBoth(prism(n, 0), text("fan-%d", n), random);
    for (const int n : {10, 40, 100}) saveBoth(stripBox(n), text("strips-%d", n), random);
    for (const int n : {16, 64, 256}) {
        saveBoth(fork(n, 0.05, 0.1, 0.1, 0), text("fork-%d", n), random);
        save(fork(n, 0.05, 0.1, 0.1, 0.02), text("fork-%d-bent", n));
    }
    // Thin sheets of any shape
    for (int k = 0; k < 40; ++k) {
        Random own(1000 + k);
        save(anySheet(own, 12), text("sheet-%d", k));
    }
    // Tetrahedra of a random mesh that hang together
    for (int k = 0; k < 420; ++k) {
        Random own(2000 + k);
        save(largest(cells(own, 20 + 5 * (k % 20), 1)), text("polyhedron-%d", k));
    }
    save(jessen(), "jessen");
    // Blocks with a point on an edge, very close to one of its ends
    const Mesh2D smooth = splitLongEdges(block(), 0.5);
    for (int k = 0; k < 10; ++k)
        for (const double share : {1e-3, 1e-6}) {
            Random own(3000 + k);
            const int i = own.below(3), f = own.below(int(smooth.facets.size()));
            save(withPoint(smooth, f, i, share), text("needle-%d-%g", k, share));
        }
}
