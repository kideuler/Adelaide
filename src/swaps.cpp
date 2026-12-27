#include "swaps.hpp"

#include <algorithm>
#include <cmath>

namespace adelaide::detail {

double quality(Point3 a, Point3 b, Point3 c, Point3 d)
{
    const Point3 u = b - a, v = c - a, w = d - a;
    // Twice the area of each face, with the normals pointing inwards. Together they are zero.
    const Point3 atB = cross(v, w), atC = cross(w, u), atD = cross(u, v),
                 atA = -1.0 * (atB + atC + atD);
    const double volume = dot(u, atB);
    if (!(volume > 0)) return 0;
    const double a2 = 1 / dot(atA, atA), b2 = 1 / dot(atB, atB), c2 = 1 / dot(atC, atC),
                 d2 = 1 / dot(atD, atD);
    // The faces opposite two corners meet in the edge between the other two.
    const auto sine = [](double x, double y, Point3 n, Point3 m, Point3 edge) {
        const double s = x * y * dot(edge, edge);
        return dot(n, m) > 0 ? 0.5 * s : s;
    };
    const double least = std::min({sine(a2, b2, atA, atB, w - v), sine(a2, c2, atA, atC, w - u),
                                   sine(a2, d2, atA, atD, v - u), sine(b2, c2, atB, atC, w),
                                   sine(b2, d2, atB, atD, v), sine(c2, d2, atC, atD, u)});
    const double q = volume * least * volume;
    return q <= 1 ? q : 0; // else a face is so thin that the numbers are not finite
}

double fullness(Point3 a, Point3 b, Point3 c, Point3 d)
{
    const Point3 u = b - a, v = c - a, w = d - a;
    const double square = (dot(u, u) + dot(v, v) + dot(w, w) + dot(v - u, v - u) +
                           dot(w - u, w - u) + dot(w - v, w - v)) /
                          6;
    if (!(square > 0)) return 0;
    return 1.41421356237309504880 * dot(u, cross(v, w)) / (square * std::sqrt(square));
}

FaceSwap::FaceSwap(const Tets& mesh, int t, int i)
{
    const Link link = mesh.T[t].n[i];
    if (link.isLocked()) return;
    const auto [x, y, z] = mesh.T[t].face(i);
    const int p = mesh.T[t].v[i], q = mesh.T[link.tet()].v[link.face()];
    old = {t, link.tet()};
    fresh = {{x, y, q, p}, {y, z, q, p}, {z, x, q, p}};
}

bool swapBad(Tets& mesh, int t)
{
    const auto worse = [](double x, double y) { return std::max(x, y); };
    const auto none = [](int, int) { return 0.0; };
    static thread_local Tets::Ring ring;
    const Tets::Corners c = mesh.T[t].v;
    for (const auto& [i, j] : EDGE) {
        const int a = c[i], b = c[j];
        mesh.ring(a, b, t, ring, LARGEST_RING);
        if (!ring.isClosed || ring.isLocked) continue;
        double now = 1;
        for (const int u : ring.tets) now = std::min(now, quality(mesh, mesh.T[u].v));
        const auto triangle = [&](int p, int q, int s) {
            return 1 - std::min(quality(mesh, {p, q, s, b}), quality(mesh, {p, s, q, a}));
        };
        if (removeEdge(mesh, a, b, t, 1 - now - 1e-6, triangle, none, worse)) return true;
    }
    for (int i = 0; i < 4; ++i) {
        const FaceSwap swap(mesh, t, i);
        if (!swap.isPossible()) continue;
        const double now = std::min(quality(mesh, c), quality(mesh, mesh.T[swap.old[1]].v));
        double then = 1;
        for (const Tets::Corners& k : swap.fresh) then = std::min(then, quality(mesh, k));
        if (then > now + 1e-6 && mesh.replace(swap.old, swap.fresh)) return true;
    }
    return false;
}

void shellOf(Tets& mesh, int v, Shell& shell)
{
    shell.tets = mesh.star(v);
    shell.faces.clear();
    for (const int t : shell.tets) shell.faces.push_back(mesh.T[t].face(mesh.T[t].indexOf(v)));
}

std::vector<int> cornersOf(const std::vector<Tets::Face>& faces)
{
    std::vector<int> corners;
    for (const Tets::Face& f : faces) corners.insert(corners.end(), f.begin(), f.end());
    std::sort(corners.begin(), corners.end());
    corners.erase(std::unique(corners.begin(), corners.end()), corners.end());
    return corners;
}

bool seesAll(const Tets& mesh, const std::vector<Tets::Face>& faces, int v)
{
    for (const Tets::Face& f : faces)
        if (f[0] != v && f[1] != v && f[2] != v && mesh.orient(f, v) <= 0) return false;
    return true;
}

Corner bestCorner(const Tets& mesh, const std::vector<Tets::Face>& faces, Measure measure,
                  double least)
{
    static thread_local std::vector<int> corners;
    static thread_local std::vector<Tets::Face> order;
    corners.clear();
    for (const Tets::Face& f : faces) corners.insert(corners.end(), f.begin(), f.end());
    std::sort(corners.begin(), corners.end());
    corners.erase(std::unique(corners.begin(), corners.end()), corners.end());
    order = faces;
    Corner best;
    for (const int v : corners) {
        double worst = 1;
        for (std::size_t k = 0; k < order.size() && worst > least; ++k) {
            const Tets::Face f = order[k];
            if (f[0] == v || f[1] == v || f[2] == v) continue;
            worst =
                std::min(worst, measure(mesh.at(f[0]), mesh.at(f[1]), mesh.at(f[2]), mesh.at(v)));
            // A face that rules one corner out often does so for the next one, too.
            if (worst <= least) std::swap(order[k], order[k / 2]);
        }
        if (!(worst > least) || !seesAll(mesh, faces, v)) continue;
        best = {worst, v};
        least = worst;
    }
    return best;
}

void joinTo(int v, const std::vector<Tets::Face>& faces, std::vector<Tets::Corners>& fresh)
{
    fresh.clear();
    for (const Tets::Face& f : faces)
        if (f[0] != v && f[1] != v && f[2] != v) fresh.push_back({f[0], f[1], f[2], v});
}

} // namespace adelaide::detail
