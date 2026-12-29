// Makes the surface of a solid finer (docs/algorithm.md, section 12).
#include "environment.hpp"
#include "index.hpp"
#include "sizes.hpp"
#include "skin.hpp"
#include "stop.hpp"
#include "triangulate.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>
#include <utility>

namespace adelaide {

namespace {

using namespace detail;

std::vector<std::array<Point3, 3>> trianglesOf(const Skin& skin)
{
    std::vector<std::array<Point3, 3>> triangles;
    for (const Facet& f : skin.facets)
        triangles.push_back({skin.points[f.a], skin.points[f.b], skin.points[f.c]});
    return triangles;
}

/// Cuts the edges into pieces, and then fills each facet with triangles that fit to the pieces.
///
/// Facets with the same corners get the same triangles, and in another surface too if h is the
/// same. So the surfaces of solids that touch each other still fit together.
class Refiner {
public:
    /// Adds the places to `surprises` from which h grows much faster than it seemed.
    Refiner(const Skin& skin, const Sizes& sizes, std::vector<Sample>& surprises)
        : skin_(skin), sizes_(sizes), fine_{skin.points, skin.source, {}, {}}
    {
        cutEdges(surprises);
        Table<3> facetAt;
        std::vector<std::array<std::size_t, 2>> parts(skin.facets.size());
        for (std::size_t g = 0; g < skin.facets.size(); ++g) {
            Facet f = skin.facets[g];
            const auto add = [&] {
                fine_.facets.push_back(f);
                fine_.given.push_back(skin.given[g]);
            };
            std::array<int, 3> corners{f.a, f.b, f.c};
            if (!isCut(corners)) {
                add();
                continue;
            }
            std::sort(corners.begin(), corners.end(),
                      [&](int u, int v) { return before(skin.points[u], skin.points[v]); });
            const auto [a, b, c] = corners;
            const bool isTurned = (f.a == a ? f.b : f.b == a ? f.c : f.a) == c;
            int first = facetAt[sorted(corners)]; // with these corners
            if (first == NONE) {
                facetAt.add(sorted(corners), first = int(g));
                parts[g][0] = parts_.size();
                refine(a, b, c);
                parts[g][1] = parts_.size();
            }
            for (std::size_t k = parts[first][0]; k < parts[first][1]; ++k) {
                std::tie(f.a, f.b, f.c) = std::tie(parts_[k][0], parts_[k][1], parts_[k][2]);
                if (isTurned) std::swap(f.b, f.c);
                add();
            }
        }
    }

    Skin&& result() { return std::move(fine_); }

private:
    /// The points of a side in the order in which they follow each other, with both ends.
    using Side = std::vector<int>;

    void cutEdges(std::vector<Sample>& surprises)
    {
        Mesh1D edges{skin_.points, {}}, pieces;
        for (std::size_t g = 0; g < skin_.facets.size(); ++g) {
            const Facet& f = skin_.facets[g];
            for (const auto& [u, v] : {std::pair(f.a, f.b), {f.b, f.c}, {f.c, f.a}})
                if (edgeAt_[sorted(u, v)] == NONE) {
                    edgeAt_.add(sorted(u, v), int(edges.segments.size()));
                    edges.segments.push_back({u, v, skin_.given[g]});
                }
        }
        try {
            pieces = cutSegments(edges, sizes_, surprises);
        } catch (const Error& e) {
            throw Error(e.code(), e.what(), {}, {}, e.edges());
        }
        fine_.points = pieces.points;
        fine_.source.resize(fine_.points.size(), NONE);
        auto piece = pieces.segments.begin();
        for (const Segment& s : edges.segments) {
            Side& edge = edges_.emplace_back(1, s.a);
            while (edge.back() != s.b) edge.push_back(piece++->b);
        }
    }

    const Side& edge(int a, int b) const { return edges_[edgeAt_[sorted(a, b)]]; }

    bool isCut(const std::array<int, 3>& corners) const
    {
        const auto [a, b, c] = corners;
        return std::max({edge(a, b).size(), edge(b, c).size(), edge(c, a).size()}) > 2;
    }

    Side side(int a, int b) const
    {
        Side points = edge(a, b);
        if (points.front() != a) std::reverse(points.begin(), points.end());
        return points;
    }

    /// Adds the parts of the triangle between these points.
    void refine(int a, int b, int c)
    {
        const Side ab = side(a, b), bc = side(b, c), ca = side(c, a);
        if (fill({ab, bc, ca})) return;
        // The side with the most points must be the first.
        if (ab.size() >= std::max(bc.size(), ca.size()))
            join(ab, bc, ca);
        else if (bc.size() >= ca.size())
            join(bc, ca, ab);
        else
            join(ca, ab, bc);
    }

    /// Fills the triangle between these sides with others that have the right size. Returns false
    /// if they would not fit to the sides, because it is too thin for that.
    bool fill(const std::array<Side, 3>& sides)
    {
        Mesh1D boundary;
        std::vector<int> index;
        for (const Side& side : sides)
            for (std::size_t k = 0; k + 1 < side.size(); ++k) {
                index.push_back(side[k]);
                boundary.points.push_back(fine_.points[side[k]]);
            }
        const int n = int(index.size());
        double sum = 0, density = 0;
        for (int k = 0; k < n; ++k) {
            boundary.segments.push_back({k, (k + 1) % n});
            const double h = sizes_(boundary.points[k]);
            sum += h;
            density += 1 / h;
        }
        const Point3 p = fine_.points[sides[0][0]], q = fine_.points[sides[1][0]],
                     r = fine_.points[sides[2][0]];
        const double area = 0.5 * norm(cross(q - p, r - p));
        Options options;
        options.planeTolerance = std::numeric_limits<double>::infinity();
        TriMesh mesh;
        try {
            mesh = triangulate(boundary, sizes_, options, {},
                               countTriangles(area, std::sqrt(sum / density)));
        } catch (const Error& e) {
            if (isFinal(e)) throw;
            return false;
        }
        const auto isSide = [&](const Segment& s) {
            const int from = mesh.source[s.a], to = mesh.source[s.b];
            return from != NONE && to == (from + 1) % n;
        };
        if (int(mesh.segments.size()) != n ||
            !std::all_of(mesh.segments.begin(), mesh.segments.end(), isSide))
            return false;
        std::vector<int> vertex;
        for (std::size_t k = 0; k < mesh.points.size(); ++k) {
            vertex.push_back(mesh.source[k] != NONE ? index[mesh.source[k]]
                                                    : int(fine_.points.size()));
            if (mesh.source[k] != NONE) continue;
            fine_.points.push_back(mesh.points[k]);
            fine_.source.push_back(NONE);
        }
        for (const auto& [u, v, x] : mesh.triangles)
            parts_.push_back({vertex[u], vertex[v], vertex[x]});
        return true;
    }

    /// Joins the points of one side, which has some between its ends, to those of the other two.
    void join(const Side& ab, const Side& bc, const Side& ca)
    {
        Side over(ca.rbegin(), ca.rend());
        over.insert(over.end(), bc.rbegin() + 1, bc.rend());
        const auto length = [&](int u, int v) { return norm(fine_.points[u] - fine_.points[v]); };
        parts_.push_back({ab[0], ab[1], over[1]});
        std::size_t i = 1, j = 1;
        while (i + 2 < ab.size() || j + 2 < over.size()) {
            const bool isNext =
                j + 2 >= over.size() ||
                (i + 2 < ab.size() && length(ab[i + 1], over[j]) < length(ab[i], over[j + 1]));
            if (isNext) {
                parts_.push_back({ab[i], ab[i + 1], over[j]});
                ++i;
            } else {
                parts_.push_back({ab[i], over[j + 1], over[j]});
                ++j;
            }
        }
        parts_.push_back({ab[i], ab[i + 1], over[j]});
    }

    const Skin& skin_;
    const Sizes& sizes_;
    Skin fine_;
    Table<2> edgeAt_;
    std::vector<Side> edges_;
    std::vector<std::array<int, 3>> parts_; // of all facets with different corners
};

} // namespace

Mesh2D splitLongEdges(const Mesh2D& surface, const SizeField& h, const Options& options)
{
    const PlainArithmetic plain;
    const StopGuard guard(options.shouldStop);
    validate(surface);
    const Skin skin = tidied(surface);
    Sizes sizes(h, trianglesOf(skin));
    double largest = 0, area = 0;
    for (const Point3& p : skin.points)
        largest = std::max({largest, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
    for (const auto& [a, b, c] : trianglesOf(skin)) area += 0.5 * norm(cross(b - a, c - a));
    if (sizes.isUniform()) requireExact(largest, sizes({}));

    Skin fine;
    for (int round = 0;; ++round) {
        requireFew(sizes.isUniform() ? countTriangles(area, sizes({})) : sizes.expected());
        std::vector<Sample> surprises;
        fine = Refiner(skin, sizes, surprises).result();
        if (sizes.isUniform() || round == MOST_ROUNDS) break;
        const bool isSurprised = !surprises.empty();
        // Now h may turn out to be smaller somewhere.
        if (!sizes.lookAgain(trianglesOf(fine), std::move(surprises)) && !isSurprised) break;
    }

    Mesh2D out{surface.points, {}};
    std::vector<int> index;
    for (std::size_t v = 0; v < fine.points.size(); ++v) {
        index.push_back(fine.source[v] == NONE ? int(out.points.size()) : fine.source[v]);
        if (fine.source[v] == NONE) out.points.push_back(fine.points[v]);
    }
    for (Facet f : fine.facets) {
        f.a = index[f.a];
        f.b = index[f.b];
        f.c = index[f.c];
        out.facets.push_back(f);
    }
    return out;
}

} // namespace adelaide
