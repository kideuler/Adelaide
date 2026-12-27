// The surface of a solid in, tetrahedra out (docs/algorithm.md, section 12).
#include "crossings.hpp"
#include "environment.hpp"
#include "front3.hpp"
#include "improve.hpp"
#include "recover.hpp"
#include "regions.hpp"
#include "sizes.hpp"
#include "tets.hpp"
#include "triangulate.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <string>
#include <utility>

namespace adelaide {

Mesh2D::Mesh2D(const TriMesh& mesh) : points(mesh.points)
{
    facets.reserve(mesh.triangles.size());
    for (std::size_t k = 0; k < mesh.triangles.size(); ++k) {
        const auto& [a, b, c] = mesh.triangles[k];
        facets.push_back({a, b, c, k < mesh.matID.size() ? mesh.matID[k] : 0});
    }
}

namespace {

using namespace detail;
using Corners = std::array<int, 3>;

constexpr int MOST_TRIES = 20;       // with other random numbers each time
constexpr int MOST_CROSSINGS = 1000; // to be found

std::string describe(const Mesh2D& surface, int k)
{
    const Point3 p = surface.points[k];
    char text[120];
    std::snprintf(text, sizeof text, "point %d (%.6g, %.6g, %.6g)", k, p.x, p.y, p.z);
    return text;
}

std::string name(const Mesh2D& surface, int k)
{
    const Facet& f = surface.facets[k];
    return "triangle " + std::to_string(k) + " (" + std::to_string(f.a) + "-" +
           std::to_string(f.b) + "-" + std::to_string(f.c) + ", face " + std::to_string(f.face) +
           ")";
}

/// Throws InvalidInput if a number is not finite, or if a facet refers to no point.
void validate(const Mesh2D& surface)
{
    const auto fail = [](const std::string& what) { throw Error(ErrorCode::InvalidInput, what); };
    if (surface.facets.empty()) fail("the surface has no facets");
    const int n = int(surface.points.size());
    for (int k = 0; k < n; ++k) {
        const Point3 p = surface.points[k];
        for (const double x : {p.x, p.y, p.z})
            if (!(std::abs(x) <= HUGE_LENGTH))
                fail(describe(surface, k) + " has a coordinate that is not a number up to 1e30");
    }
    for (std::size_t k = 0; k < surface.facets.size(); ++k) {
        const Facet& f = surface.facets[k];
        for (const int v : {f.a, f.b, f.c})
            if (v < 0 || v >= n)
                fail("facet " + std::to_string(k) + " refers to a point that does not exist");
        if (f.w < -1 || f.w > 1) fail("facet " + std::to_string(k) + " has w outside -1..1");
    }
}

/// A surface with each point and each triangle only once.
struct Skin {
    std::vector<Point3> points;
    std::vector<int> source; ///< the number of each point in the surface that was given
    std::vector<Facet> facets;
    std::vector<int> given; ///< the number of each facet there
};

/// Two facets with the same corners become one.
void merge(const Mesh2D& surface, Facet& f, Facet other, int g, int k, Interior rule)
{
    const bool isAlike = f.b == (other.a == f.a ? other.b : other.b == f.a ? other.c : other.a);
    if (!isAlike) {
        std::swap(other.matBehind, other.matFront);
        other.w = -other.w;
    }
    f.w = rule == Interior::EvenOdd ? (f.w ^ other.w) & 1 : f.w + other.w;
    if (f.w < -1 || f.w > 1)
        throw Error(ErrorCode::WrongLoops,
                    name(surface, g) + " and " + name(surface, k) +
                        " are the same and face the same way",
                    {}, {g, k});
    for (int Facet::*const mat : {&Facet::matBehind, &Facet::matFront}) {
        if (f.*mat != 0 && other.*mat != 0 && f.*mat != other.*mat)
            throw Error(ErrorCode::WrongMaterials,
                        name(surface, g) + " and " + name(surface, k) +
                            " are the same but name different materials on the same side",
                        {}, {g, k});
        if (f.*mat == 0) f.*mat = other.*mat;
    }
}

Skin skinOf(const Mesh2D& surface, Interior rule)
{
    double largest = 0;
    for (const Point3& p : surface.points)
        largest = std::max({largest, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
    double least = HUGE_LENGTH; // of the longest edges of all triangles that are not just a point
    for (const Facet& f : surface.facets) {
        const Point3 a = surface.points[f.a], b = surface.points[f.b], c = surface.points[f.c];
        const double longest = std::max({norm(b - a), norm(c - b), norm(a - c)});
        if (longest > 1e-12 * largest) least = std::min(least, longest);
    }
    const std::vector<int> first = weld(surface.points, samePlace(largest, least));

    Skin skin;
    std::vector<int> index(surface.points.size(), NONE);
    for (int k = 0; k < int(first.size()); ++k)
        if (first[k] == k) {
            index[k] = int(skin.points.size());
            skin.points.push_back(surface.points[k]);
            skin.source.push_back(k);
        }
    Table<3> known;
    known.reserve(surface.facets.size());
    for (int k = 0; k < int(surface.facets.size()); ++k) {
        Facet f = surface.facets[k];
        f.a = index[first[f.a]];
        f.b = index[first[f.b]];
        f.c = index[first[f.c]];
        if (f.a == f.b || f.b == f.c || f.c == f.a) continue; // it has no area, so nothing is lost
        if (isFlat(skin.points[f.a], skin.points[f.b], skin.points[f.c]))
            throw Error(ErrorCode::InvalidInput,
                        name(surface, k) + " is flat: its corners are in one line", {}, {k});
        const int g = known.add(sorted({f.a, f.b, f.c}), int(skin.facets.size()));
        if (g < int(skin.facets.size())) {
            merge(surface, skin.facets[g], f, skin.given[g], k, rule);
            continue;
        }
        skin.facets.push_back(f);
        skin.given.push_back(k);
    }
    if (skin.facets.empty())
        throw Error(ErrorCode::WrongLoops, "the facets do not enclose a solid");
    return skin;
}

/// Throws OpenBoundary if the facets do not form closed surfaces.
void requireClosed(const Mesh2D& surface, const Skin& skin, Interior rule)
{
    struct Edge {
        int a, b, facet, balance = 0;
    };
    std::vector<Edge> edges;
    Table<2> at;
    at.reserve(skin.facets.size() * 3 / 2);
    for (std::size_t g = 0; g < skin.facets.size(); ++g) {
        const Facet& f = skin.facets[g];
        for (const auto& [a, b] : {std::pair(f.a, f.b), std::pair(f.b, f.c), std::pair(f.c, f.a)}) {
            const int e = at.add(sorted(a, b), int(edges.size()));
            if (e == int(edges.size())) edges.push_back({a, b, skin.given[g]});
            edges[e].balance += edges[e].a == a ? f.w : -f.w;
        }
    }
    for (const Edge& e : edges) {
        if (rule == Interior::EvenOdd ? e.balance % 2 == 0 : e.balance == 0) continue;
        std::string what = "the surface is not closed at the edge from " +
                           describe(surface, skin.source[e.a]) + " to " +
                           describe(surface, skin.source[e.b]);
        if (rule == Interior::Left && e.balance % 2 == 0)
            what += ", or its triangles change direction there (then use Interior::EvenOdd)";
        throw Error(ErrorCode::OpenBoundary, what, {}, {e.facet});
    }
}

/// Throws Crossing if facets meet anywhere else than at common corners and edges.
void requireNoCrossings(const Mesh2D& surface, const Skin& skin)
{
    std::vector<Corners> triangles;
    for (const Facet& f : skin.facets) triangles.push_back({f.a, f.b, f.c});
    const auto crossings = findCrossings(skin.points, triangles, MOST_CROSSINGS);
    if (!crossings.empty()) {
        std::vector<int> facets;
        for (const auto& [g, k] : crossings) {
            facets.push_back(skin.given[g]);
            facets.push_back(skin.given[k]);
        }
        const Facet& f = skin.facets[crossings[0][0]];
        std::string what = name(surface, facets[0]) + " crosses or touches " +
                           name(surface, facets[1]) + " near " +
                           describe(surface, skin.source[f.a]);
        if (crossings.size() > 1)
            what += " (and " + std::to_string(crossings.size() - 1) +
                    (crossings.size() >= MOST_CROSSINGS ? " or more" : "") + " other crossings)";
        throw Error(ErrorCode::Crossing, what, {}, facets);
    }
    const auto [point, facet] = findPointOnTriangle(skin.points, triangles);
    if (point != NONE)
        throw Error(ErrorCode::Crossing,
                    describe(surface, skin.source[point]) + " lies on " +
                        name(surface, skin.given[facet]) + " but is not one of its corners",
                    {}, {skin.given[facet]});
}

/// A mesh in which all facets are faces.
Tets enclose(const Skin& skin, int seed)
{
    Tets mesh = delaunay(skin.points, std::uint64_t(seed));
    std::vector<Corners> triangles;
    for (const Facet& f : skin.facets) triangles.push_back({f.a, f.b, f.c});
    Recovery(mesh, triangles).run();
    return mesh;
}

/// The sizes at the vertices: beside the surface as it has them, inside as they are wanted.
struct Spacing {
    std::vector<double> h; ///< 0 where the vertex is not inside
    std::vector<Sample> surface;
};

Spacing spacingOf(const Skin& skin)
{
    std::vector<double> sum(skin.points.size(), 0), count(skin.points.size(), 0);
    for (const Facet& f : skin.facets)
        for (const auto& [a, b] : {std::pair(f.a, f.b), std::pair(f.b, f.c), std::pair(f.c, f.a)})
            for (const int v : {a, b}) {
                sum[v] += norm(skin.points[b] - skin.points[a]);
                ++count[v];
            }
    Spacing spacing;
    spacing.h.assign(skin.points.size(), 0);
    for (std::size_t v = 0; v < sum.size(); ++v)
        if (count[v] > 0) {
            spacing.h[v] = sum[v] / count[v];
            spacing.surface.push_back({skin.points[v], spacing.h[v]});
        }
    return spacing;
}

/// Checks a mesh without using anything that was needed to make it, apart from the tetrahedra and
/// their regions. Returns what is wrong, or nullptr.
const char* audit(const Skin& skin, const Tets& mesh, const std::vector<Region>& regions)
{
    Table<3> facetAt, open;
    facetAt.reserve(skin.facets.size());
    for (int g = 0; g < int(skin.facets.size()); ++g)
        facetAt.add(sorted({skin.facets[g].a, skin.facets[g].b, skin.facets[g].c}), g);
    for (std::size_t v = 0; v < skin.points.size(); ++v) {
        const Point3 p = mesh.V[v].p, q = skin.points[v];
        if (p.x != q.x || p.y != q.y || p.z != q.z) return "a point has moved";
    }
    std::vector<std::array<int, 2>> uses(skin.facets.size(), {NONE, NONE}); // behind, in front
    for (std::size_t t = 0; t < mesh.T.size(); ++t) {
        if (!mesh.isUsed(int(t)) || !regions[mesh.T[t].region].isInside) continue;
        const Tet& tet = mesh.T[t];
        const auto& [a, b, c, d] = tet.v;
        for (const int v : tet.v)
            if (mesh.V[v].isExact) return "a point has no position";
        if (!(orient(mesh.at(a), mesh.at(b), mesh.at(c), mesh.at(d)) > 0))
            return "a tetrahedron is flat";
        for (int i = 0; i < 4; ++i) {
            const Tets::Face f = tet.face(i);
            const auto key = sorted(f);
            if (const int g = facetAt[key]; g != NONE) {
                const int k = f[0] == skin.facets[g].a ? 0 : f[1] == skin.facets[g].a ? 1 : 2;
                int& use = uses[g][f[(k + 1) % 3] == skin.facets[g].b];
                if (use != NONE) return "two tetrahedra are on the same side of a triangle";
                use = tet.region;
            } else if (const int other = open[key]; other != NONE) {
                if (other != tet.region) return "nothing separates two regions";
                open.remove(key);
            } else {
                open.add(key, tet.region);
            }
        }
    }
    if (!open.isEmpty()) return "there is a hole";
    for (std::size_t g = 0; g < uses.size(); ++g) {
        const Facet& f = skin.facets[g];
        const auto [behind, front] = uses[g];
        const bool isWall = (behind != NONE) != (front != NONE);
        if (f.w == 0 ? isWall : !isWall || (behind != NONE) != (f.w > 0))
            return "a triangle of the surface is missing";
        if ((behind != NONE && regions[behind].matID != f.matBehind) ||
            (front != NONE && regions[front].matID != f.matFront))
            return "a triangle has the wrong material beside it";
    }
    return nullptr;
}

TetMesh output(const Skin& skin, const Tets& mesh, const std::vector<Region>& regions,
               const std::vector<double>& h)
{
    TetMesh out;
    std::vector<int> index(mesh.V.size(), NONE);
    std::vector<bool> isUsed(mesh.V.size(), false);
    std::vector<int> tets;
    for (int t = 0; t < int(mesh.T.size()); ++t) {
        if (!mesh.isUsed(t) || !regions[mesh.T[t].region].isInside) continue;
        tets.push_back(t);
        for (const int v : mesh.T[t].v) isUsed[v] = true;
    }
    const auto add = [&](int v, int source) {
        index[v] = int(out.points.size());
        out.points.push_back(mesh.at(v));
        out.source.push_back(source);
        out.h.push_back(h[v]);
    };
    const int old = int(skin.points.size());
    for (int v = 0; v < old; ++v)
        if (isUsed[v]) add(v, skin.source[v]);

    // The others and the tetrahedra follow each other along a curve through the solid. So what is
    // close to each other in space is mostly close in memory too.
    const auto sortAlongCurve = [](std::vector<int>& things, const std::vector<Point3>& places) {
        const std::vector<std::uint64_t> keys = alongCurve(places);
        std::vector<std::pair<std::uint64_t, int>> order(things.size());
        for (std::size_t k = 0; k < things.size(); ++k) order[k] = {keys[k], things[k]};
        std::sort(order.begin(), order.end());
        for (std::size_t k = 0; k < things.size(); ++k) things[k] = order[k].second;
    };
    std::vector<int> inside;
    std::vector<Point3> places;
    for (int v = old; v < int(mesh.V.size()); ++v)
        if (isUsed[v]) {
            inside.push_back(v);
            places.push_back(mesh.at(v));
        }
    sortAlongCurve(inside, places);
    for (const int v : inside) add(v, -1);
    places.clear();
    for (const int t : tets) {
        const auto& [a, b, c, d] = mesh.T[t].v;
        places.push_back(0.25 * mesh.at(a) + 0.25 * mesh.at(b) + 0.25 * mesh.at(c) +
                         0.25 * mesh.at(d));
    }
    sortAlongCurve(tets, places);
    out.tets.reserve(tets.size());
    out.matID.reserve(tets.size());
    for (const int t : tets) {
        const auto& [a, b, c, d] = mesh.T[t].v;
        out.tets.push_back({index[a], index[b], index[c], index[d]});
        out.matID.push_back(regions[mesh.T[t].region].matID);
    }
    for (Facet f : skin.facets) {
        if (index[f.a] == NONE || index[f.b] == NONE || index[f.c] == NONE) continue;
        f.a = index[f.a];
        f.b = index[f.b];
        f.c = index[f.c];
        out.facets.push_back(f);
    }
    return out;
}

} // namespace

TetMesh tetrahedralize(const Mesh2D& surface, const SizeField& h, const Options& options)
{
    const PlainArithmetic plain;
    detail::validate(options);
    validate(surface);
    const Sizes wanted(h); // checks h
    Skin skin = skinOf(surface, options.interior);
    requireClosed(surface, skin, options.interior);
    requireNoCrossings(surface, skin);
    const Spacing spacing = spacingOf(skin);

    std::string why;
    for (int seed = 0; seed < MOST_TRIES; ++seed) {
        try {
            Tets mesh = enclose(skin, seed);
            Skin result = skin;
            const std::vector<Region> regions = findRegions(mesh, result.facets, options.interior);

            std::vector<std::array<Point3, 4>> solid;
            const auto look = [&] {
                solid.clear();
                for (int t = 0; t < int(mesh.T.size()); ++t) {
                    if (!mesh.isUsed(t) || !regions[mesh.T[t].region].isInside) continue;
                    const auto& [a, b, c, d] = mesh.T[t].v;
                    solid.push_back({mesh.at(a), mesh.at(b), mesh.at(c), mesh.at(d)});
                }
            };
            look();
            Sizes sizes(h, solid, spacing.surface);
            const Tets empty = mesh;
            std::vector<double> at;
            for (int round = 0;; ++round) {
                if (sizes.expected() > MOST_TETS || round > MOST_ROUNDS)
                    failTooMany(sizes.expected(), sizes.cause(), "tetrahedra");
                at = spacing.h;
                at.resize(mesh.V.size(), 0);
                for (int v = 0; v < int(mesh.V.size()); ++v)
                    if (at[v] == 0 && mesh.V[v].tet != NONE &&
                        regions[mesh.T[mesh.V[v].tet].region].isInside)
                        at[v] = sizes(mesh.at(v));
                const double most = round < MOST_ROUNDS
                                        ? 3 * sizes.expected() + 10 * double(solid.size()) + 1e4
                                        : MOST_TETS;
                if (Front3(mesh, regions, sizes, at).run(most)) break;
                look(); // h is much smaller somewhere than it seemed
                sizes.lookAgain(solid);
                mesh = empty;
            }
            Improver(mesh, regions, at).run(options.improvementRounds);
            if (const char* const fault = audit(result, mesh, regions)) throw Stuck(fault);
            return output(result, mesh, regions, at);
        } catch (const Stuck& e) {
            why = e.what();
        }
    }
    throw Error(ErrorCode::NoRoom, "no mesh after " + std::to_string(MOST_TRIES) +
                                       " attempts, probably because parts of the surface are too "
                                       "close to each other: " +
                                       why);
}

} // namespace adelaide
