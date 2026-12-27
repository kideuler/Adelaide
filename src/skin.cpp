#include "skin.hpp"

#include "crossings.hpp"
#include "environment.hpp"
#include "index.hpp"
#include "sizes.hpp"
#include "triangulate.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <queue>
#include <tuple>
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

namespace detail {
namespace {

constexpr int MOST_CROSSINGS = 1000; // to be found
constexpr std::size_t MOST_FACETS = 500'000'000;

std::string describe(int k, Point3 p)
{
    char text[120];
    std::snprintf(text, sizeof text, "point %d (%.6g, %.6g, %.6g)", k, p.x, p.y, p.z);
    return text;
}

std::string describe(int k, int a, int b, int c, int face)
{
    return "facet " + std::to_string(k) + " (points " + std::to_string(a) + ", " +
           std::to_string(b) + " and " + std::to_string(c) + ", face " + std::to_string(face) + ")";
}

std::array<std::array<int, 2>, 3> edgesOf(const Facet& f)
{
    return {{{f.a, f.b}, {f.b, f.c}, {f.c, f.a}}};
}

/// The same triangle, but its corners start with this one.
Facet turned(Facet f, int first)
{
    while (f.a != first) std::tie(f.a, f.b, f.c) = std::tuple(f.b, f.c, f.a);
    return f;
}

/// Takes out the facets whose corners are in one line. The ones beside their longest side are cut
/// in two there, at the corner that is on it. So the surface stays the same.
void removeFlat(Skin& skin)
{
    std::vector<Facet>& facets = skin.facets;
    const auto isFlat = [&](const Facet& f) {
        return detail::isFlat(skin.points[f.a], skin.points[f.b], skin.points[f.c]);
    };
    // Those with the longest sides come first. Then hardly any flat one gets cut in two.
    std::priority_queue<std::pair<double, int>> flat;
    const auto noteIfFlat = [&](int g) {
        if (!isFlat(facets[g])) return;
        double longest = 0;
        for (const auto& [a, b] : edgesOf(facets[g]))
            longest = std::max(longest, norm(skin.points[b] - skin.points[a]));
        flat.push({longest, g});
    };
    for (int g = 0; g < int(facets.size()); ++g) noteIfFlat(g);
    if (flat.empty()) return;

    std::map<std::array<int, 2>, std::vector<int>> at; // the facets at each edge
    const auto note = [&](int g) {
        for (const auto& [a, b] : edgesOf(facets[g])) at[sorted(a, b)].push_back(g);
    };
    for (int g = 0; g < int(facets.size()); ++g) note(g);
    std::vector<bool> isGone(facets.size(), false);
    while (!flat.empty()) {
        const int g = flat.top().second;
        flat.pop();
        if (isGone[g]) continue;
        isGone[g] = true;
        // The corner between the others
        const auto between = [&](int p, int a, int b) {
            const auto isBetween = [](double x, double y, double z) {
                return std::min(y, z) <= x && x <= std::max(y, z);
            };
            const Point3 q = skin.points[p], u = skin.points[a], v = skin.points[b];
            return isBetween(q.x, u.x, v.x) && isBetween(q.y, u.y, v.y) && isBetween(q.z, u.z, v.z);
        };
        Facet f = facets[g];
        while (!between(f.b, f.c, f.a)) f = turned(f, f.b);
        const std::vector<int> others = at[sorted(f.a, f.c)];
        for (const int k : others) {
            if (isGone[k]) continue;
            isGone[k] = true;
            Facet o = turned(facets[k], f.a);
            if (o.b != f.c) o = turned(o, f.c);
            // Now o.a and o.b are the ends of the edge.
            if (o.c == f.b) continue; // it is flat too, and nothing is left of it
            for (const auto& [a, b] : {std::pair(o.a, f.b), std::pair(f.b, o.b)}) {
                Facet part = o;
                part.a = a;
                part.b = b;
                facets.push_back(part);
                skin.given.push_back(skin.given[k]);
                isGone.push_back(false);
                note(int(facets.size()) - 1);
                noteIfFlat(int(facets.size()) - 1);
            }
        }
    }
    std::size_t kept = 0;
    for (std::size_t g = 0; g < facets.size(); ++g)
        if (!isGone[g]) {
            facets[kept] = facets[g];
            skin.given[kept++] = skin.given[g];
        }
    facets.resize(kept);
    skin.given.resize(kept);
}

/// Cuts all edges in two that are too long, and their pieces, and the edges that this adds. Whether
/// an edge is cut depends on nothing but the edge, so the facets still fit together.
void cutLongEdges(Skin& skin, const Sizes& sizes)
{
    std::vector<double> h;
    for (const Point3& p : skin.points) h.push_back(sizes(p));
    constexpr int SHORT = -2; // the edge stays as it is
    Table<2> middles;
    middles.reserve(2 * skin.facets.size());
    const auto middleOf = [&](int a, int b) {
        if (const int known = middles[sorted(a, b)]; known != NONE) return known;
        const Point3 p = 0.5 * skin.points[a] + 0.5 * skin.points[b];
        const double length = norm(skin.points[b] - skin.points[a]), most = std::min(h[a], h[b]);
        const double here = length > most ? most : sizes(p);
        int& middle = middles.add(sorted(a, b), SHORT);
        if (!(length > std::min(most, here))) return middle;
        middle = int(skin.points.size());
        skin.points.push_back(p);
        skin.source.push_back(NONE);
        h.push_back(sizes(p));
        return middle;
    };
    std::vector<Facet> cut, todo;
    std::vector<int> given;
    for (std::size_t g = 0; g < skin.facets.size(); ++g) {
        todo.push_back(skin.facets[g]);
        while (!todo.empty()) {
            const Facet f = todo.back();
            todo.pop_back();
            // The longest edge first: then no angle gets much smaller than those that are there.
            double longest = 0;
            int first = NONE, middle = NONE;
            for (const auto& [a, b] : edgesOf(f)) {
                const double length = norm(skin.points[b] - skin.points[a]);
                if (!(length > longest)) continue;
                const int m = middleOf(a, b);
                if (m == SHORT) continue;
                longest = length;
                first = a;
                middle = m;
            }
            if (first == NONE) {
                cut.push_back(f);
                given.push_back(skin.given[g]);
                continue;
            }
            if (cut.size() > MOST_FACETS) failTooMany(double(cut.size()), sizes.cause());
            Facet one = turned(f, first), two = one;
            one.b = middle;
            two.a = middle;
            todo.push_back(two);
            todo.push_back(one);
        }
    }
    skin.facets = std::move(cut);
    skin.given = std::move(given);
}

/// What two facets with the same corners say together.
Facet merged(const Skin& skin, int g, int k, Interior rule)
{
    Facet f = skin.facets[g], other = turned(skin.facets[k], f.a);
    if (other.b != f.b) {
        std::swap(other.matBehind, other.matFront);
        other.w = -other.w;
    }
    const auto fail = [&](ErrorCode code, const std::string& what) {
        throw Error(code,
                    skin.nameOfFacet(k) + " is in the same place as " + skin.nameOfFacet(g) + what,
                    {}, {skin.given[g], skin.given[k]});
    };
    f.w = rule == Interior::EvenOdd ? (f.w ^ other.w) & 1 : f.w + other.w;
    if (f.w < -1 || f.w > 1)
        fail(ErrorCode::WrongLoops, " and faces the same way, so two solids overlap");
    for (int Facet::*const mat : {&Facet::matBehind, &Facet::matFront}) {
        if (f.*mat != 0 && other.*mat != 0 && f.*mat != other.*mat)
            fail(ErrorCode::WrongMaterials, ", but names material " + std::to_string(other.*mat) +
                                                " instead of " + std::to_string(f.*mat) +
                                                " on one side");
        if (f.*mat == 0) f.*mat = other.*mat;
    }
    return f;
}

void mergeCopies(Skin& skin, Interior rule)
{
    Table<3> known;
    known.reserve(skin.facets.size());
    std::size_t kept = 0;
    for (std::size_t k = 0; k < skin.facets.size(); ++k) {
        const Facet& f = skin.facets[k];
        const int g = known.add(sorted({f.a, f.b, f.c}), int(kept));
        if (g < int(kept)) {
            skin.facets[g] = merged(skin, g, int(k), rule);
            continue;
        }
        skin.facets[kept] = f;
        skin.given[kept++] = skin.given[k];
    }
    skin.facets.resize(kept);
    skin.given.resize(kept);
}

} // namespace

std::vector<std::array<int, 3>> Skin::triangles() const
{
    std::vector<std::array<int, 3>> corners;
    corners.reserve(facets.size());
    for (const Facet& f : facets) corners.push_back({f.a, f.b, f.c});
    return corners;
}

std::string Skin::nameOfPoint(int v) const { return describe(source[v], points[v]); }

std::string Skin::nameOfFacet(int g) const
{
    const Facet& f = facets[g];
    return describe(given[g], source[f.a], source[f.b], source[f.c], f.face);
}

void validate(const Mesh2D& surface)
{
    const auto fail = [](const std::string& what, std::vector<int> facets = {}) {
        throw Error(ErrorCode::InvalidInput, what, {}, std::move(facets));
    };
    if (surface.facets.empty()) fail("the surface has no facets");
    if (surface.points.size() > MOST_FACETS || surface.facets.size() > MOST_FACETS)
        fail("the surface has too many points or facets");
    const int n = int(surface.points.size());
    for (int k = 0; k < n; ++k) {
        const Point3 p = surface.points[k];
        for (const double x : {p.x, p.y, p.z})
            if (!(std::abs(x) <= HUGE_LENGTH))
                fail(describe(k, p) + " has a coordinate that is not a number up to 1e30");
    }
    for (int k = 0; k < int(surface.facets.size()); ++k) {
        const Facet& f = surface.facets[k];
        for (const int v : {f.a, f.b, f.c})
            if (v < 0 || v >= n)
                fail(describe(k, f.a, f.b, f.c, f.face) + " refers to a point that does not exist",
                     {k});
        if (f.w < -1 || f.w > 1)
            fail(describe(k, f.a, f.b, f.c, f.face) + " has w outside -1..1", {k});
    }
}

Skin tidied(const Mesh2D& surface)
{
    double largest = 0;
    for (const Point3& p : surface.points)
        largest = std::max({largest, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
    double least = HUGE_LENGTH; // of the longest edges of all facets that are not just a point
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
    for (int k = 0; k < int(surface.facets.size()); ++k) {
        Facet f = surface.facets[k];
        f.a = index[first[f.a]];
        f.b = index[first[f.b]];
        f.c = index[first[f.c]];
        if (f.a == f.b || f.b == f.c || f.c == f.a) continue; // only an edge: nothing is lost
        skin.facets.push_back(f);
        skin.given.push_back(k);
    }
    removeFlat(skin);
    return skin;
}

Skin skinOf(const Mesh2D& surface, Interior rule)
{
    Skin skin = tidied(surface);
    mergeCopies(skin, rule);
    if (skin.facets.empty())
        throw Error(ErrorCode::WrongLoops, "the facets do not enclose a solid");
    return skin;
}

void requireClosed(const Skin& skin, Interior rule)
{
    struct Edge {
        int a, b, facet, balance = 0;
    };
    std::vector<Edge> edges;
    Table<2> at;
    at.reserve(skin.facets.size() * 3 / 2);
    for (int g = 0; g < int(skin.facets.size()); ++g)
        for (const auto& [a, b] : edgesOf(skin.facets[g])) {
            const int e = at.add(sorted(a, b), int(edges.size()));
            if (e == int(edges.size())) edges.push_back({a, b, g});
            edges[e].balance += edges[e].a == a ? skin.facets[g].w : -skin.facets[g].w;
        }
    for (const Edge& e : edges) {
        const bool isEven = e.balance % 2 == 0;
        if (rule == Interior::EvenOdd ? isEven : e.balance == 0) continue;
        throw Error(ErrorCode::OpenBoundary,
                    isEven ? "the facets do not all face outwards: " + skin.nameOfFacet(e.facet) +
                                 " and the next one beyond the edge from " + skin.nameOfPoint(e.a) +
                                 " to " + skin.nameOfPoint(e.b) +
                                 " do not agree (Interior::EvenOdd ignores directions)"
                           : "the surface is not closed: something is missing at the edge from " +
                                 skin.nameOfPoint(e.a) + " to " + skin.nameOfPoint(e.b) + " of " +
                                 skin.nameOfFacet(e.facet),
                    {}, {skin.given[e.facet]});
    }
}

void requireNoCrossings(const Skin& skin)
{
    const std::vector<std::array<int, 3>> triangles = skin.triangles();
    const auto crossings = findCrossings(skin.points, triangles, MOST_CROSSINGS);
    if (!crossings.empty()) {
        std::vector<int> facets;
        for (const auto& [g, k] : crossings) {
            facets.push_back(skin.given[g]);
            facets.push_back(skin.given[k]);
        }
        const auto [g, k] = crossings[0];
        std::string what = skin.nameOfFacet(g) + " crosses or touches " + skin.nameOfFacet(k) +
                           " near " + skin.nameOfPoint(skin.facets[g].a);
        if (const std::size_t more = crossings.size() - 1; more > 0)
            what += "; there are " + std::to_string(more) + " more such pairs" +
                    (crossings.size() >= MOST_CROSSINGS ? " or even more" : "");
        throw Error(ErrorCode::Crossing, what, {}, facets);
    }
    const auto [point, facet] = findPointOnTriangle(skin.points, triangles);
    if (point != NONE)
        throw Error(ErrorCode::Crossing,
                    skin.nameOfPoint(point) + " is on " + skin.nameOfFacet(facet) +
                        " but is not one of its corners",
                    {}, {skin.given[facet]});
}

} // namespace detail

Mesh2D splitLongEdges(const Mesh2D& surface, const SizeField& h)
{
    using namespace detail;
    const PlainArithmetic plain;
    validate(surface);
    Skin skin = tidied(surface);
    const auto triangles = [&] {
        std::vector<std::array<Point3, 3>> all;
        for (const Facet& f : skin.facets)
            all.push_back({skin.points[f.a], skin.points[f.b], skin.points[f.c]});
        return all;
    };
    Sizes sizes(h, triangles());
    double largest = 0, area = 0;
    for (const Point3& p : skin.points)
        largest = std::max({largest, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
    if (sizes.isUniform()) requireExact(largest, sizes({}));
    for (const auto& [a, b, c] : triangles()) area += 0.5 * norm(cross(b - a, c - a));
    for (int round = 0; round <= MOST_ROUNDS; ++round) {
        requireFew(sizes.isUniform() ? countTriangles(area, sizes({})) : sizes.expected());
        const std::size_t before = skin.facets.size();
        cutLongEdges(skin, sizes);
        if (sizes.isUniform() || skin.facets.size() == before) break;
        sizes.lookAgain(triangles()); // now h may turn out to be smaller somewhere
    }

    Mesh2D fine{surface.points, {}};
    std::vector<int> index;
    for (std::size_t v = 0; v < skin.points.size(); ++v) {
        index.push_back(skin.source[v] == NONE ? int(fine.points.size()) : skin.source[v]);
        if (skin.source[v] == NONE) fine.points.push_back(skin.points[v]);
    }
    for (Facet f : skin.facets) {
        f.a = index[f.a];
        f.b = index[f.b];
        f.c = index[f.c];
        fine.facets.push_back(f);
    }
    return fine;
}

} // namespace adelaide
