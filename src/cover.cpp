// Covers facets and whole planes of the surface with faces of the mesh (docs/algorithm.md, section
// 12). Where edges go through a plane, this needs new points in it.
#include "recover.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <utility>

namespace adelaide::detail {

/// Adds points at random places in some facets of one plane, until hardly any of these places are
/// without a face in that plane.
void Recovery::addPoints(const Area& area, std::vector<int>& added)
{
    constexpr int ENOUGH = 200; // places in a row that need no point
    constexpr int STEPS = 1024; // short fractions make short numbers
    Dice& dice = mesh_.dice;
    std::vector<double> areas; // of the facets up to each one
    for (const int g : area.facets)
        areas.push_back((areas.empty() ? 0 : areas.back()) + norm(normalOf(g)));
    const std::size_t most = added.size() + 2000;
    for (int found = 0; found < ENOUGH && added.size() < most; ++found) {
        const double which = dice.between(0, areas.back());
        const auto it = std::upper_bound(areas.begin(), areas.end() - 1, which);
        const Tets::Face& f = facets_[area.facets[std::size_t(it - areas.begin())]];
        int i = 1 + dice.below(STEPS - 2), j = 1 + dice.below(STEPS - 2);
        if (i + j >= STEPS) {
            i = STEPS - i;
            j = STEPS - j - (i + STEPS - j == STEPS);
        }
        const ExactPoint a = mesh_.exact(f[0]);
        const ExactPoint b = pointAt(a, double(i) / STEPS, pointAt(mesh_.exact(f[1]), -1, a));
        const int p = mesh_.addVertex(
            pointAt(b, double(j) / STEPS, pointAt(mesh_.exact(f[2]), -1, a)), Kind::Temp);
        const int t = mesh_.locate(p, mesh_.V[f[0]].tet, false);
        const auto isInPlane = [&](int v) { return side(f[0], f[1], f[2], v) == 0; };
        const Tets::Corners& c = mesh_.T[t].v;
        if (std::count_if(c.begin(), c.end(), isInPlane) == 3 || !mesh_.dig(p, t)) {
            mesh_.popVertex();
            continue;
        }
        mesh_.fill(p);
        added.push_back(p);
        found = 0;
    }
}

/// Covers an area with faces, which get the number of its first facet. Its border must be in the
/// mesh. The list gets the new points inside.
void Recovery::cover(const Area& area, std::vector<int>& added)
{
    constexpr std::size_t MANY = 30;
    const int g = area.facets[0], up = above(g);
    const Tets::Face f = facets_[g];
    const auto height = [&](int v) { return side(f[0], f[1], f[2], v); };
    bool isSpread = false;
    std::set<std::array<int, 2>> open(area.border.begin(), area.border.end()); // without a face
    Border todo = area.border;
    while (!todo.empty()) {
        const auto [u, v] = todo.back();
        todo.pop_back();
        if (open.count({u, v}) == 0) continue;
        // Points wherever something goes through the plane can be thousands. A few in good places
        // get rid of most of that.
        if (added.size() >= MANY && !std::exchange(isSpread, true)) addPoints(area, added);
        const auto isLeft = [&, from = u, to = v](int w) { return side(from, to, w, up) > 0; };
        mesh_.ring(u, v, mesh_.findEdge(u, v), ring_);
        int w = NONE;
        for (const int x : ring_.v)
            if (height(x) == 0 && isLeft(x)) w = x;
        if (w == NONE) {
            // Cut the edge of the ring that goes through the plane there.
            const std::vector<int> around = ring_.v;
            for (std::size_t k = 0; k < around.size() && w == NONE; ++k) {
                const int p = around[k], q = around[(k + 1) % around.size()];
                if (height(p) * height(q) >= 0) continue;
                w = mesh_.addVertex(meet(mesh_.exact(p), mesh_.exact(q), mesh_.exact(f[0]),
                                         mesh_.exact(f[1]), mesh_.exact(f[2])),
                                    Kind::Temp);
                if (!isLeft(w)) { // the plane on the other side
                    mesh_.popVertex();
                    w = NONE;
                    continue;
                }
                if (mesh_.lockedEdges[sorted(p, q)] != NONE)
                    throw Stuck("an edge goes through a triangle");
                splitEdge(p, q, w);
                added.push_back(w);
            }
            if (w == NONE) throw Stuck("a triangle cannot be covered");
        } else if (mesh_.V[w].kind == Kind::Helper) { // exactly in the plane, by chance
            mesh_.V[w].kind = Kind::Temp;
            helpers_.erase(std::find(helpers_.begin(), helpers_.end(), w));
            added.push_back(w);
        }
        const int t = mesh_.findFace(u, v, w);
        if (t == NONE) throw Stuck("a triangle has a gap");
        int i = 0;
        while (mesh_.T[t].v[i] == u || mesh_.T[t].v[i] == v || mesh_.T[t].v[i] == w) ++i;
        if (mesh_.T[t].n[i].isLocked()) throw Stuck("a triangle is covered twice");
        mesh_.setLock(t, i, true);
        facetAt_.add(sorted({u, v, w}), g) = g;
        for (const auto& [p, q] : Border{{u, v}, {v, w}, {w, u}}) {
            if (open.erase({p, q}) > 0) continue;
            open.insert({q, p});
            todo.push_back({q, p});
        }
    }
}

/// Takes the locks and the numbers away from all faces that `cover` has made.
void Recovery::uncover(const Area& area)
{
    Border todo = area.border;
    while (!todo.empty()) {
        const auto [u, v] = todo.back();
        todo.pop_back();
        mesh_.ring(u, v, mesh_.findEdge(u, v), ring_);
        for (std::size_t k = 0; k < ring_.v.size(); ++k) {
            const int w = ring_.v[k], t = ring_.tets[k];
            const Tets::Face f = sorted({u, v, w});
            if (facetAt_[f] != area.facets[0]) continue;
            facetAt_.remove(f);
            mesh_.setLock(t, mesh_.T[t].indexOf(ring_.v[(k + 1) % ring_.v.size()]), false);
            todo.push_back({v, w});
            todo.push_back({w, u});
        }
    }
    for (const int g : area.facets) facetAt_.add(sorted(facets_[g]), g) = g;
}

/// Covers a facet with faces. Its edges must be in the mesh, maybe in pieces.
void Recovery::facetExactly(int g)
{
    Area area;
    area.facets = {g};
    for (int i = 0; i < 3; ++i) addPieces(edgesOf_[g][i], facets_[g][i], area.border);
    isDone_[g] = true;
    std::vector<int> points;
    cover(area, points);
    takeOff(points);
}

/// The facets that are connected to this one in its plane.
std::vector<int> Recovery::planeAround(int first) const
{
    std::vector<int> facets{first};
    std::set<int> known{first};
    for (std::size_t k = 0; k < facets.size(); ++k)
        for (const int e : edgesOf_[facets[k]]) {
            if (!isInPlane(e)) continue;
            const int next = facetsAt_[firstAt_[e]] + facetsAt_[firstAt_[e] + 1] - facets[k];
            if (known.insert(next).second) facets.push_back(next);
        }
    return facets;
}

/// Finds the border of an area, and the edges inside that are missing.
void Recovery::survey(Area& area)
{
    // The numbers are best for the largest facet.
    std::vector<int>& facets = area.facets;
    const auto isSmaller = [&](int g, int h) { return norm(normalOf(g)) < norm(normalOf(h)); };
    std::iter_swap(facets.begin(), std::max_element(facets.begin(), facets.end(), isSmaller));
    const std::set<int> all(facets.begin(), facets.end());
    const int up = above(facets[0]);
    area.border.clear();
    area.missing.clear();
    for (const int g : facets) {
        const auto& [a, b, c] = facets_[g];
        const int turned = side(a, b, c, up) < 0;
        for (int i = 0; i < 3; ++i) {
            const int e = edgesOf_[g][i], first = firstAt_[e];
            const bool isInside = numberOfFacets(e) == 2 && all.count(facetsAt_[first]) > 0 &&
                                  all.count(facetsAt_[first + 1]) > 0;
            if (!isInside)
                addPieces(e, facets_[g][(i + turned) % 3], area.border);
            else if (!edges_[e].isDone && facetsAt_[first] == g)
                area.missing.push_back(e);
        }
    }
    sortByLength(area.missing);
}

/// Brings the missing edges of an area into the mesh. Its border must be there, maybe in pieces. If
/// many long and thin triangles have a corner in common, this is a lot easier than one after the
/// other.
void Recovery::fillArea(const Area& area)
{
    // First any triangles cover it.
    const int first = area.facets[0];
    std::vector<int> points;
    cover(area, points);
    plane_ = first;
    takeOff(points);
    plane_ = NONE;
    uncover(area);

    // Now flips are easy.
    const Point3 n = normalOf(first);
    const Tets::Plane plane{facets_[first], mesh_.at(facets_[first][0]), 1 / norm(n) * n, 0};
    for (const int e : area.missing) {
        const auto [a, b] = edges_[e].ends;
        if (mesh_.findEdge(a, b) != NONE || flipAway(plane, a, b, true)) edgeDone(e);
    }
}

/// Does this with all planes that have some of these edges inside, and covers their facets.
void Recovery::planesExactly(const std::vector<int>& edges)
{
    std::vector<bool> isKnown(facets_.size(), false); // whether a facet is in one of them
    std::vector<Area> areas;
    for (const int e : edges) {
        const int g = facetsAt_[firstAt_[e]];
        if (edges_[e].isDone || !isInPlane(e) || isKnown[g]) continue;
        areas.emplace_back().facets = planeAround(g);
        for (const int h : areas.back().facets) isKnown[h] = true;
    }
    const auto isAtPlane = [&](int e) {
        const auto first = facetsAt_.begin();
        return !isInPlane(e) && std::any_of(first + firstAt_[e], first + firstAt_[e + 1],
                                            [&](int g) { return isKnown[g]; });
    };
    for (const int e : edges)
        if (isAtPlane(e) && !edges_[e].isDone) edgeAnyway(e);
    for (Area& area : areas) {
        survey(area);
        fillArea(area);
        for (const int g : area.facets)
            if (isReady(g)) facetExactly(g);
    }
    for (const int e : edges)
        if (isAtPlane(e)) finish(e);
}

} // namespace adelaide::detail
