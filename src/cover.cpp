// Covers facets and whole planes of the surface with faces of the mesh (docs/algorithm.md, section
// 12). Where edges go through a plane, this needs new points in it.
#include "recover.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <utility>

namespace adelaide::detail {

namespace {

/// If fewer edges are missing in a plane, it is easier to go one by one.
constexpr std::size_t MANY_EDGES = 5;

} // namespace

/// Whether a vertex is above the plane of an area (1), below it (-1), or in it (0).
int Recovery::side(const Area& area, int v) const
{
    if (area.rough == NONE) {
        const auto [a, b, c] = facets_[area.facets[0]];
        return side(a, b, c, v);
    }
    if (mesh_.isInRough(v, area.rough)) return 0;
    const Tets::Plane& plane = mesh_.rough.planes[area.rough];
    return dot(plane.normal, mesh_.at(v) - plane.middle) > 0 ? 1 : -1;
}

/// A new vertex on the surface that is in these rough planes.
int Recovery::addTemp(const ExactPoint& p, const std::vector<int>& rough)
{
    const int v = mesh_.addVertex(p, Kind::Temp);
    if (rough.empty()) return v;
    mesh_.rough.at.resize(mesh_.V.size());
    mesh_.rough.at[v] = rough;
    return v;
}

/// A helper that is exactly on the surface becomes one of the points there.
void Recovery::makeTemp(int v)
{
    mesh_.V[v].kind = Kind::Temp;
    helpers_.erase(std::find(helpers_.begin(), helpers_.end(), v));
}

/// A point that was to be on the surface becomes a helper.
void Recovery::letGo(int v)
{
    mesh_.V[v].kind = Kind::Helper;
    if (v < int(mesh_.rough.at.size())) mesh_.rough.at[v].clear();
    helpers_.push_back(v);
}

/// If an edge is in the mesh in pieces, it is missing again.
void Recovery::takeBack(int e)
{
    const std::vector<int> chain = chainOf(e);
    if (chain.size() <= 2) return;
    for (std::size_t k = 0; k + 1 < chain.size(); ++k)
        mesh_.lockedEdges.remove(sorted(chain[k], chain[k + 1]));
    chains_.erase(e);
    edges_[e].isDone = false;
}

/// Puts a new vertex into a rough plane, in or at tetrahedron t. Returns NONE if the mesh has no
/// good place for it.
int Recovery::addNear(const ExactPoint& p, int plane, int t)
{
    // This comes from other points like it. Without rounding, the fractions would get longer and
    // longer. With nothing but doubles it would be as rough as the plane, and there would often be
    // no place for the next one.
    constexpr int DIGITS = 100;
    const Point3 q = rounded(p);
    const double size = std::max({std::abs(q.x), std::abs(q.y), std::abs(q.z)});
    const int v = addTemp(shortened(p, std::ldexp(size, -DIGITS)), {plane});
    if (mesh_.dig(v, mesh_.locate(v, t, false))) {
        mesh_.fill(v);
        return v;
    }
    mesh_.popVertex();
    return NONE;
}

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
        const int p = addTemp(pointAt(b, double(j) / STEPS, pointAt(mesh_.exact(f[2]), -1, a)),
                              area.rough == NONE ? std::vector<int>{} : std::vector{area.rough});
        const int t = mesh_.locate(p, mesh_.V[f[0]].tet, false);
        const auto isInPlane = [&](int v) { return side(area, v) == 0; };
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

/// Adds a point in the plane of an area, to the left of edge uv, where another edge goes through
/// that. Returns NONE if there is no such place.
int Recovery::addBeside(const Area& area, int u, int v)
{
    constexpr int TRIES = 20;
    const auto isLeft = [&](int w) { return side(u, v, w, above(area.facets[0])) > 0; };
    mesh_.ring(u, v, mesh_.findEdge(u, v), ring_);
    const std::vector<int> around = ring_.v, tets = ring_.tets;
    for (std::size_t k = 0; k < tets.size(); ++k) {
        const int p = around[k], q = around[(k + 1) % around.size()];
        if (side(area, p) * side(area, q) >= 0) continue;
        if (area.rough == NONE) {
            const auto [a, b, c] = facets_[area.facets[0]];
            const int w = addTemp(meet(mesh_.exact(p), mesh_.exact(q), mesh_.exact(a),
                                       mesh_.exact(b), mesh_.exact(c)),
                                  {});
            if (isLeft(w)) {
                if (mesh_.lockedEdges[sorted(p, q)] != NONE)
                    throw Stuck("an edge goes through a triangle");
                splitEdge(p, q, w);
                return w;
            }
            mesh_.popVertex(); // the plane on the other side
            continue;
        }
        const Tets::Plane& plane = mesh_.rough.planes[area.rough];
        const double from = dot(plane.normal, mesh_.at(p) - plane.middle),
                     to = dot(plane.normal, mesh_.at(q) - plane.middle);
        const ExactPoint start = mesh_.exact(u), along = pointAt(mesh_.exact(v), -1, start);
        const ExactPoint there = pointAt(mesh_.exact(p), from / (from - to),
                                         pointAt(mesh_.exact(q), -1, mesh_.exact(p)));
        const int w = addTemp(there, {area.rough});
        const bool isHere = isLeft(w);
        mesh_.popVertex();
        if (!isHere) continue;
        // If the mesh has no good place for a point there, it may have one closer to uv.
        if (const int x = addNear(there, area.rough, tets[k]); x != NONE) return x;
        const ExactPoint across = pointAt(there, -1, start);
        for (int i = 0; i < TRIES; ++i) {
            const double s = mesh_.dice.between(0.1, 0.8), r = mesh_.dice.between(0.1, 0.9 - s);
            const ExactPoint closer = pointAt(pointAt(start, s, across), r, along);
            if (const int x = addNear(closer, area.rough, tets[k]); x != NONE) return x;
        }
    }
    return NONE;
}

/// Covers an area with faces, which get the number of its first facet. Its border must be in the
/// mesh. The list gets the new points inside.
void Recovery::cover(const Area& area, std::vector<int>& added)
{
    constexpr std::size_t MANY = 30;
    constexpr int MOST = 10; // new points beside one edge
    const int g = area.facets[0], up = above(g);
    bool isSpread = false;
    std::set<std::array<int, 2>> open(area.border.begin(), area.border.end()); // without a face
    std::map<std::array<int, 2>, int> beside;                                  // so many new points
    Border todo = area.border;
    mesh_.dice.shuffle(todo);
    while (!todo.empty()) {
        const auto [u, v] = todo.back();
        todo.pop_back();
        if (open.count({u, v}) == 0) continue;
        // Points wherever something goes through the plane can be thousands. A few in good places
        // get rid of most of that.
        if (added.size() >= MANY && !std::exchange(isSpread, true)) addPoints(area, added);
        mesh_.ring(u, v, mesh_.findEdge(u, v), ring_);
        int w = NONE;
        for (const int x : ring_.v)
            if (side(area, x) == 0 && side(u, v, x, up) > 0) w = x;
        if (w == NONE) {
            w = addBeside(area, u, v);
            if (w == NONE || ++beside[{u, v}] > MOST) throw Stuck("a plane cannot be covered");
            added.push_back(w);
            todo.push_back({u, v});
            continue;
        }
        if (mesh_.V[w].kind == Kind::Helper) { // exactly in the plane, by chance
            makeTemp(w);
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
    if (!takeOff(points).empty()) throw Stuck("a point cannot leave a triangle");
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
    try {
        cover(area, points);
        plane_ = first;
        points = takeOff(points);
        if (!points.empty() && area.rough == NONE) throw Stuck("a point cannot leave a plane");
        plane_ = NONE;
    } catch (const Stuck&) {
        plane_ = NONE;
        uncover(area);
        throw;
    }
    uncover(area);
    for (const int v : points) letGo(v);
    if (!points.empty()) makeRoom();

    // Now flips are easy.
    const Point3 n = normalOf(first);
    const Tets::Plane plane =
        area.rough == NONE
            ? Tets::Plane{facets_[first], mesh_.at(facets_[first][0]), 1 / norm(n) * n, 0}
            : mesh_.rough.planes[area.rough];
    for (const int e : area.missing) {
        const auto [a, b] = edges_[e].ends;
        if (mesh_.findEdge(a, b) != NONE || flipAway(plane, a, b, true)) edgeDone(e);
    }
}

/// Does this with all planes that have many of these edges inside, and covers their facets.
void Recovery::planesExactly(const std::vector<int>& edges)
{
    std::vector<bool> isKnown(facets_.size(), false), isInArea = isKnown; // for each facet
    std::vector<Area> areas;
    for (const int e : edges) {
        const int g = facetsAt_[firstAt_[e]];
        if (edges_[e].isDone || !isInPlane(e) || isKnown[g]) continue;
        Area area;
        area.facets = planeAround(g);
        for (const int h : area.facets) isKnown[h] = true;
        survey(area);
        if (area.missing.size() < MANY_EDGES) continue;
        for (const int h : area.facets) isInArea[h] = true;
        areas.push_back(std::move(area));
    }
    const auto isAtPlane = [&](int e) {
        const auto first = facetsAt_.begin();
        return !isInPlane(e) && std::any_of(first + firstAt_[e], first + firstAt_[e + 1],
                                            [&](int g) { return isInArea[g]; });
    };
    for (const int e : edges)
        if (isAtPlane(e) && !edges_[e].isDone) edgeAnyway(e);
    for (Area& area : areas) {
        survey(area);
        allowPoints(area.missing.size());
        fillArea(area);
        for (const int g : area.facets)
            if (isReady(g)) facetExactly(g);
    }
    for (const int e : edges)
        if (isAtPlane(e)) finish(e);
}

/// The same for rough planes, but only where many edges are missing, and without the facets.
void Recovery::planesRoughly()
{
    constexpr int TRIES = 3; // the order in which an area is covered makes a difference
    std::vector<int> planeOf(facets_.size(), NONE);
    for (int g = 0; g < int(facets_.size()); ++g) {
        const auto [a, b, c] = facets_[g];
        mesh_.countCommon({a, b, c}, &planeOf[g]);
    }
    for (int first = 0; first < int(facets_.size()); ++first) {
        Area area;
        area.rough = std::exchange(planeOf[first], NONE);
        if (area.rough == NONE || mesh_.rough.isBent[area.rough]) continue;
        area.facets = {first};
        for (std::size_t k = 0; k < area.facets.size(); ++k)
            visitBeside(area.facets[k], [&](int h, int) {
                if (planeOf[h] != area.rough) return;
                planeOf[h] = NONE;
                area.facets.push_back(h);
            });
        survey(area);
        for (int k = 0; k < TRIES && area.missing.size() >= MANY_EDGES; ++k) {
            fillRoughly(area);
            survey(area);
        }
    }
}

/// Brings missing edges of an area in a rough plane into the mesh. If this is not possible, it
/// takes back everything that would be in the way later.
void Recovery::fillRoughly(Area& area)
{
    const std::set<int> inside(area.missing.begin(), area.missing.end());
    const int before = int(mesh_.V.size());
    std::vector<int> around;
    try {
        for (const int g : area.facets)
            for (const int e : edgesOf_[g])
                if (!edges_[e].isDone && inside.count(e) == 0) {
                    edgeAnyway(e);
                    around.push_back(e);
                }
        survey(area);
        fillArea(area);
    } catch (const Stuck&) {
        for (const int e : around) takeBack(e);
        for (int v = before; v < int(mesh_.V.size()); ++v) {
            if (mesh_.V[v].tet == NONE)
                mesh_.move(v, mesh_.at(v)); // it needs no exact position
            else if (mesh_.V[v].kind == Kind::Temp)
                letGo(v);
        }
        makeRoom();
    }
}

} // namespace adelaide::detail
