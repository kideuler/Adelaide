// Points exactly on the surface, which make it a part of the mesh and then vanish again
// (docs/algorithm.md, section 12).
#include "recover.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <queue>
#include <set>
#include <utility>

namespace adelaide::detail {

std::vector<int> Recovery::chainOf(int e) const
{
    const auto it = chains_.find(e);
    if (it != chains_.end()) return it->second;
    return {edges_[e].ends[0], edges_[e].ends[1]};
}

/// The corner of the box that is most above a facet. From there it looks counter-clockwise.
int Recovery::above(int g)
{
    if (above_[g] != NONE) return above_[g];
    const auto [a, b, c] = facet(g);
    const Point3 A = mesh_.at(a), n = cross(mesh_.at(b) - A, mesh_.at(c) - A);
    double highest = 0;
    for (int v = mesh_.box; v < mesh_.box + 8; ++v) {
        if (side(a, b, c, v) <= 0) continue;
        const Point3 way = mesh_.at(v) - A;
        const double height = dot(n, way) / norm(way);
        if (above_[g] != NONE && !(height > highest)) continue;
        highest = height;
        above_[g] = v;
    }
    return above_[g];
}

/// Vertex p lies inside face i of tetrahedron t: two of them become six.
void Recovery::splitFace(int t, int i, int p)
{
    const Link link = mesh_.T[t].n[i];
    const Tets::Face f = mesh_.T[t].face(i);
    const int v = mesh_.T[t].v[i], q = mesh_.T[link.tet()].v[link.face()];
    fresh_.clear();
    for (int k = 0; k < 3; ++k) {
        const int x = f[k], y = f[(k + 1) % 3];
        fresh_.push_back({x, y, p, v});
        fresh_.push_back({y, x, p, q});
    }
    if (!mesh_.replace({t, link.tet()}, fresh_)) throw Stuck("a face cannot be split");
}

/// Vertex p lies inside edge xy: each tetrahedron around it becomes two.
void Recovery::splitEdge(int x, int y, int p)
{
    mesh_.ring(x, y, mesh_.findEdge(x, y), ring_);
    fresh_.clear();
    for (std::size_t k = 0; k < ring_.v.size(); ++k) {
        const int u = ring_.v[k], v = ring_.v[(k + 1) % ring_.v.size()];
        fresh_.push_back({x, p, u, v});
        fresh_.push_back({p, y, u, v});
    }
    if (!ring_.isClosed || !mesh_.replace(ring_.tets, fresh_))
        throw Stuck("an edge cannot be split");
}

/// Whether an edge of a facet is in the mesh in pieces.
bool Recovery::isInPieces(int g) const
{
    const std::array<int, 3>& edges = edgesOf_[g];
    return std::any_of(edges.begin(), edges.end(), [&](int e) { return chains_.count(e) > 0; });
}

/// Adds the pieces of an edge to a border, in their order from this end of it.
void Recovery::addPieces(int e, int from, Border& border) const
{
    std::vector<int> chain = chainOf(e);
    if (chain[0] != from) std::reverse(chain.begin(), chain.end());
    for (std::size_t k = 0; k + 1 < chain.size(); ++k) border.push_back({chain[k], chain[k + 1]});
}

/// Whether an edge has two facets, both in one plane.
bool Recovery::isInPlane(int e) const
{
    if (numberOfFacets(e) != 2) return false;
    const auto [a, b] = edges_[e].ends;
    const auto corner = [&, others = a + b](int k) {
        const Tets::Face& f = facets_[facetsAt_[firstAt_[e] + k]];
        return f[0] + f[1] + f[2] - others;
    };
    return side(a, b, corner(0), corner(1)) == 0;
}

/// Adds points in the middle of an edge, in the middle of its halves and so on, wherever a piece
/// is not in the mesh yet. Among well shaped tetrahedra not many are needed. Among flat ones it can
/// be a lot more than there are things in the way. Returns whether all pieces are in the mesh then.
bool Recovery::addPoints(int e)
{
    struct Piece {
        double from, to;
        std::array<int, 2> ends;
    };
    const std::array<int, 2>& ends = edges_[e].ends;
    const ExactPoint start = mesh_.exact(ends[0]), along = pointAt(mesh_.exact(ends[1]), -1, start);
    std::vector<int> rough; // the planes that it is in
    for (int k = 0; mesh_.isCareful && k < int(mesh_.rough.planes.size()); ++k)
        if (mesh_.isInRough(ends[0], k) && mesh_.isInRough(ends[1], k)) rough.push_back(k);
    const int tries = mesh_.isCareful ? 20 : 1; // not every place is good then
    std::vector<Piece> todo{{0, 1, ends}};
    bool isDone = true;
    std::size_t left = 2000;
    if (!mesh_.isCareful) {
        findCrossed(ends[0], ends[1], crossed_);
        left = std::min(left, crossed_.count() + 10);
    }
    std::size_t next = 0;
    for (; next < todo.size() && left > 0; ++next) {
        const Piece piece = todo[next];
        const auto [a, b] = piece.ends;
        if (mesh_.findEdge(a, b) != NONE) continue;
        double middle = 0.5 * (piece.from + piece.to);
        int p = NONE;
        for (int k = 0; k < tries && p == NONE; ++k) {
            if (k > 0) middle = mesh_.dice.between(piece.from, piece.to);
            p = addTemp(pointAt(start, middle, along), rough);
            if (mesh_.dig(p, mesh_.locate(p, mesh_.V[a].tet, false))) break;
            mesh_.popVertex();
            p = NONE;
        }
        if (p == NONE) {
            isDone = false;
            continue;
        }
        mesh_.fill(p);
        --left;
        todo.push_back({piece.from, middle, {a, p}});
        todo.push_back({middle, piece.to, {p, b}});
    }
    return isDone && next == todo.size();
}

/// Brings an edge into the mesh in pieces: with some points at good places, and one wherever it
/// still goes through a face or an edge.
void Recovery::edgeExactly(int e)
{
    allowPoints(1);
    // In a rough plane, the others could make flat tetrahedra.
    if (!addPoints(e) && mesh_.isCareful) throw Stuck("an edge is in the way in a rough plane");
    const auto [a, b] = edges_[e].ends;
    std::vector<int> chain{a};
    for (;;) {
        const int c = chain.back(), t = mesh_.toward(c, b);
        if (mesh_.T[t].has(b)) break;
        const int own = mesh_.T[t].indexOf(c);
        const Tets::Face f = mesh_.T[t].face(own);
        std::array<int, 3> pass; // how the edge passes each side of the opposite face
        for (int k = 0; k < 3; ++k) pass[k] = side(a, b, f[k], f[(k + 1) % 3]);
        const int zeros = int(std::count(pass.begin(), pass.end(), 0));
        int p = NONE;
        if (zeros == 0) {
            p = mesh_.addVertex(meet(mesh_.exact(a), mesh_.exact(b), mesh_.exact(f[0]),
                                     mesh_.exact(f[1]), mesh_.exact(f[2])),
                                Kind::Temp);
            splitFace(t, own, p);
        } else if (zeros == 1) {
            const int k = int(std::find(pass.begin(), pass.end(), 0) - pass.begin());
            const int u = f[k], v = f[(k + 1) % 3];
            if (mesh_.lockedEdges[sorted(u, v)] != NONE) throw Stuck("two edges cross");
            // Any plane through uv will do that does not have the edge in it.
            const int w = f[(k + 2) % 3];
            p = mesh_.addVertex(meet(mesh_.exact(a), mesh_.exact(b), mesh_.exact(u), mesh_.exact(v),
                                     mesh_.exact(w)),
                                Kind::Temp);
            splitEdge(u, v, p);
        } else {
            const int v = pass[0] == 0 && pass[2] == 0 ? f[0] : pass[0] == 0 ? f[1] : f[2];
            if (mesh_.V[v].kind == Kind::Helper) {
                if (nudge(v)) continue;
                makeTemp(v);
            }
            if (mesh_.V[v].kind != Kind::Temp) throw Stuck("a point lies on an edge");
            p = v; // one of those from before
        }
        chain.push_back(p);
    }
    chain.push_back(b);
    chainDone(e, std::move(chain));
}

/// An edge is in the mesh now, maybe in pieces.
void Recovery::chainDone(int e, std::vector<int> chain)
{
    for (std::size_t k = 0; k + 1 < chain.size(); ++k)
        mesh_.lockedEdges.add(sorted(chain[k], chain[k + 1]), e);
    edges_[e].isDone = true;
    if (chain.size() > 2) chains_[e] = std::move(chain);
}

/// Brings an edge into the mesh, in pieces if there is no other way.
void Recovery::edgeAnyway(int e)
{
    if (edgeByFlips(e))
        edgeDone(e);
    else
        edgeExactly(e);
}

/// Brings the edges that are still missing into the mesh, one at a time, the one that crosses least
/// first. The points of each vanish as soon as possible. So there is never much in the way, and
/// swaps are enough for many of the others.
void Recovery::edgesExactly(const std::vector<int>& edges)
{
    using Job = std::pair<std::size_t, int>;
    std::priority_queue<Job, std::vector<Job>, std::greater<Job>> jobs;
    const auto effort = [&](int e) {
        findCrossed(edges_[e].ends[0], edges_[e].ends[1], crossed_);
        return crossed_.count();
    };
    for (const int e : edges)
        if (!edges_[e].isDone) jobs.emplace(effort(e), e);
    while (!jobs.empty()) {
        const int e = jobs.top().second;
        jobs.pop();
        // The mesh has changed in the meantime.
        if (const std::size_t now = effort(e); !jobs.empty() && now > jobs.top().first) {
            jobs.emplace(now, e);
            continue;
        }
        if (edgeBySwaps(e)) {
            edgeDone(e);
            continue;
        }
        edgeExactly(e);
        finish(e);
        makeRoom();
    }
}

/// Allows the points for so many more edges or facets, if there are not too many already.
void Recovery::allowPoints(std::size_t more)
{
    mostPoints_ += limits_.points * double(more);
    if (double(mesh_.V.size()) > mostPoints_) throw Stuck("too many exact points");
}

/// Covers the facets at an edge, if all their edges are in the mesh now. After that no points are
/// left on those edges whose facets are all covered.
void Recovery::finish(int e)
{
    for (int k = firstAt_[e]; k < firstAt_[e + 1]; ++k)
        if (const int g = facetsAt_[k]; !isDone_[g] && isReady(g)) facetExactly(g);
    for (int k = firstAt_[e]; k < firstAt_[e + 1]; ++k)
        for (const int f : edgesOf_[facetsAt_[k]]) takeOffEdge(f);
}

/// Takes points inside of facets off the surface again, the last one first. The helpers that this
/// leaves have to get away from the surface each time. Otherwise the next ones are even closer to
/// it, and soon there are no numbers left for that. A point that is stuck waits until the others
/// are gone. Returns those that are stuck even then.
std::vector<int> Recovery::takeOff(std::vector<int> points)
{
    std::vector<int> stuck;
    do {
        stuck.clear();
        for (auto it = points.rbegin(); it != points.rend(); ++it) {
            const std::size_t vertices = mesh_.V.size(), helpers = helpers_.size();
            try {
                removeTemp(*it, NONE);
            } catch (const Stuck&) {
                while (mesh_.V.size() > vertices) mesh_.popVertex();
                helpers_.resize(helpers);
                stuck.push_back(*it);
                continue;
            }
            makeRoom();
        }
        std::reverse(stuck.begin(), stuck.end());
        points.swap(stuck);
    } while (!points.empty() && points.size() < stuck.size());
    return points;
}

/// The same for the points on an edge, if there are some and all facets there are covered.
void Recovery::takeOffEdge(int e)
{
    const auto first = facetsAt_.begin();
    if (chains_.count(e) == 0 || !std::all_of(first + firstAt_[e], first + firstAt_[e + 1],
                                              [&](int g) { return isDone_[g]; }))
        return;
    for (;;) {
        const std::vector<int> chain = chainOf(e);
        if (chain.size() <= 2) break;
        // The one that leaves the shortest piece. Around long ones there is too much.
        std::size_t best = 0;
        double shortest = std::numeric_limits<double>::infinity();
        for (std::size_t k = 1; k + 1 < chain.size(); ++k) {
            const double length = norm(mesh_.at(chain[k + 1]) - mesh_.at(chain[k - 1]));
            if (!(length < shortest)) continue;
            shortest = length;
            best = k;
        }
        removeTemp(chain[best], e);
        makeRoom();
    }
    chains_.erase(e);
}

/// If an edge has only one facet, that does not divide what is around the edge. Point q on it could
/// not vanish then. So this adds a second facet beside q for the time being. It goes from the edge
/// into the volume on the other side, with a helper in each face that it cuts.
void Recovery::addWing(int e, int q)
{
    const std::vector<int> chain = chainOf(e);
    const auto it = std::find(chain.begin(), chain.end(), q);
    const int start = *(it - 1), end = *(it + 1);
    std::set<int> around;
    for (const int t : mesh_.star(q))
        for (const int v : mesh_.T[t].v)
            if (v != q && v != start && v != end) around.insert(v);

    // The plane goes through the edge and point z. No other vertex may be on it.
    const Tets::Face& f = facets_[facetsAt_[firstAt_[e]]];
    int i = 0;
    while (sorted(f[i], f[(i + 1) % 3]) != edges_[e].ends) ++i;
    const Point3 a = mesh_.at(f[i]), along = mesh_.at(f[(i + 1) % 3]) - a;
    const Point3 up = heightAbove(mesh_.at(f[0]), mesh_.at(f[1]), mesh_.at(f[2]), a).normal;
    const ExactPoint A = mesh_.exact(chain.front()), B = mesh_.exact(chain.back());
    Point3 z;
    std::map<int, int> sides; // of the plane
    for (int attempt = 0;; ++attempt) {
        if (attempt == 50) throw Stuck("there is no plane beside an edge");
        const double angle = mesh_.dice.between(-1, 1);
        z = a + std::cos(angle) * cross(along, up) + norm(along) * std::sin(angle) * up;
        bool isFine = true;
        for (const int v : around) {
            sides[v] = orientExact(A, B, z, mesh_.exact(v));
            isFine = isFine && sides[v] != 0;
        }
        if (isFine) break;
    }

    // From the edge on one side of q to that on the other side
    mesh_.ring(q, start, mesh_.findEdge(q, start), ring_);
    const ExactPoint Q = mesh_.exact(q), S = mesh_.exact(start);
    std::size_t k = 0;
    const auto isBetween = [&](int u, int v) {
        return orientExact(Q, S, mesh_.exact(u), z) > 0 && orientExact(Q, S, z, mesh_.exact(v)) > 0;
    };
    while (k < ring_.v.size() && !isBetween(ring_.v[k], ring_.v[(k + 1) % ring_.v.size()])) ++k;
    if (k == ring_.v.size()) throw Stuck("there is no way around an edge");
    int t = ring_.tets[k], top = start, u = ring_.v[k], v = ring_.v[(k + 1) % ring_.v.size()];
    std::vector<int> points{start};
    while (top != end) {
        // The face with q, u and v is the next one that the plane cuts.
        const Link link = mesh_.T[t].n[mesh_.T[t].indexOf(top)];
        if (link.isLocked()) throw Stuck("a triangle is in the way beside an edge");
        const int next = mesh_.T[link.tet()].v[link.face()];
        const ExactPoint across = meet(mesh_.exact(u), mesh_.exact(v), A, B, z);
        const ExactPoint p = pointAt(Q, 0.5, pointAt(across, -1, Q));
        const int w = mesh_.addVertex(p, Kind::Helper);
        helpers_.push_back(w);
        splitFace(t, mesh_.T[t].indexOf(top), w);
        points.push_back(w);
        if (next == end) break;
        (sides[next] == sides[u] ? u : v) = next;
        top = w;
        for (const int c : mesh_.created()) {
            const Tet& tet = mesh_.T[c];
            if (tet.has(q) && tet.has(w) && tet.has(u) && tet.has(v)) t = c;
        }
    }
    points.push_back(end);

    const int number = int(facets_.size());
    wing_ = {chain.front(), chain.back(), points[1]};
    above_[number] = NONE;
    for (std::size_t j = 0; j + 1 < points.size(); ++j) {
        const Tets::Face face{q, points[j], points[j + 1]};
        const int c = mesh_.findFace(face[0], face[1], face[2]);
        if (c == NONE) throw Stuck("a plane beside an edge has a gap");
        int own = 0;
        while (sorted(mesh_.T[c].face(own)) != sorted(face)) ++own;
        mesh_.setLock(c, own, true);
        facetAt_.add(sorted(face), number);
    }
}

/// Which way the corners i, j and k of a polygon turn: 1 if to the left.
int Recovery::turn(const Polygon& p, int i, int j, int k) const
{
    // If they are on the same side of the facet, they are in line. Numbers take long to tell that.
    if ((p.sides[i] & p.sides[j] & p.sides[k]) != 0) return 0;
    return side(p.v[i], p.v[j], p.v[k], p.up);
}

/// Triangles between one corner of a polygon and all the others. None if one would turn the wrong
/// way.
std::vector<Tets::Face> Recovery::fan(const Polygon& p, int hub) const
{
    std::vector<Tets::Face> triangles;
    const int n = int(p.v.size()),
              first = int(std::find(p.v.begin(), p.v.end(), hub) - p.v.begin());
    for (int k = 1; k + 1 < n; ++k) {
        const int i = (first + k) % n, j = (first + k + 1) % n;
        if (turn(p, first, i, j) <= 0) return {};
        triangles.push_back({hub, p.v[i], p.v[j]});
    }
    return triangles;
}

/// Divides a polygon into triangles by cutting off the best corner each time. None if that fails.
std::vector<Tets::Face> Recovery::ears(const Polygon& p) const
{
    struct Ear {
        int previous, next;
        bool isConvex, isFree;
        int inside;   // a corner in the triangle that would cut this one off, if one is known
        double shape; // of that triangle
    };
    const int n = int(p.v.size());
    std::vector<Ear> at(p.v.size());
    const auto update = [&](int k) {
        Ear& ear = at[k];
        ear.isConvex = turn(p, ear.previous, k, ear.next) > 0;
        ear.isFree = false;
        ear.inside = NONE;
        const Point3 x = mesh_.at(p.v[ear.previous]), y = mesh_.at(p.v[k]),
                     z = mesh_.at(p.v[ear.next]), a = y - x, b = z - y, c = x - z;
        ear.shape = norm(cross(a, b)) / std::max(dot(a, a) + dot(b, b) + dot(c, c), 1e-300);
    };
    for (int k = 0; k < n; ++k) {
        at[k].previous = (k + n - 1) % n;
        at[k].next = (k + 1) % n;
        update(k);
    }
    // If something is in the triangle, then a corner that is not convex is too.
    const auto findInside = [&](int y) {
        const int x = at[y].previous, z = at[y].next;
        for (int w = at[z].next; w != x; w = at[w].next)
            if (!at[w].isConvex && turn(p, x, y, w) >= 0 && turn(p, y, z, w) >= 0 &&
                turn(p, z, x, w) >= 0)
                return w;
        return NONE;
    };
    std::vector<Tets::Face> triangles;
    int start = 0;
    for (int left = n; left > 3; --left) {
        int best;
        do {
            best = NONE;
            int k = start;
            do {
                const Ear& ear = at[k];
                const bool isBlocked = ear.inside != NONE && !at[ear.inside].isConvex;
                if (ear.isConvex && !isBlocked && (best == NONE || ear.shape > at[best].shape))
                    best = k;
                k = ear.next;
            } while (k != start);
            if (best == NONE) return {};
            if (!at[best].isFree) at[best].inside = findInside(best);
            at[best].isFree = at[best].inside == NONE;
        } while (!at[best].isFree);
        const int x = at[best].previous, z = at[best].next;
        triangles.push_back({p.v[x], p.v[best], p.v[z]});
        at[x].next = z;
        at[z].previous = x;
        update(x);
        update(z);
        start = x;
    }
    const int x = at[start].previous, z = at[start].next;
    if (turn(p, x, start, z) <= 0) return {};
    triangles.push_back({p.v[x], p.v[start], p.v[z]});
    return triangles;
}

/// A direction from any point of an edge into a part of what is around it, which is between two
/// facets. Or from any point of a facet to one side of it. `walls` are these facets, and on which
/// side of each the part is.
ExactPoint Recovery::wayInto(const std::map<int, int>& walls, int e) const
{
    Point3 way;
    for (const auto& [g, s] : walls) {
        const Tets::Face& f = facet(g);
        const ExactPoint a = mesh_.exact(f[0]);
        way = way + double(s) * heightAbove(a, mesh_.exact(f[1]), mesh_.exact(f[2]), a).normal;
    }
    if (norm(way) > 0.1) return 1 / norm(way) * way;
    // The two normals are almost opposite, so there may be nothing left of the sum but rounding
    // errors. The facets are close to each other then. What is halfway between two directions in
    // them is exactly between them, and the opposite of that is in the other part.
    const std::array<int, 2>& ends = edges_[e].ends;
    const ExactPoint start = mesh_.exact(ends[0]), along = pointAt(mesh_.exact(ends[1]), -1, start);
    const Point3 u = rounded(along);
    const auto isBeside = [&](int v) { return v != ends[0] && v != ends[1]; };
    ExactPoint between;
    for (const auto& [g, s] : walls) {
        const Tets::Face& f = facet(g);
        const int c = *std::find_if(f.begin(), f.end(), isBeside);
        const ExactPoint d = pointAt(mesh_.exact(c), -1, start);
        const ExactPoint across = pointAt(d, -dot(rounded(d), u) / dot(u, u), along);
        const Point3 v = rounded(across);
        between = pointAt(between, 1 / std::max(std::hypot(v.x, v.y, v.z), 1e-300), across);
    }
    const auto& [g, s] = *walls.begin();
    const auto& [x, y, z] = facet(g);
    const bool isInside = s == orientExact(mesh_.exact(x), mesh_.exact(y), mesh_.exact(z),
                                           pointAt(start, 1, between));
    return isInside ? between : pointAt({}, -1, between);
}

/// What is around point q on the surface: the parts between its facets, and what is left of these
/// facets without it.
Recovery::Around Recovery::lookAround(int q)
{
    Around around;
    around.tets = mesh_.star(q);
    std::map<int, std::map<int, int>> after; // facet -> corner beside q -> the next one
    std::set<int> seen;
    for (const int first : around.tets) {
        if (!seen.insert(first).second) continue;
        Around::Part& part = around.parts.emplace_back();
        std::vector<int> todo{first};
        while (!todo.empty()) {
            const int t = todo.back();
            todo.pop_back();
            for (int i = 0; i < 4; ++i) {
                const Tet& tet = mesh_.T[t];
                const Tets::Face f = tet.face(i);
                if (tet.v[i] == q) {
                    part.outer.push_back(f);
                    continue;
                }
                if (!tet.n[i].isLocked()) {
                    if (seen.insert(tet.n[i].tet()).second) todo.push_back(tet.n[i].tet());
                    continue;
                }
                const int g = facetAt_[sorted(f)];
                const int k = f[0] == q ? 0 : f[1] == q ? 1 : 2;
                int x = f[(k + 1) % 3], y = f[(k + 2) % 3];
                if (side(q, x, y, above(g)) < 0) std::swap(x, y);
                const int s = side(q, x, y, tet.v[i]);
                if (part.walls.emplace(g, s).first->second != s)
                    throw Stuck("something is on both sides of a triangle");
                after[g][x] = y;
                around.faces.push_back(sorted(f));
            }
        }
    }
    for (const auto& [g, next] : after) {
        std::set<int> starts;
        for (const auto& [x, y] : next) starts.insert(x);
        for (const auto& [x, y] : next) starts.erase(y);
        Polygon& p = around.holes[g];
        p.up = above(g);
        p.v.push_back(starts.empty() ? next.begin()->first : *starts.begin());
        for (auto it = next.find(p.v[0]); it != next.end() && it->second != p.v[0];
             it = next.find(it->second)) {
            // This can only happen in a rough plane, if some of its triangles are turned over.
            if (p.v.size() > next.size()) throw Stuck("the triangles around a point overlap");
            p.v.push_back(it->second);
        }
        p.sides.assign(p.v.size(), 0);
        for (int i = 0; i < 3 && g < int(facets_.size()) && g != plane_; ++i)
            for (const int v : chainOf(edgesOf_[g][i]))
                if (const auto it = std::find(p.v.begin(), p.v.end(), v); it != p.v.end())
                    p.sides[std::size_t(it - p.v.begin())] |= 1 << i;
    }
    return around;
}

/// Divides the holes that q leaves in its facets into triangles, and looks for a corner in each
/// part that sees all of it. Of all ways to do that this takes the best one.
Recovery::Filling Recovery::fillingOf(const Around& around, bool isOnEdge) const
{
    Filling best;
    std::pair<int, double> bestRank{-1, 0}; // the number of corners, and the worst tetrahedron
    std::vector<int> hubs = around.holes.begin()->second.v;
    if (isOnEdge) hubs = {hubs.front(), hubs.back()};
    hubs.push_back(NONE);
    for (const int hub : hubs) {
        if (hub == NONE && bestRank.first == int(around.parts.size())) break; // good enough
        Filling next;
        bool isValid = true;
        for (const auto& [g, polygon] : around.holes) {
            next.triangles[g] = hub == NONE ? ears(polygon) : fan(polygon, hub);
            isValid = isValid && !next.triangles[g].empty();
        }
        if (!isValid) continue;
        std::pair<int, double> rank{0, 1};
        for (const Around::Part& part : around.parts) {
            std::vector<Tets::Face>& faces = next.faces.emplace_back(part.outer);
            for (const auto& [g, s] : part.walls)
                for (const Tets::Face& t : next.triangles[g])
                    faces.push_back(s > 0 ? t : Tets::Face{t[0], t[2], t[1]});
            const Corner corner = bestCorner(mesh_, faces, fullness, 1e-9);
            next.corners.push_back(corner.v);
            if (corner.v == NONE) continue;
            ++rank.first;
            rank.second = std::min(rank.second, corner.worst);
        }
        if (rank <= bestRank) continue;
        bestRank = rank;
        best = std::move(next);
    }
    if (bestRank.first < 0) throw Stuck("a hole in the surface cannot be closed");
    return best;
}

/// Takes point q off the surface. e is the edge on which it is, or NONE if it is inside a facet.
void Recovery::removeTemp(int q, int e)
{
    if (e != NONE && numberOfFacets(e) == 1) addWing(e, q);
    const Around around = lookAround(q);
    if (around.holes.empty()) { // what covers a rough plane has passed by it
        letGo(q);
        return;
    }
    Filling filling = fillingOf(around, e != NONE);
    std::vector<Tets::Corners> fresh;
    for (std::size_t k = 0; k < around.parts.size(); ++k) {
        int v = filling.corners[k];
        // A new point: every short step from q in this direction gets to a place that sees all.
        if (v == NONE) v = newApex(filling.faces[k], q, wayInto(around.parts[k].walls, e));
        joinTo(v, filling.faces[k], fresh_);
        fresh.insert(fresh.end(), fresh_.begin(), fresh_.end());
    }
    if (!mesh_.replace(around.tets, fresh, true))
        throw Stuck("a point cannot be taken off the surface");

    // The new triangles take over the locks, apart from those of the wing.
    for (const Tets::Face& f : around.faces) facetAt_.remove(f);
    filling.triangles.erase(int(facets_.size()));
    Table<3> locks;
    for (const auto& [g, triangles] : filling.triangles)
        for (const Tets::Face& t : triangles) {
            locks.add(sorted(t), g);
            facetAt_.add(sorted(t), g) = g;
        }
    for (const int t : std::vector<int>(mesh_.created()))
        for (int i = 0; i < 4; ++i)
            if (locks[sorted(mesh_.T[t].face(i))] != NONE) mesh_.setLock(t, i, true);
    if (e == NONE) return;
    std::vector<int>& chain = chains_[e];
    const auto it = std::find(chain.begin(), chain.end(), q);
    const int x = *(it - 1), y = *(it + 1);
    mesh_.lockedEdges.remove(sorted(x, q));
    mesh_.lockedEdges.remove(sorted(q, y));
    mesh_.lockedEdges.add(sorted(x, y), e);
    chain.erase(it);
}

/// A new vertex that sees all faces of a shell. Vertex q is on its border, and the direction goes
/// inside.
int Recovery::newApex(const std::vector<Tets::Face>& faces, int q, const ExactPoint& direction)
{
    const ExactPoint start = mesh_.exact(q);
    const int v = mesh_.addVertex(start, Kind::Helper);
    place(faces, v);
    if (!seesAll(mesh_, faces, v)) {
        double reach = std::numeric_limits<double>::infinity();
        for (const int w : cornersOf(faces))
            if (w != q) reach = std::min(reach, mesh_.distance(q, w));
        const auto findPlace = [&] {
            for (int digits = 60; digits < 6000; digits = digits * 5 / 4)
                for (int k = 1; k < digits; k += std::max(1, digits / 24)) {
                    const ExactPoint p = pointAt(start, std::ldexp(reach, -k), direction);
                    mesh_.move(v, shortened(p, std::ldexp(reach, -digits)));
                    if (seesAll(mesh_, faces, v)) return true;
                }
            return false;
        };
        if (!findPlace()) throw Stuck("there is no room beside the surface");
    }
    helpers_.push_back(v);
    return v;
}

} // namespace adelaide::detail
