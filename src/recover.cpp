#include "recover.hpp"
#include "stop.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace adelaide::detail {

Recovery::Recovery(Tets& mesh, const std::vector<Tets::Face>& facets, RecoveryLimits limits)
    : mesh_(mesh), facets_(facets), limits_(limits), isDone_(facets.size(), false),
      above_(facets.size() + 1, NONE)
{
    edgesOf_.reserve(facets.size());
    edgeAt_.reserve(facets.size() * 3 / 2);
    facetAt_.reserve(facets.size());
    for (int g = 0; g < int(facets.size()); ++g) {
        checkStop(g);
        std::array<int, 3> edges;
        for (int i = 0; i < 3; ++i) {
            const auto ends = sorted(facets[g][i], facets[g][(i + 1) % 3]);
            edges[i] = edgeAt_.add(ends, int(edges_.size()));
            if (edges[i] == int(edges_.size())) edges_.push_back({ends});
        }
        edgesOf_.push_back(edges);
        facetAt_.add(sorted(facets[g]), g);
    }
    count.edges = int(edges_.size());
    firstAt_.assign(edges_.size() + 1, 0);
    for (const auto& edges : edgesOf_)
        for (const int e : edges) ++firstAt_[e + 1];
    for (std::size_t e = 0; e < edges_.size(); ++e) firstAt_[e + 1] += firstAt_[e];
    facetsAt_.resize(3 * facets.size());
    std::vector<int> next(firstAt_.begin(), firstAt_.end() - 1);
    for (int g = 0; g < int(facets.size()); ++g)
        for (const int e : edgesOf_[g]) facetsAt_[next[e]++] = g;
}

/// Looks which edges are in the mesh.
void Recovery::findEdges()
{
    for (Edge& e : edges_) e.isDone = false;
    mesh_.lockedEdges.clear();
    mesh_.lockedEdges.reserve(edges_.size());
    for (const Tet& t : mesh_.T) {
        checkStop();
        if (t.v[0] == NONE) continue;
        for (const auto& [i, j] : EDGE)
            if (const int e = edgeAt_[sorted(t.v[i], t.v[j])]; e != NONE && !edges_[e].isDone)
                edgeDone(e);
    }
}

void Recovery::edgeDone(int e)
{
    edges_[e].isDone = true;
    mesh_.lockedEdges.add(edges_[e].ends, e);
}

void Recovery::facetDone(int g)
{
    isDone_[g] = true;
    const Tets::Face& f = facets_[g];
    const int t = mesh_.findFace(f[0], f[1], f[2]);
    const Tet& tet = mesh_.T[t];
    int i = 0;
    while (tet.v[i] == f[0] || tet.v[i] == f[1] || tet.v[i] == f[2]) ++i;
    mesh_.setLock(t, i, true);
}

bool Recovery::isReady(int g) const
{
    const auto [a, b, c] = edgesOf_[g];
    return edges_[a].isDone && edges_[b].isDone && edges_[c].isDone;
}

/// The short ones first: they cross less, and after that the long ones do too.
void Recovery::sortByLength(std::vector<int>& edges) const
{
    const auto length = [&](int e) {
        return norm(mesh_.at(edges_[e].ends[1]) - mesh_.at(edges_[e].ends[0]));
    };
    std::stable_sort(edges.begin(), edges.end(),
                     [&](int e, int f) { return length(e) < length(f); });
}

/// Tries to do something for each item, first in this order and then in another one, as long as
/// that helps for some, but no more than so many rounds. Returns those that are left.
template <class Attempt, class Success>
std::vector<int> Recovery::work(std::vector<int> items, int rounds, const Attempt& attempt,
                                const Success& success)
{
    for (int round = 0; round < rounds && !items.empty(); ++round) {
        if (round > 0) mesh_.dice.shuffle(items);
        std::vector<int> rest;
        for (const int x : items)
            if (attempt(x))
                success(x);
            else
                rest.push_back(x);
        const std::size_t solved = items.size() - rest.size();
        const bool isWorthIt = 4 * solved > items.size();
        items = std::move(rest);
        if (!isWorthIt) break;
    }
    return items;
}

/// The edges that are not in the mesh, the short ones first.
std::vector<int> Recovery::missingEdges()
{
    std::vector<int> edges;
    for (int e = 0; e < int(edges_.size()); ++e)
        if (!edges_[e].isDone) edges.push_back(e);
    mesh_.dice.shuffle(edges);
    sortByLength(edges);
    return edges;
}

/// Tries to bring these edges into the mesh with swaps. Returns those that are left.
std::vector<int> Recovery::edgeSwaps(std::vector<int> edges, int rounds, int& counter)
{
    return work(
        std::move(edges), rounds, [&](int e) { return edgeByFlips(e); },
        [&](int e) {
            edgeDone(e);
            ++counter;
        });
}

/// Swaps in another mesh, which has nothing flat in these planes. As long as that is so, the edges
/// there are easy. If a lot of them are left, the first mesh gets its chance, too. Returns the
/// edges that are left in the better one of the two.
std::vector<int> Recovery::swapsWithCare(Tets::RoughPlanes rough)
{
    const double all = double(missingEdges().size());
    const RecoveryCount before = count;
    std::vector<Point3> points;
    for (const Vertex& v : mesh_.V)
        if (v.kind == Kind::Given) points.push_back(v.p);
    Tets other = std::exchange(mesh_, delaunay(points, mesh_.dice.next(), std::move(rough)));
    const auto swapMeshes = [&] {
        std::swap(mesh_, other);
        placed_.clear();
        tried_.clear();
        findEdges();
    };
    findEdges();
    std::vector<int> edges = missingEdges();
    // If a whole solid is as flat as a rough plane, nothing but flat tetrahedra can fill it.
    const bool isUseless = double(edges.size()) > 1.5 * all;
    if (!isUseless) {
        mesh_.isCareful = true;
        edgeSwaps(std::move(edges), 6, count.bySwaps);
        if (limits_.planes) planesRoughly();
        mesh_.isCareful = false;
        mesh_.rough = {};
        tried_.clear();
        edges = edgeSwaps(missingEdges(), 6, count.bySwaps);
        count.exactly = int(chains_.size());
        if (double(edges.size() + chains_.size()) <= 0.1 * all) return edges;
    }

    const RecoveryCount careful = std::exchange(count, before);
    std::vector<int> helpers = std::exchange(helpers_, {});
    auto chains = std::exchange(chains_, {});
    swapMeshes();
    std::vector<int> left = edgeSwaps(missingEdges(), 6, count.bySwaps);
    if (isUseless || left.size() <= edges.size() + chains.size()) return left;
    swapMeshes();
    count = careful;
    helpers_ = std::move(helpers);
    for (auto& [e, chain] : chains) chainDone(e, std::move(chain));
    return edges;
}

void Recovery::run()
{
    findEdges(); // most of them are there already
    Tets::RoughPlanes rough = findRoughPlanes();
    std::vector<int> edges = rough.planes.empty() ? edgeSwaps(missingEdges(), 6, count.bySwaps)
                                                  : swapsWithCare(std::move(rough));
    edges = work(
        std::move(edges), 1, [&](int e) { return edgeByHelpers(e); },
        [&](int e) {
            edgeDone(e);
            ++count.byHelpers;
        });
    sweep();
    edges = edgeSwaps(std::move(edges), 2, count.byHelpers);

    sortByLength(edges);
    mostPoints_ = double(mesh_.V.size()) + 5 * limits_.points;
    count.exactly += int(edges.size());
    if (limits_.planes) planesExactly(edges);
    edgesExactly(edges);

    // Now the triangles.
    for (int t = 0; t < int(mesh_.T.size()); ++t) {
        checkStop(t);
        if (!mesh_.isUsed(t)) continue;
        for (int i = 0; i < 4; ++i) {
            if (mesh_.T[t].n[i].isLocked()) continue;
            const int g = facetAt_[sorted(mesh_.T[t].face(i))];
            if (g == NONE) continue;
            isDone_[g] = true;
            mesh_.setLock(t, i, true);
        }
    }
    std::vector<int> facets;
    for (int g = 0; g < int(facets_.size()); ++g)
        if (!isDone_[g]) facets.push_back(g);
    mesh_.dice.shuffle(facets);
    facets = work(
        std::move(facets), 3, [&](int g) { return !isInPieces(g) && facetBySwaps(g); },
        [&](int g) {
            facetDone(g);
            ++count.facetsBySwaps;
        });
    facets = work(
        std::move(facets), 1, [&](int g) { return !isInPieces(g) && facetByHelpers(g); },
        [&](int g) {
            facetDone(g);
            ++count.facetsByHelpers;
        });
    sweep();

    for (const int g : facets) {
        allowPoints(1);
        facetExactly(g);
    }
    count.facetsExactly = int(facets.size());
    for (int e = 0; e < int(edges_.size()); ++e) takeOffEdge(e);
    snap();
    tried_.clear();
    sweep();
    for (const Tets::Face& f : facets_)
        if (!hasFacet(f)) throw Stuck("a triangle is missing");
    count.helpers = int(helpers().size());
    mesh_.lockedEdges.clear(); // now they all have locked faces
}

// ---- What is in the way ----

/// How the line between a and b goes through triangle x, y, z: 0 if it does not, 1 if it goes
/// through the inside, 2 if it goes through an edge or a corner. If they have a corner in common,
/// that does not count.
int Recovery::facesCut(int a, int b, int x, int y, int z) const
{
    if (a == x || a == y || a == z || b == x || b == y || b == z) return 0;
    if (side(x, y, z, a) * side(x, y, z, b) >= 0) return 0;
    const int s = side(a, b, x, y), u = side(a, b, y, z), v = side(a, b, z, x);
    if (std::max({s, u, v}) > 0 && std::min({s, u, v}) < 0) return 0;
    return s != 0 && u != 0 && v != 0 ? 1 : 2;
}

/// Whether the lines ab and xy cross, not counting their ends. At least one of the others must not
/// be in one plane with them.
bool Recovery::cutsEdge(int a, int b, int x, int y, const int* others, int number) const
{
    if (a == x || a == y || b == x || b == y || side(a, b, x, y) != 0) return false;
    for (int k = 0; k < number; ++k) {
        const int w = others[k];
        if (w != a && w != b && w != x && w != y && side(a, b, x, w) * side(a, b, y, w) < 0 &&
            side(x, y, a, w) * side(x, y, b, w) < 0)
            return true;
    }
    return false;
}

void Recovery::findCrossed(int a, int b, Crossed& found)
{
    found.faces.clear();
    found.edges.clear();
    found.on = NONE;
    Table<2> seen; // edges
    visited_.resize(mesh_.T.size(), 0);
    ++visit_;
    const auto add = [&](int t) {
        if (visited_[t] == visit_) return;
        visited_[t] = visit_;
        todo_.push_back(t);
    };
    todo_.clear();
    const int first = mesh_.between(a, b);
    if (mesh_.T[first].has(a) && mesh_.T[first].has(b)) return;
    add(first);
    while (!todo_.empty()) {
        const int t = todo_.back();
        todo_.pop_back();
        const Tet& tet = mesh_.T[t];
        // On which side of each face are a and b, and how does the line pass each edge?
        std::array<int, 4> apart;
        for (int i = 0; i < 4; ++i) {
            const Tets::Face f = tet.face(i);
            const auto sideOf = [&](int v) {
                if (f[0] == v || f[1] == v || f[2] == v) return 0;
                return tet.v[i] == v ? 1 : side(f[0], f[1], f[2], v);
            };
            apart[i] = sideOf(a) * sideOf(b);
        }
        std::array<std::array<int, 4>, 4> pass{};
        for (const auto& [i, j] : EDGE) {
            const int x = tet.v[i], y = tet.v[j];
            if (x == a || x == b || y == a || y == b) continue;
            pass[i][j] = side(a, b, x, y);
            pass[j][i] = -pass[i][j];
        }
        for (int i = 0; i < 4; ++i) {
            const auto& [x, y, z] = FACE[i];
            if (apart[i] >= 0 || pass[x][y] == 0 || pass[x][y] != pass[y][z] ||
                pass[y][z] != pass[z][x])
                continue;
            const Link link = tet.n[i];
            if (link.isEnd() || visited_[link.tet()] == visit_) continue;
            found.faces.push_back({t, i});
            add(link.tet());
        }
        for (const auto& [i, j] : EDGE) {
            const int x = tet.v[i], y = tet.v[j];
            if (x == a || x == b || y == a || y == b || pass[i][j] != 0) continue;
            const auto& [k, l] = REST[i][j];
            if (!(pass[i][k] * pass[j][k] < 0 && apart[l] < 0) &&
                !(pass[i][l] * pass[j][l] < 0 && apart[k] < 0))
                continue;
            if (seen[sorted(x, y)] != NONE) continue;
            seen.add(sorted(x, y), 0);
            found.edges.push_back({t, x, y});
            // The line goes on in both directions, each time into one tetrahedron at the edge, or
            // along a face between two of them.
            mesh_.ring(x, y, t, ring_);
            const std::size_t n = ring_.v.size();
            int now = side(x, y, ring_.v[0], b);
            for (std::size_t m = 0; m < ring_.tets.size(); ++m) {
                const int next = side(x, y, ring_.v[(m + 1) % n], b);
                if (now * next <= 0) add(ring_.tets[m]);
                now = next;
            }
        }
        for (int i = 0; i < 4; ++i) {
            const int v = tet.v[i];
            if (v == a || v == b || pass[i][0] != 0 || pass[i][1] != 0 || pass[i][2] != 0 ||
                pass[i][3] != 0)
                continue;
            // It is on the straight line, but is it between a and b?
            bool isOn = true;
            const Point3 p = mesh_.at(a), q = mesh_.at(b), r = mesh_.at(v);
            for (double Point3::*const x : {&Point3::x, &Point3::y, &Point3::z})
                isOn = isOn && std::min(p.*x, q.*x) <= r.*x && r.*x <= std::max(p.*x, q.*x);
            if (!isOn) continue;
            found.on = v;
            return;
        }
    }
}

// ---- Swaps ----

namespace {

constexpr double NEVER = std::numeric_limits<double>::infinity();
double sum(double x, double y) { return x + y; }

} // namespace

/// Removes the edge xy of tetrahedron t from the mesh, if the line ab then crosses fewer things
/// than now, or with a slack of 1 not more.
bool Recovery::swapEdgeOff(int a, int b, int t, int x, int y, int slack)
{
    mesh_.ring(x, y, t, ring_, LARGEST_RING);
    if (!ring_.isClosed || ring_.isLocked) return false;
    // The same signs are needed again and again: on which side the line passes an edge.
    constexpr int UNKNOWN = 2;
    std::array<std::array<signed char, LARGEST_RING + 2>, LARGEST_RING + 2> known;
    for (auto& row : known) row.fill(UNKNOWN);
    slot_.resize(mesh_.V.size());
    slot_[x] = LARGEST_RING;
    slot_[y] = LARGEST_RING + 1;
    for (std::size_t k = 0; k < ring_.v.size(); ++k) slot_[ring_.v[k]] = int(k);
    const auto passes = [&](int p, int q) {
        const int i = slot_[p], j = slot_[q];
        if (known[i][j] == UNKNOWN) {
            const bool isJoined = p == a || p == b || q == a || q == b;
            known[i][j] = (signed char)(isJoined ? 0 : side(a, b, p, q));
            known[j][i] = (signed char)(-known[i][j]);
        }
        return int(known[i][j]);
    };
    const auto cutsFace = [&](int p, int q, int s) { // through the inside
        const int u = passes(p, q);
        return u != 0 && passes(q, s) == u && passes(s, p) == u &&
               side(p, q, s, a) * side(p, q, s, b) < 0;
    };
    // At most two vertices of the ring are in one plane with xy.
    const std::array<int, 5> others{ring_.v[0], ring_.v[1], ring_.v[2], x, y};
    const auto cutsLine = [&](int p, int q, int number) {
        return passes(p, q) == 0 && cutsEdge(a, b, p, q, others.data(), number);
    };

    int now = cutsLine(x, y, 3);
    for (const int v : ring_.v) now += cutsFace(x, y, v);
    const auto triangle = [&](int p, int q, int s) {
        if (mesh_.isFlat({p, q, s, y}) || mesh_.isFlat({p, s, q, x})) return NEVER;
        return double(cutsFace(p, q, s));
    };
    const auto diagonal = [&](int p, int q) {
        return double(cutsFace(p, q, x) + cutsFace(p, q, y) + cutsLine(p, q, 5));
    };
    return removeEdge(mesh_, x, y, t, now + slack, triangle, diagonal, sum);
}

/// The same for face i of tetrahedron t.
bool Recovery::swapFaceOff(int a, int b, int t, int i, int slack)
{
    const FaceSwap swap(mesh_, t, i);
    const Tets::Face f = mesh_.T[t].face(i);
    bool canSwap = swap.isPossible();
    for (const Tets::Corners& c : swap.fresh) canSwap = canSwap && !mesh_.isFlat(c);
    if (!canSwap) {
        for (int k = 0; k < 3; ++k)
            if (swapEdgeOff(a, b, t, f[k], f[(k + 1) % 3], slack)) return true;
        return false;
    }
    const int p = swap.fresh[0][3], q = swap.fresh[0][2];
    int after = cutsEdge(a, b, p, q, f.data(), 3);
    for (const int v : f) after += facesCut(a, b, v, p, q) == 1;
    return after < 1 + slack && mesh_.replace(swap.old, swap.fresh);
}

/// Makes the ring around an edge smaller until swapEdgeOff can remove it.
bool Recovery::loosen(int a, int b, int x, int y)
{
    const int first = mesh_.findEdge(x, y);
    if (first == NONE) return false; // it has gone in the meantime
    mesh_.ring(x, y, first, ring_, LARGEST_RING);
    if (!ring_.isClosed || ring_.isLocked) return false;
    const std::vector<int> around = ring_.v;
    for (const int v : around)
        for (const int w : {x, y}) {
            const int t = mesh_.findEdge(w, v);
            if (t == NONE || !swapEdgeOff(a, b, t, w, v, 1)) continue;
            if (swapEdgeOff(a, b, mesh_.findEdge(x, y), x, y, 0)) return true;
        }
    return false;
}

/// Swaps away what is in the way of an edge until it is in the mesh.
bool Recovery::edgeBySwaps(int e)
{
    const auto [a, b] = edges_[e].ends;
    if (!limits_.swaps) return mesh_.findEdge(a, b) != NONE;
    struct Job {
        int t, x, y, z; // edge xy of a tetrahedron, or its face xyz
    };
    std::vector<Job> jobs;
    const auto swapOff = [&, from = a, to = b](const Job& job, int slack) {
        const auto& [t, x, y, z] = job;
        const Tet& tet = mesh_.T[t]; // earlier swaps may have changed it
        if (!tet.has(x) || !tet.has(y) || (z != NONE && !tet.has(z))) return false;
        if (z == NONE) return swapEdgeOff(from, to, t, x, y, slack);
        int i = 0;
        while (tet.v[i] == x || tet.v[i] == y || tet.v[i] == z) ++i;
        return swapFaceOff(from, to, t, i, slack);
    };
    int sideways = 2; // swaps after which it may cross as much as before
    for (int round = 0; round < 100; ++round) {
        if (mesh_.findEdge(a, b) != NONE) return true;
        findCrossed(a, b, crossed_);
        if (crossed_.on != NONE) return false;
        jobs.clear();
        jobs.reserve(crossed_.count());
        for (const auto& [t, i] : crossed_.faces) {
            const Tets::Face f = mesh_.T[t].face(i);
            jobs.push_back({t, f[0], f[1], f[2]});
        }
        for (const auto& [t, x, y] : crossed_.edges) jobs.push_back({t, x, y, NONE});
        mesh_.dice.shuffle(jobs);
        bool hasHelped = false;
        for (const Job& job : jobs) hasHelped |= swapOff(job, 0);
        int attempts = 3; // more take too long
        for (std::size_t k = 0; k < jobs.size() && attempts > 0 && !hasHelped; ++k) {
            if (jobs[k].z != NONE) continue;
            --attempts;
            hasHelped = loosen(a, b, jobs[k].x, jobs[k].y);
        }
        if (hasHelped) continue;
        if (sideways-- == 0) return false;
        for (std::size_t k = 0; k < jobs.size() && !hasHelped; ++k) hasHelped = swapOff(jobs[k], 1);
        if (!hasHelped) return false;
    }
    return mesh_.findEdge(a, b) != NONE;
}

/// The edges of the mesh that go through the inside of a facet. Its own edges must be there, maybe
/// in pieces.
std::vector<Recovery::Crossed::Bar> Recovery::piercing(int g)
{
    const Tets::Face& f = facets_[g];
    std::vector<Crossed::Bar> found;
    Table<2> seen;
    const auto look = [&](int t, int p, int q) {
        const auto key = sorted(p, q);
        if (seen[key] != NONE) return;
        seen.add(key, 0);
        if (facesCut(p, q, f[0], f[1], f[2]) == 1) found.push_back({t, p, q});
    };
    for (const int e : edgesOf_[g]) {
        const std::vector<int> chain = chainOf(e);
        for (std::size_t i = 0; i + 1 < chain.size(); ++i) {
            mesh_.ring(chain[i], chain[i + 1], mesh_.findEdge(chain[i], chain[i + 1]), ring_);
            for (std::size_t k = 0; k < ring_.v.size(); ++k)
                look(ring_.tets[k], ring_.v[k], ring_.v[(k + 1) % ring_.v.size()]);
        }
    }
    for (std::size_t k = 0; k < found.size(); ++k) {
        mesh_.ring(found[k].x, found[k].y, found[k].t, ring_);
        for (const int t : ring_.tets)
            for (const auto& [i, j] : EDGE) look(t, mesh_.T[t].v[i], mesh_.T[t].v[j]);
    }
    return found;
}

/// Swaps the edges away that go through a facet until it is in the mesh. Each success can make it
/// possible for others beside it.
bool Recovery::facetBySwaps(int g)
{
    const Tets::Face& f = facets_[g];
    if (!limits_.swaps) return hasFacet(f);
    const auto isBar = [&](int p, int q) { return facesCut(p, q, f[0], f[1], f[2]) == 1; };
    const auto swapOff = [&](const Crossed::Bar& bar, int limit) {
        const auto& [old, x, y] = bar;
        const int t = mesh_.T[old].has(x) && mesh_.T[old].has(y) ? old : mesh_.findEdge(x, y);
        if (t == NONE) return false; // it has gone in the meantime
        const auto triangle = [&, p = x, q = y](int r, int s, int u) {
            return side(r, s, u, q) > 0 && side(r, u, s, p) > 0 ? 0 : NEVER;
        };
        const auto diagonal = [&](int p, int q) { return double(isBar(p, q)); };
        return removeEdge(mesh_, x, y, t, limit, triangle, diagonal, sum);
    };
    std::vector<Crossed::Bar> bars = piercing(g);
    for (int sideways = 6;; --sideways) {
        mesh_.dice.shuffle(bars);
        const auto addNew = [&] {
            for (const int t : std::vector<int>(mesh_.created()))
                for (const auto& [i, j] : EDGE) {
                    const int x = mesh_.T[t].v[i], y = mesh_.T[t].v[j];
                    if (isBar(x, y)) bars.push_back({t, x, y});
                }
        };
        for (std::size_t k = 0; k < bars.size(); ++k)
            if (swapOff(bars[k], 1)) addNew();
        if (hasFacet(f)) return true;
        if (sideways == 0) return false;
        // Now those that leave as many as before
        const std::vector<Crossed::Bar> left = piercing(g);
        bars.clear();
        for (std::size_t k = 0; k < left.size() && bars.empty(); ++k)
            if (swapOff(left[k], 2)) addNew();
        if (bars.empty()) return false;
    }
}

// ---- Helpers ----

/// Adds a point in the volume. The tetrahedra in `force` have to make way for it, if possible.
bool Recovery::putHelper(Point3 p, int near, const std::vector<int>& force)
{
    const int v = mesh_.addVertex(p, Kind::Helper);
    const int t = mesh_.locate(v, near, false);
    if (t == NONE || (!mesh_.dig(v, t, {force}) && (force.empty() || !mesh_.dig(v, t)))) {
        mesh_.popVertex();
        return false;
    }
    mesh_.fill(v);
    helpers_.push_back(v);
    return true;
}

/// Moves a helper a little, off an edge or a triangle of the surface that it is on by chance.
bool Recovery::nudge(int v)
{
    shellOf(mesh_, v, shell_);
    const ExactPoint before = mesh_.exact(v);
    const Point3 p = mesh_.at(v);
    double part = 0.3;
    for (int k = 0; k < 40; ++k) {
        part *= 0.8;
        mesh_.move(v, p + part * somewhere(shell_.tets, before));
        if (seesAll(mesh_, shell_.faces, v)) return true;
    }
    mesh_.move(v, before);
    return false;
}

namespace {

Point3 between(double part, Point3 a, Point3 b) { return a + part * (b - a); }

/// About where the line from a to b goes through the plane of a triangle.
Point3 crossing(Point3 a, Point3 b, Point3 x, Point3 y, Point3 z)
{
    const Point3 n = cross(y - x, z - x);
    const double above = dot(n, a - x), below = dot(n, b - x), part = above / (above - below);
    return between(part > 0 && part < 1 ? part : 0.5, a, b);
}

} // namespace

/// Swaps, and if the edge is in a plane where others are in the way, flips those.
bool Recovery::edgeByFlips(int e)
{
    constexpr std::size_t MANY = 4;
    const auto [a, b] = edges_[e].ends;
    if (mesh_.findEdge(a, b) != NONE) return true;
    const Tets::Plane* const rough = mesh_.isCareful ? mesh_.roughPlane(a, b) : nullptr;
    const auto flips = [&, from = a, to = b] {
        if (rough) return flipAway(*rough, from, to, limits_.helpers);
        findCrossed(from, to, crossed_);
        if (crossed_.on != NONE || crossed_.edges.empty()) return false;
        const auto [t, x, y] = crossed_.edges[mesh_.dice.below(int(crossed_.edges.size()))];
        const Point3 n = cross(mesh_.at(y) - mesh_.at(x), mesh_.at(from) - mesh_.at(x));
        const double size = norm(n);
        return size > 0 &&
               flipAway({{x, y, from}, mesh_.at(x), 1 / size * n, 0}, from, to, limits_.helpers);
    };
    // Swaps need fewer helpers. But if a lot is in the way, they take long and hardly ever succeed.
    findCrossed(a, b, crossed_);
    return (crossed_.count() >= MANY && flips()) || edgeBySwaps(e) || flips() || edgeBySwaps(e);
}

/// When that does not help either, adds a point beside whatever blocks the edge, and tries again.
bool Recovery::edgeByHelpers(int e)
{
    if (!limits_.helpers) return false;
    const auto [a, b] = edges_[e].ends;
    constexpr std::size_t FEW = 25; // with more it takes long and hardly ever succeeds
    findCrossed(a, b, crossed_);
    if (crossed_.count() > FEW) return false;
    const Point3 A = mesh_.at(a), B = mesh_.at(b);
    Dice& dice = mesh_.dice;
    std::size_t least = std::numeric_limits<std::size_t>::max();
    for (int attempts = 8; attempts > 0; --attempts) {
        if (edgeByFlips(e)) return true;
        findCrossed(a, b, crossed_);
        if (crossed_.count() < least) {
            least = crossed_.count();
            attempts = 8;
        }
        if (crossed_.on != NONE) {
            if (mesh_.V[crossed_.on].kind != Kind::Helper || !nudge(crossed_.on)) return false;
        } else if (!crossed_.edges.empty()) {
            // The two edges cross. Halfway to an end of the other one, a little off their plane
            Crossed::Bar bar = crossed_.edges[dice.below(int(crossed_.edges.size()))];
            if (dice.below(2) == 0) std::swap(bar.x, bar.y);
            const Point3 X = mesh_.at(bar.x), along = mesh_.at(bar.y) - X, n = cross(B - A, along);
            const double square = std::max(dot(n, n), 1e-300);
            const Point3 s = A + dot(cross(X - A, along), n) / square * (B - A);
            const Point3 p = between(0.5, s, X);
            const double off = (dice.below(2) == 0 ? -0.1 : 0.1) * norm(p - X);
            putHelper(p + off / std::sqrt(square) * n, mesh_.V[a].tet);
        } else if (!crossed_.faces.empty()) {
            // Between the place where it goes through a face and an edge of that, best a locked one
            const auto [t, i] = crossed_.faces[dice.below(int(crossed_.faces.size()))];
            const Tets::Face f = mesh_.T[t].face(i);
            const Point3 s = crossing(A, B, mesh_.at(f[0]), mesh_.at(f[1]), mesh_.at(f[2]));
            std::vector<int> choice;
            for (int k = 0; k < 3; ++k)
                if (mesh_.lockedEdges[sorted(f[k], f[(k + 1) % 3])] != NONE) choice.push_back(k);
            const int k = choice.empty() ? dice.below(3) : choice[dice.below(int(choice.size()))];
            const Point3 p = 1.0 / 3 * (s + mesh_.at(f[k]) + mesh_.at(f[(k + 1) % 3]));
            putHelper(p, mesh_.V[a].tet, {t, mesh_.T[t].n[i].tet()});
        } else {
            return false;
        }
    }
    return edgeByFlips(e);
}

bool Recovery::facetByHelpers(int g)
{
    if (!limits_.helpers) return false;
    const Tets::Face& f = facets_[g];
    for (int attempt = 0; attempt < 6; ++attempt) {
        if (facetBySwaps(g)) return true;
        const std::vector<Crossed::Bar> bars = piercing(g);
        if (bars.empty()) return false;
        Crossed::Bar bar = bars[mesh_.dice.below(int(bars.size()))];
        if (mesh_.dice.below(2) == 0) std::swap(bar.x, bar.y);
        const Point3 X = mesh_.at(bar.x), s = crossing(X, mesh_.at(bar.y), mesh_.at(f[0]),
                                                       mesh_.at(f[1]), mesh_.at(f[2]));
        putHelper(between(0.5, s, X), bar.t);
    }
    return facetBySwaps(g);
}

} // namespace adelaide::detail
