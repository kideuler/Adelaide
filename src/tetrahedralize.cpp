// The surface of a solid in, tetrahedra out (docs/algorithm.md, section 12).
#include "environment.hpp"
#include "front3.hpp"
#include "improve.hpp"
#include "recover.hpp"
#include "regions.hpp"
#include "sizes.hpp"
#include "skin.hpp"
#include "stop.hpp"
#include "tets.hpp"
#include "triangulate.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <string>
#include <utility>

namespace adelaide {

namespace {

using namespace detail;

constexpr int MOST_TRIES = 20; // with other random numbers each time
/// If h grows too fast at a few places after so many rounds, that does not matter any more.
constexpr int ENOUGH_ROUNDS = 3;

/// A mesh in which all facets are faces. How long that takes for a difficult surface is a matter of
/// luck, and most attempts are done long before an unlucky one would be. So each has a limit. It
/// grows, because a few surfaces do need more.
Tets enclose(const Skin& skin, int attempt)
{
    Tets mesh = delaunay(skin.points, std::uint64_t(attempt));
    const std::vector<Tets::Face> triangles = skin.triangles();
    RecoveryLimits limits;
    limits.points = 100 * std::pow(1.5, attempt);
    Recovery(mesh, triangles, limits).run();
    return mesh;
}

/// How long the edges at the points of the surface are. 0 at a point without triangles.
struct EdgeLengths {
    std::vector<double> mean, longest;
};

EdgeLengths edgeLengthsOf(const Skin& skin)
{
    const std::vector<double> none(skin.points.size(), 0);
    EdgeLengths edges{none, none};
    std::vector<double> count = none;
    for (const Facet& f : skin.facets)
        for (const auto& [a, b] : {std::pair(f.a, f.b), std::pair(f.b, f.c), std::pair(f.c, f.a)}) {
            const double length = norm(skin.points[b] - skin.points[a]);
            for (const int v : {a, b}) {
                edges.mean[v] += length;
                edges.longest[v] = std::max(edges.longest[v], length);
                ++count[v];
            }
        }
    for (std::size_t v = 0; v < count.size(); ++v)
        if (count[v] > 0) edges.mean[v] /= count[v];
    return edges;
}

/// The part of a mesh that is inside, with the sizes there. The first vertices are the points of
/// the surface. Those without triangles come again later, like the others inside.
Volume inside(const Tets& mesh, const std::vector<Region3>& regions,
              const std::vector<double>& atSurface, const std::vector<double>& h)
{
    Volume volume;
    std::vector<int> index(mesh.V.size(), NONE);
    for (std::size_t v = 0; v < atSurface.size(); ++v) {
        if (atSurface[v] > 0) index[v] = int(v);
        volume.vertices.push_back({mesh.at(int(v)), atSurface[v]});
    }
    volume.fixed = atSurface.size();
    for (int t = 0; t < int(mesh.T.size()); ++t) {
        checkStop(t);
        if (!mesh.isUsed(t) || !regions[mesh.T[t].region].isInside) continue;
        Tets::Corners corners = mesh.T[t].v;
        for (int& v : corners) {
            if (index[v] == NONE) {
                index[v] = int(volume.vertices.size());
                volume.vertices.push_back({mesh.at(v), std::size_t(v) < h.size() ? h[v] : 0});
            }
            v = index[v];
        }
        volume.tets.push_back(corners);
    }
    return volume;
}

/// Checks a mesh without using anything that was needed to make it, apart from the tetrahedra and
/// their regions. Returns what is wrong, or nullptr.
const char* audit(const Skin& skin, const Tets& mesh, const std::vector<Region3>& regions)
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
        checkStop(t);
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
        const bool isSolidBehind = f.side >= 0, isSolidInFront = f.side <= 0;
        if ((behind != NONE) != isSolidBehind || (front != NONE) != isSolidInFront)
            return "a triangle of the surface is missing";
        if ((behind != NONE && regions[behind].matID != f.matBehind) ||
            (front != NONE && regions[front].matID != f.matFront))
            return "a triangle has the wrong material beside it";
    }
    return nullptr;
}

TetMesh output(const Skin& skin, const Tets& mesh, const std::vector<Region3>& regions,
               const Sizes& sizes, const EdgeLengths& edges)
{
    TetMesh out;
    std::vector<int> index(mesh.V.size(), NONE);
    std::vector<bool> isUsed(mesh.V.size(), false);
    std::vector<int> tets;
    for (int t = 0; t < int(mesh.T.size()); ++t) {
        checkStop(t);
        if (!mesh.isUsed(t) || !regions[mesh.T[t].region].isInside) continue;
        tets.push_back(t);
        for (const int v : mesh.T[t].v) isUsed[v] = true;
    }
    // The edges that splitLongEdges makes are a little shorter than h. If this were the h of the
    // next mesh, it would split them again, and in a loop they would get shorter and shorter.
    const auto sizeAt = [&](int v) {
        const Point3 p = mesh.at(v);
        if (v >= int(edges.mean.size()) || edges.mean[v] == 0) return sizes(p);
        const double h = sizes.wanted(p);
        return edges.mean[v] > 0.45 * h && edges.mean[v] < 1.3 * h ? h : edges.longest[v];
    };
    const auto add = [&](int v, int source) {
        index[v] = int(out.points.size());
        out.points.push_back(mesh.at(v));
        out.source.push_back(source);
        out.h.push_back(sizeAt(v));
    };
    const int old = int(skin.points.size());
    for (int v = 0; v < old; ++v)
        if (isUsed[v]) add(v, skin.source[v]);

    // The others and the tetrahedra follow each other along a curve through the solid. So what is
    // close to each other in space is mostly close in memory too.
    std::vector<int> inside;
    std::vector<Point3> places;
    for (int v = old; v < int(mesh.V.size()); ++v)
        if (isUsed[v]) {
            inside.push_back(v);
            places.push_back(mesh.at(v));
        }
    for (const int k : sortedAlongCurve(places)) add(inside[k], -1);
    places.clear();
    for (const int t : tets) {
        checkStop(places.size());
        const auto& [a, b, c, d] = mesh.T[t].v;
        places.push_back(0.25 * mesh.at(a) + 0.25 * mesh.at(b) + 0.25 * mesh.at(c) +
                         0.25 * mesh.at(d));
    }
    out.tets.reserve(tets.size());
    out.matID.reserve(tets.size());
    for (const int k : sortedAlongCurve(places)) {
        checkStop(out.tets.size());
        const int t = tets[k];
        const auto& [a, b, c, d] = mesh.T[t].v;
        out.tets.push_back({index[a], index[b], index[c], index[d]});
        out.matID.push_back(regions[mesh.T[t].region].matID);
    }
    for (Facet f : skin.facets) {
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
    const StopGuard guard(options.shouldStop);
    detail::validate(options);
    validate(surface);
    const Sizes wanted(h); // checks h
    const Skin skin = skinOf(surface, options.interior);
    requireClosed(skin, options.interior);
    requireNoCrossings(skin);
    const EdgeLengths edges = edgeLengthsOf(skin);
    const bool isNumber = wanted.isUniform();

    std::string why;
    for (int attempt = 0; attempt < MOST_TRIES; ++attempt) {
        try {
            Tets mesh = enclose(skin, attempt);
            Skin result = skin;
            const std::vector<Region3> regions = findRegions(mesh, result, options.interior);
            for (Vertex& v : mesh.V) // nothing outside needs a better place
                if (v.kind == Kind::Helper && v.tet != NONE &&
                    !regions[mesh.T[v.tet].region].isInside)
                    v.kind = Kind::Box;

            std::vector<double> at; // the sizes at all vertices
            Sizes sizes(h, inside(mesh, regions, edges.mean, at), skin.triangles());
            const Tets empty = mesh;
            for (int round = 0;; ++round) {
                if (sizes.expected() > MOST_TETS || round > MOST_ROUNDS)
                    failTooMany(sizes.expected(), sizes.cause(), "tetrahedra");
                at = edges.mean;
                at.resize(mesh.V.size(), 0);
                for (int v = 0; v < int(mesh.V.size()); ++v)
                    if (at[v] == 0 && mesh.V[v].tet != NONE &&
                        regions[mesh.T[mesh.V[v].tet].region].isInside)
                        at[v] = sizes(mesh.at(v));
                const double most = round < MOST_ROUNDS
                                        ? 3 * sizes.expected() + 10 * double(empty.count()) + 1e4
                                        : MOST_TETS;
                const bool isFull = Front3(mesh, regions, sizes, at).run(most);
                if (isFull && (isNumber || round >= ENOUGH_ROUNDS)) break;
                // The front has met h all over the solid, or at least where there were too many.
                const bool hasLearned = sizes.lookAgain(inside(mesh, regions, edges.mean, at));
                if (isFull && !hasLearned) break;
                mesh = empty;
            }
            if (options.improvementRounds > 0)
                Improver(mesh, regions, at).run(options.improvementRounds);
            if (const char* const fault = audit(result, mesh, regions)) throw Stuck(fault);
            return output(result, mesh, regions, sizes, edges);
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
