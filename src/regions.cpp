#include "regions.hpp"

#include <string>
#include <utility>

namespace adelaide::detail {
namespace {

/// Whether the corners of this face run in the same direction as those of the facet.
bool isAlike(const Tets::Face& f, const Facet& facet)
{
    const int k = f[0] == facet.a ? 0 : f[1] == facet.a ? 1 : 2;
    return f[(k + 1) % 3] == facet.b;
}

} // namespace

std::vector<Region3> findRegions(Tets& mesh, Skin& skin, Interior rule)
{
    std::vector<Facet>& facets = skin.facets;
    constexpr int UNSEEN = -1;
    Table<3> facetAt;
    facetAt.reserve(facets.size());
    for (int g = 0; g < int(facets.size()); ++g)
        facetAt.add(sorted({facets[g].a, facets[g].b, facets[g].c}), g);
    for (Tet& t : mesh.T) t.region = UNSEEN;

    // From the outside in, one region after the other. A region has the winding number of the
    // surfaces around it.
    struct Start {
        int t, wind;
    };
    int corner = 0;
    while (mesh.V[corner].kind != Kind::Box) ++corner;
    std::vector<Start> starts{{mesh.V[corner].tet, 0}};
    std::vector<Region3> regions;
    std::vector<std::array<int, 2>> sides(facets.size(), {NONE, NONE}); // regions behind, in front
    std::vector<int> todo;
    for (std::size_t s = 0; s < starts.size(); ++s) {
        const auto [first, wind] = starts[s];
        if (mesh.T[first].region != UNSEEN) continue;
        const int number = int(regions.size());
        regions.push_back({wind == 1, 0});
        int& mat = regions.back().matID;
        int source = NONE; // a facet that names the material
        todo.assign(1, first);
        mesh.T[first].region = number;
        while (!todo.empty()) {
            const int t = todo.back();
            todo.pop_back();
            for (int i = 0; i < 4; ++i) {
                const Link link = mesh.T[t].n[i];
                if (link.isEnd()) continue;
                const int u = link.tet();
                if (!link.isLocked()) {
                    if (mesh.T[u].region != UNSEEN) continue;
                    mesh.T[u].region = number;
                    todo.push_back(u);
                    continue;
                }
                const Tets::Face f = mesh.T[t].face(i);
                const int g = facetAt[sorted(f)];
                const Facet& facet = facets[g];
                const bool isInFront = isAlike(f, facet);
                sides[g][isInFront] = number;

                const int beyond = rule == Interior::EvenOdd ? wind ^ (facet.w & 1)
                                   : isInFront               ? wind + facet.w
                                                             : wind - facet.w;
                if (beyond != 0 && beyond != 1)
                    throw Error(ErrorCode::WrongLoops,
                                "the facets do not enclose a solid: " + skin.nameOfFacet(g) +
                                    (beyond < 0
                                         ? " faces the wrong way or is part of a surface outside "
                                           "the others"
                                         : " faces the same way as a surface around it (with w = 0 "
                                           "it would be an interface)"),
                                {}, {skin.given[g]});
                starts.push_back({u, beyond});

                const int named = isInFront ? facet.matFront : facet.matBehind;
                if (named == 0 || named == mat) continue;
                if (wind == 0)
                    throw Error(ErrorCode::WrongMaterials,
                                skin.nameOfFacet(g) + " has material " + std::to_string(named) +
                                    " on a side that is outside the solid",
                                {}, {skin.given[g]});
                if (mat != 0)
                    throw Error(ErrorCode::WrongMaterials,
                                "no facets separate material " + std::to_string(mat) + " at " +
                                    skin.nameOfFacet(source) + " from material " +
                                    std::to_string(named) + " at " + skin.nameOfFacet(g),
                                {}, {skin.given[source], skin.given[g]});
                mat = named;
                source = g;
            }
        }
    }

    bool isEmpty = true;
    for (const Region3& r : regions) isEmpty = isEmpty && !r.isInside;
    if (isEmpty) throw Error(ErrorCode::WrongLoops, "the facets do not enclose a solid");
    std::size_t kept = 0;
    for (std::size_t g = 0; g < facets.size(); ++g) {
        const Region3 &behind = regions[sides[g][0]], &front = regions[sides[g][1]];
        if (!behind.isInside && !front.isInside) continue; // a wall outside
        Facet& f = facets[kept];
        f = facets[g];
        skin.given[kept++] = skin.given[g];
        f.matBehind = behind.matID;
        f.matFront = front.matID;
        if (rule == Interior::Left) continue;
        f.w = behind.isInside != front.isInside; // now the direction is known
        if (front.isInside && !behind.isInside) {
            std::swap(f.b, f.c);
            std::swap(f.matBehind, f.matFront);
        }
    }
    facets.resize(kept);
    skin.given.resize(kept);
    return regions;
}

} // namespace adelaide::detail
