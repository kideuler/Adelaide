// Makes the triangles of a surface faces of a mesh of tetrahedra (docs/algorithm.md, section 12).
#pragma once

#include "boxtree.hpp"
#include "swaps.hpp"
#include "tets.hpp"

#include <array>
#include <map>
#include <unordered_map>
#include <vector>

namespace adelaide::detail {

struct RecoveryLimits {
    /// Tests turn these steps off, so that only those are left that are hardly ever needed.
    bool swaps = true, helpers = true, planes = true;
    int placeFails = 0; ///< how many times in 100 `place` must fail, for tests too
    /// So many exact points it may need for each edge or facet that nothing else can bring into the
    /// mesh. If there are more, the whole thing gets into a tangle, and it is better to start
    /// again.
    double points = 1e300;
};

/// What happened, for tests and for tuning.
struct RecoveryCount {
    int edges = 0;                               ///< of the surface
    int bySwaps = 0, byHelpers = 0, exactly = 0; ///< edges that were missing
    int facetsBySwaps = 0, facetsByHelpers = 0, facetsExactly = 0;
    int helpers = 0; ///< left at the end
    int snapRounds = 0;
};

/// Changes a Delaunay mesh so that some triangles are faces of it, and locks them. Their corners
/// are vertices of the mesh. They must not cross each other.
class Recovery {
public:
    Recovery(Tets& mesh, const std::vector<Tets::Face>& facets, RecoveryLimits limits = {});

    /// Throws Stuck if that fails.
    void run();

    RecoveryCount count;

private:
    struct Edge {
        std::array<int, 2> ends;
        bool isDone = false; ///< whether it is in the mesh, maybe in pieces
    };
    /// What is between the two ends of an edge that is missing.
    struct Crossed {
        struct Side {
            int t, i;
        };
        struct Bar {
            int t, x, y;
        };
        std::vector<Side> faces;
        std::vector<Bar> edges;
        int on = NONE; ///< a vertex that is exactly on the edge

        std::size_t count() const { return faces.size() + edges.size(); }
    };

    /// What a point leaves in the plane of a facet when it vanishes.
    struct Polygon {
        std::vector<int> v;     ///< its corners. Seen from `up` they run counter-clockwise
        std::vector<int> sides; ///< bit i tells whether the corner is on side i of the facet
        int up = NONE;
    };

    /// What is around a point on the surface.
    struct Around {
        struct Part {
            std::vector<Tets::Face> outer;
            std::map<int, int> walls; ///< facets, and on which side of them it is
        };
        std::vector<int> tets;
        std::vector<Part> parts;       ///< the facets divide it into these
        std::vector<Tets::Face> faces; ///< all locked faces at the point
        std::map<int, Polygon> holes;  ///< in each facet
    };
    /// What can take its place.
    struct Filling {
        std::map<int, std::vector<Tets::Face>> triangles; ///< for each hole
        std::vector<std::vector<Tets::Face>> faces;       ///< all around each part
        std::vector<int> corners; ///< the one that sees all of a part, or NONE
    };

    int side(int a, int b, int c, int d) const
    {
        const double x = mesh_.orient(a, b, c, d);
        return (x > 0) - (x < 0);
    }

    // recover.cpp
    void findEdges();
    void edgeDone(int e);
    void facetDone(int g);
    bool isReady(int g) const;
    void sortByLength(std::vector<int>& edges) const;
    std::vector<int> missingEdges();
    std::vector<int> edgeSwaps(std::vector<int> edges, int rounds, int& counter);
    std::vector<int> swapsWithCare(Tets::RoughPlanes rough);
    int facesCut(int a, int b, int x, int y, int z) const;
    bool cutsEdge(int a, int b, int x, int y, const int* others, int count) const;
    void findCrossed(int a, int b, Crossed& found);
    bool swapEdgeOff(int a, int b, int t, int x, int y, int slack);
    bool swapFaceOff(int a, int b, int t, int i, int slack);
    bool loosen(int a, int b, int x, int y);
    bool edgeBySwaps(int e);
    bool edgeByFlips(int e);
    bool edgeByHelpers(int e);
    std::vector<Crossed::Bar> piercing(int g);
    bool hasFacet(const Tets::Face& f) { return mesh_.findFace(f[0], f[1], f[2]) != NONE; }
    bool facetBySwaps(int g);
    bool facetByHelpers(int g);
    bool putHelper(Point3 p, int near, const std::vector<int>& force = {});
    bool nudge(int v);
    template <class Attempt, class Success>
    std::vector<int> work(std::vector<int> items, int rounds, const Attempt& attempt,
                          const Success& success);

    // planes.cpp
    struct Patch {
        std::vector<int> facets;
        Tets::Plane plane;
        double area = 0, length = 0, width = 0; // width: roughly, where it is shortest
    };
    /// Calls visit(h, e) for all facets h that have an edge e in common with facet g.
    template <class Visit>
    void visitBeside(int g, const Visit& visit) const
    {
        for (const int e : edgesOf_[g])
            for (int i = firstAt_[e]; i < firstAt_[e + 1]; ++i)
                if (facetsAt_[i] != g) visit(facetsAt_[i], e);
    }
    Point3 normalOf(int g) const;
    void fit(Patch& patch) const;
    Patch grow(int first, double limit, std::vector<int>& patchOf) const;
    void addPatches(const std::vector<int>& facets, int round, std::vector<int>& patchOf,
                    std::vector<Patch>& patches) const;
    struct Cloud {
        std::vector<int> points;
        BoxTree tree;
    };
    void adjust(Tets::Plane& plane, const std::vector<int>& points) const;
    Tets::Plane planeOf(const Patch& patch, double off, const Cloud& cloud,
                        std::vector<int>& points) const;
    static bool isRough(const Patch& patch);
    static bool isBent(const Patch& patch);
    bool isHidden(const Patch& patch, const std::vector<int>& patchOf) const;
    Tets::RoughPlanes findRoughPlanes() const;
    struct Arc {
        std::vector<int> corners, tets;
    };
    bool arcAround(int x, int y, int z, int w, Arc& arc);
    int apexOver(const Tets::Plane& floor, int x, int y, int z, int w);
    bool flip(const Tets::Plane& plane, int x, int y, int z, int w, bool mayHelp);
    std::vector<std::array<int, 2>> barsBetween(const Tets::Plane& plane, int eye, int a, int b);
    bool flipAway(const Tets::Plane& plane, int a, int b, bool mayHelp);

    // cover.cpp
    /// Edges on whose left there is a polygon.
    using Border = std::vector<std::array<int, 2>>;
    /// Facets in one plane that are covered all at once.
    struct Area {
        std::vector<int> facets;  ///< the first one stands for all
        Border border;            ///< seen from above the first facet, with the area on the left
        std::vector<int> missing; ///< edges inside
        int rough = NONE;         ///< the number of the plane if it is a rough one
    };
    int side(const Area& area, int v) const;
    int addTemp(const ExactPoint& p, const std::vector<int>& rough);
    void makeTemp(int v);
    int addNear(const ExactPoint& p, int plane, int t);
    int addBeside(const Area& area, int u, int v);
    void letGo(int v);
    void chainDone(int e, std::vector<int> chain);
    void takeBack(int e);
    void addPoints(const Area& area, std::vector<int>& added);
    void cover(const Area& area, std::vector<int>& added);
    void uncover(const Area& area);
    void facetExactly(int g);
    std::vector<int> planeAround(int g) const;
    void survey(Area& area);
    void fillArea(const Area& area);
    void planesExactly(const std::vector<int>& edges);
    void planesRoughly();
    void fillRoughly(Area& area);

    // exactpoints.cpp
    std::vector<int> chainOf(int e) const;
    bool isInPieces(int g) const;
    void addPieces(int e, int from, Border& border) const;
    int numberOfFacets(int e) const { return firstAt_[e + 1] - firstAt_[e]; }
    bool isInPlane(int e) const;
    const Tets::Face& facet(int g) const { return g < int(facets_.size()) ? facets_[g] : wing_; }
    int above(int g);
    void splitFace(int t, int i, int p);
    void splitEdge(int x, int y, int p);
    bool addPoints(int e);
    void edgeExactly(int e);
    void edgeAnyway(int e);
    void edgesExactly(const std::vector<int>& edges);
    void allowPoints(std::size_t more);
    std::vector<int> takeOff(std::vector<int> points);
    void takeOffEdge(int e);
    void finish(int e);
    void addWing(int e, int q);
    Around lookAround(int q);
    Filling fillingOf(const Around& around, bool isOnEdge) const;
    void removeTemp(int q, int e);
    int turn(const Polygon& p, int i, int j, int k) const;
    std::vector<Tets::Face> fan(const Polygon& p, int hub) const;
    std::vector<Tets::Face> ears(const Polygon& p) const;
    ExactPoint wayInto(const std::map<int, int>& walls, int e) const;
    int newApex(const std::vector<Tets::Face>& faces, int q, const ExactPoint& direction);

    // snap.cpp
    Height heightOver(const Tets::Face& f, int v) const;
    bool place(const std::vector<Tets::Face>& faces, int v);
    bool refill(int v, double least);
    bool dismiss(int v);
    void sweep();
    void makeRoom();
    bool peel(int v);
    Point3 somewhere(const std::vector<int>& star, const ExactPoint& from);
    bool replant(int v);
    void unflatten(const std::vector<int>& vertices);
    std::vector<int> around(std::vector<int> vertices, int edges) const;
    bool swapFlat(int t);
    void shake(int v);
    void snap();
    std::vector<int> helpers();

    Tets& mesh_;
    const std::vector<Tets::Face>& facets_;
    RecoveryLimits limits_;
    std::vector<std::array<int, 3>> edgesOf_; // of each facet; edge i goes from corner i to i + 1
    std::vector<bool> isDone_;                // facets that are in the mesh
    std::vector<int> above_; // for each facet and the wing a corner of the box above it, or NONE
    std::vector<Edge> edges_;
    std::vector<int> facetsAt_, firstAt_; // the facets of edge e start at firstAt_[e]
    Table<2> edgeAt_;                     // the numbers of the edges
    Table<3> facetAt_;                    // the numbers of the facets, for all locked faces
    std::unordered_map<int, std::vector<int>> chains_; // vertices along edges that are in pieces
    Tets::Face wing_{NONE, NONE, NONE}; // the plane of a facet that is there for a moment only
    int plane_ = NONE;                  // a facet that stands for all of its plane at the moment
    std::vector<int> helpers_;
    double mostPoints_ = 1e300; // that may have been in the mesh so far
    struct Trial {
        int at = -1;      ///< the time at which `place` was tried last
        double faces = 0; ///< how many there were around it when everything else was tried
    };
    std::vector<Trial> placed_; // for each vertex
    std::vector<int> tried_;    // for each vertex the time from which on refill may work again

    // Work space
    Crossed crossed_;
    Tets::Ring ring_;
    std::vector<int> slot_; // for the vertices of a ring their place in it
    std::vector<int> visited_, todo_;
    int visit_ = 0;
    Shell shell_;
    std::vector<Tets::Corners> fresh_;
};

} // namespace adelaide::detail
