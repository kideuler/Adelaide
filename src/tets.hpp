// A mesh of tetrahedra whose connections only change in ways that keep it valid
// (docs/algorithm.md, section 12).
#pragma once

#include "exact.hpp"
#include "index.hpp"
#include "predicates3.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <exception>
#include <functional>
#include <initializer_list>
#include <limits>
#include <unordered_map>
#include <vector>

namespace adelaide::detail {

/// The corners of face i, which is opposite corner i. Seen from that corner they run
/// counter-clockwise.
constexpr int FACE[4][3] = {{1, 3, 2}, {0, 2, 3}, {0, 3, 1}, {0, 1, 2}};

/// The corners of each edge.
constexpr int EDGE[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};

/// The two corners that are not i and j, so that i, j and these are in a positive order.
constexpr int REST[4][4][2] = {{{0, 0}, {2, 3}, {3, 1}, {1, 2}},
                               {{3, 2}, {0, 0}, {0, 3}, {2, 0}},
                               {{1, 3}, {3, 0}, {0, 0}, {0, 1}},
                               {{2, 1}, {0, 2}, {1, 0}, {0, 0}}};

/// What is behind a face: the tetrahedron there, the number that the face has in it, and whether
/// the face is locked.
class Link {
public:
    Link() = default; // nothing: the end of the mesh
    Link(int tet, int face, bool isLocked = false) : code_(8 * tet + 4 * isLocked + face) {}

    /// More tetrahedra cannot be numbered.
    static constexpr int MOST = std::numeric_limits<int>::max() / 8;

    int tet() const { return code_ >> 3; }
    int face() const { return code_ & 3; }
    bool isLocked() const { return code_ & 4; } ///< also true at the end of the mesh
    bool isEnd() const { return code_ < 0; }

private:
    int code_ = -1;
};

struct Tet {
    std::array<int, 4> v{NONE, NONE, NONE, NONE}; ///< corners, in a positive order
    std::array<Link, 4> n;                        ///< what is behind face i
    int region = 0;                               ///< the same up to the next locked faces
    int mark = 0;

    int indexOf(int vertex) const
    {
        return v[0] == vertex ? 0 : v[1] == vertex ? 1 : v[2] == vertex ? 2 : 3;
    }
    bool has(int vertex) const
    {
        return v[0] == vertex || v[1] == vertex || v[2] == vertex || v[3] == vertex;
    }
    /// The corners of face i, counter-clockwise if seen from corner i.
    std::array<int, 3> face(int i) const { return {v[FACE[i][0]], v[FACE[i][1]], v[FACE[i][2]]}; }
};

enum class Kind : std::uint8_t {
    Given,  ///< a point of the surface. It never moves
    Box,    ///< a corner of the box around everything
    Temp,   ///< on the surface, but only until that is a part of the mesh
    Helper, ///< in the volume, for the sake of the surface
    Volume, ///< in the volume
};

struct Vertex {
    Point3 p;       ///< rounded if isExact
    int tet = NONE; ///< a tetrahedron at the vertex. NONE if it is not used
    Kind kind = Kind::Given;
    bool isExact = false; ///< whether no doubles can hold the position. See Tets::exact

    bool isMovable() const { return kind >= Kind::Helper && tet != NONE; }
};

/// This try has failed. Another one with other random numbers can still succeed, unless something
/// is wrong with the surface.
class Stuck : public std::exception {
public:
    explicit Stuck(const char* why) : why_(why) {}
    const char* what() const noexcept override { return why_; }

private:
    const char* why_;
};

class Tets {
public:
    using Corners = std::array<int, 4>;
    using Face = std::array<int, 3>;
    static constexpr std::size_t NO_LIMIT = std::numeric_limits<std::size_t>::max();

    /// Five tetrahedra that fill a box around these points, which become the first vertices. They
    /// are not in the mesh yet.
    explicit Tets(const std::vector<Point3>& points);

    std::vector<Tet> T; ///< some may not be in use, see isUsed
    std::vector<Vertex> V;
    int box = 0; ///< the first corner of the box. The other seven follow
    /// Changes with everything that is done. touched[v] tells when the last change at v was.
    int clock = 0;
    std::vector<int> touched;
    /// The edges that must stay. This is for the time when they have no locked faces yet.
    Table<2> lockedEdges;

    bool isUsed(int t) const { return T[t].v[0] != NONE; }
    /// The number of tetrahedra.
    std::size_t count() const { return T.size() - free_.size(); }

    // ---- Vertices ----

    int addVertex(Point3 p, Kind kind);
    int addVertex(const ExactPoint& p, Kind kind);
    /// Forgets the last vertex, which is not in use.
    void popVertex();
    /// Changes a position. The caller sees to it that the tetrahedra there stay positive.
    void move(int v, Point3 p);
    void move(int v, const ExactPoint& p);
    ExactPoint exact(int v) const { return V[v].isExact ? exact_.at(v) : ExactPoint(V[v].p); }
    const Point3& at(int v) const { return V[v].p; }
    /// Whether some positions are not doubles.
    bool hasExact() const { return !exact_.empty(); }
    /// How far apart two vertices are. This is not 0, not even if they round to the same position.
    double distance(int a, int b) const
    {
        return norm(V[a].isExact || V[b].isExact ? difference(exact(a), exact(b))
                                                 : V[b].p - V[a].p);
    }

    /// See `orient` in predicates3.hpp. Only the sign is exact.
    double orient(int a, int b, int c, int d) const
    {
        if (exact_.empty()) return detail::orient(V[a].p, V[b].p, V[c].p, V[d].p);
        return orientExactly(a, b, c, d);
    }
    double orient(const Face& f, int d) const { return orient(f[0], f[1], f[2], d); }
    /// Whether vertex p, which is not a corner of the box, is inside the sphere through the corners
    /// of tetrahedron t. If it is on the sphere, the numbers of the vertices decide, and always so
    /// that it makes sense. The corners of the box count as infinitely far away, and the sphere is
    /// a half space then. Positions that are not doubles are rounded.
    bool isInSphere(int t, int p) const;

    // ---- Planes ----

    /// A plane through three vertices. If it has a thickness, everything counts as in it that is
    /// not farther than that from its middle.
    struct Plane {
        Face corners; ///< not needed if it has a thickness. Seen from above, counter-clockwise
        Point3 middle, normal; ///< which points up and has length 1
        double thickness = 0;

        Plane flipped() const
        {
            return {{corners[1], corners[0], corners[2]}, middle, -1.0 * normal, thickness};
        }
    };
    /// Whether a vertex is above a plane (1), below it (-1), or in it (0).
    int side(const Plane& plane, int v) const
    {
        const double height = plane.thickness > 0 ? dot(plane.normal, V[v].p - plane.middle)
                                                  : orient(plane.corners, v);
        return (height > plane.thickness) - (height < -plane.thickness);
    }

    /// Planes in which given vertices would be if there were no rounding errors.
    struct RoughPlanes {
        std::vector<Plane> planes;
        std::vector<std::vector<int>> at; ///< which ones each vertex is in
        std::vector<bool> isBent;         ///< by more than what rounding explains
    };
    RoughPlanes rough;
    /// Whether `dig` and `isFlat` take these vertices as if they were exactly in their planes.
    bool isCareful = false;
    /// Whether a vertex is in one of these planes.
    bool isInRough(int v, int k) const
    {
        if (v >= int(rough.at.size())) return false;
        const std::vector<int>& planes = rough.at[v];
        return std::find(planes.begin(), planes.end(), k) != planes.end();
    }
    /// The number of rough planes that have all of these vertices. Two are only counted if they are
    /// not the same plane twice. `first` becomes the first one.
    int countCommon(std::initializer_list<int> vertices, int* first = nullptr) const;
    /// One with both vertices, or null.
    const Plane* roughPlane(int a, int b) const;
    /// Whether three vertices are on a straight edge between two of them.
    bool isStraight(int a, int b, int c) const { return isCareful && countCommon({a, b, c}) > 1; }
    /// Whether four vertices are not in a positive order.
    bool isFlat(const Corners& c) const
    {
        return orient(c[0], c[1], c[2], c[3]) <= 0 || (isCareful && isRoughlyFlat(c));
    }

    // ---- Around ----

    /// The tetrahedra around an edge in turning order, and the corners between them: tetrahedron k
    /// has v[k] and v[k + 1].
    struct Ring {
        std::vector<int> tets, v;
        bool isClosed = false; ///< else the end of the mesh is in the way
        bool isLocked = false; ///< a locked face ends at the edge
    };
    /// Seen from b, the ring around the edge ab turns counter-clockwise. t is one of the
    /// tetrahedra. Stops after `most` of them, and is not closed then.
    void ring(int a, int b, int t, Ring& r, int most = std::numeric_limits<int>::max()) const;
    /// All tetrahedra at vertex v. Stops as soon as there are at least `most`.
    const std::vector<int>& star(int v, std::size_t most = NO_LIMIT);
    /// The tetrahedron at vertex a into which the straight line to b goes. If the line goes along a
    /// face or an edge, one of those that have it. If a and b are joined, it has both.
    int toward(int a, int b);
    /// The same for one of the two ends, whichever takes less time.
    int between(int a, int b);
    /// A tetrahedron with both, or NONE.
    int findEdge(int a, int b)
    {
        const int t = between(a, b);
        return t != NONE && T[t].has(a) && T[t].has(b) ? t : NONE;
    }
    /// A tetrahedron that has the edge ab, which must be there, and the corner c too, or NONE.
    int findFace(int a, int b, int c);

    /// Walks from t to a tetrahedron that has the place of vertex p inside or on its faces. Returns
    /// NONE if it gets to the end of the mesh, or if `stopsAtLocks`, to a locked face.
    int locate(int p, int t, bool stopsAtLocks);

    // ---- Changes ----

    /// Replaces some tetrahedra by others, given by their corners. If these do not fill the same
    /// space, if one is not positive, or if a locked face would vanish, this changes nothing and
    /// returns false. With `mayUnlock` locked faces may vanish.
    bool replace(const std::vector<int>& old, const std::vector<Corners>& fresh,
                 bool mayUnlock = false);

    /// What `dig` has to keep to.
    struct Rules {
        std::vector<int> force;       ///< tetrahedra that must make way too
        std::size_t most = NO_LIMIT;  ///< more may not
        const Plane* floor = nullptr; ///< none may be below or in this plane
        double apart = 0;     ///< no corner of those with p in their sphere may be closer to p
        double aboveWall = 0; ///< and p not closer to the plane of a locked face that sees p
    };
    /// Looks for the tetrahedra that make way for vertex p. That is in t, inside or on a face. They
    /// are those with p in their sphere, as far as p can see them, and it must be possible to join
    /// p to all corners around them. Returns false if there are none, for example because p is on a
    /// locked face, or if that is against the rules.
    bool dig(int p, int t, const Rules& rules);
    bool dig(int p, int t);
    /// Adds what is behind those faces around some tetrahedra that p does not see from inside,
    /// until it sees all. These are `rim` then. Returns false if that is not possible with a few,
    /// all above the floor.
    bool spread(int p, std::vector<int>& tets, const Plane* floor = nullptr);
    /// Another way to make room for a vertex, wherever that is: some tetrahedra go, and with them
    /// what is behind those faces to which it cannot be joined. To join it, it must see the face
    /// from inside. Only vertices that can move may vanish. Returns false if something locked or
    /// the limit is in the way.
    bool clear(const std::vector<int>& tets, const std::function<bool(const Face&)>& canJoin,
               std::size_t most);
    /// Which ones these are.
    const std::vector<int>& cavity() const { return cavity_; }
    /// The faces around them. Vertex p is on the side from which their corners run
    /// counter-clockwise.
    struct Side {
        int t, i;
    };
    const std::vector<Side>& rim() const { return rim_; }
    /// Puts vertex p in their place.
    void fill(int p);

    /// Locks or unlocks face i of tetrahedron t, on both sides.
    void setLock(int t, int i, bool isLocked);

    /// Gives the tetrahedra other numbers, and the vertices that are not Given too, so that what is
    /// close to each other in space mostly is so in memory. Work on large meshes gets faster by
    /// that. Vertices that are not in use vanish. Returns the old number of each vertex.
    std::vector<int> tidy();

    /// Those that the last change has made.
    const std::vector<int>& created() const { return created_; }

    /// To be called when a vertex has moved: notes this for the vertex and those that it is joined
    /// to, which are the corners of the faces around it.
    void noteMove(int v, const std::vector<Face>& around);

    Dice dice;

private:
    struct Walk {
        int t, arrived = NONE; // the last face
    };
    bool turnToward(Walk& walk, int a, int b);
    void touch(int v) { touched[v] = clock; }
    double orientExactly(int a, int b, int c, int d) const;
    bool isRoughlyFlat(const Corners& c) const;
    int sideOfRoughSphere(int t, int p) const;
    bool mustStay(int t, int i, int p) const;
    bool isOnBorder(int t, const std::array<bool, 4>& isFar, int p) const;
    bool isAbove(const Plane& floor, int t) const;
    int take();
    void release(int t);
    int newStamp();
    bool findHolders(int p, int t);
    bool shrink(int p, std::size_t base);
    Table<2> lockedAtRim() const;
    bool hides(int t, const Table<2>& kept) const;
    bool dropHidden(std::vector<int>& dropped, std::size_t base);

    std::vector<int> free_; // numbers of tetrahedra that are not in use
    std::unordered_map<int, ExactPoint> exact_;
    int stamp_ = 0;

    // Work space
    std::vector<int> cavity_, vanishing_, created_, star_, todo_;
    std::vector<Side> rim_;
    std::vector<int> vertexMark_;
    Ring ring_;
    struct FaceEntry {
        Face key{NONE, NONE, NONE};
        int stamp = 0;
        int owner = NONE; // a new tetrahedron, or NONE if the face is on the outside
        int face = 0;
        Link behind;
        bool isOdd = false, isDone = false;
    };
    std::vector<FaceEntry> faces_;
    int faceStamp_ = 0;
};

/// The Delaunay mesh of these points, at least two and all of them different, in a large box around
/// them. The points are its first vertices, in the same order. The faces of their convex hull are
/// in the mesh. If some points are in rough planes, the mesh is not Delaunay there, but it has no
/// flat tetrahedra, as if they were exactly in these planes.
Tets delaunay(const std::vector<Point3>& points, std::uint64_t seed = 0,
              Tets::RoughPlanes rough = {});

/// Numbers that follow each other along a curve through all points, so that points with similar
/// numbers are close to each other.
std::vector<std::uint64_t> alongCurve(const std::vector<Point3>& points);
/// The indices of the points in the order of the curve.
std::vector<int> sortedAlongCurve(const std::vector<Point3>& points);

} // namespace adelaide::detail
