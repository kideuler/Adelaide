// Adelaide: triangle meshes of planar domains and of surfaces, and tetrahedra for solids, by an
// advancing-front Delaunay method.
//
// Triangles start from a 1D mesh, from a surface that is given as a function of two parameters, or
// from CAD faces, see adelaide/occt.hpp. Tetrahedra start from the triangles of the surface.
// The method is described in docs/algorithm.md.
#pragma once

#include <array>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace adelaide {

struct Point3 {
    double x = 0, y = 0, z = 0;
};

/// One piece of a 1D mesh. It runs from point a to point b.
struct Segment {
    int a = 0, b = 0;
    /// Free for the caller, for example the id of the curve that the segment was sampled from.
    int edge = 0;
    /// Where the domain is. 1: on the left of a -> b. -1: on the right.
    /// 0: on both sides; the segment is only a line that the triangles must follow.
    int side = 1;
    /// The matID on the left and on the right of a -> b, or 0 where you do not give one.
    int matLeft = 0, matRight = 0;
};

/// The boundary of the domain: points in one plane, joined by segments that form closed loops.
///
/// Points and segments can be in any order. Seen from the side the normal points to, the outer
/// loop runs counter-clockwise and holes run clockwise. If your segments have no such direction,
/// use Interior::EvenOdd. Points in the same place count as one, and a segment through a point is
/// split there; rounding errors do not matter. A point without segments becomes a vertex if it is
/// inside the domain.
///
/// Segments divide the domain into regions. To mesh several materials, let the segments between
/// them name the matID on either side. Two ways to do that:
/// - Interfaces are lines inside the domain: side = 0, with matLeft and matRight.
/// - Every region has its own loops with side = 1 and matLeft. A line between two regions is then
///   used twice, in opposite directions, with the same `edge` and, if it is curved, with the same
///   points.
/// It is enough if one segment of a region names its material.
struct Mesh1D {
    std::vector<Point3> points;
    std::vector<Segment> segments;
};

struct TriMesh {
    /// First the points of the 1D mesh in their old order, unchanged, then the new ones.
    std::vector<Point3> points;
    /// Counter-clockwise about the normal.
    std::vector<std::array<int, 3>> triangles;
    /// The material of every triangle, 0 if none is given for its region.
    std::vector<int> matID;
    /// The segments of the 1D mesh, renumbered to match `points`. Each is an edge of a triangle.
    /// matLeft and matRight are those of the triangles on either side, 0 outside the domain.
    std::vector<Segment> segments;
    /// For every point its index in the 1D mesh, or -1 if it is new. Points of the 1D mesh that
    /// no triangle uses (duplicates, points outside) are left out of `points`.
    std::vector<int> source;
    /// The edge length that was wanted at every point: h, lowered where it grows too fast. To
    /// refine the mesh, make this smaller where you need it and see `interpolate`.
    std::vector<double> h;
};

/// A triangle of a surface in space. Its normal points to the side from which a, b, c run
/// counter-clockwise.
struct Facet {
    int a = 0, b = 0, c = 0;
    /// Free for the caller, for example the id of the CAD face that the triangle belongs to.
    int face = 0;
    /// Where the solid is. 1: behind the triangle, so the normal points out of it. -1: in front.
    /// 0: on both sides; the triangle is only a wall that the tetrahedra must follow.
    int side = 1;
    /// The matID behind the triangle and in front of it, or 0 where you do not give one.
    int matBehind = 0, matFront = 0;
};

/// The surface of a solid: points in space, joined by triangles that form closed surfaces.
///
/// Points and facets can be in any order. The normals point out of the solid, so around a cavity
/// they point into it. If your triangles have no such direction, use Interior::EvenOdd. Points in
/// the same place count as one, the first of them; rounding errors do not matter. A point without
/// facets becomes a vertex if it is inside the solid.
///
/// Facets divide the solid into regions. To mesh several materials, let the facets between them
/// name the matID on either side. Two ways to do that:
/// - Interfaces are walls inside the solid: side = 0, with matBehind and matFront.
/// - Every region has its own closed surface with side = 1 and matBehind. A triangle that two
///   regions share is then used twice, in opposite directions.
/// It is enough if one facet of a region names its material.
struct Mesh2D {
    std::vector<Point3> points;
    std::vector<Facet> facets;

    Mesh2D() = default;
    Mesh2D(std::vector<Point3> p, std::vector<Facet> f) : points(std::move(p)), facets(std::move(f))
    {}
    /// The triangles of another mesh, for example one of CAD faces. Facet::face is their matID.
    Mesh2D(const TriMesh& mesh);
};

struct TetMesh {
    /// First the points of the surface in their old order, unchanged, then the new ones.
    std::vector<Point3> points;
    /// The corners a, b, c run counter-clockwise if seen from d.
    std::vector<std::array<int, 4>> tets;
    /// The material of every tetrahedron, 0 if none is given for its region.
    std::vector<int> matID;
    /// The triangles of the surface, renumbered to match `points`. Each is a face of a tetrahedron.
    /// matBehind and matFront are those of the tetrahedra on either side, 0 outside the solid.
    std::vector<Facet> facets;
    /// For every point its index in the surface, or -1 if it is new. Points of the surface that no
    /// tetrahedron uses (duplicates, points outside) are left out of `points`.
    std::vector<int> source;
    /// The edge length that was wanted at every point: h, lowered where it grows too fast. Where
    /// the triangles of the surface are much smaller or larger, it is the length of their edges. To
    /// refine the mesh, make this smaller where you need it and see `interpolate`.
    std::vector<double> h;
};

namespace detail {
class MeshFunction;
class Sizes;
} // namespace detail

/// A function of the position, made by `interpolate`.
class Interpolation {
public:
    double operator()(Point3 p) const;

private:
    friend class SizeField;
    friend Interpolation interpolate(const TriMesh& mesh, const std::vector<double>& values);
    friend Interpolation interpolate(const TetMesh& mesh, const std::vector<double>& values);
    Interpolation() = default;
    std::shared_ptr<const detail::MeshFunction> mesh_;
};

/// The function that has these values at the points of the mesh and is linear in its triangles.
/// Outside the mesh it has the value at the nearest place in the mesh. Use it as the h of the next
/// mesh, or to carry results over to that mesh. It does not refer to `mesh` later on.
Interpolation interpolate(const TriMesh& mesh, const std::vector<double>& values);
/// The same for the tetrahedra of a solid.
Interpolation interpolate(const TetMesh& mesh, const std::vector<double>& values);

/// The wanted length of the edges, h: a number, or a function of the position.
/// Both turn into a SizeField by themselves:
///
///     triangulate(boundary, 0.1);
///     triangulate(boundary, [](Point3 p) { return 0.01 + 0.2 * p.x; });
///     triangulate(boundary, interpolate(mesh, sizes)); // sizes at the points of another mesh
///
/// The function must be positive in the domain, and may be infinite where any length will do. It is
/// called some 10 times per triangle or tetrahedron, and never for a place outside the domain. (If
/// a surface is curved, some places are a little beside it.) The places that it is asked for are up
/// to h apart, but no more than a tenth of the domain. So a spot in which h is much smaller than
/// around it can be missed if it is tiny: let h grow with the distance from there instead of
/// jumping.
class SizeField {
public:
    SizeField(double h) : number_(h) {}
    SizeField(Interpolation h) : function_(h), mesh_(std::move(h.mesh_)) {}
    template <class Function,
              class = std::enable_if_t<!std::is_same_v<Function, SizeField> &&
                                       std::is_invocable_r_v<double, Function&, Point3>>>
    SizeField(Function h) : function_(std::move(h))
    {}

    /// How much longer than its neighbours an edge may be, about. Where the function grows faster,
    /// the edges are shorter than it says. This keeps the elements in good shape. Infinity turns it
    /// off.
    double maxGrowth = 1.3;

private:
    friend class detail::Sizes;
    std::function<double(Point3)> function_; // empty if h is a number
    std::shared_ptr<const detail::MeshFunction> mesh_;
    double number_ = 0;
};

/// A place on a surface, and the derivatives of that place by u and by v. Leave them out where they
/// are not known.
struct SurfacePoint {
    static constexpr double UNKNOWN = std::numeric_limits<double>::quiet_NaN();

    Point3 p;
    Point3 du{UNKNOWN, UNKNOWN, UNKNOWN}, dv{UNKNOWN, UNKNOWN, UNKNOWN};
};

/// A surface, given as a function of two parameters. A cylinder, for example:
///
///     Surface cylinder = [](double u, double v) { return Point3{cos(u), sin(u), v}; };
///
/// If the function returns a SurfacePoint, it has to be called only a third as often.
///
/// The surface must be smooth, apart from creases that are segments: the sides of a patch, or lines
/// inside it with side = 0. It may be stretched, bent or closed in any way, but not be folded back
/// on itself. At poles, where a whole segment is in one place in space, the function may be
/// singular. It is only called for places in the domain.
class Surface {
public:
    template <class Function, class = std::enable_if_t<
                                  !std::is_same_v<Function, Surface> &&
                                  (std::is_invocable_r_v<Point3, Function&, double, double> ||
                                   std::is_invocable_r_v<SurfacePoint, Function&, double, double>)>>
    Surface(Function f)
    {
        if constexpr (std::is_invocable_r_v<SurfacePoint, Function&, double, double>)
            function_ = std::move(f);
        else
            function_ = [f = std::move(f)](double u, double v) mutable {
                return SurfacePoint{f(u, v)};
            };
    }

    SurfacePoint operator()(double u, double v) const { return function_(u, v); }

private:
    std::function<SurfacePoint(double, double)> function_;
};

/// A piece of a surface: all that is inside of a boundary in the (u, v) plane.
struct Patch {
    Surface surface;
    /// Its points are {u, v}. All that is said about Mesh1D is true here too. If the outer loop
    /// runs counter-clockwise, the triangles face the side that du x dv points to, else the other.
    Mesh1D boundary;
    /// The material of the triangles, where the segments name none.
    int matID = 0;
};

/// The boundary of a rectangle in the (u, v) plane. Segment::edge is 1 for v = v0, 2 for u = u1,
/// 3 for v = v1 and 4 for u = u0.
Mesh1D rectangle(double u0, double u1, double v0, double v1);

/// How the domain follows from the segments of a 1D mesh, or a solid from the facets of a 2D mesh.
enum class Interior {
    /// From their directions, see Segment::side and Facet::side. The normal of a 1D mesh follows
    /// too.
    Oriented,
    /// Directions are ignored: a region is inside if an odd number of loops encloses it, or of
    /// closed surfaces. Without Options::normal the normal of a 1D mesh points up (+z), or for a
    /// vertical plane towards +y, or +x if the plane is x = const.
    EvenOdd,
};

struct Options {
    /// CAD faces ignore this and the next option: their edges and surface have a direction.
    Interior interior = Interior::Oriented;
    /// The side of the plane that the triangles are to face, if you want to choose or check it.
    /// With Interior::Oriented, loops that run the wrong way about this normal are an error.
    Point3 normal;
    /// Smoothing passes over the new points. 0 turns smoothing off. It ends earlier when nothing
    /// moves far any more.
    int smoothingSweeps = 3;
    /// How far a point may be from the plane, in units of h or of the domain if that is smaller.
    /// CAD faces that are not so close to one plane count as curved.
    double planeTolerance = 1e-3;
    /// For CAD faces: how often a piece of an edge may be halved. That is done where something lies
    /// between a chord and its curve, for example in thin layers, and where the chords would make a
    /// face more than a quarter larger.
    int maxHalvings = 20;
    /// For curved surfaces: by how much they may turn along one edge, in degrees. Where h is too
    /// long for that, the edges are shorter. With 45 a cylinder has at least 8 around it. Bends
    /// with a radius of less than h/10 do not count: they are taken for sharp edges.
    double maxTurn = 45;
    /// For patches of surfaces: keeps the segments as they are, instead of cutting them. Then they
    /// must be short enough for the bends of the surface.
    bool keepSegments = false;
    /// For tetrahedra: how often all of them get better shapes, as far as that is possible. After
    /// that only places with bad ones get some more work. More rounds take longer and make the
    /// mean better, but hardly the worst. 0 turns all of this off.
    int improvementRounds = 4;
    /// Called at the start and then about ten times a second, in the same thread. When it returns
    /// true, the function ends with the error Stopped. What it throws is passed on. So a run can
    /// end after some time, or when somebody closes a window.
    std::function<bool()> shouldStop;
};

enum class ErrorCode {
    InvalidInput,   ///< h is not positive or far too small, or an index or another number is wrong.
    OpenBoundary,   ///< The segments or facets are not closed, or change direction on the way.
    NotPlanar,      ///< A point of a 1D mesh is too far from the plane.
    Crossing,       ///< Segments or facets cross, or CAD faces touch without a common edge.
    WrongLoops,     ///< They do not enclose anything, for example if some face the wrong way.
    SamplingFailed, ///< A surface jumps or folds back on itself, or a CAD edge is broken.
    WrongMaterials, ///< Nothing separates two materials, or one is given for the outside.
    TooCoarse,      ///< The triangles are too large for the bends of a surface.
    NoRoom,         ///< Parts of the surface of a solid are too close to each other.
    Stopped,        ///< Options::shouldStop has returned true.
};

/// Everything the library throws, apart from std::bad_alloc and what your own functions throw.
class Error : public std::runtime_error {
public:
    Error(ErrorCode code, const std::string& message, std::vector<int> edges = {},
          std::vector<int> segments = {}, std::vector<int> facets = {})
        : std::runtime_error(message), code_(code), edges_(std::move(edges)),
          segments_(std::move(segments)), facets_(std::move(facets))
    {}

    ErrorCode code() const noexcept { return code_; }
    /// The segments that the message is about, if it is about some: their indices in
    /// Mesh1D::segments. If there are several patches, the segments of all boundaries are counted,
    /// one patch after the other. For Crossing these are two for each crossing. (If there are more
    /// than a thousand crossings, some can be missing.)
    const std::vector<int>& segments() const noexcept { return segments_; }
    /// Segment::edge of each of them. For CAD faces there are only these: the indices of the edges.
    const std::vector<int>& edges() const noexcept { return edges_; }
    /// The same for the surface of a solid: indices in Mesh2D::facets.
    const std::vector<int>& facets() const noexcept { return facets_; }

private:
    ErrorCode code_;
    std::vector<int> edges_, segments_, facets_;
};

/// Fills a 1D mesh with triangles whose edges are about h long.
///
/// The segments are kept as they are. For good triangles they should be at most h long and not
/// much shorter; see splitLongSegments for a boundary that is still too coarse.
TriMesh triangulate(const Mesh1D& boundary, const SizeField& h, const Options& options = {});

/// Cuts every segment that is longer than h into pieces of at most h. The old points keep their
/// indices. Only one of the options matters here, shouldStop.
Mesh1D splitLongSegments(const Mesh1D& boundary, const SizeField& h, const Options& options = {});

/// Covers a piece of a surface with triangles whose edges are about h long. All points of the mesh
/// are on the surface.
///
///     Patch pipe{cylinder, rectangle(0, 2 * pi, 0, 5)};
///     TriMesh mesh = triangulate(pipe, 0.1);
///
/// Segments that are too long are cut into pieces. Sides that meet in space are joined, like
/// u = 0 and u = 2 pi here, so a closed surface becomes a closed mesh. `source` tells the index of
/// a point in the boundary.
TriMesh triangulate(const Patch& patch, const SizeField& h, const Options& options = {});

/// The same for several patches, in one mesh. They are joined where their sides meet. `source`
/// counts the points of all boundaries, one patch after the other.
TriMesh triangulate(const std::vector<Patch>& patches, const SizeField& h,
                    const Options& options = {});

/// Cuts every edge that is longer than h into pieces of at most h, and replaces the triangles that
/// have such edges by smaller ones with edges of about h. The old points keep their indices, and
/// the new triangles have the face number and the materials of the one that they are in.
///
/// Thin triangles stay as thin as they are. Flat ones are left out, and those beside them are cut
/// to fit. Only one of the options matters here, shouldStop.
Mesh2D splitLongEdges(const Mesh2D& surface, const SizeField& h, const Options& options = {});

/// Fills a solid with tetrahedra whose edges are about h long.
///
/// The triangles of its surface are kept as they are. Beside them the edges are as long as theirs,
/// and farther inside they become h. If h is smaller, that takes about a quarter of the length of
/// such an edge. If it is larger, they grow as fast as SizeField::maxGrowth allows. So for good
/// tetrahedra the triangles should have good shapes and edges of about h. A surface that is only
/// too coarse can be refined with splitLongEdges.
TetMesh tetrahedralize(const Mesh2D& surface, const SizeField& h, const Options& options = {});

} // namespace adelaide
