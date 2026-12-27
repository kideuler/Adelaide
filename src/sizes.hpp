// How long the edges are to be at every place (docs/algorithm.md, section 3).
#pragma once

#include "boxtree.hpp"
#include "point3.hpp"

#include <array>
#include <functional>
#include <vector>

namespace adelaide::detail {

/// A place and the value of a function there.
struct Sample {
    Point3 p;
    double value;
};

/// A function that is linear in every triangle or tetrahedron of a mesh.
class MeshFunction {
public:
    using Triangle = std::array<Sample, 3>;
    using Tetrahedron = std::array<Sample, 4>;

    explicit MeshFunction(std::vector<Triangle> triangles);
    explicit MeshFunction(std::vector<Tetrahedron> tets);

    /// The place in the mesh that is closest to p: p itself, unless it is outside.
    Sample nearest(Point3 p) const;
    /// It has only one kind of these.
    const std::vector<Triangle>& triangles() const { return triangles_; }
    const std::vector<Tetrahedron>& tets() const { return tets_; }

private:
    std::vector<Triangle> triangles_;
    std::vector<Tetrahedron> tets_;
    BoxTree tree_;
};

/// A triangle on a surface that is so curved there that edges may be no longer than `most`. The
/// surface can be this far away from the triangle.
struct Bend {
    std::array<Point3, 3> where;
    double most, away;
};

/// How far p is from a triangle.
double distance(Point3 p, const std::array<Point3, 3>& triangle);

/// About how many triangles fill an area if their edges are this long. An equilateral one covers
/// 0.43 h^2.
inline double countTriangles(double area, double h) { return 2.4 * area / h / h; }
/// The same for tetrahedra that fill a volume. A regular one has 0.12 h^3, but such ones leave
/// gaps.
inline double countTets(double volume, double h) { return 9 * volume / h / h / h; }
/// More of them cannot be numbered.
constexpr double MOST_TETS = 2.5e8;

/// h as the mesh uses it: what the caller wants, but lowered where it grows too fast, and where the
/// surface is too curved for it.
class Sizes {
public:
    /// Not lowered. Throws InvalidInput if h cannot be a size. `h` must outlive this.
    explicit Sizes(const SizeField& h);
    explicit Sizes(SizeField&&) = delete;

    /// Lowered as much as h demands in this domain, given as triangles that fill it, and as the
    /// bends in it demand.
    Sizes(const SizeField& h, const std::vector<std::array<Point3, 3>>& domain,
          std::vector<Bend> bends = {});

    /// For the inside of a solid, given as tetrahedra that fill it, when the sizes at its surface
    /// are fixed. Going away from there, the sizes approach h no faster than h may grow. So close
    /// to large triangles they are larger than h. Smaller tetrahedra would not fit there.
    Sizes(const SizeField& h, const std::vector<std::array<Point3, 4>>& solid,
          std::vector<Sample> surface);

    /// Lowers them more, after another look at the same domain: other triangles that fill it can
    /// show more of h. So can places from which h grows too fast, if these are known.
    void lookAgain(const std::vector<std::array<Point3, 3>>& domain,
                   std::vector<Sample> sources = {});
    void lookAgain(const std::vector<std::array<Point3, 4>>& solid);

    double operator()(Point3 p) const;
    /// Whether they are the same everywhere.
    bool isUniform() const { return !h_->function_ && bends_.empty() && sources_.empty(); }
    double slope() const { return slope_; } ///< no size grows faster than this

    /// About how many triangles or tetrahedra fill the domain, as far as is known. 0 if the sizes
    /// are uniform.
    double expected() const { return expected_; }
    /// What is to blame if they are too many, for messages.
    std::string cause() const { return bends_.empty() ? "h" : "h or maxTurn"; }

private:
    template <class Shape>
    class Look; // in sizes.cpp

    template <class Shape>
    void look(const std::vector<typename Shape::Element>& domain, bool isLinear);
    template <class Shape, class Domain>
    void lookEverywhere(const Domain& domain, bool needsGuess);
    template <std::size_t N>
    std::vector<std::array<Sample, N>>
    samples(const std::vector<std::array<Point3, N>>& domain) const;
    template <class Elements, class PlaceOf>
    void raiseSmallest(const Elements& elements, const PlaceOf& placeOf);
    Sample ask(Point3 p) const;
    double adapt(const Sample& wanted) const;
    double raise(Point3 p, double size) const;
    double lower(Point3 p, double size) const;
    double bendSlope() const;
    void addSources(std::vector<Sample> found);

    const SizeField* h_;
    double slope_;
    double smallest_; // no size may be smaller than this
    double expected_ = 0;
    std::vector<Sample> sources_; // places from which h grows too fast
    BoxTree tree_;                // of the sources
    std::vector<Sample> fixed_;   // on the surface of a solid
    BoxTree fixedTree_;
    std::vector<Bend> bends_;
    BoxTree bendTree_;
};

/// Of one line.
constexpr double MAX_PIECES = 1e7;

/// Cuts a line into pieces. At the place s along the line a piece is to be size(s) long: each of n
/// pieces has 1/n of the integral of ds / size(s). Returns the ends of the pieces, or none if there
/// would be more than MAX_PIECES.
///
/// Adds the places to `jumps` beside which the size is more than twice as large as it can be if it
/// grows with this slope.
std::vector<double> divide(double from, double to, const std::function<double(double)>& size,
                           double slope, std::vector<double>& jumps);
/// The same with pieces of equal length.
std::vector<double> divide(double from, double to, double size);

} // namespace adelaide::detail
