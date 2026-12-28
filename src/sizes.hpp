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

/// A mesh of tetrahedra with values at its vertices.
struct Volume {
    std::vector<Sample> vertices;
    std::vector<std::array<int, 4>> tets;
    std::size_t fixed = 0; ///< so many of the vertices are on the surface, the first ones

    std::size_t size() const { return tets.size(); }
    std::array<Sample, 4> operator[](std::size_t k) const
    {
        const auto& [a, b, c, d] = tets[k];
        return {vertices[a], vertices[b], vertices[c], vertices[d]};
    }
};

/// Places with small sizes. Going away from them, the sizes may only grow with a slope.
class Sources {
public:
    void add(std::vector<Sample> places, double slope);
    double lower(Point3 p, double size) const;
    bool isEmpty() const { return places_.empty(); }

private:
    double slope_ = 1;
    std::vector<Sample> places_;
    BoxTree tree_;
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

    /// For the inside of a solid when the triangles of its surface are fixed. Going away from
    /// there, the sizes approach h no faster than h may grow. So close to large triangles they are
    /// larger than h. Smaller tetrahedra would not fit there. `solid` tells only the sizes at its
    /// surface, which are 0 where no triangle is.
    ///
    /// This looks only at some places whether h grows too fast. The front finds more on its way.
    Sizes(const SizeField& h, Volume solid, const std::vector<std::array<int, 3>>& surface);

    /// Lowers them more, after another look at the same domain: other triangles that fill it can
    /// show more of h. So can places from which h grows too fast, if these are known. Returns
    /// whether the triangles have shown something.
    bool lookAgain(const std::vector<std::array<Point3, 3>>& domain,
                   std::vector<Sample> sources = {});
    /// The same for a solid. The mesh tells the sizes that the front has used so far. Returns
    /// whether there are places from which they grow too fast.
    bool lookAgain(Volume mesh);

    double operator()(Point3 p) const;
    /// The same, but only lowered where h grows too fast, whatever the surface of a solid is like.
    double wanted(Point3 p) const;
    /// Whether they are the same everywhere.
    bool isUniform() const
    {
        return !h_->function_ && bends_.empty() && sources_.isEmpty() && fixed_.empty();
    }
    /// Going away from the triangles of a solid, no size falls faster than this. If it is less,
    /// then a coarse surface keeps h from being small far into the solid. If it is more, there are
    /// flat tetrahedra at large triangles.
    double fall() const { return std::max(slope_, 4.0); }
    double slope() const { return slope_; } ///< how fast they may grow

    /// About how many triangles or tetrahedra fill the domain, as far as is known. 0 if the sizes
    /// are uniform.
    double expected() const { return expected_; }
    /// What is to blame if they are too many, for messages.
    std::string cause() const { return bends_.empty() ? "h" : "h or maxTurn"; }

private:
    template <class Shape>
    class Look; // in sizes.cpp

    bool look(const std::vector<std::array<Sample, 3>>& domain, bool isLinear);
    void lookAtMesh();
    void fix(const Volume& solid, std::vector<std::array<int, 3>> triangles);
    void findSteep(const Sample& a, const Sample& b, double factor, double extraSlope,
                   std::vector<Sample>& found) const;
    void lowerInside(Volume& mesh) const;
    void countAgain(const std::vector<std::array<Point3, 3>>& domain);
    std::vector<std::array<Sample, 3>>
    samples(const std::vector<std::array<Point3, 3>>& domain) const;
    template <class Elements>
    void raiseSmallest(const Elements& elements);
    Sample ask(Point3 p) const;
    double adapt(const Sample& wanted) const;
    double limit(const Sample& wanted) const;
    double raise(Point3 p, double size) const;
    double lower(Point3 p, double size) const;
    double bendSlope() const;

    const SizeField* h_;
    double slope_;
    double smallest_; // no size may be smaller than this
    double expected_ = 0;
    Sources sources_;                           // places from which h grows too fast
    std::vector<MeshFunction::Triangle> fixed_; // the surface of a solid, or enough of it
    BoxTree fixedTree_;
    Sources besideFixed_; // the corners of these triangles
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
