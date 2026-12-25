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

/// A function that is linear in every triangle of a mesh.
class MeshFunction {
public:
    MeshFunction(const TriMesh& mesh, const std::vector<double>& values);

    /// The place in the mesh that is closest to p: p itself, unless it is outside.
    Sample nearest(Point3 p) const;
    const std::vector<std::array<Sample, 3>>& triangles() const { return triangles_; }

private:
    std::vector<std::array<Sample, 3>> triangles_;
    BoxTree tree_;
};

/// About how many triangles fill an area if their edges are this long. An equilateral one covers
/// 0.43 h^2.
inline double countTriangles(double area, double h) { return 2.4 * area / h / h; }

/// h as the mesh uses it: what the caller wants, but lowered where it grows too fast.
class Sizes {
public:
    /// Not lowered. Throws InvalidInput if h cannot be a size. `h` must outlive this.
    explicit Sizes(const SizeField& h);
    explicit Sizes(SizeField&&) = delete;

    /// Lowered as much as h demands in this domain, given as triangles that fill it.
    Sizes(const SizeField& h, const std::vector<std::array<Point3, 3>>& domain);

    /// Lowers them more, after another look at the same domain: other triangles that fill it can
    /// show more of h. So can places from which h grows too fast, if these are known.
    void lookAgain(const std::vector<std::array<Point3, 3>>& domain,
                   std::vector<Sample> sources = {});

    double operator()(Point3 p) const;
    bool isUniform() const { return !h_->function_; }
    double slope() const { return slope_; } ///< no size grows faster than this

    /// About how many triangles fill the domain, as far as is known. 0 if h is a number.
    double expectedTriangles() const { return expected_; }

private:
    using Corners = std::vector<std::array<Sample, 3>>;
    class Look; // in sizes.cpp

    void look(const Corners& triangles, bool isLinear);
    Corners cornersOf(const std::vector<std::array<Point3, 3>>& triangles) const;
    Sample ask(Point3 p) const;
    double lower(const Sample& wanted) const;
    void addSources(std::vector<Sample> found);

    const SizeField* h_;
    double slope_;
    double smallest_; // no size may be smaller than this
    double expected_ = 0;
    std::vector<Sample> sources_; // places from which h grows too fast
    BoxTree tree_;                // of the sources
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
