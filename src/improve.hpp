// Better shapes for the tetrahedra in a solid (docs/algorithm.md, section 12).
#pragma once

#include "regions.hpp"
#include "swaps.hpp"
#include "tets.hpp"

#include <array>
#include <optional>
#include <utility>
#include <vector>

namespace adelaide::detail {

/// What may be lost for the sake of the worst tetrahedron. Those that are good enough never count.
enum class Price {
    Sums,    ///< 1 / sine of the smallest angles of all others must not get larger in total
    Squares, ///< the same with squares, so that bad ones count more
    Any,
};

/// The faces around a point, stored so that many places for the point can be compared quickly. All
/// positions are relative to one of them, in units of about the length of the edges.
class Umbrella {
public:
    enum class Goal {
        Sum, ///< of 1 / sine of the smallest angle
        Worst,
    };

    void clear() { blocks_.clear(), count_ = 0; }
    void add(Point3 a, Point3 b, Point3 c);
    /// How bad the tetrahedra are between the faces and p. Infinite if this is not below `limit`,
    /// if the quality of one is below `least`, or if what they count for the price is above `most`.
    double cost(Point3 p, Goal goal, double least, double limit, double most, Price price) const;
    /// The same for tetrahedra with these qualities.
    static double cost(const std::vector<double>& qualities, Goal goal);

private:
    static constexpr int LANES = 4; // so many at the same time, if the processor can do that
    struct Block {
        double ax[LANES], ay[LANES], az[LANES], bx[LANES], by[LANES], bz[LANES], cx[LANES],
            cy[LANES], cz[LANES];
        double nx[LANES], ny[LANES], nz[LANES]; // normal vector
        // The squared lengths of the edges compared to the squared length of the normal vector
        double ab[LANES], bc[LANES], ca[LANES];
    };
    static void measure(const Block& f, Point3 p, double* qualities);

    std::vector<Block> blocks_;
    int count_ = 0;
};

/// Moves the points inside, swaps connections, and deletes or adds points, so that the worst
/// tetrahedra get better. The surface stays as it is.
class Improver {
public:
    /// `h` has the size at every vertex, and gets those of new ones.
    Improver(Tets& mesh, const std::vector<Region3>& regions, std::vector<double>& h);

    void run(int rounds);

private:
    bool isInside(int t) const { return regions_[mesh_.T[t].region].isInside; }
    void noteCreated();
    bool isUnchanged(int t, int clock) const;
    std::vector<int> worstFirst(double limit) const;
    std::vector<int> verticesAround(const std::vector<int>& tets) const;

    using Goal = Umbrella::Goal;
    bool smooth(int v, int tries, Goal goal);
    bool swap(int t, Goal goal);
    bool hasMoreFacesThan(std::size_t most, int v) const;
    bool deleteVertex(int v, double slack);
    std::optional<Point3> besideNeedle(int t, Point3 middle, double h);
    bool addVertex(int t);
    bool settle(int v, double h);
    double nearest(int v);
    void swapAll();
    void relax(const std::vector<int>& vertices);
    bool areTooMany(const std::vector<int>& bad) const;
    void repair(const std::vector<int>& bad, bool canAdd);
    void repair(int t, bool canAdd);
    void repairWorst(Price price, double limit);

    Tets& mesh_;
    const std::vector<Region3>& regions_;
    std::vector<double>& h_;
    std::vector<double> quality_;           // of each tetrahedron inside
    std::vector<std::array<int, 2>> tried_; // when it could not be swapped, for each goal
    struct Failures {
        int count = 0, clock = NONE;
    };
    std::vector<Failures> failures_; // how often nothing at all has helped, and when the last time
    Price price_ = Price::Sums;      // for the sake of the worst one
    std::size_t mostFaces_;     // points with more of them around do not move for the worst one
    std::vector<int> smoothed_; // for each vertex, when no place was better for the worst
    Shell shell_;
    Umbrella umbrella_;
    std::vector<std::pair<double, int>> order_;
    std::vector<double> values_;
    Tets::Ring ring_;
    std::vector<Tets::Corners> fresh_;
};

} // namespace adelaide::detail
