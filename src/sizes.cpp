#include "sizes.hpp"
#include "environment.hpp"
#include "index.hpp"
#include "stop.hpp"

#include <cstdio>
#include <limits>
#include <map>
#include <random>
#include <string>
#include <tuple>

namespace adelaide {

double Interpolation::operator()(Point3 p) const { return mesh_->nearest(p).value; }

namespace {

/// The places and values at the corners of all elements of a mesh.
template <std::size_t N>
std::vector<std::array<detail::Sample, N>>
withValues(const std::vector<Point3>& points, const std::vector<std::array<int, N>>& elements,
           const std::vector<double>& values, const std::string& name)
{
    if (elements.empty())
        throw Error(ErrorCode::InvalidInput, "cannot interpolate in a mesh without " + name + "s");
    if (values.size() != points.size())
        throw Error(ErrorCode::InvalidInput,
                    "there are " + std::to_string(values.size()) + " values for the " +
                        std::to_string(points.size()) + " points of the mesh");
    std::vector<std::array<detail::Sample, N>> corners(elements.size());
    for (std::size_t k = 0; k < elements.size(); ++k)
        for (std::size_t i = 0; i < N; ++i) {
            const int v = elements[k][i];
            if (v < 0 || v >= int(points.size()) ||
                !(detail::norm(points[v]) <= detail::HUGE_LENGTH))
                throw Error(ErrorCode::InvalidInput,
                            "a " + name +
                                " refers to a point that does not exist or is not finite");
            corners[k][i] = {points[v], values[v]};
        }
    return corners;
}

} // namespace

Interpolation interpolate(const TriMesh& mesh, const std::vector<double>& values)
{
    const detail::PlainArithmetic plain;
    Interpolation f;
    f.mesh_ = std::make_shared<const detail::MeshFunction>(
        withValues(mesh.points, mesh.triangles, values, "triangle"));
    return f;
}

Interpolation interpolate(const TetMesh& mesh, const std::vector<double>& values)
{
    const detail::PlainArithmetic plain;
    Interpolation f;
    f.mesh_ = std::make_shared<const detail::MeshFunction>(
        withValues(mesh.points, mesh.tets, values, "tetrahedron"));
    return f;
}

namespace detail {

// ---- MeshFunction ----

namespace {

/// This part of a value that may be infinite.
double share(double part, double value) { return part == 0 ? 0 : part * value; }

/// The weights of the corners at the place in triangle a, b, c that is closest to p. The triangle
/// may be flat, and corners may be in the same place.
std::array<double, 3> closestPlace(Point3 p, Point3 a, Point3 b, Point3 c)
{
    const Point3 ab = b - a, ac = c - a;
    const double ab_a = dot(ab, p - a), ac_a = dot(ac, p - a); // how far p is ahead of a, ...
    const double ab_b = dot(ab, p - b), ac_b = dot(ac, p - b);
    const double ab_c = dot(ab, p - c), ac_c = dot(ac, p - c);
    if (ab_a <= 0 && ac_a <= 0) return {1, 0, 0};
    if (ab_b >= 0 && ac_b <= ab_b) return {0, 1, 0};
    if (ac_c >= 0 && ab_c <= ac_c) return {0, 0, 1};
    const double atC = ab_a * ac_b - ab_b * ac_a; // twice the area p, a, b, times that of a, b, c
    if (atC <= 0 && ab_a >= 0 && ab_b <= 0 && ab_a > ab_b) {
        const double t = ab_a / (ab_a - ab_b);
        return {1 - t, t, 0};
    }
    const double atB = ab_c * ac_a - ab_a * ac_c;
    if (atB <= 0 && ac_a >= 0 && ac_c <= 0 && ac_a > ac_c) {
        const double t = ac_a / (ac_a - ac_c);
        return {1 - t, 0, t};
    }
    const double atA = ab_b * ac_c - ab_c * ac_b, toB = ac_b - ab_b, toC = ab_c - ac_c;
    if (atA <= 0 && toB >= 0 && toC >= 0 && toB + toC > 0) {
        const double t = toB / (toB + toC);
        return {0, 1 - t, t};
    }
    // The areas can only be negative because of rounding errors.
    const double u = std::max(atA, 0.0), v = std::max(atB, 0.0), w = std::max(atC, 0.0);
    if (!(u + v + w > 0)) return {1, 0, 0};
    return {u / (u + v + w), v / (u + v + w), w / (u + v + w)};
}

double volume(Point3 a, Point3 b, Point3 c, Point3 d)
{
    return dot(cross(b - a, c - a), d - a) / 6;
}

/// The place in a triangle or a tetrahedron that is closest to p, and the value there.
Sample closest(Point3 p, const MeshFunction::Triangle& t)
{
    const auto& [a, b, c] = t;
    const auto [u, v, w] = closestPlace(p, a.p, b.p, c.p);
    return {u * a.p + v * b.p + w * c.p, share(u, a.value) + share(v, b.value) + share(w, c.value)};
}
Sample closest(Point3 p, const MeshFunction::Tetrahedron& t)
{
    const auto& [a, b, c, d] = t;
    const double whole = volume(a.p, b.p, c.p, d.p);
    const double u = volume(p, b.p, c.p, d.p) / whole, v = volume(a.p, p, c.p, d.p) / whole,
                 w = volume(a.p, b.p, p, d.p) / whole, x = volume(a.p, b.p, c.p, p) / whole;
    if (u >= 0 && v >= 0 && w >= 0 && x >= 0)
        return {p, share(u, a.value) + share(v, b.value) + share(w, c.value) + share(x, d.value)};
    // In a flat one the numbers above may mean nothing. But it is as good as its faces.
    using Face = MeshFunction::Triangle;
    Sample best = closest(p, Face{a, b, c});
    for (const Face& face : {Face{a, b, d}, Face{a, c, d}, Face{b, c, d}})
        if (const Sample s = closest(p, face); norm(s.p - p) < norm(best.p - p)) best = s;
    return best;
}

template <std::size_t N>
Box boxAround(const std::array<Point3, N>& corners)
{
    Box box{corners[0], corners[0]};
    for (const Point3& p : corners) {
        box.low = {std::min(box.low.x, p.x), std::min(box.low.y, p.y), std::min(box.low.z, p.z)};
        box.high = {std::max(box.high.x, p.x), std::max(box.high.y, p.y),
                    std::max(box.high.z, p.z)};
    }
    return box;
}

} // namespace

double distance(Point3 p, const std::array<Point3, 3>& triangle)
{
    const auto& [a, b, c] = triangle;
    const auto [u, v, w] = closestPlace(p, a, b, c);
    return norm(u * a + v * b + w * c - p);
}

MeshFunction::MeshFunction(std::vector<Triangle> triangles) : triangles_(std::move(triangles))
{
    tree_ = BoxTree(triangles_, [](const Triangle& t) {
        return boxAround(std::array{t[0].p, t[1].p, t[2].p});
    });
}

MeshFunction::MeshFunction(std::vector<Tetrahedron> tets) : tets_(std::move(tets))
{
    tree_ = BoxTree(tets_, [](const Tetrahedron& t) {
        return boxAround(std::array{t[0].p, t[1].p, t[2].p, t[3].p});
    });
}

Sample MeshFunction::nearest(Point3 p) const
{
    // Still outside, but the numbers below stay finite.
    p = {std::clamp(p.x, -HUGE_LENGTH, HUGE_LENGTH), std::clamp(p.y, -HUGE_LENGTH, HUGE_LENGTH),
         std::clamp(p.z, -HUGE_LENGTH, HUGE_LENGTH)};
    Sample found{p, std::numeric_limits<double>::quiet_NaN()}; // stays if p is not a number
    double best = std::numeric_limits<double>::infinity();
    tree_.search(p, best, [&](int k) {
        const Sample s = tets_.empty() ? closest(p, triangles_[k]) : closest(p, tets_[k]);
        const double distance = norm(s.p - p);
        if (distance < best) {
            best = distance;
            found = s;
        }
    });
    return found;
}

// ---- Sizes ----

Sizes::Sizes(const SizeField& h) : h_(&h), slope_(h.maxGrowth - 1), smallest_(1 / HUGE_LENGTH)
{
    if (isUniform() && !(h.number_ >= smallest_ && h.number_ <= HUGE_LENGTH)) {
        char text[80];
        std::snprintf(text, sizeof text, "h must be between 1e-30 and 1e30, but is %.6g",
                      h.number_);
        throw Error(ErrorCode::InvalidInput, text);
    }
    if (!(slope_ > 0)) throw Error(ErrorCode::InvalidInput, "maxGrowth must be more than 1");
}

namespace {

/// A place, what h is there, and what it is changed to.
struct Place {
    Point3 p;
    double wanted, size;
};
using Part = std::array<Place, 4>;

/// How to divide triangles: into quadrilaterals. Two corners of these can be the same.
struct Triangles {
    using Element = std::array<Sample, 3>;
    using Domain = std::vector<Element>; ///< with h at the corners
    static constexpr bool HAS_SIZES = false;
    static constexpr std::array<std::array<int, 2>, 4> SIDES{{{0, 1}, {1, 2}, {2, 3}, {3, 0}}};
    static constexpr double FARTHEST = 0.1; ///< distance of two places, as a part of the domain
    /// The size is too steep if it is more than this times the lower one, and more than the slope
    /// and this times the distance above it. The small part is for rounding errors.
    static constexpr double FACTOR = 1 + 1e-9, EXTRA_SLOPE = 0.05;

    static double contentOf(const Element& t)
    {
        return 0.5 * norm(cross(t[1].p - t[0].p, t[2].p - t[0].p));
    }
    static double contentOf(const Part& q)
    {
        return 0.5 * norm(cross(q[2].p - q[0].p, q[3].p - q[1].p));
    }
    static double count(double area, double h) { return countTriangles(area, h); }

    /// The parts of a triangle on either side of the height on its longest side.
    template <class Between>
    static std::array<Part, 2> startOf(const std::array<Place, 3>& t, const Between& between)
    {
        int i = 0;
        double longest = -1;
        for (int k = 0; k < 3; ++k)
            if (const double side = norm(t[(k + 1) % 3].p - t[k].p); side > longest) {
                longest = side;
                i = k;
            }
        const Place a = t[i], b = t[(i + 1) % 3], c = t[(i + 2) % 3];
        const Place foot = between(a, b, dot(c.p - a.p, b.p - a.p) / (longest * longest));
        return {Part{foot, a, a, c}, Part{foot, b, b, c}};
    }

    /// Cuts off the other half of a part, unless its corners are at most h apart.
    template <class Between>
    static bool halve(Part& q, Part& other, double farthest, const Between& between)
    {
        const auto side = [&](int i) { return norm(q[(i + 1) % 4].p - q[i].p); };
        const double length = std::max(side(0), side(2)), width = std::max(side(1), side(3));
        if (std::max(length, width) <=
            std::min({q[0].size, q[1].size, q[2].size, q[3].size, farthest}))
            return false;
        if (width > length) std::rotate(q.begin(), q.begin() + 1, q.end());
        const auto [a, b, c, d] = q;
        const Place m = between(a, b, 0.5), n = between(d, c, 0.5);
        q = {a, m, n, d};
        other = {m, b, c, n};
        return true;
    }
};

/// How to divide tetrahedra: across their longest edge.
struct Tetrahedra {
    using Element = std::array<Sample, 4>;
    using Domain = Volume; ///< with sizes at the vertices, not lowered or raised any more
    static constexpr bool HAS_SIZES = true;
    static constexpr std::array<std::array<int, 2>, 6> SIDES{
        {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}};
    static constexpr double FARTHEST = 0.1;
    static constexpr double FACTOR = 1.2, EXTRA_SLOPE = 0;

    template <class Corners>
    static double contentOf(const Corners& t)
    {
        return std::abs(volume(t[0].p, t[1].p, t[2].p, t[3].p));
    }
    static double count(double volume, double h) { return countTets(volume, h); }

    template <class Between>
    static std::array<Part, 1> startOf(const Part& t, const Between&)
    {
        return {t};
    }

    /// Two halves have many more corners than places. So these may be a little farther apart.
    template <class Between>
    static bool halve(Part& t, Part& other, double farthest, const Between& between)
    {
        int i = 0, j = 0;
        double longest = -1;
        for (const auto& [k, l] : SIDES)
            if (const double side = norm(t[l].p - t[k].p); side > longest) {
                longest = side;
                i = k;
                j = l;
            }
        if (longest <=
            std::min(1.5 * std::min({t[0].size, t[1].size, t[2].size, t[3].size}), farthest))
            return false;
        const Place m = between(t[i], t[j], 0.5);
        other = t;
        t[j] = other[i] = m;
        return true;
    }
};

} // namespace

/// Looks for places from which h grows too fast, all over a domain. Shape tells what that is made
/// of.
template <class Shape>
class Sizes::Look {
public:
    using Element = typename Shape::Element;
    using Domain = typename Shape::Domain;

    /// The domain is given as elements that fill it. If `isLinear`, the values at their corners
    /// tell what h is between them.
    Look(const Sizes& sizes, const Domain& domain, bool isLinear);

    /// Looks at all of it.
    void run();
    /// Looks only at some places, chosen at random. That finds what is not tiny, and tells about
    /// how many elements there will be.
    void glance();

    std::vector<Sample> found;
    double count = 0; ///< about how many elements the mesh will have

private:
    Place at(const Sample& s) const { return {s.p, s.value, sizes_.adapt(s)}; }
    /// The size at a corner of the domain.
    double sizeAt(const Sample& s) const { return Shape::HAS_SIZES ? s.value : sizes_.adapt(s); }
    Place between(const Place& a, const Place& b, double part) const;
    auto startOf(const Element& element) const
    {
        std::array<Place, std::tuple_size_v<Element>> places;
        for (std::size_t i = 0; i < places.size(); ++i)
            places[i] = {element[i].p, element[i].value, sizeAt(element[i])};
        return Shape::startOf(places, [&](const Place& a, const Place& b, double part) {
            return between(a, b, part);
        });
    }
    bool halve(Part& part, Part& other) const
    {
        return Shape::halve(
            part, other, farthest_,
            [&](const Place& a, const Place& b, double share) { return between(a, b, share); });
    }
    void compare(const Part& part);
    void visit(const Part& part);
    std::vector<std::pair<std::size_t, double>> chooseFromDomain(std::minstd_rand& random) const;
    template <class Use>
    double guessRest(std::minstd_rand& random, int most, const Use& use) const;

    /// About how many elements there will be, if each corner tells h for a quarter of the part.
    static double countOf(const Part& part)
    {
        double sum = 0;
        for (const Place& corner : part)
            sum += Shape::count(Shape::contentOf(part) / 4, corner.size);
        return sum;
    }

    const Sizes& sizes_;
    const Domain& domain_;
    bool isLinear_;
    double farthest_;         // the places may not be farther apart than this
    std::size_t next_ = 0;    // the first element of the domain that is still to be visited, ...
    std::vector<Part> ahead_; // ... and parts of the one before it
    double visits_ = 0;       // can be far more than the elements, if a part has hardly any area
    double many_;             // elements or visits, and it is time to guess what is still to come
};

template <class Shape>
Sizes::Look<Shape>::Look(const Sizes& sizes, const Domain& domain, bool isLinear)
    : sizes_(sizes), domain_(domain), isLinear_(isLinear), farthest_(sizes.smallest_),
      many_(std::max(1e6, 10 * double(domain.size())))
{
    const Point3 middle = domain[0][0].p;
    for (std::size_t k = 0; k < domain.size(); ++k)
        for (const Sample& s : domain[k])
            farthest_ = std::max(farthest_, Shape::FARTHEST * norm(s.p - middle));
}

template <class Shape>
void Sizes::Look<Shape>::run()
{
    while (next_ < domain_.size()) {
        const auto start = startOf(domain_[next_++]);
        ahead_.assign(start.rbegin(), start.rend());
        while (!ahead_.empty()) {
            Part part = ahead_.back(), other;
            ahead_.pop_back();
            while (halve(part, other)) ahead_.push_back(other);
            visit(part);
        }
    }
}

/// The place at this part of the way from a to b.
template <class Shape>
Place Sizes::Look<Shape>::between(const Place& a, const Place& b, double part) const
{
    if (norm(b.p - a.p) == 0) return a;
    const Point3 p = a.p + part * (b.p - a.p);
    if (!isLinear_) return at(sizes_.ask(p));
    return at({p, share(1 - part, a.wanted) + share(part, b.wanted)});
}

/// Compares the sizes at the corners, which are at most h apart.
template <class Shape>
void Sizes::Look<Shape>::compare(const Part& part)
{
    for (const auto& [i, j] : Shape::SIDES)
        sizes_.findSteep({part[i].p, part[i].size}, {part[j].p, part[j].size}, Shape::FACTOR,
                         Shape::EXTRA_SLOPE, found);
}

template <class Shape>
void Sizes::Look<Shape>::visit(const Part& part)
{
    checkStop();
    compare(part);
    count += countOf(part);
    ++visits_;

    // If there will be far too many elements, it takes far too long to look at everything. A guess
    // can be too high if the mesh is very fine at a place where nothing told of that. But not five
    // of them.
    if (std::max(count, visits_) < many_ && found.size() < 50000000) return;
    many_ = 2 * std::max(count, visits_);
    std::minstd_rand random; // the same numbers each time
    int high = 0;
    while (high < 5 && count + guessRest(random, 300, [](const Part&) {}) > 1e9) ++high;
    if (high == 5 || found.size() >= 50000000)
        throw Error(ErrorCode::InvalidInput,
                    sizes_.cause() + " is too small: the mesh would have far too many triangles");
}

template <class Shape>
void Sizes::Look<Shape>::glance()
{
    std::minstd_rand random; // the same numbers each time
    count = guessRest(random, 1000, [&](const Part& part) { compare(part); });
}

/// Elements of the domain that are still to be visited, and how many of them each one stands for.
/// If there are very many, only some are chosen at random, by what one of their corners tells.
template <class Shape>
std::vector<std::pair<std::size_t, double>>
Sizes::Look<Shape>::chooseFromDomain(std::minstd_rand& random) const
{
    std::vector<std::pair<std::size_t, double>> chosen;
    const std::size_t rest = domain_.size() - next_;
    if (rest <= 20000) {
        for (std::size_t k = next_; k < domain_.size(); ++k) chosen.push_back({k, 1});
        return chosen;
    }
    // The content and the number of elements in each of them, and in all
    std::vector<std::array<double, 2>> each;
    std::array<double, 2> all{1e-300, 1e-300};
    Sample last{{}, std::numeric_limits<double>::quiet_NaN()}; // often the same for two of them
    double size = 0;
    for (std::size_t k = next_; k < domain_.size(); ++k) {
        checkStop(k);
        const Element& element = domain_[k];
        const Sample& a = element[0];
        if (a.value != last.value || norm(a.p - last.p) > 0) {
            last = a;
            size = sizeAt(a);
        }
        const double content = Shape::contentOf(element);
        each.push_back({content, Shape::count(content, size)});
        for (const int i : {0, 1}) all[i] += each.back()[i];
    }
    double passed = double(random()) / (double(random.max()) + 1);
    for (std::size_t k = 0; k < rest; ++k) {
        const double chance = std::min(5000 * (each[k][0] / all[0] + each[k][1] / all[1]), 1.0);
        passed += chance;
        if (passed < 1) continue;
        passed -= 1;
        chosen.push_back({next_ + k, 1 / chance});
    }
    return chosen;
}

/// About how many elements there will be in what is still to be visited. It is divided in the same
/// way, but only about `most` parts are kept each time, chosen at random. One that is kept with the
/// chance p stands for 1/p parts. `use` gets the smallest parts. See docs/algorithm.md,
/// section 3.3.
template <class Shape>
template <class Use>
double Sizes::Look<Shape>::guessRest(std::minstd_rand& random, int most, const Use& use) const
{
    struct Weighted {
        Part part;
        double weight; // the number of parts it stands for
    };
    std::vector<Weighted> parts;
    const auto thinOut = [&] {
        // The more elements a part seems to have, the better must be its chance. Its content
        // counts too, because the corners do not tell everything.
        double elements = 1e-300, content = 1e-300;
        for (const auto& [part, weight] : parts) {
            elements += weight * countOf(part);
            content += weight * Shape::contentOf(part);
        }
        std::size_t kept = 0;
        double passed = double(random()) / (double(random.max()) + 1);
        for (Weighted w : parts) {
            const double share = countOf(w.part) / elements + Shape::contentOf(w.part) / content;
            const double chance = std::min(0.5 * most * w.weight * share, 1.0);
            passed += chance;
            if (passed < 1) continue;
            passed -= 1;
            w.weight /= chance;
            parts[kept++] = w;
        }
        parts.resize(kept);
    };

    for (const Part& part : ahead_) parts.push_back({part, 1});
    for (const auto& [k, weight] : chooseFromDomain(random)) {
        checkStop();
        for (const Part& part : startOf(domain_[k])) parts.push_back({part, weight});
        if (parts.size() > 10000) thinOut();
    }
    // Neighbours have places in common. h need not be asked again there.
    std::map<std::array<double, 3>, Place> known;
    const auto middle = [&](const Place& a, const Place& b, double) {
        const Point3 p = 0.5 * (a.p + b.p);
        const auto [it, isNew] = known.try_emplace({p.x, p.y, p.z});
        if (isNew) it->second = between(a, b, 0.5);
        return it->second;
    };
    double sum = 0;
    std::vector<Weighted> halves;
    while (!parts.empty()) {
        checkStop();
        if (parts.size() > std::size_t(most)) thinOut();
        halves.clear();
        for (auto& [part, weight] : parts) {
            Part other;
            if (Shape::halve(part, other, farthest_, middle)) {
                halves.push_back({part, weight});
                halves.push_back({other, weight});
            } else {
                sum += weight * countOf(part);
                use(part);
            }
        }
        parts.swap(halves);
    }
    return sum;
}

/// For smaller sizes the coordinates of these elements would not be exact enough. One that is the
/// same everywhere, as in the plane z = 5, does not matter.
template <class Elements>
void Sizes::raiseSmallest(const Elements& elements)
{
    for (double Point3::*const x : {&Point3::x, &Point3::y, &Point3::z}) {
        double low = HUGE_LENGTH, high = -HUGE_LENGTH;
        for (std::size_t k = 0; k < elements.size(); ++k)
            for (const Sample& corner : elements[k]) {
                low = std::min(low, corner.p.*x);
                high = std::max(high, corner.p.*x);
            }
        if (low < high) smallest_ = std::max({smallest_, 1e-12 * -low, 1e-12 * high});
    }
}

Sizes::Sizes(const SizeField& h, const std::vector<std::array<Point3, 3>>& domain,
             std::vector<Bend> bends)
    : Sizes(h)
{
    if (h.function_ || !bends.empty()) {
        std::vector<Triangles::Element> places; // h must not be asked before that
        for (const auto& [a, b, c] : domain) places.push_back({Sample{a, 0}, {b, 0}, {c, 0}});
        raiseSmallest(places);
    }
    bends_ = std::move(bends);
    for (Bend& bend : bends_) bend.most = std::max(bend.most, smallest_);
    bendTree_ = BoxTree(bends_, [&](const Bend& bend) {
        Box box = boxAround(bend.where);
        box.offset = bend.most / bendSlope() - bend.away;
        return box;
    });
    if (!h.function_) {
        if (!bends_.empty()) countAgain(domain);
        return;
    }
    if (h.mesh_) lookAtMesh();
    if (h.mesh_ && h.mesh_->tets().empty()) return;
    look(samples(domain), false);
}

/// Another mesh that tells h does that at its corners. Between them h is linear.
void Sizes::lookAtMesh()
{
    const MeshFunction& mesh = *h_->mesh_;
    raiseSmallest(mesh.triangles());
    raiseSmallest(mesh.tets());
    if (mesh.tets().empty()) {
        look(mesh.triangles(), true);
        return;
    }
    std::vector<Sample> found;
    for (const MeshFunction::Tetrahedron& t : mesh.tets()) {
        for (const Sample& s : t)
            if (!(s.value >= smallest_)) adapt(s); // which throws
        for (const auto& [i, j] : Tetrahedra::SIDES) {
            const bool isLow = t[i].value < t[j].value;
            const Sample &low = isLow ? t[i] : t[j], &high = isLow ? t[j] : t[i];
            if (high.value > 1.01 * low.value + slope_ * norm(high.p - low.p)) found.push_back(low);
        }
    }
    for (Sample& s : found) s.value = adapt(s);
    sources_.add(std::move(found), slope_);
}

/// Finds the lower one of two sizes if it is too low for the other one.
void Sizes::findSteep(const Sample& a, const Sample& b, double factor, double extraSlope,
                      std::vector<Sample>& found) const
{
    const Sample &low = a.value < b.value ? a : b, &high = a.value < b.value ? b : a;
    const bool isSteep = high.value > factor * low.value + (slope_ + extraSlope) * norm(b.p - a.p);
    // Beside a large triangle that is fixed, a size can be higher than h. That tells nothing.
    if (isSteep && high.value > raise(high.p, 0)) found.push_back(low);
}

/// Takes the triangles of a surface into account. There can be thousands of needles side by side,
/// and some of them say what all do. So thin triangles are left out at random, unless that would
/// make the sizes there much smaller.
void Sizes::fix(const Volume& solid, std::vector<std::array<int, 3>> triangles)
{
    const auto samples = [&](const std::array<int, 3>& t) -> MeshFunction::Triangle {
        return {solid.vertices[t[0]], solid.vertices[t[1]], solid.vertices[t[2]]};
    };
    Dice dice;
    std::vector<std::array<int, 3>> others;
    for (double share = 20; !triangles.empty(); share *= 10) {
        others.clear();
        for (const auto& t : triangles) {
            const auto [a, b, c] = samples(t);
            const double longest = std::max({norm(b.p - a.p), norm(c.p - b.p), norm(a.p - c.p)});
            const double width = norm(cross(b.p - a.p, c.p - a.p)) / longest;
            if (dice.between(0, longest) < share * (width + 1e-6 * longest))
                fixed_.push_back({a, b, c});
            else
                others.push_back(t);
        }
        fixedTree_ = BoxTree(fixed_, [&](const MeshFunction::Triangle& t) {
            Box box = boxAround(std::array{t[0].p, t[1].p, t[2].p});
            box.offset = -std::max({t[0].value, t[1].value, t[2].value}) / fall();
            return box;
        });
        triangles.clear();
        for (const auto& t : others) {
            const auto [a, b, c] = samples(t);
            const Point3 middle = 1.0 / 3 * (a.p + b.p + c.p);
            if (raise(middle, 0) < (a.value + b.value + c.value) / 6) triangles.push_back(t);
        }
    }
}

Sizes::Sizes(const SizeField& h, Volume solid, const std::vector<std::array<int, 3>>& surface)
    : Sizes(h)
{
    fix(solid, surface);
    std::vector<Sample> corners;
    for (std::size_t v = 0; v < solid.fixed; ++v)
        if (solid.vertices[v].value > 0) corners.push_back(solid.vertices[v]);
    besideFixed_.add(corners, slope_);
    raiseSmallest(solid);
    if (!h.function_) {
        if (h.number_ < smallest_)
            throw Error(ErrorCode::InvalidInput,
                        "h is too small for coordinates as large as these");
        // No size is below these. So if there is room for so many tetrahedra, that is all to know.
        double size = h.number_, volume = 0;
        for (const Sample& s : corners) size = std::min(size, s.value);
        for (std::size_t k = 0; k < solid.size(); ++k) volume += Tetrahedra::contentOf(solid[k]);
        expected_ = countTets(volume, size);
        if (expected_ < 0.1 * MOST_TETS) return;
    } else if (h.mesh_) {
        lookAtMesh();
    } else {
        // In the end h is needed on the surface, too. If it is wrong there, that is an error now.
        for (const Sample& s : corners) wanted(s.p);
    }
    for (std::size_t v = solid.fixed; v < solid.vertices.size(); ++v)
        solid.vertices[v].value = (*this)(solid.vertices[v].p);
    // What one pass finds makes the sizes smaller around it, so that the next one can find more.
    for (int pass = 0; pass < 3; ++pass) {
        Look<Tetrahedra> look(*this, solid, false);
        look.glance();
        expected_ = look.count;
        if (look.found.empty()) break;
        sources_.add(std::move(look.found), slope_);
        lowerInside(solid);
    }
}

/// Lowers the sizes at the vertices of a mesh after sources have been added.
void Sizes::lowerInside(Volume& mesh) const
{
    for (std::size_t v = mesh.fixed; v < mesh.vertices.size(); ++v) {
        checkStop();
        mesh.vertices[v].value = adapt(mesh.vertices[v]);
    }
}

/// Guesses the number of triangles if h is a number but the domain has bends.
void Sizes::countAgain(const std::vector<std::array<Point3, 3>>& domain)
{
    const auto places = samples(domain);
    Look<Triangles> look(*this, places, true);
    look.glance();
    expected_ = look.count;
}

bool Sizes::lookAgain(const std::vector<std::array<Point3, 3>>& domain, std::vector<Sample> sources)
{
    if (!sources.empty()) sources_.add(std::move(sources), slope_);
    if (domain.empty()) return false;
    bool hasFound = false;
    if (h_->function_)
        hasFound = look(samples(domain), false);
    else if (!isUniform())
        countAgain(domain);
    expected_ = std::max(expected_, double(domain.size()));
    return hasFound;
}

bool Sizes::lookAgain(Volume mesh)
{
    std::vector<Sample> found;
    const auto compare = [&](const Sample& s, const Sample& t) {
        findSteep(s, t, Tetrahedra::FACTOR, Tetrahedra::EXTRA_SLOPE, found);
    };
    for (const auto& t : mesh.tets) {
        checkStop();
        for (const auto& [i, j] : Tetrahedra::SIDES)
            if (std::min(t[i], t[j]) >= int(mesh.fixed))
                compare(mesh.vertices[t[i]], mesh.vertices[t[j]]);
    }
    // Another mesh has told everything that it knows. A function may do more than that in between.
    if (h_->function_ && !h_->mesh_)
        for (std::size_t k = 0; k < mesh.size(); ++k) {
            const auto corners = mesh[k];
            Sample middle;
            for (const Sample& s : corners) middle.p = middle.p + 0.25 * s.p;
            middle.value = (*this)(middle.p);
            for (std::size_t i = 0; i < 4; ++i)
                if (mesh.tets[k][i] >= int(mesh.fixed)) compare(middle, corners[i]);
        }
    const bool hasFound = !found.empty();
    sources_.add(std::move(found), slope_);
    lowerInside(mesh);
    Look<Tetrahedra> look(*this, mesh, false);
    look.glance();
    expected_ = std::max({expected_, double(mesh.size()), look.count});
    return hasFound;
}

/// The triangles with h at their corners.
std::vector<std::array<Sample, 3>>
Sizes::samples(const std::vector<std::array<Point3, 3>>& domain) const
{
    std::vector<std::array<Sample, 3>> corners(domain.size());
    for (std::size_t k = 0; k < domain.size(); ++k)
        for (std::size_t i = 0; i < 3; ++i) corners[k][i] = ask(domain[k][i]);
    return corners;
}

/// Lowers the sizes where h grows too fast in these triangles. Returns whether there was such a
/// place.
bool Sizes::look(const std::vector<std::array<Sample, 3>>& domain, bool isLinear)
{
    // What a look finds makes the sizes smaller around it. So the next one takes smaller steps
    // there and can find more, for example the rest of a thin line. Mostly the third finds nothing.
    for (int pass = 0; pass < 10; ++pass) {
        Look<Triangles> look(*this, domain, isLinear);
        look.run();
        expected_ = look.count;
        if (look.found.empty()) return pass > 0;
        sources_.add(std::move(look.found), slope_);
    }
    return true;
}

void Sources::add(std::vector<Sample> found, double slope)
{
    slope_ = slope;
    const auto plantTree = [&] {
        tree_ = BoxTree(places_, [&](const Sample& s) { return Box{s.p, s.p, s.value / slope_}; });
    };
    // One on the side of a triangle was found from both sides.
    const auto key = [](const Sample& s) { return std::tie(s.p.x, s.p.y, s.p.z); };
    std::sort(found.begin(), found.end(),
              [&](const Sample& a, const Sample& b) { return key(a) < key(b); });
    found.erase(std::unique(found.begin(), found.end(),
                            [&](const Sample& a, const Sample& b) { return key(a) == key(b); }),
                found.end());
    places_.insert(places_.end(), found.begin(), found.end());
    plantTree();

    // Many of them are superfluous because of others.
    std::vector<Sample> needed;
    for (const Sample& s : places_) {
        checkStop();
        if (lower(s.p, s.value) == s.value) needed.push_back(s);
    }
    places_ = std::move(needed);
    plantTree();
}

double Sources::lower(Point3 p, double size) const
{
    double reach = size / slope_;
    tree_.search(p, reach, [&](int k) {
        const double limit = places_[k].value + slope_ * norm(places_[k].p - p);
        if (limit < size) {
            size = limit;
            reach = size / slope_;
        }
    });
    return size;
}

double Sizes::operator()(Point3 p) const { return isUniform() ? h_->number_ : adapt(ask(p)); }

double Sizes::wanted(Point3 p) const { return isUniform() ? h_->number_ : limit(ask(p)); }

/// What h is at p.
Sample Sizes::ask(Point3 p) const
{
    checkStop();
    if (!h_->function_) return {p, h_->number_};
    if (!h_->mesh_) return {p, h_->function_(p)};
    // Outside another mesh its sizes go on as they are at the edge of it, lowered ones too.
    const Sample s = h_->mesh_->nearest(p);
    return norm(s.p - p) > 0 ? Sample{p, limit(s)} : s;
}

/// Checks a size that is wanted, and lowers it where the sizes around it are smaller.
double Sizes::limit(const Sample& wanted) const
{
    const Point3 p = wanted.p;
    if (!(wanted.value >= smallest_)) {
        char text[160];
        std::snprintf(text, sizeof text, "%s %.6g at (%.6g, %.6g, %.6g)",
                      wanted.value > 0 ? "h is too small:" : "h must be positive, but is",
                      wanted.value, p.x, p.y, p.z);
        throw Error(ErrorCode::InvalidInput, text);
    }
    return lower(p, std::min(wanted.value, HUGE_LENGTH));
}

/// The same, and adapts it to the surface of a solid.
double Sizes::adapt(const Sample& wanted) const
{
    return besideFixed_.lower(wanted.p, raise(wanted.p, limit(wanted)));
}

/// Going away from a large triangle that is fixed, the size may only fall with this slope.
double Sizes::raise(Point3 p, double size) const
{
    double reach = -size / fall();
    fixedTree_.search(p, reach, [&](int k) {
        const Sample s = closest(p, fixed_[k]);
        const double limit = s.value - fall() * norm(s.p - p);
        if (limit > size) {
            size = limit;
            reach = -size / fall();
        }
    });
    return size;
}

/// Going away from each source and each bend, the size may only grow with this slope.
double Sizes::lower(Point3 p, double size) const
{
    size = sources_.lower(p, size);
    double reach = size / bendSlope();
    bendTree_.search(p, reach, [&](int k) {
        const auto& [where, most, away] = bends_[k];
        const double limit = most + bendSlope() * std::max(distance(p, where) - away, 0.0);
        if (limit < size) {
            size = limit;
            reach = size / bendSlope();
        }
    });
    return size;
}

/// A bend lowers the sizes around it even if the slope is infinite: how far the surface is from the
/// triangles is not known exactly.
double Sizes::bendSlope() const { return std::min(slope_, 1.0); }

// ---- Lines ----

namespace {
/// How many pieces a line gets that needs this many. The small part is for rounding errors.
double wholePieces(double needed) { return std::max(1.0, std::ceil(needed - 1e-6)); }
} // namespace

std::vector<double> divide(double from, double to, double size)
{
    const double n = wholePieces((to - from) / size);
    std::vector<double> ends;
    if (!(n <= MAX_PIECES)) return ends;
    for (int i = 1; i < int(n); ++i) ends.push_back(from + (to - from) * i / n);
    ends.push_back(to);
    return ends;
}

std::vector<double> divide(double from, double to, const std::function<double(double)>& size,
                           double slope, std::vector<double>& jumps)
{
    // The line up to places[k] needs needed[k] pieces.
    std::vector<double> places{from}, needed{0};
    for (double s = from, h = size(from); s < to;) {
        const double next = std::min(s + 0.25 * h, to), after = size(next);
        const double low = std::min(h, after), high = std::max(h, after);
        const double growth = (high - low) / low; // as if it were linear between the two places
        needed.push_back(needed.back() +
                         (next - s) / low * (growth > 0 ? std::log1p(growth) / growth : 1));
        places.push_back(next);
        if (!(next > s && needed.back() <= MAX_PIECES)) return {};
        if (high > 2 * (low + slope * (next - s))) jumps.push_back(h < after ? s : next);
        s = next;
        h = after;
    }
    const double n = wholePieces(needed.back());
    std::vector<double> ends;
    if (!(n <= MAX_PIECES)) return ends;
    std::size_t k = 1;
    for (int i = 1; i < int(n); ++i) {
        const double share = needed.back() * i / n;
        while (needed[k] < share) ++k;
        ends.push_back(places[k - 1] + (places[k] - places[k - 1]) * (share - needed[k - 1]) /
                                           (needed[k] - needed[k - 1]));
    }
    ends.push_back(to);
    return ends;
}

} // namespace detail
} // namespace adelaide
