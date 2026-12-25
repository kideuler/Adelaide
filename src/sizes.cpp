#include "sizes.hpp"
#include "environment.hpp"

#include <cstdio>
#include <limits>
#include <string>
#include <tuple>

namespace adelaide {

double Interpolation::operator()(Point3 p) const { return mesh_->nearest(p).value; }

Interpolation interpolate(const TriMesh& mesh, const std::vector<double>& values)
{
    const detail::PlainArithmetic plain;
    if (mesh.triangles.empty())
        throw Error(ErrorCode::InvalidInput, "cannot interpolate in a mesh without triangles");
    if (values.size() != mesh.points.size())
        throw Error(ErrorCode::InvalidInput,
                    "there are " + std::to_string(values.size()) + " values for the " +
                        std::to_string(mesh.points.size()) + " points of the mesh");
    for (const auto& triangle : mesh.triangles)
        for (const int v : triangle)
            if (v < 0 || v >= int(mesh.points.size()) ||
                !(detail::norm(mesh.points[v]) <= detail::HUGE_LENGTH))
                throw Error(ErrorCode::InvalidInput,
                            "a triangle refers to a point that does not exist or is not finite");
    Interpolation f;
    f.mesh_ = std::make_shared<const detail::MeshFunction>(mesh, values);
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

} // namespace

MeshFunction::MeshFunction(const TriMesh& mesh, const std::vector<double>& values)
{
    triangles_.reserve(mesh.triangles.size());
    for (const auto& [a, b, c] : mesh.triangles)
        triangles_.push_back({Sample{mesh.points[a], values[a]}, Sample{mesh.points[b], values[b]},
                              Sample{mesh.points[c], values[c]}});
    tree_ = BoxTree(triangles_, [](const std::array<Sample, 3>& t) -> Box {
        const Point3 a = t[0].p, b = t[1].p, c = t[2].p;
        return {{std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}), std::min({a.z, b.z, c.z})},
                {std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}), std::max({a.z, b.z, c.z})}};
    });
}

Sample MeshFunction::nearest(Point3 p) const
{
    // Still outside, but the numbers below stay finite.
    p = {std::clamp(p.x, -HUGE_LENGTH, HUGE_LENGTH), std::clamp(p.y, -HUGE_LENGTH, HUGE_LENGTH),
         std::clamp(p.z, -HUGE_LENGTH, HUGE_LENGTH)};
    Sample found{p, std::numeric_limits<double>::quiet_NaN()}; // stays if p is not a number
    double best = std::numeric_limits<double>::infinity();
    tree_.search(p, best, [&](int t) {
        const auto& [a, b, c] = triangles_[t];
        const auto [u, v, w] = closestPlace(p, a.p, b.p, c.p);
        const Point3 q = u * a.p + v * b.p + w * c.p;
        const double distance = norm(q - p);
        if (distance < best) {
            best = distance;
            found = {q, share(u, a.value) + share(v, b.value) + share(w, c.value)};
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

/// Looks for places from which h grows too fast, all over a domain.
class Sizes::Look {
public:
    /// The domain is given as triangles that fill it, with h at their corners. If `isLinear`, that
    /// tells what h is between them.
    Look(const Sizes& sizes, const Corners& domain, bool isLinear);

    std::vector<Sample> found;
    double triangles = 0; ///< about how many the mesh will have

private:
    /// What h is at a place, and what it is lowered to.
    struct Place {
        Point3 p;
        double wanted, size;
        bool isFound = false;
    };

    Place at(const Sample& s) const { return {s.p, s.value, sizes_.lower(s)}; }
    Place between(const Place& a, const Place& b, double part = 0.5) const;
    void visit(const std::array<Sample, 3>& t);
    void visit(Place& a, Place& b, Place& c, Place& d);
    double needed(const std::array<Sample, 3>& t) const;
    double estimate(const Corners& part) const;
    void requireFew() const;

    static double areaOf(const std::array<Sample, 3>& t)
    {
        return 0.5 * norm(cross(t[1].p - t[0].p, t[2].p - t[0].p));
    }

    const Sizes& sizes_;
    const Corners& domain_;
    bool isLinear_;
    double farthest_;   // the places may not be farther apart than this
    double many_ = 1e6; // triangles, and it is time to find out how many there will be
    std::vector<std::array<Sample, 4>> around_; // the quadrilaterals that visit() is dividing
};

Sizes::Look::Look(const Sizes& sizes, const Corners& domain, bool isLinear)
    : sizes_(sizes), domain_(domain), isLinear_(isLinear), farthest_(sizes.smallest_)
{
    std::size_t worst = 0;
    double most = 0;
    for (std::size_t k = 0; k < domain.size(); ++k) {
        for (const Sample& s : domain[k])
            farthest_ = std::max(farthest_, 0.1 * norm(s.p - domain[0][0].p));
        if (const double n = needed(domain[k]); n > most) {
            most = n;
            worst = k;
        }
    }
    // If h is far too small, this triangle is the most likely one to show it.
    if (!domain.empty()) visit(domain[worst]);
    for (std::size_t k = 0; k < domain.size(); ++k)
        if (k != worst) visit(domain[k]);
}

void Sizes::Look::visit(const std::array<Sample, 3>& t)
{
    // The longest side is a - b. The height on it divides the triangle into two halves.
    int i = 0;
    double longest = -1;
    for (int k = 0; k < 3; ++k)
        if (const double side = norm(t[(k + 1) % 3].p - t[k].p); side > longest) {
            longest = side;
            i = k;
        }
    Place a = at(t[i]), b = at(t[(i + 1) % 3]), c = at(t[(i + 2) % 3]);
    if (longest <= std::min({a.size, b.size, c.size, farthest_})) return visit(a, b, b, c);
    Place foot = between(a, b, dot(c.p - a.p, b.p - a.p) / (longest * longest));
    visit(foot, a, a, c);
    visit(foot, b, b, c);
}

/// The place at this part of the way from a to b.
Sizes::Look::Place Sizes::Look::between(const Place& a, const Place& b, double part) const
{
    if (norm(b.p - a.p) == 0) return a;
    const Point3 p = a.p + part * (b.p - a.p);
    if (!isLinear_) return at(sizes_.ask(p));
    return at({p, share(1 - part, a.wanted) + share(part, b.wanted)});
}

/// Looks at places in the quadrilateral a, b, c, d that are at most h apart. Two of the corners can
/// be the same.
void Sizes::Look::visit(Place& a, Place& b, Place& c, Place& d)
{
    const double ab = norm(b.p - a.p), bc = norm(c.p - b.p), cd = norm(d.p - c.p),
                 da = norm(a.p - d.p);
    const double length = std::max(ab, cd), width = std::max(bc, da);
    if (width > length) return visit(b, c, d, a);
    if (length > std::min({a.size, b.size, c.size, d.size, farthest_})) {
        Place m = between(a, b), n = between(d, c);
        around_.push_back({Sample{a.p, a.wanted}, Sample{b.p, b.wanted}, Sample{c.p, c.wanted},
                           Sample{d.p, d.wanted}});
        visit(a, m, n, d);
        visit(m, b, c, n);
        around_.pop_back();
        return;
    }

    const auto compare = [&](Place& s, Place& t, double distance) {
        Place &low = s.size < t.size ? s : t, &high = s.size < t.size ? t : s;
        // A little faster will do. The second part is for rounding errors.
        const double limit = low.size + (sizes_.slope_ + 0.05) * distance + 1e-9 * low.size;
        if (low.isFound || !(high.size > limit)) return;
        low.isFound = true;
        found.push_back({low.p, low.size});
    };
    compare(a, b, ab);
    compare(b, c, bc);
    compare(c, d, cd);
    compare(d, a, da);

    triangles += countTriangles(0.5 * norm(cross(c.p - a.p, d.p - b.p)),
                                (a.size + b.size + c.size + d.size) / 4);
    if (triangles < many_ && found.size() < 50000000) return;
    requireFew();
    many_ = 2 * triangles;
}

/// The number of triangles that fill this one if h is nowhere smaller than at its corners.
double Sizes::Look::needed(const std::array<Sample, 3>& t) const
{
    const double h = std::min({sizes_.lower(t[0]), sizes_.lower(t[1]), sizes_.lower(t[2])});
    return countTriangles(areaOf(t), h);
}

/// The number of triangles in a part of the domain, from places all over it. The longer the look
/// takes, the more places there are.
double Sizes::Look::estimate(const Corners& part) const
{
    double area = 0, most = 0;
    for (const auto& t : part) {
        area += areaOf(t);
        most += needed(t);
    }
    const double n = 0.001 * triangles;
    std::vector<double> counts; // the triangles that each place stands for
    double passed = 0, u = 0.5, v = 0.5;
    for (const auto& t : part) {
        // Half of the places are spread evenly over the area. The others are where the corners tell
        // that there will be many triangles.
        const double places = n * (0.5 * areaOf(t) / area + 0.5 * needed(t) / most);
        for (passed += places; double(counts.size()) < passed;) {
            u = std::fmod(u + 0.7548776662466927, 1); // these spread evenly over a unit square
            v = std::fmod(v + 0.5698402909980532, 1);
            const bool isInside = u + v < 1;
            const Point3 p = t[0].p + (isInside ? u : 1 - u) * (t[1].p - t[0].p) +
                             (isInside ? v : 1 - v) * (t[2].p - t[0].p);
            counts.push_back(countTriangles(areaOf(t) / places, sizes_(p)));
        }
    }
    // A few places can be in a thin layer that needs less than their share of the area.
    const auto few = counts.begin() + std::min<std::ptrdiff_t>(20, counts.size() / 2);
    std::nth_element(counts.begin(), few, counts.end(), std::greater<double>());
    double sum = 0;
    for (const double count : counts) sum += std::min(count, *few);
    return sum;
}

/// Throws InvalidInput if there will be more than a billion triangles. To look at everything takes
/// far too long then. If h is far too small in one part of the domain, the look has got stuck in
/// that. So it fills some quadrilateral around this place, however small it is.
void Sizes::Look::requireFew() const
{
    bool areMany = found.size() >= 50000000 || triangles > 1e9 || estimate(domain_) > 1e9;
    for (const auto& [a, b, c, d] : around_)
        areMany = areMany || estimate({{a, b, c}, {a, c, d}}) > 1e9;
    if (areMany)
        throw Error(ErrorCode::InvalidInput,
                    "h is too small: the mesh would have far too many triangles");
}

Sizes::Sizes(const SizeField& h, const std::vector<std::array<Point3, 3>>& domain) : Sizes(h)
{
    if (isUniform()) return;
    // For smaller sizes the coordinates would not be exact enough. One that is the same everywhere,
    // as in the plane z = 5, does not matter.
    const auto raiseSmallest = [&](const auto& triangles, const auto& placeOf) {
        for (double Point3::*const x : {&Point3::x, &Point3::y, &Point3::z}) {
            double low = HUGE_LENGTH, high = -HUGE_LENGTH;
            for (const auto& t : triangles)
                for (const auto& corner : t) {
                    low = std::min(low, placeOf(corner).*x);
                    high = std::max(high, placeOf(corner).*x);
                }
            if (low < high) smallest_ = std::max({smallest_, 1e-12 * -low, 1e-12 * high});
        }
    };
    raiseSmallest(domain, [](Point3 p) { return p; });
    if (!h.mesh_) {
        look(cornersOf(domain), false);
        return;
    }
    // Between the corners of the triangles of another mesh h is linear, so they tell all about it.
    raiseSmallest(h.mesh_->triangles(), [](const Sample& s) { return s.p; });
    look(h.mesh_->triangles(), true);
}

void Sizes::lookAgain(const std::vector<std::array<Point3, 3>>& domain, std::vector<Sample> sources)
{
    if (!sources.empty()) addSources(std::move(sources));
    if (domain.empty()) return;
    look(cornersOf(domain), false);
    expected_ = std::max(expected_, double(domain.size()));
}

Sizes::Corners Sizes::cornersOf(const std::vector<std::array<Point3, 3>>& triangles) const
{
    Corners corners;
    corners.reserve(triangles.size());
    for (const auto& [a, b, c] : triangles) corners.push_back({ask(a), ask(b), ask(c)});
    return corners;
}

/// Lowers the sizes where h grows too fast in these triangles.
void Sizes::look(const Corners& triangles, bool isLinear)
{
    // What a look finds makes the sizes smaller around it. So the next one takes smaller steps
    // there and can find more, for example the rest of a thin line. Mostly the third finds nothing.
    for (int pass = 0; pass < 10; ++pass) {
        Look look(*this, triangles, isLinear);
        expected_ = look.triangles;
        if (look.found.empty()) return;
        addSources(std::move(look.found));
    }
}

void Sizes::addSources(std::vector<Sample> found)
{
    const auto plantTree = [&] {
        tree_ = BoxTree(sources_, [&](const Sample& s) { return Box{s.p, s.p, s.value / slope_}; });
    };
    // A source on the side of a triangle was found from both sides.
    const auto key = [](const Sample& s) { return std::tie(s.p.x, s.p.y, s.p.z); };
    std::sort(found.begin(), found.end(),
              [&](const Sample& a, const Sample& b) { return key(a) < key(b); });
    found.erase(std::unique(found.begin(), found.end(),
                            [&](const Sample& a, const Sample& b) { return key(a) == key(b); }),
                found.end());
    sources_.insert(sources_.end(), found.begin(), found.end());
    plantTree();

    // Many of them are superfluous because of others.
    std::vector<Sample> needed;
    for (const Sample& s : sources_)
        if (lower(s) == s.value) needed.push_back(s);
    sources_ = std::move(needed);
    plantTree();
}

double Sizes::operator()(Point3 p) const { return isUniform() ? h_->number_ : lower(ask(p)); }

/// What h is at p.
Sample Sizes::ask(Point3 p) const
{
    if (!h_->mesh_) return {p, h_->function_(p)};
    // Outside another mesh its sizes go on as they are at the edge of it, lowered ones too.
    const Sample s = h_->mesh_->nearest(p);
    return norm(s.p - p) > 0 ? Sample{p, lower(s)} : s;
}

/// Checks a size that is wanted, and lowers it: from each source on it may only grow with this
/// slope.
double Sizes::lower(const Sample& wanted) const
{
    const Point3 p = wanted.p;
    if (!(wanted.value >= smallest_)) {
        char text[160];
        std::snprintf(text, sizeof text, "%s %.6g at (%.6g, %.6g, %.6g)",
                      wanted.value > 0 ? "h is too small:" : "h must be positive, but is",
                      wanted.value, p.x, p.y, p.z);
        throw Error(ErrorCode::InvalidInput, text);
    }
    double size = std::min(wanted.value, HUGE_LENGTH), reach = size / slope_;
    tree_.search(p, reach, [&](int k) {
        const double limit = sources_[k].value + slope_ * norm(sources_[k].p - p);
        if (limit < size) {
            size = limit;
            reach = size / slope_;
        }
    });
    return size;
}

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
