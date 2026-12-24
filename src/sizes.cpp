#include "sizes.hpp"

#include <cstdio>
#include <limits>
#include <string>
#include <tuple>

namespace adelaide {

double Interpolation::operator()(Point3 p) const { return mesh_->nearest(p).value; }

Interpolation interpolate(const TriMesh& mesh, const std::vector<double>& values)
{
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

/// The weights of the corners at the place in triangle a, b, c that is closest to p.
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
    if (atC <= 0 && ab_a >= 0 && ab_b <= 0) {
        const double t = ab_a / (ab_a - ab_b);
        return {1 - t, t, 0};
    }
    const double atB = ab_c * ac_a - ab_a * ac_c;
    if (atB <= 0 && ac_a >= 0 && ac_c <= 0) {
        const double t = ac_a / (ac_a - ac_c);
        return {1 - t, 0, t};
    }
    const double atA = ab_b * ac_c - ab_c * ac_b, toB = ac_b - ab_b, toC = ab_c - ac_c;
    if (atA <= 0 && toB >= 0 && toC >= 0) {
        const double t = toB / (toB + toC);
        return {0, 1 - t, t};
    }
    const double sum = atA + atB + atC;
    return {atA / sum, atB / sum, atC / sum};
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
    Sample found{p, 0};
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
    if (isUniform() && !(h.number_ >= smallest_ && h.number_ <= HUGE_LENGTH))
        throw Error(ErrorCode::InvalidInput, "h must be positive and finite");
    if (!(slope_ > 0)) throw Error(ErrorCode::InvalidInput, "maxGrowth must be more than 1");
}

/// Looks for places from which h grows too fast, all over a domain.
class Sizes::Look {
public:
    Look(const Sizes& sizes, const std::vector<std::array<Sample, 3>>& domain);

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
    void visit(Place& a, Place& b, Place& c, Place& d);
    double estimate() const;

    static double areaOf(const std::array<Sample, 3>& t)
    {
        return 0.5 * norm(cross(t[1].p - t[0].p, t[2].p - t[0].p));
    }

    const Sizes& sizes_;
    const std::vector<std::array<Sample, 3>>& domain_;
    double farthest_ = 0; // the places may not be farther apart than this
};

Sizes::Look::Look(const Sizes& sizes, const std::vector<std::array<Sample, 3>>& domain)
    : sizes_(sizes), domain_(domain)
{
    for (const auto& t : domain)
        for (const Sample& s : t) farthest_ = std::max(farthest_, 0.1 * norm(s.p - domain[0][0].p));
    for (const auto& t : domain) {
        // The longest side is a - b. The height on it divides the triangle into two halves.
        int i = 0;
        double longest = -1;
        for (int k = 0; k < 3; ++k)
            if (const double side = norm(t[(k + 1) % 3].p - t[k].p); side > longest) {
                longest = side;
                i = k;
            }
        Place a = at(t[i]), b = at(t[(i + 1) % 3]), c = at(t[(i + 2) % 3]);
        if (longest <= std::min({a.size, b.size, c.size, farthest_})) {
            visit(a, b, b, c);
            continue;
        }
        Place foot = between(a, b, dot(c.p - a.p, b.p - a.p) / (longest * longest));
        visit(foot, a, a, c);
        visit(foot, b, b, c);
    }
}

/// The place at this part of the way from a to b.
Sizes::Look::Place Sizes::Look::between(const Place& a, const Place& b, double part) const
{
    if (norm(b.p - a.p) == 0) return a;
    const Point3 p = a.p + part * (b.p - a.p);
    // In a triangle of another mesh h is linear, so there is no need to ask for it.
    const SizeField& h = *sizes_.h_;
    return at({p, h.mesh_ ? share(1 - part, a.wanted) + share(part, b.wanted) : h.function_(p)});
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
        visit(a, m, n, d);
        visit(m, b, c, n);
        return;
    }

    const auto compare = [&](Place& s, Place& t, double distance) {
        Place &low = s.size < t.size ? s : t, &high = s.size < t.size ? t : s;
        if (low.isFound || !(high.size > 1.05 * low.size + sizes_.slope_ * distance)) return;
        low.isFound = true;
        found.push_back({low.p, low.size});
    };
    compare(a, b, ab);
    compare(b, c, bc);
    compare(c, d, cd);
    compare(d, a, da);

    const bool wasShort = triangles < 1e6;
    triangles += countTriangles(0.5 * norm(cross(c.p - a.p, d.p - b.p)),
                                (a.size + b.size + c.size + d.size) / 4);
    const bool isTooMuch = triangles > 1e9 || found.size() > 50000000;
    if (isTooMuch || (wasShort && triangles >= 1e6 && estimate() > 1e9))
        throw Error(ErrorCode::InvalidInput,
                    "h is too small: the mesh would have far too many triangles");
}

/// The number of triangles from a thousand places all over the domain. To look at everything
/// takes far too long if h is far too small.
double Sizes::Look::estimate() const
{
    constexpr int N = 1000;
    double total = 0, passed = 0;
    for (const auto& t : domain_) total += areaOf(t);
    std::vector<double> sizes;
    double u = 0.5, v = 0.5;
    for (const auto& t : domain_)
        for (passed += areaOf(t); double(sizes.size()) < passed / total * N;) {
            u = std::fmod(u + 0.7548776662466927, 1); // these spread evenly over a unit square
            v = std::fmod(v + 0.5698402909980532, 1);
            const bool isInside = u + v < 1;
            const Point3 toB = t[1].p - t[0].p, toC = t[2].p - t[0].p;
            sizes.push_back(
                sizes_(t[0].p + (isInside ? u : 1 - u) * toB + (isInside ? v : 1 - v) * toC));
        }
    // A few places can be in a thin layer that needs less than their share of the area.
    const auto few = sizes.begin() + int(sizes.size() / 50);
    std::nth_element(sizes.begin(), few, sizes.end());
    double sum = 0;
    for (const double h : sizes) sum += countTriangles(total / N, std::max(h, *few));
    return sum;
}

Sizes::Sizes(const SizeField& h, const std::vector<std::array<Point3, 3>>& domain) : Sizes(h)
{
    if (isUniform()) return;
    std::vector<std::array<Sample, 3>> own;
    if (!h.mesh_)
        for (const auto& [a, b, c] : domain)
            own.push_back({Sample{a, h.function_(a)}, {b, h.function_(b)}, {c, h.function_(c)}});
    // Between the corners of the triangles of another mesh h is linear, so they tell all about it.
    const std::vector<std::array<Sample, 3>>& triangles = h.mesh_ ? h.mesh_->triangles() : own;

    for (const auto& t : triangles)
        for (const auto& [p, value] : t) // else coordinates are not exact enough
            smallest_ = std::max(
                {smallest_, 1e-12 * std::abs(p.x), 1e-12 * std::abs(p.y), 1e-12 * std::abs(p.z)});
    // What a look finds makes the sizes smaller around it. So the next one takes smaller steps
    // there and can find more, for example the rest of a thin line. Mostly the third finds nothing.
    for (int pass = 0; pass < 10; ++pass) {
        Look look(*this, triangles);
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

double Sizes::operator()(Point3 p) const
{
    if (isUniform()) return h_->number_;
    // Outside another mesh its sizes go on as they are at the edge of it, lowered ones too.
    return lower(h_->mesh_ ? h_->mesh_->nearest(p) : Sample{p, h_->function_(p)});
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
double wholePieces(double needed, int halvings)
{
    return needed > 0 ? std::ldexp(std::max(1.0, std::ceil(needed - 1e-6)), halvings) : 1;
}
} // namespace

std::vector<double> divide(double from, double to, double size, int halvings)
{
    const double n = wholePieces((to - from) / size, halvings);
    std::vector<double> ends;
    if (!(n <= MAX_PIECES)) return ends;
    for (int i = 1; i < int(n); ++i) ends.push_back(from + (to - from) * i / n);
    ends.push_back(to);
    return ends;
}

std::vector<double> divide(double from, double to, const std::function<double(double)>& size,
                           int halvings)
{
    // The line up to places[k] needs needed[k] pieces.
    std::vector<double> places{from}, needed{0};
    for (double s = from, h = size(from); s < to;) {
        const double next = std::min(s + 0.25 * h, to), after = size(next);
        needed.push_back(needed.back() + 0.5 * (next - s) * (1 / h + 1 / after));
        places.push_back(next);
        if (!(next > s && needed.back() <= MAX_PIECES)) return {};
        s = next;
        h = after;
    }
    const double n = wholePieces(needed.back(), halvings);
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
