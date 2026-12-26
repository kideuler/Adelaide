#include "sizes.hpp"
#include "environment.hpp"

#include <cstdio>
#include <limits>
#include <random>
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

Box boxAround(const std::array<Point3, 3>& t)
{
    const auto& [a, b, c] = t;
    return {{std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}), std::min({a.z, b.z, c.z})},
            {std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}), std::max({a.z, b.z, c.z})}};
}

} // namespace

double distance(Point3 p, const std::array<Point3, 3>& triangle)
{
    const auto& [a, b, c] = triangle;
    const auto [u, v, w] = closestPlace(p, a, b, c);
    return norm(u * a + v * b + w * c - p);
}

MeshFunction::MeshFunction(const TriMesh& mesh, const std::vector<double>& values)
{
    triangles_.reserve(mesh.triangles.size());
    for (const auto& [a, b, c] : mesh.triangles)
        triangles_.push_back({Sample{mesh.points[a], values[a]}, Sample{mesh.points[b], values[b]},
                              Sample{mesh.points[c], values[c]}});
    tree_ = BoxTree(triangles_, [](const std::array<Sample, 3>& t) {
        return boxAround({t[0].p, t[1].p, t[2].p});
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

    /// Looks at all of it.
    void run();
    /// Only guesses how many triangles there will be.
    double guess() const;

    std::vector<Sample> found;
    double triangles = 0; ///< about how many the mesh will have

private:
    /// What h is at a place, and what it is lowered to.
    struct Place {
        Point3 p;
        double wanted, size;
    };
    using Quad = std::array<Place, 4>; // two of the corners can be the same

    Place at(const Sample& s) const { return {s.p, s.value, sizes_.lower(s)}; }
    Place between(const Place& a, const Place& b, double part = 0.5) const;
    std::array<Quad, 2> halvesOf(const std::array<Sample, 3>& t) const;
    bool halve(Quad& q, Quad& other) const;
    void visit(const Quad& q);
    std::vector<std::pair<std::size_t, double>> chooseFromDomain(std::minstd_rand& random) const;
    double guessRest(std::minstd_rand& random, int tries = 1) const;

    static double areaOf(const Quad& q)
    {
        return 0.5 * norm(cross(q[2].p - q[0].p, q[3].p - q[1].p));
    }
    /// About how many triangles there will be, if each corner tells h for a quarter of the area.
    static double countOf(const Quad& q)
    {
        double count = 0;
        for (const Place& corner : q) count += countTriangles(areaOf(q) / 4, corner.size);
        return count;
    }

    const Sizes& sizes_;
    const Corners& domain_;
    bool isLinear_;
    double farthest_;         // the places may not be farther apart than this
    std::size_t next_ = 0;    // the first triangle of the domain that is still to be visited, ...
    std::vector<Quad> ahead_; // ... and parts of the one before it
    double visits_ = 0;       // can be far more than the triangles, if a part has hardly any area
    double many_;             // triangles or visits, and it is time to guess what is still to come
};

Sizes::Look::Look(const Sizes& sizes, const Corners& domain, bool isLinear)
    : sizes_(sizes), domain_(domain), isLinear_(isLinear), farthest_(sizes.smallest_),
      many_(std::max(1e6, 10 * double(domain.size())))
{
    for (const auto& t : domain)
        for (const Sample& s : t) farthest_ = std::max(farthest_, 0.1 * norm(s.p - domain[0][0].p));
}

void Sizes::Look::run()
{
    while (next_ < domain_.size()) {
        const auto [first, second] = halvesOf(domain_[next_++]);
        ahead_ = {second, first};
        while (!ahead_.empty()) {
            Quad q = ahead_.back(), other;
            ahead_.pop_back();
            while (halve(q, other)) ahead_.push_back(other);
            visit(q);
        }
    }
}

/// The place at this part of the way from a to b.
Sizes::Look::Place Sizes::Look::between(const Place& a, const Place& b, double part) const
{
    if (norm(b.p - a.p) == 0) return a;
    const Point3 p = a.p + part * (b.p - a.p);
    if (!isLinear_) return at(sizes_.ask(p));
    return at({p, share(1 - part, a.wanted) + share(part, b.wanted)});
}

/// The parts of a triangle on either side of the height on its longest side.
std::array<Sizes::Look::Quad, 2> Sizes::Look::halvesOf(const std::array<Sample, 3>& t) const
{
    int i = 0;
    double longest = -1;
    for (int k = 0; k < 3; ++k)
        if (const double side = norm(t[(k + 1) % 3].p - t[k].p); side > longest) {
            longest = side;
            i = k;
        }
    const Place a = at(t[i]), b = at(t[(i + 1) % 3]), c = at(t[(i + 2) % 3]);
    const Place foot = between(a, b, dot(c.p - a.p, b.p - a.p) / (longest * longest));
    return {Quad{foot, a, a, c}, Quad{foot, b, b, c}};
}

/// Cuts off the other half of a quadrilateral, unless its corners are at most h apart.
bool Sizes::Look::halve(Quad& q, Quad& other) const
{
    const auto side = [&](int i) { return norm(q[(i + 1) % 4].p - q[i].p); };
    const double length = std::max(side(0), side(2)), width = std::max(side(1), side(3));
    if (std::max(length, width) <=
        std::min({q[0].size, q[1].size, q[2].size, q[3].size, farthest_}))
        return false;
    if (width > length) std::rotate(q.begin(), q.begin() + 1, q.end());
    const auto [a, b, c, d] = q;
    const Place m = between(a, b), n = between(d, c);
    q = {a, m, n, d};
    other = {m, b, c, n};
    return true;
}

/// Compares the sizes at the corners, which are at most h apart.
void Sizes::Look::visit(const Quad& q)
{
    for (int i = 0; i < 4; ++i) {
        const Place &s = q[i], &t = q[(i + 1) % 4];
        const Place &low = s.size < t.size ? s : t, &high = s.size < t.size ? t : s;
        // A little faster will do. The second part is for rounding errors.
        const double limit = low.size + (sizes_.slope_ + 0.05) * norm(t.p - s.p) + 1e-9 * low.size;
        if (high.size > limit) found.push_back({low.p, low.size});
    }
    triangles += countOf(q);
    ++visits_;

    // If there will be more than a billion triangles, it takes far too long to look at everything.
    // A guess can be too high if the mesh is very fine at a place where nothing told of that. But
    // not five of them.
    if (std::max(triangles, visits_) < many_ && found.size() < 50000000) return;
    many_ = 2 * std::max(triangles, visits_);
    std::minstd_rand random; // the same numbers each time
    int high = 0;
    while (high < 5 && triangles + guessRest(random) > 1e9) ++high;
    if (high == 5 || found.size() >= 50000000)
        throw Error(ErrorCode::InvalidInput,
                    sizes_.cause() + " is too small: the mesh would have far too many triangles");
}

double Sizes::Look::guess() const
{
    std::minstd_rand random; // the same numbers each time
    return guessRest(random, 3);
}

/// Triangles of the domain that are still to be visited, and how many of them each one stands for.
/// If there are very many, only some are chosen at random, by what one of their corners tells.
std::vector<std::pair<std::size_t, double>>
Sizes::Look::chooseFromDomain(std::minstd_rand& random) const
{
    std::vector<std::pair<std::size_t, double>> chosen;
    const std::size_t rest = domain_.size() - next_;
    if (rest <= 20000) {
        for (std::size_t k = next_; k < domain_.size(); ++k) chosen.push_back({k, 1});
        return chosen;
    }
    // The area and the number of triangles in each of them, and in all
    std::vector<std::array<double, 2>> each;
    std::array<double, 2> all{1e-300, 1e-300};
    Sample last{{}, std::numeric_limits<double>::quiet_NaN()}; // often the same for two of them
    double size = 0;
    for (std::size_t k = next_; k < domain_.size(); ++k) {
        const auto& [a, b, c] = domain_[k];
        if (a.value != last.value || norm(a.p - last.p) > 0) {
            last = a;
            size = sizes_.lower(a);
        }
        const double area = 0.5 * norm(cross(b.p - a.p, c.p - a.p));
        each.push_back({area, countTriangles(area, size)});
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

/// About how many triangles there will be in what is still to be visited. It is divided in the same
/// way, but only a few hundred parts are kept each time, chosen at random. One that is kept with
/// the chance p stands for 1/p parts. The result is the mean of so many tries. See
/// docs/algorithm.md, section 3.3.
double Sizes::Look::guessRest(std::minstd_rand& random, int tries) const
{
    struct Part {
        Quad quad;
        double weight; // the number of parts it stands for
    };
    const auto thinOut = [&](std::vector<Part>& parts) {
        // The more triangles a part seems to have, the better must be its chance. Its area counts
        // too, because the corners do not tell everything.
        double count = 1e-300, area = 1e-300;
        for (const auto& [quad, weight] : parts) {
            count += weight * countOf(quad);
            area += weight * areaOf(quad);
        }
        std::size_t kept = 0;
        double passed = double(random()) / (double(random.max()) + 1);
        for (Part part : parts) {
            const double share = countOf(part.quad) / count + areaOf(part.quad) / area;
            const double chance = std::min(150 * part.weight * share, 1.0);
            passed += chance;
            if (passed < 1) continue;
            passed -= 1;
            part.weight /= chance;
            parts[kept++] = part;
        }
        parts.resize(kept);
    };

    std::vector<Part> start;
    for (const Quad& q : ahead_) start.push_back({q, 1});
    std::vector<std::vector<Part>> all(tries, start);
    for (const auto& [k, weight] : chooseFromDomain(random)) {
        const std::array<Quad, 2> halves = halvesOf(domain_[k]);
        for (std::vector<Part>& parts : all) {
            for (const Quad& q : halves) parts.push_back({q, weight});
            if (parts.size() > 10000) thinOut(parts);
        }
    }
    double sum = 0;
    for (std::vector<Part>& parts : all)
        while (!parts.empty()) {
            if (parts.size() > 300) thinOut(parts);
            std::vector<Part> halves;
            for (auto& [quad, weight] : parts) {
                Quad other;
                if (halve(quad, other)) {
                    halves.push_back({quad, weight});
                    halves.push_back({other, weight});
                } else {
                    sum += weight * countOf(quad);
                }
            }
            parts = std::move(halves);
        }
    return sum / tries;
}

Sizes::Sizes(const SizeField& h, const std::vector<std::array<Point3, 3>>& domain,
             std::vector<Bend> bends)
    : Sizes(h)
{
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
    if (h.function_ || !bends.empty()) raiseSmallest(domain, [](Point3 p) { return p; });
    bends_ = std::move(bends);
    for (Bend& bend : bends_) bend.most = std::max(bend.most, smallest_);
    bendTree_ = BoxTree(bends_, [&](const Bend& bend) {
        Box box = boxAround(bend.where);
        box.offset = bend.most / bendSlope() - bend.away;
        return box;
    });
    if (!h.function_) {
        if (!bends_.empty()) expected_ = Look(*this, cornersOf(domain), true).guess();
        return;
    }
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
    if (h_->function_)
        look(cornersOf(domain), false);
    else if (!isUniform())
        expected_ = Look(*this, cornersOf(domain), true).guess();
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
        look.run();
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
    if (!h_->function_) return {p, h_->number_};
    if (!h_->mesh_) return {p, h_->function_(p)};
    // Outside another mesh its sizes go on as they are at the edge of it, lowered ones too.
    const Sample s = h_->mesh_->nearest(p);
    return norm(s.p - p) > 0 ? Sample{p, lower(s)} : s;
}

/// Checks a size that is wanted, and lowers it: from each source and each bend on it may only grow
/// with this slope.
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
    reach = size / bendSlope();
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
