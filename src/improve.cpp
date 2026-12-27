#include "improve.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace adelaide::detail {
namespace {

constexpr double GOOD = 0.573576436351046; // the sine of 35 degrees: this is what all are to reach

double gauss(Dice& dice)
{
    // The sum of these has almost a normal distribution.
    double sum = -6;
    for (int k = 0; k < 12; ++k) sum += dice.between(0, 1);
    return sum;
}

} // namespace

Improver::Improver(Tets& mesh, const std::vector<Region>& regions, std::vector<double>& h)
    : mesh_(mesh), regions_(regions), h_(h)
{}

std::vector<int> Improver::worstFirst(double limit) const
{
    std::vector<std::pair<double, int>> bad;
    for (int t = 0; t < int(mesh_.T.size()); ++t)
        if (mesh_.isUsed(t) && isInside(t))
            if (const double q = qualityOf(t); q < limit) bad.emplace_back(q, t);
    std::sort(bad.begin(), bad.end());
    std::vector<int> order;
    for (const auto& [q, t] : bad) order.push_back(t);
    return order;
}

bool Improver::smooth(int v, int tries, Goal goal)
{
    shellOf(mesh_, v, shell_);
    const std::vector<Tets::Face>& F = shell_.faces;
    const Point3 start = mesh_.at(v);
    double floor = 1;
    const auto value = [&](Point3 p, double least) {
        double worst = 1, sum = 0;
        for (const Tets::Face& f : F) {
            const double q = quality(mesh_.at(f[0]), mesh_.at(f[1]), mesh_.at(f[2]), p);
            worst = std::min(worst, q);
            if (worst <= 0 || worst < least) return -1.0;
            if (goal == Goal::Mean) sum += 1 / (q * q * q);
        }
        return goal == Goal::Worst ? worst : std::cbrt(double(F.size()) / sum);
    };
    for (const Tets::Face& f : F)
        floor = std::min(floor, quality(mesh_.at(f[0]), mesh_.at(f[1]), mesh_.at(f[2]), start));
    floor = goal == Goal::Mean ? std::min(floor, GOOD) : -1;
    Point3 best = start;
    const double first = value(start, floor);
    double high = first;
    const auto test = [&](Point3 p) {
        const double x = value(p, floor);
        if (!(x > high)) return false;
        high = x;
        best = p;
        return true;
    };
    Point3 centers, middles;
    double volume = 0;
    for (const int t : shell_.tets) {
        const auto& c = mesh_.T[t].v;
        const Point3 a = mesh_.at(c[0]), x = mesh_.at(c[1]) - a, y = mesh_.at(c[2]) - a,
                     z = mesh_.at(c[3]) - a, yz = cross(y, z);
        const double det = dot(x, yz);
        const Point3 sum = dot(x, x) * yz + dot(y, y) * cross(z, x) + dot(z, z) * cross(x, y);
        centers = centers + 0.5 * sum + det * (a - start);
        volume += det;
    }
    for (const Tets::Face& f : F)
        middles =
            middles + 1.0 / 3 * (mesh_.at(f[0]) + mesh_.at(f[1]) + mesh_.at(f[2]) - 3 * start);
    const std::array<Point3, 2> shifts{1 / volume * centers, 1.0 / double(F.size()) * middles};
    for (const double part : {1.0, 0.5})
        for (const Point3& shift : shifts) test(start + part * shift);
    double step = 1e300;
    for (const Tets::Face& f : F)
        for (const int w : f) step = std::min(step, norm(mesh_.at(w) - start));
    step *= 0.25;
    for (int k = 0; k < tries; ++k) {
        const Point3 d{step * gauss(mesh_.dice), step * gauss(mesh_.dice),
                       step * gauss(mesh_.dice)};
        step *= test(best + d) ? 1.3 : 0.85;
    }
    if (!(high > first + 1e-6)) return false;
    mesh_.move(v, best);
    if (seesAll(mesh_, F, v)) {
        mesh_.noteMove(v, F);
        return true;
    }
    mesh_.move(v, start);
    return false;
}

bool Improver::deleteVertex(int v, double slack)
{
    shellOf(mesh_, v, shell_);
    const Corner corner = bestCorner(mesh_, shell_.faces, quality);
    if (corner.v == NONE) return false;
    double now = 1;
    for (const int t : shell_.tets) now = std::min(now, qualityOf(t));
    if (corner.worst <= now - slack) return false;
    joinTo(corner.v, shell_.faces, fresh_);
    return mesh_.replace(shell_.tets, fresh_);
}

bool Improver::addVertex(int t)
{
    const auto& c = mesh_.T[t].v;
    Point3 p = 0.25 * (mesh_.at(c[0]) + mesh_.at(c[1]) + mesh_.at(c[2]) + mesh_.at(c[3]));
    const double h = 0.25 * (h_[c[0]] + h_[c[1]] + h_[c[2]] + h_[c[3]]);
    const int v = mesh_.addVertex(p, Kind::Volume);
    if (mesh_.dig(v, t)) {
        std::vector<Tets::Face> faces;
        for (const auto& [u, i] : mesh_.rim()) faces.push_back(mesh_.T[u].face(i));
        double now = 1, step = 1e300;
        for (const int u : mesh_.cavity()) now = std::min(now, qualityOf(u));
        const auto value = [&](Point3 x) {
            double worst = 1;
            for (const Tets::Face& f : faces)
                worst = std::min(worst, quality(mesh_.at(f[0]), mesh_.at(f[1]), mesh_.at(f[2]), x));
            return worst;
        };
        for (const Tets::Face& f : faces)
            for (const int w : f) step = std::min(step, 0.5 * norm(mesh_.at(w) - p));
        double best = value(p);
        for (int k = 0; k < 60; ++k) {
            const Point3 x = p + Point3{step * gauss(mesh_.dice), step * gauss(mesh_.dice),
                                        step * gauss(mesh_.dice)};
            if (const double q = value(x); q > best) {
                best = q;
                p = x;
                step *= 1.2;
            } else {
                step *= 0.88;
            }
        }
        mesh_.move(v, p);
        if (best > 1.05 * now + 1e-4 && seesAll(mesh_, faces, v)) {
            mesh_.fill(v);
            h_.resize(mesh_.V.size());
            h_[v] = h;
            return true;
        }
    }
    mesh_.popVertex();
    return false;
}

double Improver::nearest(int v)
{
    double least = 1e300;
    for (const int t : mesh_.star(v))
        for (const int w : mesh_.T[t].v)
            if (w != v) least = std::min(least, norm(mesh_.at(w) - mesh_.at(v)));
    return least;
}

void Improver::run(int rounds)
{
    for (int round = 0; round < rounds; ++round) {
        for (int v = 0; v < int(mesh_.V.size()); ++v)
            if (mesh_.V[v].isMovable()) smooth(v, 6, Goal::Mean);
        for (int k = 0; k < 4; ++k) {
            int swapped = 0;
            for (const int t : worstFirst(0.7))
                if (mesh_.isUsed(t)) swapped += swapBad(mesh_, t);
            if (swapped < 5) break;
        }
        if (round < 3)
            for (int v = 0; v < int(mesh_.V.size()); ++v)
                if (mesh_.V[v].isMovable() && nearest(v) < 0.6 * h_[v]) deleteVertex(v, 0.05);
        const std::vector<int> worst = worstFirst(GOOD);
        if (worst.empty()) return;
        for (const int t : worst) {
            if (!mesh_.isUsed(t) || qualityOf(t) >= GOOD) continue;
            std::vector<int> free;
            for (const int v : mesh_.T[t].v)
                if (mesh_.V[v].isMovable()) free.push_back(v);
            const auto helps = [&](const auto& attempt) {
                return std::any_of(free.begin(), free.end(), attempt);
            };
            if (helps([&](int v) { return smooth(v, 60, Goal::Worst) && qualityOf(t) >= GOOD; }))
                continue;
            if (swapBad(mesh_, t) || helps([&](int v) { return deleteVertex(v, 0); })) continue;
            if (round > 0) addVertex(t);
        }
    }
}

} // namespace adelaide::detail
