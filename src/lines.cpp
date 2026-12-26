#include "lines.hpp"
#include "boxtree.hpp"
#include "middle.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>

namespace adelaide::detail {
namespace {

std::vector<double> divideOne(const Line& line, const Sizes& sizes, const std::vector<Tip>& tips,
                              std::vector<Sample>& surprises)
{
    const auto sizeAt = [&](double along) { return sizes(line.at(along)); };
    std::vector<double> jumps;
    std::vector<double> ends = sizes.isUniform()
                                   ? divide(line.from, line.to, sizeAt(line.from))
                                   : divide(line.from, line.to, sizeAt, sizes.slope(), jumps);
    for (const double along : jumps) surprises.push_back({line.at(along), sizeAt(along)});
    if (ends.empty()) return ends;

    for (const Tip& tip : tips) {
        if (tip.place != line.start && tip.place != line.end) continue;
        const auto isTooClose = [&](double along) {
            const Point3 p = line.at(along);
            return tip.around(p) < 3 * sizes(p);
        };
        ends.erase(std::remove_if(ends.begin(), ends.end() - 1, isTooClose), ends.end() - 1);
    }

    // Each piece turns into a straight line. That must not be much shorter than the piece: a circle
    // gets at least three of them. But it may leave out waves that are much smaller than the piece.
    const auto hasOnlySmallWaves = [&](double from, double to) {
        const Point3 a = line.at(from), way = line.at(to) - a;
        for (int k = 1; k < 20; ++k) {
            const Point3 q = line.at(from + spread(k, 20) * (to - from)) - a;
            const double along = std::clamp(dot(q, way) / dot(way, way), 0.0, 1.0);
            if (norm(q - along * way) > 0.05 * (to - from)) return false;
        }
        return true;
    };
    std::vector<double> all;
    double last = line.from;
    const std::function<void(double, int)> add = [&](double to, int depth) {
        const double from = last, chord = norm(line.at(to) - line.at(from));
        const int n = chord > 0.3 * (to - from) ? 2 : 3;
        if (depth > 10 || chord > 0.8 * (to - from) || (n == 2 && hasOnlySmallWaves(from, to)))
            return all.push_back(last = to);
        for (int i = 1; i <= n; ++i) add(from + (to - from) * i / n, depth + 1);
    };
    for (const double to : ends) add(to, 0);
    return all;
}

/// A piece of a line.
struct Piece {
    int line;
    double from, to;
    Point3 a, b;  // its ends
    Point3 bulge; // from the middle between them to the line
};

Box boxOf(const Piece& q)
{
    const double more = 3 * norm(q.bulge);
    const Point3 margin{more, more, more};
    return {Point3{std::min(q.a.x, q.b.x), std::min(q.a.y, q.b.y), std::min(q.a.z, q.b.z)} - margin,
            Point3{std::max(q.a.x, q.b.x), std::max(q.a.y, q.b.y), std::max(q.a.z, q.b.z)} +
                margin};
}

/// Whether a part of a line stays at least so far away from p. This is much faster than to look for
/// the closest place: no place is farther from the middle than half of the length.
bool staysAway(const Line& line, double from, double to, Point3 p, double distance, int depth = 0)
{
    const double middle = 0.5 * (from + to), away = norm(line.at(middle) - p);
    if (away < distance || depth > 4) return false;
    return away - 0.5 * (to - from) > distance ||
           (staysAway(line, from, middle, p, distance, depth + 1) &&
            staysAway(line, middle, to, p, distance, depth + 1));
}

/// Finds where lines need points opposite to those on other lines.
class Matcher {
public:
    Matcher(const std::vector<Line>& lines, const std::vector<std::vector<double>>& ends)
        : lines_(lines), ends_(ends), touches_(lines.size()), beside_(lines.size())
    {}

    /// Looks for points that are in the way of a piece. Returns whether there is something new.
    bool look();
    /// The places on a line that need a point. The lines before it are finished.
    std::set<double> placesOn(int line) const;
    bool isInvolved(int line) const { return !touches_[line].empty() || !beside_[line].empty(); }

private:
    /// A place on a line that is opposite to a point near it.
    struct Touch {
        double along, distance;
    };

    void addPieces(int line, std::vector<Piece>& pieces, double least) const;

    const std::vector<Line>& lines_;
    const std::vector<std::vector<double>>& ends_;
    std::vector<std::map<int, Touch>> touches_; // for each line, by the numbers of the places
    std::vector<std::map<int, double>> beside_; // for each line the others, and how far away
};

/// Adds the pieces of a line that have a bulge, compared to their length.
void Matcher::addPieces(int line, std::vector<Piece>& pieces, double least) const
{
    const Line& l = lines_[line];
    double from = l.from;
    Point3 a = l.at(from);
    for (const double to : ends_[line]) {
        const Point3 b = l.at(to), bulge = l.at(0.5 * (from + to)) - 0.5 * (a + b);
        if (norm(bulge) >= least * (to - from)) pieces.push_back({line, from, to, a, b, bulge});
        from = to;
        a = b;
    }
}

bool Matcher::look()
{
    std::vector<Piece> pieces;
    for (int k = 0; k < int(lines_.size()); ++k) addPieces(k, pieces, 1e-6);
    if (pieces.empty()) return false;
    const BoxTree tree(pieces, boxOf);
    bool isNew = false;
    // The point is an end of lines, with this number, or it is on a line.
    const auto lookAt = [&](Point3 p, int place, int line) {
        tree.search(p, std::numeric_limits<double>::min(), [&](int i) {
            const Piece& q = pieces[i];
            const Line& other = lines_[q.line];
            if (q.line == line || (line == NONE && (place == other.start || place == other.end)))
                return;
            const double reach = 1.5 * norm(q.bulge);
            if (line != NONE) {
                const auto known = beside_[line].find(q.line);
                if (known != beside_[line].end() && known->second >= reach) return;
            }
            if (staysAway(other, q.from, q.to, p, reach)) return;
            const auto [distance, along] = closest(other.at, q.from, q.to, p);
            if (!(distance > 0) || distance >= reach) return;
            if (std::min(along - q.from, q.to - along) < 0.5 * distance) return; // near a point
            if (line == NONE) {
                isNew = touches_[q.line].insert({place, {along, distance}}).second || isNew;
                return;
            }
            for (const auto& [one, two] : {std::pair{line, q.line}, {q.line, line}}) {
                const auto [found, isFirst] = beside_[one].insert({two, reach});
                found->second = std::max(found->second, reach);
                isNew = isNew || isFirst;
            }
        });
    };
    std::map<int, Point3> places;
    for (int k = 0; k < int(lines_.size()); ++k) {
        const Line& l = lines_[k];
        places.emplace(l.start, l.at(l.from));
        places.emplace(l.end, l.at(l.to));
        for (std::size_t i = 0; i + 1 < ends_[k].size(); ++i) lookAt(l.at(ends_[k][i]), NONE, k);
    }
    for (const auto& [place, p] : places) lookAt(p, place, NONE);
    return isNew;
}

std::set<double> Matcher::placesOn(int line) const
{
    const Line& l = lines_[line];
    std::set<double> places{l.from, l.to};
    const auto add = [&](const Touch& t) {
        const auto after = places.lower_bound(t.along);
        const double toNext = after == places.end() ? 0 : *after - t.along,
                     toLast = after == places.begin() ? 0 : t.along - *std::prev(after);
        if (std::min(toNext, toLast) >= 0.5 * t.distance) places.insert(t.along);
    };
    for (const auto& [place, touch] : touches_[line]) add(touch);

    std::vector<Piece> pieces;
    addPieces(line, pieces, 0);
    const BoxTree tree(pieces, boxOf);
    for (const auto& [other, reach] : beside_[line]) {
        if (other > line) break; // that one has to follow this one
        for (std::size_t i = 0; i + 1 < ends_[other].size(); ++i) {
            const Point3 p = lines_[other].at(ends_[other][i]);
            Touch best{0, reach};
            tree.search(p, best.distance, [&](int k) {
                if (staysAway(l, pieces[k].from, pieces[k].to, p, best.distance)) return;
                const auto [distance, along] = closest(l.at, pieces[k].from, pieces[k].to, p);
                if (distance < best.distance) best = {along, distance};
            });
            if (best.distance < reach) add(best);
        }
    }
    return places;
}

} // namespace

std::vector<std::vector<double>> divide(const std::vector<Line>& lines, const Sizes& sizes,
                                        const std::vector<Tip>& tips,
                                        std::vector<Sample>& surprises)
{
    std::vector<std::vector<double>> ends;
    for (const Line& line : lines) ends.push_back(divideOne(line, sizes, tips, surprises));
    if (std::any_of(ends.begin(), ends.end(), [](const auto& list) { return list.empty(); }))
        return ends;

    Matcher matcher(lines, ends);
    for (int round = 0; round < 10 && matcher.look(); ++round)
        for (int k = 0; k < int(lines.size()); ++k) {
            if (!matcher.isInvolved(k)) continue;
            const Line& line = lines[k];
            std::vector<double> all;
            double last = line.from;
            for (const double to : matcher.placesOn(k)) {
                if (to == last) continue;
                const double size = std::min(sizes(line.at(last)), sizes(line.at(to)));
                std::vector<double> some{to};
                if (to - last > 1.3 * size)
                    some = divideOne({line.at, last, to, last == line.from ? line.start : NONE,
                                      to == line.to ? line.end : NONE},
                                     sizes, tips, surprises);
                all.insert(all.end(), some.begin(), some.end());
                last = to;
            }
            ends[k] = std::move(all);
        }
    return ends;
}

} // namespace adelaide::detail
