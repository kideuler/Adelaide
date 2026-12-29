#include "tets.hpp"

#include "predicates.hpp"
#include "stop.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <utility>

namespace adelaide::detail {

Tets::Tets(const std::vector<Point3>& points)
{
    V.reserve(points.size() + 8);
    Point3 low{HUGE_LENGTH, HUGE_LENGTH, HUGE_LENGTH}, high = -1.0 * low;
    for (const Point3& p : points) {
        addVertex(p, Kind::Given);
        low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
        high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
    }
    const Point3 size = high - low;
    const double margin = 1.5 * std::max({size.x, size.y, size.z});
    const std::array<Point3, 2> ends{low - Point3{margin, margin, margin},
                                     high + Point3{margin, margin, margin}};
    box = int(V.size());
    for (int k = 0; k < 8; ++k)
        addVertex(Point3{ends[k & 1].x, ends[k >> 1 & 1].y, ends[k >> 2].z}, Kind::Box);
    // The last one is in the middle, and the others are behind its faces.
    for (Corners c :
         {Corners{0, 1, 2, 4}, {3, 2, 1, 7}, {5, 4, 7, 1}, {6, 7, 4, 2}, {1, 2, 4, 7}}) {
        for (int& v : c) v += box;
        if (orient(c[0], c[1], c[2], c[3]) < 0) std::swap(c[0], c[1]);
        T.push_back({});
        T.back().v = c;
        for (const int v : c) V[v].tet = int(T.size()) - 1;
    }
    for (int t = 0; t < 4; ++t)
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                if (sorted(T[t].face(i)) == sorted(T[4].face(j))) {
                    T[t].n[i] = {4, j};
                    T[4].n[j] = {t, i};
                }
}

// ---- Vertices ----

int Tets::addVertex(Point3 p, Kind kind)
{
    V.push_back({p, NONE, kind, false});
    touched.push_back(clock);
    vertexMark_.push_back(0);
    return int(V.size()) - 1;
}

int Tets::addVertex(const ExactPoint& p, Kind kind)
{
    const int v = addVertex(Point3{}, kind);
    move(v, p);
    return v;
}

void Tets::popVertex()
{
    if (V.back().isExact) exact_.erase(int(V.size()) - 1);
    V.pop_back();
    touched.pop_back();
    vertexMark_.pop_back();
    if (rough.at.size() > V.size()) rough.at.resize(V.size());
}

void Tets::move(int v, Point3 p)
{
    if (V[v].isExact) exact_.erase(v);
    V[v].isExact = false;
    V[v].p = p;
}

void Tets::move(int v, const ExactPoint& p)
{
    const Point3 near = rounded(p);
    move(v, near);
    if (ExactPoint(near) == p) return;
    V[v].isExact = true;
    exact_[v] = p;
}

void Tets::noteMove(int v, const std::vector<Face>& around)
{
    ++clock;
    touch(v);
    for (const Face& f : around)
        for (const int w : f) touch(w);
}

double Tets::orientExactly(int a, int b, int c, int d) const
{
    const Vertex &A = V[a], &B = V[b], &C = V[c], &D = V[d];
    if (!A.isExact && !B.isExact && !C.isExact && !D.isExact)
        return detail::orient(A.p, B.p, C.p, D.p);
    const auto [normal, volume, error] = estimate(A.p, B.p, C.p, D.p);
    if (std::abs(volume) > error) return volume;
    return orientExact(exact(a), exact(b), exact(c), exact(d));
}

/// If some corners of tetrahedron t are infinitely far away, its sphere is a half space. This tells
/// whether only rounding errors may keep p from being exactly on the border of that.
bool Tets::isOnBorder(int t, const std::array<bool, 4>& isFar, int p) const
{
    double off = 0;
    if (p < int(rough.at.size()))
        for (const int k : rough.at[p]) off = std::max(off, rough.planes[k].thickness);
    if (off == 0) return false;
    Point3 normal;
    double all = 0;
    int near = NONE;
    for (int i = 0; i < 4; ++i) {
        if (!isFar[i]) {
            near = T[t].v[i];
            continue;
        }
        const auto [a, b, c] = T[t].face(i);
        const Point3 n = cross(at(b) - at(a), at(c) - at(a));
        normal = normal + n;
        all += norm(n);
    }
    return std::abs(dot(normal, at(p) - at(near))) <= 4 * off * all;
}

/// Where p is as if all vertices were exactly in their rough planes: inside the sphere of
/// tetrahedron t (1) or outside (-1). 0 if they have too few planes in common to tell. The two
/// tetrahedra at a triangle in a plane always get the same answer. Otherwise there would be flat
/// ones in the plane.
int Tets::sideOfRoughSphere(int t, int p) const
{
    // For a triangle in the same plane as p, the circle through its corners decides.
    for (int i = 0; i < 4; ++i) {
        const auto [a, b, d] = T[t].face(i);
        int k = NONE;
        if (countCommon({p, a, b, d}, &k) == 0) continue;
        const Point3 n = rough.planes[k].normal, middle = rough.planes[k].middle;
        const Point3 x = cross(std::abs(n.x) < 0.6 ? Point3{1, 0, 0} : Point3{0, 1, 0}, n);
        const Point3 y = cross(n, x);
        const auto flat = [&](int v) {
            return Vec2{dot(x, at(v) - middle), dot(y, at(v) - middle)};
        };
        const Vec2 A = flat(a), B = flat(b), D = flat(d);
        const double turn = detail::orient(A, B, D);
        if (turn != 0)
            return (turn > 0 ? incircle(A, B, D, flat(p)) : incircle(A, D, B, flat(p))) > 0 ? 1
                                                                                            : -1;
    }
    return 0;
}

bool Tets::isInSphere(int t, int p) const
{
    if (isCareful)
        if (const int side = sideOfRoughSphere(t, p); side != 0) return side > 0;
    Corners c = T[t].v;
    // The corners of the box count as infinitely far away. Otherwise some flat triangles of the
    // convex hull would not be in the mesh.
    std::array<bool, 4> isFar;
    for (std::size_t i = 0; i < 4; ++i) isFar[i] = V[c[i]].kind == Kind::Box;
    if (const int number = isFar[0] + isFar[1] + isFar[2] + isFar[3]; number == 4)
        return true;
    else if (number > 0)
        if (const double s = inHalfSpace(at(c[0]), at(c[1]), at(c[2]), at(c[3]), at(p), isFar);
            s != 0 && !(isCareful && isOnBorder(t, isFar, p)))
            return s > 0;
    const double s = insphere(at(c[0]), at(c[1]), at(c[2]), at(c[3]), at(p));
    if (s != 0) return s > 0;
    // Now it is as if every point were lifted a tiny bit out of space, those with high numbers far
    // more than the others. The highest number decides, unless it does not matter for the sphere.
    for (int round = 0; round < 4; ++round) {
        int k = 0;
        for (int i = 1; i < 4; ++i)
            if (c[i] > c[k]) k = i;
        if (c[k] < p) return false;
        const int corner = std::exchange(c[k], NONE);
        Corners moved = T[t].v;
        moved[k] = p;
        if (corner == p) return false;
        const double side = orient(moved[0], moved[1], moved[2], moved[3]);
        if (side != 0) return side > 0;
    }
    return false;
}

// ---- Planes ----

int Tets::countCommon(std::initializer_list<int> vertices, int* first) const
{
    const int v = *vertices.begin();
    if (v >= int(rough.at.size())) return 0;
    int found = NONE;
    for (const int k : rough.at[v]) {
        if (!std::all_of(vertices.begin() + 1, vertices.end(),
                         [&](int w) { return isInRough(w, k); }))
            continue;
        if (found == NONE) {
            found = k;
            if (first) *first = k;
        } else if (norm(cross(rough.planes[k].normal, rough.planes[found].normal)) > 0.01) {
            return 2;
        }
    }
    return found == NONE ? 0 : 1;
}

const Tets::Plane* Tets::roughPlane(int a, int b) const
{
    int k = NONE;
    return countCommon({a, b}, &k) == 0 ? nullptr : &rough.planes[k];
}

/// Whether four vertices are in one rough plane, or three on a straight edge between two of them.
bool Tets::isRoughlyFlat(const Corners& c) const
{
    return countCommon({c[0], c[1], c[2], c[3]}) > 0 || countCommon({c[0], c[1], c[2]}) > 1 ||
           countCommon({c[0], c[1], c[3]}) > 1 || countCommon({c[0], c[2], c[3]}) > 1 ||
           countCommon({c[1], c[2], c[3]}) > 1;
}

/// Whether nothing of a tetrahedron is below a plane, and not all of it is in the plane.
bool Tets::isAbove(const Plane& floor, int t) const
{
    int above = 0;
    for (const int v : T[t].v) {
        const int s = side(floor, v);
        if (s < 0) return false;
        above += s;
    }
    return above > 0;
}

// ---- Around ----

void Tets::ring(int a, int b, int t, Ring& r, int most) const
{
    checkStop();
    r.tets.assign(1, t);
    r.isClosed = r.isLocked = false;
    const int i = T[t].indexOf(a), j = T[t].indexOf(b);
    r.v.assign(1, T[t].v[REST[i][j][0]]);
    int last = T[t].v[REST[i][j][1]]; // the corner that the next one has too
    Link link = T[t].n[REST[i][j][0]];
    for (;;) {
        r.isLocked = r.isLocked || link.isLocked();
        if (link.isEnd()) return;
        const int u = link.tet();
        if (u == t) break;
        if (int(r.tets.size()) >= most) return;
        r.tets.push_back(u);
        r.v.push_back(last);
        const int over = T[u].v[link.face()];
        link = T[u].n[T[u].indexOf(last)];
        last = over;
    }
    r.isClosed = true;
}

const std::vector<int>& Tets::star(int v, std::size_t most)
{
    checkStop();
    const int stamp = newStamp();
    star_.assign(1, V[v].tet);
    T[V[v].tet].mark = stamp;
    for (std::size_t k = 0; k < star_.size() && star_.size() < most; ++k) {
        const Tet& tet = T[star_[k]];
        for (int i = 0; i < 4; ++i) {
            if (tet.v[i] == v || tet.n[i].isEnd()) continue;
            const int u = tet.n[i].tet();
            if (T[u].mark == stamp) continue;
            T[u].mark = stamp;
            star_.push_back(u);
        }
    }
    return star_;
}

/// Goes on from a tetrahedron at a to the next one there, towards b. Returns false if this is the
/// one into which the line goes.
bool Tets::turnToward(Walk& walk, int a, int b)
{
    auto& [t, arrived] = walk;
    if (t == NONE || T[t].has(b)) return false;
    const int own = T[t].indexOf(a);
    const int start = dice.below(3); // random choices keep it from going in circles
    for (int k = 0; k < 3; ++k) {
        const int i = (own + 1 + (start + k) % 3) & 3;
        if (i == arrived || orient(T[t].face(i), b) >= 0) continue;
        const Link link = T[t].n[i];
        walk = link.isEnd() ? Walk{NONE} : Walk{link.tet(), link.face()};
        return true;
    }
    return false;
}

int Tets::toward(int a, int b)
{
    checkStop();
    Walk walk{V[a].tet};
    while (turnToward(walk, a, b)) {
    }
    return walk.t;
}

int Tets::between(int a, int b)
{
    checkStop();
    // At the same time, because one of them can have thousands of tetrahedra.
    Walk fromA{V[a].tet}, fromB{V[b].tet};
    for (;;) {
        if (!turnToward(fromA, a, b)) return fromA.t;
        if (!turnToward(fromB, b, a)) return fromB.t;
    }
}

int Tets::findFace(int a, int b, int c)
{
    const int t = findEdge(a, b);
    if (t == NONE) return NONE;
    if (T[t].has(c)) return t;
    ring(a, b, t, ring_);
    for (std::size_t k = 0; k < ring_.v.size(); ++k)
        if (ring_.v[k] == c) return ring_.tets[k];
    return NONE;
}

int Tets::locate(int p, int t, bool stopsAtLocks)
{
    checkStop();
    // This too needs random choices. If it stops at locked faces, there may be no way at all.
    int arrived = NONE;
    for (int step = 0; !stopsAtLocks || step < 10000; ++step) {
        const int start = int(dice.next() & 3);
        bool isBlocked = false;
        int way = NONE;
        for (int k = 0; k < 4 && way == NONE; ++k) {
            const int i = (start + k) & 3;
            if (i == arrived || orient(T[t].face(i), p) >= 0) continue;
            const Link link = T[t].n[i];
            if (link.isEnd() || (stopsAtLocks && link.isLocked()))
                isBlocked = true;
            else
                way = i;
        }
        if (way == NONE) return isBlocked ? NONE : t;
        const Link link = T[t].n[way];
        t = link.tet();
        arrived = link.face();
    }
    return NONE;
}

// ---- Changes ----

int Tets::take()
{
    if (!free_.empty()) {
        const int t = free_.back();
        free_.pop_back();
        return t;
    }
    if (int(T.size()) >= Link::MOST)
        throw Error(ErrorCode::InvalidInput,
                    "the mesh gets more than " + std::to_string(Link::MOST) + " tetrahedra");
    T.emplace_back();
    return int(T.size()) - 1;
}

void Tets::release(int t)
{
    T[t].v = {NONE, NONE, NONE, NONE}; // it does not have any vertex now
    free_.push_back(t);
}

/// A mark that nothing has yet. Nothing has the next higher one either.
int Tets::newStamp()
{
    if (stamp_ > std::numeric_limits<int>::max() - 4) {
        for (Tet& t : T) t.mark = 0;
        std::fill(vertexMark_.begin(), vertexMark_.end(), 0);
        stamp_ = 0;
    }
    return stamp_ += 2;
}

void Tets::setLock(int t, int i, bool isLocked)
{
    const Link link = T[t].n[i];
    T[t].n[i] = {link.tet(), link.face(), isLocked};
    T[link.tet()].n[link.face()] = {t, i, isLocked};
}

bool Tets::replace(const std::vector<int>& old, const std::vector<Corners>& fresh, bool mayUnlock)
{
    for (const Corners& c : fresh)
        if (orient(c[0], c[1], c[2], c[3]) <= 0) return false;

    // A table of all faces. What is on the outside of the old ones must be so for the new ones too.
    std::size_t capacity = std::max<std::size_t>(faces_.size(), 64);
    while (capacity < 8 * (old.size() + fresh.size())) capacity *= 2;
    if (capacity > faces_.size() || faceStamp_ == std::numeric_limits<int>::max()) {
        faces_.assign(capacity, {});
        faceStamp_ = 0;
    }
    ++faceStamp_;
    const auto entryOf = [&](const Face& key) -> FaceEntry& {
        std::uint64_t h = 0;
        for (const int k : key) h = (h ^ std::uint64_t(std::uint32_t(k))) * 0x9e3779b97f4a7c15u;
        std::size_t k = std::size_t(h ^ (h >> 32)) & (faces_.size() - 1);
        while (faces_[k].stamp == faceStamp_ && faces_[k].key != key)
            k = (k + 1) & (faces_.size() - 1);
        return faces_[k];
    };
    // Whether the corners run the other way than in the key
    const auto isOdd = [](const Face& f, const Face& key) {
        return !(f == key || (f[0] == key[1] && f[1] == key[2]) ||
                 (f[0] == key[2] && f[1] == key[0]));
    };

    const int stamp = newStamp();
    for (const int t : old) T[t].mark = stamp;
    int open = 0; // faces that still need a new tetrahedron
    for (const int t : old)
        for (int i = 0; i < 4; ++i) {
            const Link link = T[t].n[i];
            if (!link.isEnd() && T[link.tet()].mark == stamp) {
                if (link.isLocked() && !mayUnlock) return false;
                continue;
            }
            const Face f = T[t].face(i), key = sorted(f);
            entryOf(key) = {key, faceStamp_, NONE, 0, link, !isOdd(f, key), false};
            ++open;
        }
    struct Pair { // face i of new tetrahedron k is face j of l, or an outer one if l is NONE
        int k, i, l, j;
        Link behind;
    };
    static thread_local std::vector<Pair> pairs;
    pairs.clear();
    for (int k = 0; k < int(fresh.size()); ++k)
        for (int i = 0; i < 4; ++i) {
            const Corners& c = fresh[k];
            const Face f{c[FACE[i][0]], c[FACE[i][1]], c[FACE[i][2]]}, key = sorted(f);
            FaceEntry& entry = entryOf(key);
            if (entry.stamp != faceStamp_) {
                entry = {key, faceStamp_, k, i, {}, isOdd(f, key), false};
                ++open;
                continue;
            }
            // The other side of the face must be free, so there are two at most.
            if (entry.isDone || entry.isOdd == isOdd(f, key)) return false;
            entry.isDone = true;
            --open;
            pairs.push_back({k, i, entry.owner, entry.face, entry.behind});
        }
    if (open != 0) return false;

    const int region = T[old[0]].region;
    std::vector<int> exactOnes; // no memory is needed if there are none
    created_.clear();
    for (const int t : old)
        for (const int v : T[t].v) {
            V[v].tet = NONE;
            if (V[v].isExact) exactOnes.push_back(v);
        }
    for (const int t : old) release(t);
    for (const Corners& c : fresh) {
        const int t = take();
        created_.push_back(t);
        T[t].v = c;
        T[t].region = region;
        for (const int v : c) V[v].tet = t;
    }
    for (const auto& [k, i, l, j, behind] : pairs) {
        const int t = created_[k];
        if (l != NONE) {
            T[t].n[i] = {created_[l], j};
            T[created_[l]].n[j] = {t, i};
            continue;
        }
        T[t].n[i] = behind;
        if (!behind.isEnd()) T[behind.tet()].n[behind.face()] = {t, i, behind.isLocked()};
    }
    // The positions of those that have vanished do not matter any more.
    for (const int v : exactOnes)
        if (V[v].tet == NONE) move(v, V[v].p);
    ++clock;
    for (const Corners& c : fresh)
        for (const int v : c) touch(v);
    return true;
}

/// Whether face i of a tetrahedron is in a rough plane, and vertex p is not one of its points.
bool Tets::mustStay(int t, int i, int p) const
{
    if (!isCareful || V[p].kind == Kind::Given) return false;
    const auto [a, b, c] = T[t].face(i);
    return countCommon({a, b, c}) > 0 && countCommon({p, a, b, c}) == 0;
}

bool Tets::spread(int p, std::vector<int>& tets, const Plane* floor)
{
    constexpr std::size_t MANY = 200;
    const int in = newStamp();
    for (const int t : tets) T[t].mark = in;
    for (std::size_t k = 0; k < tets.size(); ++k)
        for (int i = 0; i < 4; ++i) {
            const Link link = T[tets[k]].n[i];
            if (!link.isLocked() && T[link.tet()].mark == in) continue;
            const auto [a, b, c] = T[tets[k]].face(i);
            if (!isFlat({a, b, c, p})) continue;
            if (link.isLocked() || mustStay(tets[k], i, p) || tets.size() >= MANY ||
                (floor && !isAbove(*floor, link.tet())))
                return false;
            T[link.tet()].mark = in;
            tets.push_back(link.tet());
        }
    rim_.clear();
    for (const int t : tets)
        for (int i = 0; i < 4; ++i)
            if (const Link link = T[t].n[i]; link.isLocked() || T[link.tet()].mark != in)
                rim_.push_back({t, i});
    return true;
}

bool Tets::dig(int p, int t)
{
    Rules rules;
    if (isCareful) {
        rules.force = {t};
        if (!spread(p, rules.force)) return false;
    }
    return dig(p, t, rules);
}

bool Tets::dig(int p, int t, const Rules& rules)
{
    checkStop();
    const auto isTooClose = [&](int v) { return !(norm(at(v) - at(p)) >= rules.apart); };
    const auto isJustAbove = [&](const Face& f) {
        if (rules.aboveWall == 0) return false;
        const Point3 a = at(f[0]), n = cross(at(f[1]) - a, at(f[2]) - a);
        return !(dot(n, at(p) - a) >= rules.aboveWall * norm(n)) && orient(f, p) > 0;
    };
    const int in = newStamp(), out = in + 1;
    vanishing_.clear();
    cavity_.assign(1, t);
    T[t].mark = in;
    for (const int u : rules.force)
        if (T[u].mark != in) {
            T[u].mark = in;
            cavity_.push_back(u);
        }
    const std::size_t base = cavity_.size();
    for (const int u : cavity_)
        if ((rules.floor && !isAbove(*rules.floor, u)) ||
            std::any_of(T[u].v.begin(), T[u].v.end(), isTooClose))
            return false;
    for (std::size_t k = 0; k < cavity_.size(); ++k)
        for (int i = 0; i < 4; ++i) {
            const Link link = T[cavity_[k]].n[i];
            if (link.isLocked()) { // also at the end of the mesh
                if (isJustAbove(T[cavity_[k]].face(i))) return false;
                continue;
            }
            const int u = link.tet();
            if (T[u].mark >= in || mustStay(cavity_[k], i, p)) continue;
            const bool isIn = isInSphere(u, p) && !(rules.floor && !isAbove(*rules.floor, u));
            T[u].mark = isIn ? in : out;
            if (!isIn) continue;
            if (cavity_.size() >= rules.most || isTooClose(T[u].v[link.face()])) return false;
            cavity_.push_back(u);
        }
    return shrink(p, base);
}

/// Takes tetrahedra out of the cavity until p can be joined to all that is around it. The first
/// ones, `base`, must stay.
bool Tets::shrink(int p, std::size_t base)
{
    const auto isBase = [&](int t) {
        return std::find(cavity_.begin(), cavity_.begin() + std::ptrdiff_t(base), t) !=
               cavity_.begin() + std::ptrdiff_t(base);
    };
    bool isFirst = true;
    todo_.clear();
    for (;;) {
        // p must see all faces around the cavity from inside.
        int in = T[cavity_[0]].mark;
        bool hasLost = !isFirst;
        const auto isInside = [&](Link link) {
            return !link.isLocked() && T[link.tet()].mark == in;
        };
        const auto canStay = [&](int t) {
            for (int i = 0; i < 4; ++i) {
                if (isInside(T[t].n[i])) continue;
                const auto [a, b, c] = T[t].face(i);
                if (isFlat({a, b, c, p})) return false;
            }
            return true;
        };
        const auto check = [&](int t) {
            if (T[t].mark != in || canStay(t)) return true;
            if (isBase(t)) return false;
            T[t].mark = in + 1;
            hasLost = true;
            for (const Link link : T[t].n)
                if (isInside(link)) todo_.push_back(link.tet());
            return true;
        };
        if (isFirst)
            for (const int t : cavity_)
                if (!check(t)) return false;
        isFirst = false;
        while (!todo_.empty()) {
            const int t = todo_.back();
            todo_.pop_back();
            if (!check(t)) return false;
        }
        if (hasLost) {
            // What is cut off is lost too.
            const int before = in;
            in = newStamp();
            cavity_.resize(base);
            for (const int t : cavity_) T[t].mark = in;
            for (std::size_t k = 0; k < cavity_.size(); ++k)
                for (const Link link : T[cavity_[k]].n)
                    if (!link.isLocked() && T[link.tet()].mark == before) {
                        T[link.tet()].mark = in;
                        cavity_.push_back(link.tet());
                    }
        }
        rim_.clear();
        for (const int t : cavity_)
            for (int i = 0; i < 4; ++i)
                if (!isInside(T[t].n[i])) rim_.push_back({t, i});
        if (!dropHidden(todo_, base)) return false;
        if (todo_.empty()) return true;
    }
}

/// The locked edges around the cavity.
Table<2> Tets::lockedAtRim() const
{
    Table<2> found;
    for (const Side side : rim_) {
        const Face f = T[side.t].face(side.i);
        for (int i = 0; i < 3; ++i)
            if (const auto e = sorted(f[i], f[(i + 1) % 3]); lockedEdges[e] != NONE)
                found.add(e, 0);
    }
    return found;
}

/// Whether a tetrahedron has a locked edge that is not one of these.
bool Tets::hides(int t, const Table<2>& kept) const
{
    const Corners& c = T[t].v;
    return std::any_of(std::begin(EDGE), std::end(EDGE), [&](const auto& ends) {
        const auto e = sorted(c[ends[0]], c[ends[1]]);
        return lockedEdges[e] != NONE && kept[e] == NONE;
    });
}

/// No vertex and no locked edge may vanish in the cavity: each must be on its rim. If one would,
/// this takes out a tetrahedron that has it, and adds the neighbours of that to `beside`. Returns
/// false if that is not possible.
bool Tets::dropHidden(std::vector<int>& beside, std::size_t base)
{
    const int in = T[cavity_[0]].mark;
    for (const Side side : rim_)
        for (const int v : T[side.t].face(side.i)) vertexMark_[v] = in;
    const auto drop = [&](std::size_t k) {
        if (k < base) return false;
        const int t = cavity_[k];
        T[t].mark = in + 1;
        for (const Link link : T[t].n)
            if (!link.isLocked() && T[link.tet()].mark == in) beside.push_back(link.tet());
        return true;
    };

    // From the end, so that the first ones are taken only if there is no other way. As soon as one
    // is dropped, all its corners are kept, and all its edges.
    bool isDone = true;
    for (std::size_t k = cavity_.size(); k-- > 0;) {
        const Corners& c = T[cavity_[k]].v;
        if (std::all_of(c.begin(), c.end(), [&](int v) { return vertexMark_[v] == in; })) continue;
        if (!drop(k)) return false;
        isDone = false;
        for (const int v : c) vertexMark_[v] = in;
    }
    if (!isDone || lockedEdges.isEmpty()) return true;

    Table<2> kept = lockedAtRim();
    for (std::size_t k = cavity_.size(); k-- > 0;) {
        const Corners& c = T[cavity_[k]].v;
        if (!hides(cavity_[k], kept)) continue;
        if (!drop(k)) return false;
        for (const auto& [i, j] : EDGE)
            if (const auto e = sorted(c[i], c[j]); lockedEdges[e] != NONE) kept.add(e, 0);
    }
    return true;
}

bool Tets::clear(const std::vector<int>& tets, const std::function<bool(const Face&)>& canJoin,
                 std::size_t most)
{
    const int in = newStamp();
    cavity_ = tets;
    for (const int t : tets) T[t].mark = in;
    const auto isInside = [&](Link link) { return !link.isLocked() && T[link.tet()].mark == in; };
    for (std::size_t k = 0; k < cavity_.size(); ++k)
        for (int i = 0; i < 4; ++i) {
            const Link link = T[cavity_[k]].n[i];
            if (isInside(link) || canJoin(T[cavity_[k]].face(i))) continue;
            if (link.isLocked() || cavity_.size() >= most) return false;
            T[link.tet()].mark = in;
            cavity_.push_back(link.tet());
        }
    rim_.clear();
    for (const int t : cavity_)
        for (int i = 0; i < 4; ++i) {
            if (isInside(T[t].n[i])) continue;
            rim_.push_back({t, i});
            for (const int v : T[t].face(i)) vertexMark_[v] = in;
        }
    vanishing_.clear();
    for (const int t : cavity_)
        for (const int v : T[t].v) {
            if (vertexMark_[v] == in) continue;
            if (!V[v].isMovable()) return false;
            vertexMark_[v] = in;
            vanishing_.push_back(v);
        }
    if (lockedEdges.isEmpty()) return true;
    const Table<2> kept = lockedAtRim();
    return std::none_of(cavity_.begin(), cavity_.end(), [&](int t) { return hides(t, kept); });
}

void Tets::fill(int p)
{
    // Until all is joined, the old link of a face at the rim tells which new one is there.
    const int region = T[cavity_[0]].region;
    created_.clear();
    for (std::size_t k = 0; k < rim_.size(); ++k) created_.push_back(take());
    for (std::size_t k = 0; k < rim_.size(); ++k) {
        const auto [old, i] = rim_[k];
        const int t = created_[k];
        const Face f = T[old].face(i);
        Tet& tet = T[t];
        tet.v = {f[0], f[1], f[2], p};
        tet.region = region;
        tet.mark = 0;
        tet.n = {};
        tet.n[3] = T[old].n[i];
        if (const Link out = tet.n[3]; !out.isEnd())
            T[out.tet()].n[out.face()] = {t, 3, out.isLocked()};
        T[old].n[i] = {t, 3, true};
        for (const int v : tet.v) V[v].tet = t;
    }
    for (std::size_t k = 0; k < rim_.size(); ++k) {
        const auto [old, i] = rim_[k];
        const int t = created_[k];
        for (int j = 0; j < 3; ++j) {
            if (!T[t].n[j].isEnd()) continue;
            // Turn around the edge opposite corner j, through the cavity up to its rim.
            int last = T[old].v[i];
            Link link = T[old].n[FACE[i][j]];
            while (!link.isLocked()) {
                const Tet& u = T[link.tet()];
                const int over = u.v[link.face()];
                link = u.n[u.indexOf(last)];
                last = over;
            }
            const int s = link.tet(), l = T[s].indexOf(last);
            T[t].n[j] = {s, l};
            T[s].n[l] = {t, j};
        }
    }
    ++clock;
    for (const int t : cavity_) release(t);
    for (const int v : vanishing_) {
        V[v].tet = NONE;
        move(v, V[v].p); // the exact position does not matter any more
    }
    for (const int t : created_)
        for (int j = 0; j < 3; ++j) touch(T[t].v[j]);
    touch(p);
}

std::vector<int> Tets::tidy()
{
    std::vector<int> used, vertexNumber(V.size(), NONE), order;
    std::vector<Point3> places;
    for (int v = 0; v < int(V.size()); ++v)
        if (V[v].kind == Kind::Given) {
            vertexNumber[v] = int(order.size());
            order.push_back(v);
        } else if (V[v].tet != NONE) {
            used.push_back(v);
            places.push_back(V[v].p);
        }
    for (const int k : sortedAlongCurve(places)) {
        vertexNumber[used[k]] = int(order.size());
        order.push_back(used[k]);
    }
    used.clear();
    places.clear();
    for (int t = 0; t < int(T.size()); ++t) {
        checkStop(t);
        if (!isUsed(t)) continue;
        const auto& [a, b, c, d] = T[t].v;
        used.push_back(t);
        places.push_back(0.25 * V[a].p + 0.25 * V[b].p + 0.25 * V[c].p + 0.25 * V[d].p);
    }
    std::vector<int> tetNumber(T.size(), NONE);
    std::vector<Tet> tets;
    tets.reserve(T.capacity());
    for (const int k : sortedAlongCurve(places)) {
        checkStop(tets.size());
        tetNumber[used[k]] = int(tets.size());
        tets.push_back(T[used[k]]);
    }
    for (Tet& tet : tets) {
        for (int& v : tet.v) v = vertexNumber[v];
        for (Link& link : tet.n)
            if (!link.isEnd()) link = {tetNumber[link.tet()], link.face(), link.isLocked()};
    }
    T.swap(tets);
    free_.clear();
    std::vector<Vertex> vertices;
    std::vector<int> changes;
    std::unordered_map<int, ExactPoint> positions;
    for (const int v : order) {
        if (V[v].isExact) positions.emplace(int(vertices.size()), exact_.at(v));
        changes.push_back(touched[v]);
        vertices.push_back(V[v]);
        if (V[v].tet != NONE) vertices.back().tet = tetNumber[V[v].tet];
    }
    V.swap(vertices);
    touched.swap(changes);
    exact_.swap(positions);
    vertexMark_.assign(V.size(), 0);
    return order;
}

// ---- Delaunay ----

std::vector<std::uint64_t> alongCurve(const std::vector<Point3>& points)
{
    Point3 low{HUGE_LENGTH, HUGE_LENGTH, HUGE_LENGTH}, high = -1.0 * low;
    for (const Point3& p : points) {
        low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
        high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
    }
    const Point3 size = high - low;
    const double cells = 2097151 / std::max({size.x, size.y, size.z, 1 / HUGE_LENGTH});
    std::vector<std::uint64_t> numbers;
    numbers.reserve(points.size());
    for (const Point3& p : points) {
        checkStop();
        const Point3 q = cells * (p - low);
        std::array<std::uint32_t, 3> x{std::uint32_t(q.x), std::uint32_t(q.y), std::uint32_t(q.z)};
        // The Hilbert curve, see Skilling: Programming the Hilbert curve (2004)
        constexpr std::uint32_t TOP = 1u << 20;
        for (std::uint32_t bit = TOP; bit > 1; bit >>= 1)
            for (std::uint32_t& xi : x)
                if (xi & bit) {
                    x[0] ^= bit - 1;
                } else {
                    const std::uint32_t change = (x[0] ^ xi) & (bit - 1);
                    x[0] ^= change;
                    xi ^= change;
                }
        x[1] ^= x[0];
        x[2] ^= x[1];
        std::uint32_t change = 0;
        for (std::uint32_t bit = TOP; bit > 1; bit >>= 1)
            if (x[2] & bit) change ^= bit - 1;
        std::uint64_t number = 0;
        for (std::uint32_t bit = TOP; bit > 0; bit >>= 1)
            for (const std::uint32_t xi : x) number = number << 1 | (((xi ^ change) & bit) != 0);
        numbers.push_back(number);
    }
    return numbers;
}

std::vector<int> sortedAlongCurve(const std::vector<Point3>& points)
{
    const std::vector<std::uint64_t> numbers = alongCurve(points);
    std::vector<std::pair<std::uint64_t, int>> sorted(points.size());
    for (std::size_t k = 0; k < sorted.size(); ++k) sorted[k] = {numbers[k], int(k)};
    std::sort(sorted.begin(), sorted.end());
    std::vector<int> order(points.size());
    for (std::size_t k = 0; k < order.size(); ++k) order[k] = sorted[k].second;
    return order;
}

namespace {

/// Inserts all vertices of a new mesh. With rough planes some may not fit without flat tetrahedra
/// in the planes: then it says no, or, if it has to, lets a few of them be.
bool insertAll(Tets& mesh, const std::vector<std::uint64_t>& place, bool hasTo)
{
    // Rounds of random points, each with about 8 times as many as all before it. Those of a round
    // follow the curve, so that each search starts next to its goal.
    std::vector<int> order(place.size());
    for (std::size_t k = 0; k < order.size(); ++k) order[k] = int(k);
    mesh.dice.shuffle(order);
    std::vector<std::size_t> ends{order.size()};
    while (ends.back() > 200) ends.push_back(ends.back() / 8);
    std::size_t from = 0;
    for (std::size_t k = ends.size(); k-- > 0; from = ends[k])
        std::sort(order.begin() + std::ptrdiff_t(from), order.begin() + std::ptrdiff_t(ends[k]),
                  [&](int a, int b) { return std::pair(place[a], a) < std::pair(place[b], b); });
    mesh.T.reserve(7 * order.size() + 100);
    int t = 0;
    const auto insert = [&](int v) {
        t = mesh.locate(v, t, false);
        if (!mesh.dig(v, t)) return false;
        mesh.fill(v);
        t = mesh.created()[0];
        return true;
    };
    const bool isCareful = !mesh.rough.planes.empty();
    while (!order.empty()) {
        // With care some have to wait until others are there.
        mesh.isCareful = isCareful;
        std::vector<int> waiting;
        for (const int v : order)
            if (!insert(v)) waiting.push_back(v);
        mesh.isCareful = false;
        if (waiting.size() == order.size()) {
            if (!hasTo) return false;
            if (!insert(waiting.back())) throw Stuck("a point does not fit into the mesh");
            waiting.pop_back();
        }
        order = std::move(waiting);
    }
    return true;
}

} // namespace

Tets delaunay(const std::vector<Point3>& points, std::uint64_t seed, Tets::RoughPlanes rough)
{
    Tets mesh(points);
    mesh.dice = Dice(seed);
    mesh.rough = std::move(rough);
    const std::vector<std::uint64_t> place = alongCurve(points);
    for (int tries = 5; !insertAll(mesh, place, tries == 1); --tries) {
        // Some points did not fit. In another order they mostly do.
        Tets again(points);
        again.dice = mesh.dice;
        again.rough = std::move(mesh.rough);
        mesh = std::move(again);
    }
    return mesh;
}

} // namespace adelaide::detail
