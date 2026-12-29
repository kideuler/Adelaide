// Finds those of many things that are close to a place.
#pragma once

#include "point3.hpp"
#include "stop.hpp"

#include <algorithm>
#include <vector>

namespace adelaide::detail {

/// A box with something in it. The distance to it counts from `offset` on.
struct Box {
    Point3 low, high;
    double offset = 0;

    /// What is in the box cannot be closer to p than this.
    double distance(Point3 p) const
    {
        const double x = std::max({low.x - p.x, 0.0, p.x - high.x}),
                     y = std::max({low.y - p.y, 0.0, p.y - high.y}),
                     z = std::max({low.z - p.z, 0.0, p.z - high.z});
        return offset + std::sqrt(x * x + y * y + z * z);
    }
    /// Whether they have a place in common, if only at their sides.
    bool touches(const Box& b) const
    {
        return low.x <= b.high.x && b.low.x <= high.x && low.y <= b.high.y && b.low.y <= high.y &&
               low.z <= b.high.z && b.low.z <= high.z;
    }
};

/// A tree of boxes. Each branch has a box around all that is in it, and may divide into two.
class BoxTree {
public:
    BoxTree() = default;

    /// Sorts the things, so that the tree and later searches find neighbours in one place.
    /// boxOf(thing) is the box of one of them.
    template <class Thing, class BoxOf>
    BoxTree(std::vector<Thing>& things, const BoxOf& boxOf)
    {
        if (!things.empty()) grow(things, boxOf, 0, int(things.size()));
    }

    /// Calls visit(k) for each thing k that can be closer to p than `best`, first where that is
    /// most likely. `visit` lowers `best` when it finds something closer.
    template <class Visit>
    void search(Point3 p, const double& best, const Visit& visit) const
    {
        if (!branches_.empty() && branches_[0].box.distance(p) < best) search(0, p, best, visit);
    }

    /// Calls visit(k) for each thing k whose box can touch this one.
    template <class Visit>
    void findTouching(const Box& box, const Visit& visit) const
    {
        find([&](const Box& b) { return b.touches(box); }, visit);
    }

    /// Calls visit(k) for each thing k that can be in a box with fits(box). This must also be true
    /// for any larger box around such a box.
    template <class Fits, class Visit>
    void find(const Fits& fits, const Visit& visit) const
    {
        if (branches_.empty()) return;
        int waiting[64]; // each step doubles the number of things, so there are never that many
        int count = 0;
        waiting[count++] = 0;
        while (count > 0) {
            const int k = waiting[--count];
            const Branch& branch = branches_[k];
            if (!fits(branch.box)) continue;
            if (branch.second == 0) {
                for (int i = branch.from; i < branch.to; ++i) visit(i);
            } else {
                waiting[count++] = branch.second;
                waiting[count++] = k + 1;
            }
        }
    }

private:
    struct Branch {
        Box box;
        int from, to; // the things in it
        int second; // the second half, if it is divided, else 0. The first half is the next branch
    };

    template <class Thing, class BoxOf>
    int grow(std::vector<Thing>& things, const BoxOf& boxOf, int from, int to)
    {
        checkStop();
        Box all = boxOf(things[from]);
        for (int k = from + 1; k < to; ++k) {
            const Box box = boxOf(things[k]);
            all.low = {std::min(all.low.x, box.low.x), std::min(all.low.y, box.low.y),
                       std::min(all.low.z, box.low.z)};
            all.high = {std::max(all.high.x, box.high.x), std::max(all.high.y, box.high.y),
                        std::max(all.high.z, box.high.z)};
            all.offset = std::min(all.offset, box.offset);
        }
        const int branch = int(branches_.size());
        branches_.push_back({all, from, to, 0});
        if (to - from <= 4) return branch;

        const Point3 size = all.high - all.low;
        const auto axis = size.x >= size.y && size.x >= size.z ? &Point3::x
                          : size.y >= size.z                   ? &Point3::y
                                                               : &Point3::z;
        const auto place = [&](const Thing& thing) {
            const Box box = boxOf(thing);
            return box.low.*axis + box.high.*axis;
        };
        const int middle = (from + to) / 2;
        std::nth_element(things.begin() + from, things.begin() + middle, things.begin() + to,
                         [&](const Thing& a, const Thing& b) { return place(a) < place(b); });
        grow(things, boxOf, from, middle);
        const int second = grow(things, boxOf, middle, to);
        branches_[branch].second = second;
        return branch;
    }

    template <class Visit>
    void search(int k, Point3 p, const double& best, const Visit& visit) const
    {
        const Branch& branch = branches_[k];
        if (branch.second == 0) {
            for (int i = branch.from; i < branch.to; ++i) visit(i);
            return;
        }
        int near = k + 1, far = branch.second;
        double toNear = branches_[near].box.distance(p), toFar = branches_[far].box.distance(p);
        if (toFar < toNear) {
            std::swap(near, far);
            std::swap(toNear, toFar);
        }
        if (toNear < best) search(near, p, best, visit);
        if (toFar < best) search(far, p, best, visit);
    }

    std::vector<Branch> branches_;
};

} // namespace adelaide::detail
