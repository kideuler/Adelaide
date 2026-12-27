// Numbers of points, triangles and so on, and a table that finds things by such numbers.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace adelaide::detail {

constexpr int NONE = -1;

/// The numbers in ascending order: the same for an edge or a triangle, wherever it starts and
/// however it turns.
inline std::array<int, 2> sorted(int a, int b)
{
    return a < b ? std::array<int, 2>{a, b} : std::array<int, 2>{b, a};
}
inline std::array<int, 3> sorted(std::array<int, 3> k)
{
    if (k[0] > k[1]) std::swap(k[0], k[1]);
    if (k[1] > k[2]) std::swap(k[1], k[2]);
    if (k[0] > k[1]) std::swap(k[0], k[1]);
    return k;
}

/// Holds an index for each of many keys, which are made of N numbers that are not negative.
template <std::size_t N>
class Table {
public:
    using Key = std::array<int, N>;

    std::size_t size() const { return size_; }
    bool isEmpty() const { return size_ == 0; }
    void clear() { *this = Table(); }

    /// The index of this key, or NONE.
    int operator[](const Key& key) const
    {
        if (size_ == 0) return NONE;
        const Entry& entry = entries_[slotOf(key)];
        return entry.key[0] == NONE ? NONE : entry.value;
    }

    /// Adds a key, unless it is there already. Returns its index, which can be changed.
    int& add(const Key& key, int value)
    {
        if (2 * (size_ + 1) > entries_.size()) reserve(std::max<std::size_t>(8, 2 * size_));
        Entry& entry = entries_[slotOf(key)];
        if (entry.key[0] == NONE) {
            entry = {key, value};
            ++size_;
        }
        return entry.value;
    }

    void remove(const Key& key)
    {
        if (size_ == 0) return;
        std::size_t hole = slotOf(key);
        if (entries_[hole].key[0] == NONE) return;
        --size_;
        // Those behind it move up if the search for them starts at the hole or before it.
        const std::size_t mask = entries_.size() - 1;
        for (std::size_t k = (hole + 1) & mask; entries_[k].key[0] != NONE; k = (k + 1) & mask) {
            const std::size_t start = hash(entries_[k].key) & mask;
            if (((k - start) & mask) < ((k - hole) & mask)) continue;
            entries_[hole] = entries_[k];
            hole = k;
        }
        entries_[hole].key[0] = NONE;
    }

    /// Makes room for so many keys.
    void reserve(std::size_t count)
    {
        std::size_t capacity = 16;
        while (capacity < 2 * count) capacity *= 2;
        if (capacity <= entries_.size()) return;
        std::vector<Entry> old(capacity);
        old.swap(entries_);
        for (const Entry& entry : old)
            if (entry.key[0] != NONE) entries_[slotOf(entry.key)] = entry;
    }

    template <class Visit>
    void forEach(const Visit& visit) const
    {
        for (const Entry& entry : entries_)
            if (entry.key[0] != NONE) visit(entry.key, entry.value);
    }

private:
    struct Entry {
        Key key{NONE};
        int value = NONE;
    };

    static std::size_t hash(const Key& key)
    {
        std::uint64_t h = 0;
        for (const int k : key) h = (h ^ std::uint64_t(std::uint32_t(k))) * 0x9e3779b97f4a7c15u;
        return std::size_t(h ^ (h >> 32));
    }
    /// Where the key is, or the empty place where it would be.
    std::size_t slotOf(const Key& key) const
    {
        const std::size_t mask = entries_.size() - 1;
        std::size_t k = hash(key) & mask;
        while (entries_[k].key[0] != NONE && entries_[k].key != key) k = (k + 1) & mask;
        return k;
    }

    std::vector<Entry> entries_; // their number is a power of 2, and at least half are empty
    std::size_t size_ = 0;
};

/// Random numbers. They are the same on every machine.
class Dice {
public:
    explicit Dice(std::uint64_t seed = 0) : state_(seed) {}

    std::uint64_t next()
    {
        std::uint64_t z = state_ += 0x9e3779b97f4a7c15u;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9u;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebu;
        return z ^ (z >> 31);
    }
    /// 0, 1, ... or n - 1.
    int below(int n) { return int((next() >> 32) * std::uint64_t(n) >> 32); }
    /// Between two numbers.
    double between(double low, double high)
    {
        return low + (high - low) * (double(next() >> 11) * 0x1p-53);
    }
    template <class T>
    void shuffle(std::vector<T>& list)
    {
        for (int k = int(list.size()); k > 1; --k) std::swap(list[k - 1], list[below(k)]);
    }

private:
    std::uint64_t state_;
};

} // namespace adelaide::detail
