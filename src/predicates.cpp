#include "predicates.hpp"

#include <cfloat>

// The error bounds below hold for IEEE double arithmetic without reordering or excess precision.
#if defined(__FAST_MATH__) || defined(__ASSOCIATIVE_MATH__) || defined(_M_FP_FAST) ||              \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "Adelaide needs exact predicates: compile it without -ffast-math or /fp:fast"
#endif
static_assert(FLT_EVAL_METHOD == 0, "Adelaide needs plain double arithmetic (on x86, use SSE2)");

namespace adelaide::detail {
namespace {

constexpr double EPS = 0x1p-53;

// Returns the rounded result; `err` is exactly what the rounding lost.
double twoSum(double a, double b, double& err)
{
    const double sum = a + b;
    const double bRound = sum - a;
    const double aRound = sum - bRound;
    err = (a - aRound) + (b - bRound);
    return sum;
}

double twoProduct(double a, double b, double& err)
{
    const double product = a * b;
    err = std::fma(a, b, -product);
    return product;
}

/// An exact number: the sum of n non-overlapping doubles, smallest first and without zeros.
template <int N>
struct Expansion {
    double c[N];
    int n = 0;

    void push(double x)
    {
        if (x != 0 && n < N) c[n++] = x; // n is only too large if a coordinate is not a number
    }
    double sign() const { return n > 0 ? c[n - 1] : 0; }
    double estimate() const
    {
        double sum = 0;
        for (int i = 0; i < n; ++i) sum += c[i];
        return sum;
    }
};

/// a - b
Expansion<2> difference(double a, double b)
{
    Expansion<2> h;
    double err;
    const double sum = twoSum(a, -b, err);
    h.push(err);
    h.push(sum);
    return h;
}

template <int N>
Expansion<N> operator-(Expansion<N> e)
{
    for (int i = 0; i < e.n; ++i) e.c[i] = -e.c[i];
    return e;
}

/// e + f; R is the capacity of the result.
template <int R, int N, int M>
Expansion<R> sum(const Expansion<N>& e, const Expansion<M>& f)
{
    Expansion<R> h;
    double q = 0, err;
    for (int i = 0, j = 0; i < e.n || j < f.n;) {
        const bool takeE = j == f.n || (i < e.n && std::abs(e.c[i]) < std::abs(f.c[j]));
        q = twoSum(q, takeE ? e.c[i++] : f.c[j++], err);
        h.push(err);
    }
    h.push(q);
    return h;
}

template <int N, int M>
Expansion<N + M> operator+(const Expansion<N>& e, const Expansion<M>& f)
{
    return sum<N + M>(e, f);
}

template <int N>
Expansion<2 * N> operator*(const Expansion<N>& e, double b)
{
    Expansion<2 * N> h;
    double q = 0, low, err;
    for (int i = 0; i < e.n; ++i) {
        const double high = twoProduct(e.c[i], b, low);
        const double mid = twoSum(q, low, err);
        h.push(err);
        q = twoSum(high, mid, err);
        h.push(err);
    }
    h.push(q);
    return h;
}

template <int N, int M>
Expansion<2 * N * M> operator*(const Expansion<N>& e, const Expansion<M>& f)
{
    Expansion<2 * N * M> h;
    for (int j = 0; j < f.n; ++j) h = sum<2 * N * M>(h, e * f.c[j]);
    return h;
}

Expansion<1> exact(double x)
{
    Expansion<1> h;
    h.push(x);
    return h;
}

/// The incircle determinant for coordinates relative to d.
template <int N>
auto incircleDeterminant(const Expansion<N>& adx, const Expansion<N>& ady, const Expansion<N>& bdx,
                         const Expansion<N>& bdy, const Expansion<N>& cdx, const Expansion<N>& cdy)
{
    const auto a = (adx * adx + ady * ady) * (bdx * cdy + -(cdx * bdy));
    const auto b = (bdx * bdx + bdy * bdy) * (cdx * ady + -(adx * cdy));
    const auto c = (cdx * cdx + cdy * cdy) * (adx * bdy + -(bdx * ady));
    return a + b + c;
}

} // namespace

double turnExact(Vec2 a, Vec2 b, Vec2 c, Vec2 d)
{
    const auto left = difference(b.x, a.x) * difference(d.y, c.y);
    const auto right = difference(b.y, a.y) * difference(d.x, c.x);
    return (left + -right).sign();
}

double incircleAdapt(Vec2 a, Vec2 b, Vec2 c, Vec2 d, double permanent)
{
    double adxTail, adyTail, bdxTail, bdyTail, cdxTail, cdyTail;
    const double adx = twoSum(a.x, -d.x, adxTail), ady = twoSum(a.y, -d.y, adyTail);
    const double bdx = twoSum(b.x, -d.x, bdxTail), bdy = twoSum(b.y, -d.y, bdyTail);
    const double cdx = twoSum(c.x, -d.x, cdxTail), cdy = twoSum(c.y, -d.y, cdyTail);

    // The determinant of the rounded differences, without further error.
    const auto rounded =
        incircleDeterminant(exact(adx), exact(ady), exact(bdx), exact(bdy), exact(cdx), exact(cdy));
    if (adxTail == 0 && adyTail == 0 && bdxTail == 0 && bdyTail == 0 && cdxTail == 0 &&
        cdyTail == 0)
        return rounded.sign();
    double det = rounded.estimate();
    if (std::abs(det) >= (4 + 48 * EPS) * EPS * permanent) return det;

    // Add what is linear in the tails; the rest is of second order.
    const double bound =
        (44 + 576 * EPS) * EPS * EPS * permanent + (3 + 8 * EPS) * EPS * std::abs(det);
    det += ((adx * adx + ady * ady) *
                ((bdx * cdyTail + cdy * bdxTail) - (bdy * cdxTail + cdx * bdyTail)) +
            2 * (adx * adxTail + ady * adyTail) * (bdx * cdy - bdy * cdx)) +
           ((bdx * bdx + bdy * bdy) *
                ((cdx * adyTail + ady * cdxTail) - (cdy * adxTail + adx * cdyTail)) +
            2 * (bdx * bdxTail + bdy * bdyTail) * (cdx * ady - cdy * adx)) +
           ((cdx * cdx + cdy * cdy) *
                ((adx * bdyTail + bdy * adxTail) - (ady * bdxTail + bdx * adyTail)) +
            2 * (cdx * cdxTail + cdy * cdyTail) * (adx * bdy - ady * bdx));
    if (std::abs(det) >= bound) return det;

    return incircleDeterminant(difference(a.x, d.x), difference(a.y, d.y), difference(b.x, d.x),
                               difference(b.y, d.y), difference(c.x, d.x), difference(c.y, d.y))
        .sign();
}

} // namespace adelaide::detail
