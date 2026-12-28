#include "exact.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <utility>

namespace adelaide::detail {

// ---- Big ----

Big::Big(double x) : sign_((x > 0) - (x < 0))
{
    if (sign_ == 0) return;
    // |x| = whole * 2^exponent
    std::uint64_t bits;
    std::memcpy(&bits, &x, sizeof bits);
    const int field = int(bits >> 52 & 0x7ff);
    const std::uint64_t rest = bits & 0xfffffffffffff;
    const std::uint64_t whole = field == 0 ? rest : rest | 0x10000000000000;
    const int exponent = std::max(field, 1) - 1075;
    exponent_ = exponent >= 0 ? exponent / 32 : -((31 - exponent) / 32);
    const int shift = exponent - 32 * exponent_;
    const std::uint64_t low = whole << shift, high = shift > 0 ? whole >> (64 - shift) : 0;
    digits_.reset(3);
    std::uint32_t* const d = digits_.data();
    d[0] = std::uint32_t(low);
    d[1] = std::uint32_t(low >> 32);
    d[2] = std::uint32_t(high);
    trim();
}

/// Removes zeros at both ends.
void Big::trim()
{
    const std::uint32_t* const d = digits_.data();
    const std::size_t n = digits_.size();
    std::size_t first = 0, last = 0;
    while (last < n && d[n - 1 - last] == 0) ++last;
    while (first + last < n && d[first] == 0) ++first;
    if (first + last > 0) digits_.cut(first, last);
    exponent_ += int(first);
    if (digits_.size() == 0) exponent_ = sign_ = 0;
}

Big Big::operator-() const
{
    Big result = *this;
    result.sign_ = -sign_;
    return result;
}

/// The sign of |a| - |b|
int Big::compareSizes(const Big& a, const Big& b)
{
    if (a.sign_ == 0 || b.sign_ == 0) return std::abs(a.sign_) - std::abs(b.sign_);
    if (a.end() != b.end()) return a.end() < b.end() ? -1 : 1;
    for (int k = a.end() - 1; k >= std::min(a.exponent_, b.exponent_); --k)
        if (a.digit(k) != b.digit(k)) return a.digit(k) < b.digit(k) ? -1 : 1;
    return 0;
}

Big Big::sum(const Big& a, const Big& b, int signOfB)
{
    Big result;
    if (a.sign_ == 0 || signOfB == 0) {
        result = signOfB == 0 ? a : b;
        if (signOfB != 0) result.sign_ = signOfB;
        return result;
    }
    const bool isSmaller = compareSizes(a, b) < 0;
    const Big &large = isSmaller ? b : a, &small = isSmaller ? a : b;
    result.sign_ = isSmaller ? signOfB : a.sign_;
    result.exponent_ = std::min(a.exponent_, b.exponent_);
    const std::size_t n = std::size_t(large.end() - result.exponent_);
    result.digits_.reset(n + 1);
    std::uint32_t* const d = result.digits_.data();
    std::copy_n(large.digits_.data(), large.digits_.size(),
                d + (large.exponent_ - result.exponent_));
    // From here on d has the digits of `small` or is beyond them.
    const std::uint32_t* const s = small.digits_.data();
    const std::size_t from = std::size_t(small.exponent_ - result.exponent_),
                      size = small.digits_.size();
    std::uint64_t carry = 0;
    for (std::size_t k = 0; k < size || carry != 0; ++k) {
        const std::uint64_t x = d[from + k], y = k < size ? s[k] : 0;
        const std::uint64_t digit = a.sign_ == signOfB ? x + y + carry : x - y - carry;
        d[from + k] = std::uint32_t(digit);
        carry = digit >> 32 & 1; // after a subtraction all higher bits are 1 if it went below 0
    }
    result.trim();
    return result;
}

Big operator*(const Big& a, const Big& b)
{
    Big result;
    if (a.sign_ == 0 || b.sign_ == 0) return result;
    if (a.isOne()) return b;
    if (b.isOne()) return a;
    result.sign_ = a.sign_ * b.sign_;
    result.exponent_ = a.exponent_ + b.exponent_;
    const std::size_t n = a.digits_.size(), m = b.digits_.size();
    result.digits_.reset(n + m);
    const std::uint32_t *const x = a.digits_.data(), *const y = b.digits_.data();
    std::uint32_t* const d = result.digits_.data();
    for (std::size_t i = 0; i < n; ++i) {
        std::uint64_t carry = 0;
        for (std::size_t j = 0; j < m; ++j) {
            carry += std::uint64_t(x[i]) * y[j] + d[i + j];
            d[i + j] = std::uint32_t(carry);
            carry >>= 32;
        }
        d[i + m] = std::uint32_t(carry);
    }
    result.trim();
    return result;
}

double ratio(const Big& a, const Big& b)
{
    if (a.sign_ == 0) return 0;
    // The first digits, as a number between 1 and 2^32, and the place of the first one
    const auto start = [](const Big& x) {
        const int place = x.end() - 1;
        return std::pair(double(x.digit(place)) + 0x1p-32 * double(x.digit(place - 1)) +
                             0x1p-64 * double(x.digit(place - 2)),
                         place);
    };
    const auto [x, placeA] = start(a);
    const auto [y, placeB] = start(b);
    return a.sign_ * b.sign_ * std::ldexp(x / y, 32 * (placeA - placeB));
}

double quotient(const Big& a, const Big& b)
{
    // Only the first digits have been used for q. What is left tells how far off it is.
    const double q = ratio(a, b);
    return std::isfinite(q) ? q + ratio(a - Big(q) * b, b) : q;
}

// ---- Points ----

Point3 rounded(const ExactPoint& p)
{
    return {quotient(p.x, p.w), quotient(p.y, p.w), quotient(p.z, p.w)};
}

ExactPoint shortened(const ExactPoint& p, double error)
{
    if (!(error > 0)) return p;
    const auto shorter = [&](const Big& x) {
        Big result, rest = x;
        for (;;) {
            const double part = quotient(rest, p.w);
            if (std::abs(part) <= error) return result;
            result = result + Big(part);
            rest = rest - Big(part) * p.w;
        }
    };
    return {shorter(p.x), shorter(p.y), shorter(p.z), 1.0};
}

bool operator==(const ExactPoint& a, const ExactPoint& b)
{
    return (a.x * b.w - b.x * a.w).sign() == 0 && (a.y * b.w - b.y * a.w).sign() == 0 &&
           (a.z * b.w - b.z * a.w).sign() == 0;
}

ExactPoint pointAt(const ExactPoint& p, double t, const ExactPoint& d)
{
    const Big w = Big(t) * p.w;
    return {p.x * d.w + w * d.x, p.y * d.w + w * d.y, p.z * d.w + w * d.z, p.w * d.w};
}

ExactPoint operator+(const ExactPoint& p, Point3 d)
{
    return {p.x + Big(d.x) * p.w, p.y + Big(d.y) * p.w, p.z + Big(d.z) * p.w, p.w};
}

Point3 difference(const ExactPoint& a, const ExactPoint& b)
{
    const Big w = a.w * b.w;
    return {ratio(b.x * a.w - a.x * b.w, w), ratio(b.y * a.w - a.y * b.w, w),
            ratio(b.z * a.w - a.z * b.w, w)};
}

namespace {

/// The determinant of the four rows (x, y, z, w). If all w are 1, it is that of b - a, c - a and
/// d - a, but with the other sign.
Big determinant(const ExactPoint& a, const ExactPoint& b, const ExactPoint& c, const ExactPoint& d)
{
    const auto xy = [](const ExactPoint& p, const ExactPoint& q) { return p.x * q.y - q.x * p.y; };
    const auto zw = [](const ExactPoint& p, const ExactPoint& q) { return p.z * q.w - q.z * p.w; };
    return xy(a, b) * zw(c, d) - xy(a, c) * zw(b, d) + xy(a, d) * zw(b, c) + xy(b, c) * zw(a, d) -
           xy(b, d) * zw(a, c) + xy(c, d) * zw(a, b);
}

} // namespace

int orientExact(const ExactPoint& a, const ExactPoint& b, const ExactPoint& c, const ExactPoint& d)
{
    return -determinant(a, b, c, d).sign();
}

ExactPoint meet(const ExactPoint& a, const ExactPoint& b, const ExactPoint& x, const ExactPoint& y,
                const ExactPoint& z)
{
    // The determinant is linear in its last row, and 0 for all points of the plane.
    Big atA = determinant(x, y, z, a), atB = determinant(x, y, z, b);
    const auto at = [&](const Big& p, const Big& q) { return atB * p - atA * q; };
    ExactPoint p(at(a.x, b.x), at(a.y, b.y), at(a.z, b.z), at(a.w, b.w));
    return p.w.sign() > 0 ? p : ExactPoint(-p.x, -p.y, -p.z, -p.w);
}

Height heightAbove(const ExactPoint& a, const ExactPoint& b, const ExactPoint& c,
                   const ExactPoint& p)
{
    struct Vector {
        Big x, y, z;
    };
    const auto from = [&](const ExactPoint& q) { // q - a, times a positive number
        return Vector{q.x * a.w - a.x * q.w, q.y * a.w - a.y * q.w, q.z * a.w - a.z * q.w};
    };
    const Vector u = from(b), v = from(c), d = from(p);
    const Vector n{u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x};
    // Divided by the largest number, so that nothing overflows
    const Big* largest = &n.x;
    for (const Big* x : {&n.y, &n.z})
        if (largest->sign() == 0 || std::abs(ratio(*x, *largest)) > 1) largest = x;
    const Big size = largest->sign() < 0 ? -*largest : *largest;
    const Point3 normal{ratio(n.x, size), ratio(n.y, size), ratio(n.z, size)};
    const double most = norm(normal);
    const double height = ratio(n.x * d.x + n.y * d.y + n.z * d.z, size * a.w * p.w);
    return {1 / most * normal, height / most};
}

} // namespace adelaide::detail
