// Numbers without rounding errors, and points that no doubles can hold (docs/algorithm.md,
// section 12).
#pragma once

#include "point3.hpp"

#include <cstdint>
#include <vector>

namespace adelaide::detail {

/// A whole number times a power of 2^32. It can have any number of digits.
class Big {
public:
    Big() = default; // 0
    Big(double x);

    int sign() const { return sign_; }
    Big operator-() const;
    friend Big operator+(const Big& a, const Big& b) { return sum(a, b, b.sign_); }
    friend Big operator-(const Big& a, const Big& b) { return sum(a, b, -b.sign_); }
    friend Big operator*(const Big& a, const Big& b);

    /// The double that is closest to a / b, or one of the two around it. It is the quotient itself
    /// if a double can hold that.
    friend double quotient(const Big& a, const Big& b);

private:
    static Big sum(const Big& a, const Big& b, int signOfB);
    static int compareSizes(const Big& a, const Big& b);
    int end() const { return exponent_ + int(digits_.size()); }
    std::uint32_t digit(int place) const // counts 2^(32 place)
    {
        return place < exponent_ || place >= end() ? 0 : digits_[std::size_t(place - exponent_)];
    }
    void trim();

    std::vector<std::uint32_t> digits_; // the smallest first. Neither the first nor the last is 0
    int exponent_ = 0;                  // the place of the first digit
    int sign_ = 0;
};

/// The point (x/w, y/w, z/w). w is positive.
struct ExactPoint {
    Big x, y, z, w = 1;

    ExactPoint() = default;
    ExactPoint(Point3 p) : x(p.x), y(p.y), z(p.z) {}
    ExactPoint(Big x_, Big y_, Big z_, Big w_)
        : x(std::move(x_)), y(std::move(y_)), z(std::move(z_)), w(std::move(w_))
    {}
};

/// The closest point with doubles as coordinates, or one beside it.
Point3 rounded(const ExactPoint& p);
/// p itself if that is not farther away than `error` in each coordinate, or else a point that is
/// closer than that and has fewer digits, if p has very many.
ExactPoint shortened(const ExactPoint& p, double error);
bool operator==(const ExactPoint& a, const ExactPoint& b);

/// p + d
ExactPoint operator+(const ExactPoint& p, Point3 d);
/// b - a, rounded only at the end
Point3 difference(const ExactPoint& a, const ExactPoint& b);

/// The sign of `orient` in predicates3.hpp.
int orientExact(const ExactPoint& a, const ExactPoint& b, const ExactPoint& c, const ExactPoint& d);
/// Where the line ab meets the plane xyz. They must not be parallel.
ExactPoint meet(const ExactPoint& a, const ExactPoint& b, const ExactPoint& x, const ExactPoint& y,
                const ExactPoint& z);

/// How a point lies to a plane.
struct Height {
    Point3 normal; ///< of the plane, with the length 1
    double height; ///< of the point above the plane, on the side of the normal
};
/// The height of p above the plane abc. Rounded only at the end, so that it is right even if it is
/// far smaller than the rounding errors of the coordinates.
Height heightAbove(const ExactPoint& a, const ExactPoint& b, const ExactPoint& c,
                   const ExactPoint& p);

} // namespace adelaide::detail
