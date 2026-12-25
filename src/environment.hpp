// The floating-point environment of the caller.
#pragma once

#include <cfenv>

namespace adelaide::detail {

/// As long as this exists, results are rounded to the nearest number and nothing traps. The
/// predicates need the first. The second is off in programs that use OSD::SetSignal of Open
/// CASCADE, for example: there a division by zero ends the program.
class PlainArithmetic {
public:
    PlainArithmetic()
    {
        std::feholdexcept(&before_);
        std::fesetround(FE_TONEAREST);
    }
    ~PlainArithmetic() { std::fesetenv(&before_); }
    PlainArithmetic(const PlainArithmetic&) = delete;
    PlainArithmetic& operator=(const PlainArithmetic&) = delete;

private:
    std::fenv_t before_;
};

} // namespace adelaide::detail
