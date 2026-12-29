// How the caller can stop a run, see Options::shouldStop.
#pragma once

#include <chrono>
#include <cstddef>
#include <functional>

namespace adelaide::detail {

/// As long as this exists, checkStop() asks this function now and then, if it is called in the same
/// thread. An empty function changes nothing. So if h uses this library, too, that also ends when
/// the caller wants to stop.
class StopGuard {
public:
    /// `pause` is the time between two questions. The first one is now.
    explicit StopGuard(const std::function<bool()>& shouldStop,
                       std::chrono::milliseconds pause = std::chrono::milliseconds(100));
    ~StopGuard();
    StopGuard(const StopGuard&) = delete;
    StopGuard& operator=(const StopGuard&) = delete;

private:
    friend void checkStop();
    void ask();

    const std::function<bool()>& shouldStop_;
    const std::chrono::milliseconds pause_;
    std::chrono::steady_clock::time_point next_;
    int count_ = 0; ///< of the checks since the last look at the clock
    StopGuard* const before_;
};

/// Throws Stopped if the caller wants to stop. Everything that can take long has to call this at
/// least once in a thousandth of a second or so.
void checkStop();

/// The same in step k of a loop with quick steps: most of them do nothing here.
inline void checkStop(std::size_t k)
{
    if (k % 256 == 255) checkStop();
}

} // namespace adelaide::detail
