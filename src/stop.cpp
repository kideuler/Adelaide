#include "stop.hpp"

#include "adelaide/adelaide.hpp"

#include <utility>

namespace adelaide::detail {
namespace {

thread_local StopGuard* current = nullptr;

} // namespace

StopGuard::StopGuard(const std::function<bool()>& shouldStop, std::chrono::milliseconds pause)
    : shouldStop_(shouldStop), pause_(pause), before_(current)
{
    if (!shouldStop) return;
    ask();
    current = this;
}

StopGuard::~StopGuard() { current = before_; }

void StopGuard::ask()
{
    // The function may do anything, for example handle the events of a window. If that makes a
    // mesh, too, that one has nothing to do with this one.
    struct Break {
        StopGuard* const before = std::exchange(current, nullptr);
        ~Break() { current = before; }
    } during;
    if (shouldStop_()) throw Error(ErrorCode::Stopped, "stopped, because shouldStop returned true");
    next_ = std::chrono::steady_clock::now() + pause_;
}

void checkStop()
{
    StopGuard* const guard = current;
    if (!guard) return;
    // Looking at the clock takes longer than all the rest.
    if (guard->pause_.count() > 0) {
        if (++guard->count_ < 16) return;
        guard->count_ = 0;
        if (std::chrono::steady_clock::now() < guard->next_) return;
    }
    guard->ask();
}

} // namespace adelaide::detail
