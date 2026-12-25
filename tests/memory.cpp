// An operator new that can run out of memory. It has a file of its own because compilers warn if
// they see that `delete` calls std::free.
#include "support.hpp"

#include <cstdlib>
#include <new>

std::atomic<long> adelaide::allocationsLeft{-1};

void* operator new(std::size_t size)
{
    if (adelaide::allocationsLeft >= 0 && adelaide::allocationsLeft-- <= 0) {
        adelaide::allocationsLeft = 0;
        throw std::bad_alloc();
    }
    if (void* memory = std::malloc(size > 0 ? size : 1)) return memory;
    throw std::bad_alloc();
}

// With an address sanitizer this one does not call the other by itself.
void* operator new(std::size_t size, const std::nothrow_t&) noexcept
{
    try {
        return operator new(size);
    } catch (const std::bad_alloc&) {
        return nullptr;
    }
}

void operator delete(void* memory) noexcept { std::free(memory); }
void operator delete(void* memory, std::size_t) noexcept { std::free(memory); }
