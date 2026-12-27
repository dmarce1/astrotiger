// GNU ld audit only. Relink the unmodified probe object with --wrap=pow.
// Count external calls, including initialization, outside of the timed build.
#include <cstddef>
#include <cstdio>

namespace {
struct Counter {
    std::size_t calls = 0;
    ~Counter() {
        std::fprintf(stderr, "pow calls %zu\n", calls);
    }
} counter;
}    // namespace

extern "C" double __real_pow(double, double);

extern "C" double __wrap_pow(double x, double y) {
    ++counter.calls;
    return __real_pow(x, y);
}
