#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include KERNEL_HEADER

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    int const n = std::atoi(argv[1]);
    if (n < 1) return 2;
    using Clock = std::chrono::steady_clock;
    auto const start = Clock::now();
    double const sum = KERNEL_ENTRY(n);
    auto const end = Clock::now();
    if (!std::isfinite(sum)) throw std::runtime_error("Nonfinite checksum");
    std::printf("%lld %a\n",
        static_cast<long long>(std::chrono::duration_cast<std::chrono::nanoseconds>(end - start).count()), sum);
}
