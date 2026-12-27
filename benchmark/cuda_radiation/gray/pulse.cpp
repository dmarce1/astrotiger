// Link only the production pulse and its dependencies, using section GC.
#include <chrono>
#include <cstdio>
#include <fstream>
#include <stdexcept>

#include "periodic_radiation.cpp"

namespace {
template <class State>
void run(int width, int steps, std::ofstream &dump) {
    constexpr int rank = sizeof(State) == sizeof(radiation::M2) ? 2 : 3;
    astro_cuda::ScopedMode const mode(astro_cuda::Mode::automatic);
    auto const before = astro_cuda::transfers();
    auto const completed = astro_cuda::radiationSteps();
    auto const start = std::chrono::steady_clock::now();
    auto const result = problems::pulse<State>(width, steps, .002, 1.);
    double const us = std::chrono::duration<double, std::micro>(
        std::chrono::steady_clock::now() - start).count();
    auto const after = astro_cuda::transfers();
    if (astro_cuda::radiationSteps() != completed + steps)
        throw std::runtime_error("unexpected pulse CPU fallback");
    auto const uploads = after.uploads - before.uploads;
    auto const downloads = after.downloads - before.downloads;
    std::size_t const calls = width == 27 ? steps : 1;
#ifdef REUSE
    auto const expected = calls + 2;
#else
    auto const expected = calls * 3;
#endif
    if (uploads != expected || downloads != 2 * calls)
        throw std::runtime_error("unexpected pulse transfer count");
    std::printf("%d,%d,%d,%.6f,%zu,%zu,%zu,%zu\n", rank, width, steps, us, uploads,
        after.bytesToDevice - before.bytesToDevice, downloads, after.bytesToHost - before.bytesToHost);
    if (dump.is_open())
        dump.write(reinterpret_cast<char const *>(result.data()), result.size() * sizeof(State));
}
}    // namespace

int main(int argc, char **argv) {
    if (!astro_cuda::available())
        throw std::runtime_error("no CUDA device");
    std::ofstream dump;
    if (argc > 1) {
        dump.exceptions(std::ios::failbit | std::ios::badbit);
        dump.open(argv[1], std::ios::binary);
    }
    std::puts("rank,width,steps,us,h2d,h2d_bytes,d2h,d2h_bytes");
    run<radiation::M2>(31, 1, dump);
    run<radiation::M3>(31, 1, dump);
    run<radiation::M2>(27, 3, dump);
    run<radiation::M3>(27, 3, dump);
    if (dump.is_open()) {
        run<radiation::M2>(31, 3, dump);
        run<radiation::M3>(31, 3, dump);
        dump.close();
    }
}
