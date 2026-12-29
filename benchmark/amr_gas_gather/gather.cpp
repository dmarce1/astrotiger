// Time only the ordinary single-owner volume gather on a fixed nonuniform field.
// Without an argument, write both outputs for a byte-for-byte comparison.
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <sys/resource.h>

#include "amr_slab_gas.hpp"

namespace dist = amr::distributed;

struct Mesh {
    static constexpr int width = 24;
    amr::PatchBox<3> box{0, amr::Region<3>(width)};

    int baseWidth() const { return width; }
    std::size_t size() const { return 1; }
    std::size_t owner(std::size_t) const { return 0; }
    auto const &region(std::size_t) const { return box; }
};

int main(int argc, char **argv) {
    int const count = argc == 2 ? std::atoi(argv[1]) : 0;
    if (argc > 2 || (argc == 2 && count <= 0))
        return 2;
    constexpr int n = 32;
    Mesh mesh;
    dist::PeriodicPoisson field(n, 1., 1., 24);
    auto rho = field.scalarSource();
    for (int x = 0; x < n; ++x)
        for (int y = 0; y < n; ++y)
            for (int z = 0; z < n; ++z)
                rho[(x*n + y)*n + z] =
                    1 + .1 * std::sin((x + 3*y + z) * (2 * std::numbers::pi / n));
    std::vector<double> const work(rho.begin(), rho.end());
    dist::Result solve{};
    field.solve(solve);
    if (field.wideGather())
        throw std::runtime_error("Expected an ordinary-range field");
    dist::SlabGas gas(mesh, field, n);
    constexpr int size = Mesh::width * Mesh::width * Mesh::width;
    std::vector<double> cells(5 * size);
    std::vector<std::vector<double>> answers(1);
    dist::Result gather{};
    for (bool const step : {false, true}) {
        gas.sample(answers, work, step, gather, cells);
        auto const start = std::chrono::steady_clock::now();
        for (int i = 0; i < count; ++i)
            gas.sample(answers, work, step, gather, cells);
        std::chrono::duration<double> const elapsed = std::chrono::steady_clock::now() - start;
        auto const length = std::size_t(step ? 5 : 4) * size;
        for (std::size_t i = 0; i < length; ++i)
            if (!std::isfinite(cells[i]))
                throw std::runtime_error("Nonfinite ordinary gather");
        if (count) {
            std::printf("%.10g %a ", elapsed.count()/count, cells[12]);
        } else if (std::fwrite(cells.data(), sizeof(double), length, stdout) != length) {
            return 1;
        }
    }
    if (count) {
        rusage usage{};
        if (getrusage(RUSAGE_SELF, &usage))
            return 1;
        std::printf("%zu %zu %ld\n", gather.gravityBytes, gather.gravityPackets, usage.ru_maxrss);
    }
    return gather.gravityBytes || gather.gravityPackets || std::fflush(stdout);
}
