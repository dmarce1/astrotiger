#include <array>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string_view>

#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "cuda_radiation.hpp"
#include "wrap.hpp"

namespace {
using RK = ImexTransport<3>;
void require(bool ok, char const *what) {
    if (!ok)
        throw std::runtime_error(what);
}

astro_cuda::ScatteringTable makeTable() {
    astro_cuda::ScatteringTable rk{};
    for (int s = 0; s < 3; ++s) {
        rk.diagonal[s] = RK::implicitA(s + 1, s + 1);
        for (int j = 0; j <= s; ++j) {
            rk.weight[s][j] = RK::a(s + 1, j);
            rk.correction[s][j] = RK::implicitA(s + 1, j) - rk.weight[s][j];
        }
    }
    for (int j = 0; j < 4; ++j)
        rk.weight[3][j] = RK::b(j);
    return rk;
}

template <int D>
void run(double opacity, bool shorten) {
    constexpr int width = 5, count = D == 2 ? 25 : 125, steps = 9;
    using Cell = astro_cuda::RadiationModes<D>;
    auto const &basis = astro_cuda::hydro::basis<D>();
    auto const rk = makeTable();
    std::array<Cell, count> initial{};
    for (auto &cell : initial)
        cell.value[D][0] = 1.;
    initial[0].value[0][D + 1] = initial[0].value[1][D + 1] = .4;
    initial[0].value[D][D + 1] = .05;
    initial[0].value[0][D + 2] = .013;
    auto const attempt = [&](auto &cells, Fault fault, double dt = .001) {
        audit = {fault};
        return astro_cuda::radiationScattering(basis, cells.data(), width, count, .2, dt,
            opacity, opacity / width, steps, shorten ? dt / 2 : dt, rk);
    };
    auto const exact = [](auto const &a, auto const &b) {
        require(!std::memcmp(a.data(), b.data(), count * sizeof(Cell)), "output mismatch");
    };
    auto const cleanup = [] {
        require(audit.destroys == audit.graphs && audit.releases == audit.instances, "graph leak");
    };
    auto direct = initial;
    require(attempt(direct, Fault::create), "direct fallback");
    require(audit.direct == 1 + 4 * steps && audit.launches == 0, "fallback launch count");
    cleanup();
    for (auto fault : {Fault::node, Fault::instantiate, Fault::none}) {
        auto cells = initial;
        auto const before = astro_cuda::radiationSteps();
        require(attempt(cells, fault), "valid scattering rejected");
        exact(cells, direct);
        cleanup();
        require(astro_cuda::radiationSteps() - before == 4 * steps, "stage count");
        int const replays = fault == Fault::none ? steps - 1 - shorten : 0;
        require(audit.direct == 1 + 4 * (steps - replays) && audit.launches == replays &&
                audit.instances == (replays > 0) && audit.nodes == (fault == Fault::node ? 2 : 4),
            "submission counts");
        if (replays)
            std::printf("D=%d chi=%.0f short=%d direct=%d nodes=%d graph=%d free_before=%zu free_during=%zu\n",
                D, opacity, shorten, audit.direct, audit.nodes, replays, audit.before, audit.during);
    }
    auto const before = astro_cuda::radiationSteps();
    auto cells = initial;
    bool caught = false;
    try {
        attempt(cells, Fault::launch);
    } catch (std::runtime_error const &e) {
        caught = std::string_view(e.what()).starts_with("CUDA M1 graph launch");
    }
    require(caught && audit.direct == 5 && audit.launches == 1, "launch retried");
    exact(cells, initial);
    cleanup();
    require(!attempt(cells, Fault::none, .2), "CFL retry");
    exact(cells, initial);
    cleanup();
    cells[0].value[D][0] = -1.;
    auto const invalid = cells;
    require(!attempt(cells, Fault::none), "invalid mean");
    exact(cells, invalid);
    cleanup();
    require(astro_cuda::radiationSteps() == before, "failed run published");
    cells = initial;
    require(attempt(cells, Fault::none), "recovery");
    exact(cells, direct);
    cleanup();
}
}    // namespace

int main() {
    for (double opacity : {0., 8.})
        for (bool shorten : {false, true}) {
            run<2>(opacity, shorten);
            run<3>(opacity, shorten);
        }
    std::puts("audit passed");
}
