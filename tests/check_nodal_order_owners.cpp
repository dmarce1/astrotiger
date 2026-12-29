// Run the smooth mixed-level refinement study through the production HPX workers.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <limits>
#include <stdexcept>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_collectives.hpp"
#include "nodal_amr_step.hpp"
#include "nodal_amr_workers.hpp"
#include "nodal_order.hpp"
#include "options.hpp"

namespace nodal::adaptive::accuracy {
namespace {

using Norms = std::array<double, 4>;

Norms compareOwners(int width, int axis, bool oblique, double phase, bool ader, double endTime = 0.08) {
    auto owned = contact(width, axis, oblique, phase);
    auto const batch = advanceOwners(owned, width, ader, 0, 0., endTime,
        std::numeric_limits<int>::max());
    auto const &result = batch.result;
    // Each periodic cut has 2W fine subfaces visited twice per coarse cycle.
    // The coarse and fine halves contain W²/2 and 2W² elements respectively.
    auto const cycles = std::size_t(result.cycles);
    if (result.time != endTime || result.cycles < 2 || result.fineSteps != 2 * cycles ||
        result.updates != cycles * (9 * width * width / 2) ||
        batch.remoteMixed != std::size_t(8 * width) || !result.packets || !result.bytes ||
        !result.transferPackets || !result.transferBytes)
        throw std::runtime_error("Expected two owners exchanging both periodic refinement cuts");

    auto serial = contact(width, axis, oblique, phase);
    Transfer const transfer;
    Stepper stepper;
    double time = 0;
    double pressureError = 0;
    for (int cycle = 0; cycle < result.cycles; ++cycle) {
        // Smooth contacts must take the full coarse CFL without retries.
        double const remaining = endTime - time;
        double const cfl = !ader && !cycle ? 0.5 / 7 : 1. / 7;
        double const expected = contactStep(serial, width, cycle, ader, remaining, pressureError);
        double const dt = stepper.step(serial, transfer, width, ader, remaining, cfl, true);
        if (!(dt > 0 && std::abs(dt - expected) <= 1.e-13 * expected))
            throw std::runtime_error("Unexpected coarse-grid time step");
        time = dt == remaining ? endTime : time + dt;
    }
    auto const &stats = stepper.statistics();
    if (time != endTime || batch.retries != 0 || stats.interfaces != batch.stats.interfaces ||
        stats.limited != batch.stats.limited || stats.predictorFallbacks != batch.stats.predictorFallbacks)
        throw std::runtime_error("Serial and distributed nodal advancement disagree");

    Norms errors{};
    visit(owned, width, axis, oblique, phase, [&](std::size_t i, int j, double z, double w, bool edge, int level) {
        auto const &u = owned.state[i][j];
        auto const &v = serial.state[i][j];
        if (!admissible(u)) throw std::runtime_error("Nonphysical smooth contact");
        for (int f = 0; f < Gas::kFields; ++f) {
            if (std::bit_cast<std::uint64_t>(u[f]) != std::bit_cast<std::uint64_t>(v[f])) {
                std::fprintf(stderr, "width=%d axis=%d ader=%d cell=%zu node=%d field=%d "
                    "owned=%a serial=%a\n", width, axis, int(ader), i, j, f, u[f], v[f]);
                throw std::runtime_error("HPX changed a smooth-contact node");
            }
        }
        double const delta = std::abs(u.getDensity() - density(z, time));
        errors[0] += w * delta;
        errors[1] += w * delta * delta;
        if (edge) errors[2 + level] += w * delta;
        pressureError = std::max(pressureError, std::abs(u.getPressure() - 1));
    });
    if (!(pressureError < 1.e-10)) throw std::runtime_error("Lost contact pressure equilibrium");
    errors[1] = std::sqrt(errors[1]);
    // Two one-cell strips on each level, with spacings 1/W and 1/(2W).
    errors[2] *= width / 2.;
    errors[3] *= width;
    std::printf("method=%s width=%d axis=%d oblique=%d phase=%g steps=%d fine_steps=%zu "
        "remote_mixed_subfaces=%zu packets=%zu bytes=%zu rho_l1=%.16g peak_dp=%.4e bitwise=1\n",
        ader ? "ader" : "rk", width, axis, int(oblique), phase, result.cycles, result.fineSteps,
        cycles * batch.remoteMixed, result.packets, result.bytes, errors[0], pressureError);
    return errors;
}

void studyOwners(bool ader, int axis, bool oblique, double phase) {
    auto previous = compareOwners(8, axis, oblique, phase, ader);
    for (int width : {16, 32}) {
        auto const next = compareOwners(width, axis, oblique, phase, ader);
        Norms orders{};
        for (std::size_t i = 0; i < orders.size(); ++i) orders[i] = std::log2(previous[i] / next[i]);
        std::printf("  order L1=%.4f L2=%.4f coarse=%.4f fine=%.4f\n",
            orders[0], orders[1], orders[2], orders[3]);
        if (width == 32)
            for (double rate : orders)
                if (!(rate >= 3.7)) throw std::runtime_error("Distributed AMR lost fourth order");
        previous = next;
    }
}

}    // namespace
}    // namespace nodal::adaptive::accuracy

int main(int argc, char **argv) {
    // All processes set the same fixed hierarchy before starting HPX.
    globalOptions.amr.levels = 1;
    globalOptions.amr.ratio = 2;
    globalOptions.amr.subcycle = true;
    globalOptions.amr.distributed = true;
    globalOptions.hydro.reconstruction = "nodal";
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        int status = 0;
        try {
            if (amr::distributed::sites() != 2)
                throw std::runtime_error("Expected exactly two HPX localities");
            for (bool ader : {false, true}) {
                nodal::adaptive::accuracy::studyOwners(ader, 0, false, 0.073);
                nodal::adaptive::accuracy::studyOwners(ader, 1, true, 0.137);
            }
            nodal::adaptive::accuracy::compareOwners(16, 1, true, 0.137, false, 0.5);
        } catch (std::exception const &e) {
            std::fprintf(stderr, "Nodal order owner check failed %s\n", e.what());
            status = 1;
        }
        hpx::finalize();
        return status;
    }, argc, argv, params);
}
