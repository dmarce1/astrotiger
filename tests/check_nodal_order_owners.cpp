// Run the smooth mixed-level refinement study through the production HPX workers.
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

constexpr double endTime = 0.08;

void compareOwners(int width, int axis, bool oblique, double phase, bool ader) {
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
    std::size_t retries = 0;
    for (int cycle = 0; cycle < result.cycles; ++cycle) {
        // Use a local Stepper with the same startup, endpoint and rejection
        // rules as the workers. No collective may be entered by this oracle.
        double const remaining = endTime - time;
        double clip = remaining;
        double cfl = !ader && !cycle ? 0.5 / 7 : 1. / 7;
        for (int attempt = 0;; ++attempt) {
            try {
                double const dt = stepper.step(serial, transfer, width, ader, clip, cfl, true);
                time = dt == remaining ? endTime : time + dt;
                break;
            } catch (std::domain_error const &) {
                if (attempt == 12) throw;
                ++retries;
                clip *= 0.5;
                cfl *= 0.5;
            }
        }
    }
    auto const &stats = stepper.statistics();
    if (time != endTime || retries != batch.retries || stats.interfaces != batch.stats.interfaces ||
        stats.limited != batch.stats.limited || stats.predictorFallbacks != batch.stats.predictorFallbacks)
        throw std::runtime_error("Serial and distributed nodal advancement disagree");

    double error = 0;
    visit(owned, width, axis, oblique, phase, [&](std::size_t i, int j, double z, double w, bool, int) {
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
        error += w * std::abs(u.getDensity() - density(z, time));
    });
    std::printf("method=%s width=%d axis=%d oblique=%d phase=%g steps=%d fine_steps=%zu "
        "remote_mixed_subfaces=%zu packets=%zu bytes=%zu rho_l1=%.16g bitwise=1\n",
        ader ? "ader" : "rk", width, axis, int(oblique), phase, result.cycles, result.fineSteps,
        cycles * batch.remoteMixed, result.packets, result.bytes, error);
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
                for (int width : {8, 16, 32}) {
                    nodal::adaptive::accuracy::compareOwners(width, 0, false, 0.073, ader);
                    nodal::adaptive::accuracy::compareOwners(width, 1, true, 0.137, ader);
                }
            }
        } catch (std::exception const &e) {
            std::fprintf(stderr, "Nodal order owner check failed %s\n", e.what());
            status = 1;
        }
        hpx::finalize();
        return status;
    }, argc, argv, params);
}
