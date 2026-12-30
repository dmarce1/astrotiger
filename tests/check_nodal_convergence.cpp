// Refine space and time together at fixed physical interfaces and final time.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string_view>

#include "nodal_amr_step.hpp"
#include "nodal_order.hpp"
#include "options.hpp"

namespace nodal::adaptive::accuracy {
namespace {

struct Errors {
    double global = 0, square = 0;
    std::array<double, 2> band{};
};

Errors measure(int width, bool ader, int axis, bool oblique, double phase, double end = 0.08) {
    Mesh mesh = contact(width, axis, oblique, phase);
    int const ratio = amr::refinementRatio();
    // A composite Lobatto rule on unequal spacings need not integrate the
    // two halves of this sine to exact opposites. Preserve the discrete sum.
    long double initialMass = 0, initialEnergy = 0;
    visit(mesh, width, axis, oblique, phase, [&](auto i, int j, double, double w, bool, int) {
        initialMass += w * mesh.state[i][j].getDensity();
        initialEnergy += w * mesh.state[i][j].getEnergy();
    });
    Transfer const transfer;
    Stepper stepper;
    double time = 0, pressureError = 0;
    int cycles = 0;
    while (time < end) {
        double const remaining = end - time;
        double const cfl = (!ader && !cycles ? 0.5 : 1.) / 7;
        double const expected = contactStep(mesh, width, cycles, ader, remaining, pressureError);
        double const step = stepper.step(mesh, transfer, width, ader, remaining, cfl, true);
        if (!(step > 0 && step <= remaining && std::abs(step - expected) <= 1.e-13 * expected))
            throw std::runtime_error("Subcycling changed the coarse-grid CFL");
        time = step == remaining ? end : time + step;
        ++cycles;
    }
    // The two subdomains occupy half the area each. Check the actual
    // number of limited-DG updates independently of the stepping logic.
    auto const &stats = stepper.statistics();
    std::size_t const updates = std::size_t(width) * width / 2 * (1 + ratio * ratio * ratio) * cycles;
    if (mesh.fineSteps(true) != ratio || cycles < 2 ||
        stats.interfaces != updates * 24 * (ader ? 1 : 10))
        throw std::runtime_error("Missing subcycled element updates");
    Errors error;
    std::array<double, 2> area{};
    long double mass = 0, energy = 0;
    visit(mesh, width, axis, oblique, phase, [&](auto i, int j, double z, double w, bool edge, int l) {
        auto const &u = mesh.state[i][j];
        if (!admissible(u)) throw std::runtime_error("Nonphysical advected contact");
        double const dp = std::abs(u.getPressure() - 1.);
        if (!std::isfinite(dp)) throw std::runtime_error("Nonfinite contact pressure");
        pressureError = std::max(pressureError, dp);
        mass += w * u.getDensity();
        energy += w * u.getEnergy();
        double const delta = std::abs(u.getDensity() - density(z, time));
        error.global += w * delta;
        error.square += w * delta * delta;
        if (edge) {
            error.band[l] += w * delta;
            area[l] += w;
        }
    });
    if (std::abs(mass - initialMass) > 2.e-12 || std::abs(energy - initialEnergy) > 3.e-12)
        throw std::runtime_error("Nonconservative contact update");
    error.square = std::sqrt(error.square);
    // Normalize each shrinking strip by its own area. Otherwise the
    // decreasing number of interface cells relative to volume adds an order.
    for (int l : {0, 1}) {
        if (std::abs(area[l] - 2. / (width * (l ? ratio : 1))) > 1.e-12)
            throw std::runtime_error("Invalid coarse/fine strip");
        error.band[l] /= area[l];
    }
    std::printf("%s r=%d axis=%d oblique=%d phase=%g t=%g W=%d cycles=%d fine_steps=%d "
                "L1=%.10e L2=%.10e coarse=%.10e fine=%.10e max_dp=%.4e limited=%zu fallbacks=%zu\n",
        ader ? "ADER" : "RK", ratio, axis, int(oblique), phase, time, width, cycles, cycles * ratio,
        error.global, error.square, error.band[0], error.band[1], pressureError,
        stats.limited, stats.predictorFallbacks);
    std::fflush(stdout);
    if (!(pressureError < 1.e-10))
        throw std::runtime_error("Lost pressure equilibrium on the advected contact");
    return error;
}

bool study(int cap, bool ader, int axis, bool oblique, double phase) {
    auto previous = measure(8, ader, axis, oblique, phase);
    bool pass = true;
    for (int width = 16; width <= cap; width *= 2) {
        auto const next = measure(width, ader, axis, oblique, phase);
        auto const rate = [](double a, double b) { return std::log2(a / b); };
        double const l1 = rate(previous.global, next.global);
        double const l2 = rate(previous.square, next.square);
        double const coarse = rate(previous.band[0], next.band[0]);
        double const fine = rate(previous.band[1], next.band[1]);
        std::printf("  order L1=%.4f L2=%.4f coarse=%.4f fine=%.4f\n", l1, l2, coarse, fine);
        if (width >= 32 && !(l1 >= 3.7 && l2 >= 3.7 && coarse >= 3.7 && fine >= 3.7)) pass = false;
        previous = next;
    }
    return pass;
}

}    // namespace
}    // namespace nodal::adaptive::accuracy

int main(int argc, char **argv) {
    try {
        bool const full = argc == 2 && std::string_view(argv[1]) == "--extended";
        if (argc != 1 && !full) throw std::invalid_argument("Expected optional --extended");
        bool pass = true;
        for (bool ader : {false, true}) {
            globalOptions.amr.ratio = 2;
            pass &= nodal::adaptive::accuracy::study(full ? 64 : 32, ader, 0, false, 0.073);
            pass &= nodal::adaptive::accuracy::study(full ? 64 : 32, ader, 1, true, 0.137);
            // Roundoff-driven interface instabilities can be invisible at
            // t=0.08. Require pressure equilibrium for many more RK cycles.
            if (!ader) nodal::adaptive::accuracy::measure(16, false, 1, true, 0.137, 0.5);
            if (full) {
                globalOptions.amr.ratio = 3;
                pass &= nodal::adaptive::accuracy::study(32, ader, 1, false, 0.073);
            }
        }
        if (!pass) throw std::runtime_error("Subcycled contact lost fourth-order convergence");
    } catch (std::exception const &e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    }
    return 0;
}
