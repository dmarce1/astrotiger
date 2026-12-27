#include <cstdio>
#include <fstream>
#include <stdexcept>

#include "options.hpp"
#include "problems.hpp"
#include "schwarzschild_puncture.hpp"

namespace problems {

void runSchwarzschildPuncture(Run const &run) {
    if (run.order != 4) {
        throw std::invalid_argument("schwarzschild_puncture requires grid.order=4 (P3)");
    }
    std::ofstream out;
    if (run.output) {
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out.open("schwarzschild_puncture.csv");
    }
    auto const r = fo_ccz4::puncture::evolve(run.width, run.finalTime, getOptions().grid.boxLength,
        0.25, run.output ? &out : nullptr, run.outputEvery);
    if (out.is_open()) {
        out.close();
    }
    auto const &a = r.final;
    std::printf("schwarzschild_puncture steps=%zu t=%.12g mass=1 spin=0 limited_elements=%zu"
                " nodes=%zu min_lapse=%.12g min_phi=%.12g max_shift=%.12g max_abs_K=%.12g"
                " max_abs_theta=%.12g hamiltonian_rms=%.12g momentum_rms=%.12g reduction_rms=%.12g\n",
        r.steps, r.time, r.limitedElements, r.nodes, a.minLapse, a.minPhi, a.maxShift,
        a.maxK, a.maxTheta, a.hamiltonian, a.momentum, a.reduction);
}

} // namespace problems
