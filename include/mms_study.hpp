#pragma once

#include "mms_norms.hpp"

namespace mms {

enum class Mode { hydro, radiation, coupled };
enum class Integrator { rk, ader };

struct Result {
    Norms norms;
    int steps;
    double evolutionSeconds;
};

template <int order>
Result run(Profile const& profile, Mode mode, int width, double finalTime,
    Integrator integrator = Integrator::rk, double cfl = 0.8);

}    // namespace mms
