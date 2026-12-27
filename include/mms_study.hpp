#pragma once

#include <array>
#include <valarray>

#include "mms_norms.hpp"

namespace mms {

enum class Mode { hydro, radiation, coupled };
enum class Integrator { rk, ader };

struct Result {
    Norms norms;
    int steps;
    double evolutionSeconds;
};

// An optional additional physical source sees the current RK stage, after
// any implicit exchange. It contributes an increment, including the dt factor.
template <int order>
struct GasSource {
    using Row = std::array<std::valarray<double>, kModeSize<3, order>>;
    using State = std::array<Row const*, 9>;
    using Increment = std::array<Row*, 9>;

    virtual void add(State const&, Increment const&, double time, double dt) = 0;
    virtual void finish(State const&, double time) = 0;
    virtual ~GasSource() = default;
};

template <int order>
Result runWithSource(Profile const& profile, Mode mode, int width, double finalTime,
    Integrator integrator, double cfl, GasSource<order>* source);

template <int order>
Result run(Profile const& profile, Mode mode, int width, double finalTime,
    Integrator integrator = Integrator::rk, double cfl = 0.8) {
    return runWithSource<order>(profile, mode, width, finalTime, integrator, cfl, nullptr);
}

}    // namespace mms
