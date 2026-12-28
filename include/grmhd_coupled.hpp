// Ideal GRMHD with light-speed divergence cleaning on dynamical FO-CCZ4 slices.
#pragma once

#include "grmhd.hpp"
#include "valencia_coupled.hpp"

namespace grmhd {

using State = valencia::FluidState<Conserved>;

struct Parameters {
    fo_ccz4::Parameters gravity{};
    double gamma = 5.0 / 3;
    bool fixedMetric = false;
    double damping = 1; // proper-time decay rate of the cleaning scalar
    bool limiter = true;
    double shockThreshold = 0.2;
    valencia::Atmosphere atmosphere{};
    bool hybrid = false;
    valencia::Eos eos() const {
        return {gamma, hybrid};
    }
    void validate() const;
};

Conserved sources(fo_ccz4::State const &g, Point const &gas, double damping);
void addMatter(fo_ccz4::State &rate, Point const &gas, fo_ccz4::Parameters const &p);
fo_ccz4::Constraints constraints(fo_ccz4::State const &g, fo_ccz4::Gradient const &dg,
    Point const &gas);

struct Coupled : valencia::Coupling<Conserved, Parameters, Point> {
    static Fluctuations fluctuations(State const &l, State const &r, int axis, Parameters const &p);
};

template <int D, int N>
using Dg = fo_ccz4::Dg<D, N, Coupled>;

// Expanding initial data with constant densitized normal magnetic field.
State expandingGas(double x, double gamma, bool perturbed);

} // namespace grmhd
