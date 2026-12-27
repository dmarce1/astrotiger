#include <stdexcept>

#include "linear_gr.hpp"

namespace linear_gr {

State rhs(State const &u, Gradient const &du, Tensor const &stress) {
    State rate;
    rate.h = u.pi;
    for (int f = 0; f < 10; ++f) {
        rate.pi[f] = coupling * stress[f];
        for (int k = 0; k < 3; ++k) {
            rate.pi[f] += du[k].phi[k][f];
            rate.phi[k][f] = du[k].pi[f];
        }
    }
    return rate;
}

Constraints constraints(State const &u, Gradient const &du, Tensor const &stress) {
    Constraints result;
    for (int nu = 0; nu < 4; ++nu) {
        int const time = index(0, nu);
        double c = -u.pi[time], dc = -coupling * stress[time];
        for (int k = 0; k < 3; ++k) {
            int const space = index(k + 1, nu);
            c += u.phi[k][space];
            dc += du[k].pi[space] - du[k].phi[k][time];
        }
        result.harmonic[nu] = c;
        result.harmonicRate[nu] = dc;
    }
    for (int k = 0; k < 3; ++k) {
        for (int f = 0; f < 10; ++f) {
            result.reduction[k][f] = u.phi[k][f] - du[k].h[f];
        }
    }
    return result;
}

Fluctuations fluctuations(State const &left, State const &right, int axis) {
    if (axis < 0 || axis >= 3) {
        throw std::invalid_argument("Linear GR requires a spatial axis in [0,2]");
    }
    Fluctuations result;
    for (int f = 0; f < 10; ++f) {
        auto const [l, r] =
            detail::split({left.pi[f], left.phi[axis][f]}, {right.pi[f], right.phi[axis][f]});
        result.left.pi[f] = result.left.phi[axis][f] = l;
        result.right.pi[f] = r;
        result.right.phi[axis][f] = -r;
    }
    return result;
}

}    // namespace linear_gr
