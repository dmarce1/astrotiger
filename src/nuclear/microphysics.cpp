#include <algorithm>
#include <stdexcept>

#include <actual_network.H>
#include <burner.H>

#include "backend.hpp"

namespace nuclear {

static_assert(count == NumSpec);

Isotopes const& isotopes() {
    static constexpr auto nuclei = [] {
        Isotopes result{};
        for (int i = 0; i < NumSpec; ++i) {
            result[i] = {static_cast<unsigned>(NetworkProperties::zion(i + 1)),
                static_cast<unsigned>(NetworkProperties::aion(i + 1))};
        }
        return result;
    }();
    return nuclei;
}

double detail::integrate(double rho, double temperature, double dt, Fractions& x) {
    static bool const initialized = [] {
        actual_network_init();
#ifdef NEW_NETWORK_IMPLEMENTATION
        RHS::rhs_init();
#else
        actual_rhs_init();
#endif
        return true;
    }();
    (void) initialized;

    burn_t state{};
    state.rho = rho;
    state.T = temperature;
    std::copy(x.begin(), x.end(), state.xn);
    burner(state, dt);
    if (!state.success) {
        throw std::runtime_error("Microphysics VODE burn failed");
    }
    std::copy_n(state.xn, count, x.begin());
    static_assert(integrator_rp::subtract_internal_energy);
    return state.e;
}

}    // namespace nuclear
