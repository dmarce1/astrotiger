#include <algorithm>
#include <stdexcept>

#include <actual_network.H>
#include <burner.H>

#include "backend.hpp"
#ifdef NEW_NETWORK_IMPLEMENTATION
#include "cold_burn.hpp"
#endif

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

static void initializeNetwork() {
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
}

#ifdef NEW_NETWORK_IMPLEMENTATION
bool detail::negligible(double rho, double temperature, double seconds, double energy,
    helmholtz::Composition mix, Fractions const &x, double limit) {
    initializeNetwork();
    return skipColdBurn(rho, temperature, seconds, energy, mix.abar, mix.zbar, x.data(), limit);
}
#endif

double detail::integrate(double rho, double temperature, double dt, Fractions& x) {
    initializeNetwork();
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
