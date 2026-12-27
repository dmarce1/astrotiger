// Cold carbon states from the Coulomb-off Sedov positivity searches.
#include <cmath>
#include <cstdio>

#include <helmholtz/eos.hpp>

#include "saha.hpp"

int main() {
    helmholtz::Eos const eos;
    Options::Hydro h;
    h.abar = 12;
    h.zbar = 6;
    h.sahaMixture = {{1., 12., 6}};
    struct Trial {
        double rho, energy, kelvin;
    };
    // Density and specific energy in the driver's units. The temperatures
    // come from a separate bisection using only the forward Saha table.
    for (auto const& a : {
             Trial{1.0050060071602709, 5.915346423684409e-6, 11865.218351317262},
             Trial{1.0050060071602718, 5.915346421276853e-6, 11865.218349896639},
             Trial{1.1897087892050278, 6.0687840170749355e-6, 12090.806050797653},
             Trial{1.1897087892568872, 6.0802179993083475e-6, 12097.568629485462},
             Trial{1.18970876285811, 2.598274513075786e-7, 1000.0006940996365}}) {
        stellar_eos::SahaState s{};
        double t = 0;
        double const target = a.energy * 4.e16;
        bool const ok = stellar_eos::invertSaha(eos.tableView(), h, a.rho * 1.e-4, target,
            helmholtz::Variable::energy, t, s);
        if (!ok || !(std::abs(t / a.kelvin - 1) < 1.e-10 &&
                       std::abs(s.energy.value - target) <= 2.e-12 * target &&
                       s.pressure.value > 0 && s.energy.dTemperature > 0 && s.soundSquared > 0)) {
            std::fprintf(stderr, "Failed at rho %.17g e %.17g T %.17g\n", a.rho, a.energy, t);
            return 1;
        }
    }
    std::puts("Five archived carbon inversions passed.");
}
