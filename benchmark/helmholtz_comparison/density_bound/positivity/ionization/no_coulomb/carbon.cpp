#include <cstdio>

#include <helmholtz/device.hpp>
#include <helmholtz/eos.hpp>

#include "saha.hpp"

int main() {
    helmholtz::Eos const eos;
    auto const table = eos.tableView();
    Options::Hydro h;
    h.abar = 12;
    h.zbar = 6;
    h.sahaMixture.push_back({1., 12., 6});
    double t, rho;
    while (std::scanf("%lf %lf", &t, &rho) == 2) {
        stellar_eos::SahaState s{};
        if (!stellar_eos::evaluateSaha(table, h, rho, t, s)) return 2;
        helmholtz::Result r;
        if (helmholtz::evaluate(table, {t, rho, 12., s.freeCharge}, r, {false})
            != helmholtz::Status::success) return 3;
        auto const& p = s.pressure;
        auto const& e = s.energy;
        for (auto const v : {p.value, e.value, s.entropy, s.freeCharge, s.eta, s.ionizationEnergy,
                 p.dTemperature, p.dDensity, e.dTemperature, e.dDensity, s.coupling,
                 p.value - r.total.pressure.value, e.value - (r.total.energy.value + s.ionizationEnergy),
                 r.ions.pressure.value, r.ions.energy.value, s.soundSquared}) {
            std::printf("%.17g ", v);
        }
        std::puts("");
    }
}
