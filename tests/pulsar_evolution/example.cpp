#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string_view>

#include "pulsar_evolution.hpp"
#include "sources.hpp"

namespace {

using namespace pulsar::v1;

int count(std::string_view text, int limit) {
    int n{};
    auto const end = text.data() + text.size();
    auto const [p, error] = std::from_chars(text.data(), end, n);
    if (error != std::errc{} || p != end || n < 1 || n > limit) {
        throw std::invalid_argument("Expected a positive count within the pilot range");
    }
    return n;
}

void exterior(std::string_view name, int n, int steps) {
    bool const wind = name == "wind";
    double const omega = wind ? -0.1 : 0.01509;
    double const inclination = name == "tilted" ? std::numbers::pi / 3 : 0;
    Evolution run = wind ?
        Evolution(gr::flatMesh({n + 1, n, n, 3}, 1), omega, gr::MichelWind{0.8}) :
        Evolution(gr::rotatingMesh({n + 1, n, n, 42}, tov::RotatingStar(omega, tov::gamma, 128, 6)),
            omega, gr::Dipole{1, inclination});
    auto const initial = sample(run.shell());
    auto const unit = Scale::solar();
    double const dt = run.shell().mesh().maxStep();
    for (int i = 0; i < steps; ++i) {
        run.advance(dt);
    }
    auto const &b = run.totals();
    auto const d = sample(run.shell());
    double const change = d.field.killingEnergy - initial.field.killingEnergy;
    std::cout << "mode=prescribed case=" << name << " n=" << n << " steps=" << b.steps
              << " dt=" << dt << " t=" << run.shell().time()
              << " seconds=" << run.shell().time() * unit.seconds
              << " omega=" << omega << " star_feedback=off gap_feedback=off\n"
              << "initial_EM=" << initial.field.killingEnergy << " delta_EM=" << change
              << " injected=" << b.fields.injected << " escaped=" << b.fields.escaped
              << " corrections=" << b.fields.killingLoss << " residual=" << b.energyError(change)
              << " impulse=" << b.impulse << " torque=" << d.surface.torque
              << " outer_torque=" << d.outer.torque << " power=" << d.surface.power
              << " outer_power=" << d.outer.power << '\n'
              << "Q_gauss=" << d.enclosedCharge << " divB=" << d.field.maxDivB
              << " EB_over_B2=" << d.field.maxEB << " drift2=" << d.field.maxDrift2
              << " min_B2_minus_E2=" << d.field.minInvariant << " caps=" << b.fields.local.caps
              << " null_repairs=" << b.fields.local.nulls << '\n';
}

}    // namespace

int main(int argc, char **argv) try {
    std::cout << std::setprecision(17);
    std::string_view const name = argc > 1 ? argv[1] : "tilted";
    if (name == "sources" && argc <= 3) {
        int const steps = argc == 3 ? count(argv[2], 1000000) : 32;
        auto const initial = Uniform::expanding();
        auto u = initial;
        for (int i = 0; i < steps; ++i) {
            u.advance(0.04 / steps);
        }
        auto const c = u.residual();
        std::cout << "mode=homogeneous_GRMHD_M1_FO steps=" << steps
                  << " K=" << u.g[fo::K] << " H=" << c.hamiltonian
                  << " momentum=" << std::hypot(c.momentum[0], c.momentum[1], c.momentum[2])
                  << " geometric_work=" << u.geometricWork << " absorbed=" << u.absorbed
                  << " residual=" << u.balance(initial) << '\n';
    } else if ((name == "wind" || name == "aligned" || name == "tilted") && argc <= 4) {
        int const n = argc > 2 ? count(argv[2], 128) : 12;
        if (n < 6 || n % 2) {
            throw std::invalid_argument("Expected even angular resolution 6 through 128");
        }
        exterior(name, n, argc > 3 ? count(argv[3], 1000000) : 32);
    } else {
        throw std::invalid_argument("Use {wind|aligned|tilted} [n [steps]] or sources [steps]");
    }
    return 0;
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
