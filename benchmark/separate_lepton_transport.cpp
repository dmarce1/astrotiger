// Periodic pair pulse. Emit the initial and final profiles as CSV.
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <span>
#include <stdexcept>
#include <string_view>
#include <system_error>

#include "separate_lepton_transport.hpp"

namespace {

template <typename T>
T parse(std::string_view text, T low, T high) {
    T value{};
    auto const end = text.data() + text.size();
    auto const [next, ec] = std::from_chars(text.data(), end, value);
    if (ec != std::errc{} || next != end || !(value >= low && value <= high)) {
        throw std::invalid_argument("Invalid argument or value outside the supported range");
    }
    return value;
}

template <int rank>
void run(int cells, int steps, double ne, double fe, double np, double fp, double opacity) {
    using namespace radiation;
    auto const c = getCodeConstants();
    constexpr double mu = .5;
    double const rest = electronMass() * c.c * c.c / c.kB;
    double const unit = .025 * c.aR * std::pow(.5 * rest, 4);
    double const rho = unit / (pairMassUnit(mu, c) * c.c * c.c);
    std::array<FrequencyGroup, 4> const bands{{{.8 * rest, 0, opacity}, {1.2 * rest, 0, opacity},
        {2 * rest, 0, opacity}, {std::numeric_limits<double>::infinity(), 0, opacity}}};
    PairModel model{{1., 2., 4.}};
    model.leptonTransport = true;
    model.cooling = opacity > 0;
    leptons::SeparateTransport<1, rank> grid(cells, bands, model);
    double const dx = 1. / cells;
    MultigroupStep const step(rho, mu, 4. / 3, .8 * dx / c.c, 1.);
    for (int i = 0; i < cells; ++i) {
        double const x = (i + .5) * dx;
        double const profile = std::exp(-100 * (x - .5) * (x - .5));
        auto const fill = [&](std::span<double> bins, double n, double f) {
            for (int j = 0; j < (rank + 1) * (rank + 1); ++j) {
                bins[grid.model().index(1, j)] = n * profile * leptons::initialMoment(j, f);
            }
        };
        fill(grid.electrons(i), ne, fe);
        fill(grid.positrons(i), np, fp);
        grid.gas(i) = {0., 0., 0., 3 * unit};
        leptons::addKineticStress(grid.gas(i), grid.model(), rho, mu, grid.electrons(i), grid.positrons(i));
    }
    std::puts("step,x,n_minus,n_plus,charge,jx,jy,jz,material_energy,photon_energy");
    auto const write = [&](int number) {
        for (int i = 0; i < cells; ++i) {
            auto const a = grid.diagnose(i);
            double radiation = 0.;
            for (auto const &band : grid.photons(i)) {
                radiation += band[0];
            }
            std::printf("%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                number, (i + .5) * dx, a.electrons, a.positrons, a.charge, a.current[0],
                a.current[1], a.current[2], grid.gas(i)[3] / unit, radiation / unit);
        }
    };
    write(0);
    for (int i = 0; i < steps; ++i) {
        if (opacity == 0) {
            grid.stream(step, dx);
        } else {
            grid.advance(step, dx);
        }
    }
    write(steps);
}

}    // namespace

int main(int argc, char **argv) {
    if (argc != 9) {
        std::fprintf(stderr, "usage: %s rank cells steps n_minus f_minus n_plus f_plus opacity\n", argv[0]);
        return 2;
    }
    try {
        auto const rank = parse(argv[1], 1, 4);
        auto const cells = parse(argv[2], 1, 65536);
        auto const steps = parse(argv[3], 1, 1000000);
        auto const density = [](char const *s) {
            return parse(s, 0., 1.e6);
        };
        auto const flux = [](char const *s) {
            return parse(s, -1., 1.);
        };
        std::array const runners{run<1>, run<2>, run<3>, run<4>};
        runners[rank - 1](cells, steps, density(argv[4]), flux(argv[5]), density(argv[6]),
            flux(argv[7]), parse(argv[8], 0., 1.e6));
    } catch (std::exception const &e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
