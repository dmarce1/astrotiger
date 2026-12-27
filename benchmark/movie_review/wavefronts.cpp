// Sample two resolutions on identical physical clocks using the production FV grids.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "literature_hydro_fv.hpp"
#include "mhd_volume_ct.hpp"
#include "options.hpp"

namespace {
namespace hydro = problems::literature_hydro;
namespace volume = mhd::volume;

void sample(std::ofstream &file, std::array<double, 3> const &header, std::vector<float> const &fields) {
    static_assert(std::endian::native == std::endian::little);
    file.write(reinterpret_cast<char const *>(header.data()), header.size() * sizeof(double));
    file.write(reinterpret_cast<char const *>(fields.data()), fields.size() * sizeof(float));
}

template <class Advance, class Record>
void evolve(double end, int count, Advance advance, Record record) {
    double t = 0;
    for (int f = 0; f <= count; ++f) {
        double const target = end * f / count;
        while (t < target) {
            double const dt = advance(t, target - t);
            if (!(t + dt > t && dt <= target - t)) {
                throw std::runtime_error("Invalid simulation timestep");
            }
            t = dt == target - t ? target : t + dt;
        }
        record(t);
    }
}

void mach(int n, int count, std::ofstream &out) {
    hydro::Domain const d("double_mach", n);
    hydro::Grid<hydro::Air> grid(d);
    std::vector<float> rho(grid.cells.size());
    double m0 = 0, e0 = 0;
    evolve(.2, count, [&](double t, double limit) { return grid.advance(t, limit, 2); }, [&](double t) {
        double mass = 0, energy = 0;
        for (size_t i = 0; i < grid.cells.size(); ++i) {
            auto const &u = grid.cells[i];
            rho[i] = u.getDensity();
            if (!(rho[i] > 0 && u.getPressure() > 0)) {
                throw std::runtime_error("Invalid shock state");
            }
            mass += u.getDensity();
            energy += u.getEnergy();
        }
        mass *= d.volume();
        energy *= d.volume();
        if (t == 0) {
            m0 = mass;
            e0 = energy;
        }
        double const dm = mass - m0 - grid.balance.mass;
        double const de = energy - e0 - grid.balance.energy;
        if (!(std::abs(dm) < 1.e-8 && std::abs(de) < 1.e-7)) {
            throw std::runtime_error("Mach reflection budget error");
        }
        sample(out, {t, dm, de}, rho);
        std::printf("mach n=%d t=%.9g dm=%.6g de=%.6g\n", n, t, dm, de);
    });
}

void sheet(int n, int count, std::ofstream &out) {
    globalOptions.hydro.gamma = 5. / 3;
    globalOptions.hydro.mhdSolver = RiemannSolver::hlld;
    globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    volume::ConstrainedGrid grid(volume::Shock::sheet, n);
    std::vector<float> plane(2 * n * n);
    constexpr double b0 = mhd::literature::fieldUnit;
    auto const b2 = [](auto const &u) { return u[5] * u[5] + u[6] * u[6] + u[7] * u[7]; };
    evolve(10., count, [&](double, double limit) { return grid.advance(limit); }, [&](double t) {
        auto const total = grid.totals();
        for (int f = 0; f < volume::State::kPsi; ++f) {
            if (!(std::abs(total[f] - grid.expected()[f]) < 1.e-10)) {
                throw std::runtime_error("Current sheet conservation error");
            }
        }
        double const div = grid.maxDivergence();
        if (!(div * grid.width() < 1.e-9)) {
            throw std::runtime_error("Nonzero CT divergence");
        }
        double magnetic = 0;
        for (int p = 0; p < grid.size(); ++p) {
            auto const &u = grid.state(p);
            if (!(u.getDensity() > 0 && u.getPressure() > 0)) {
                throw std::runtime_error("Invalid current sheet state");
            }
            magnetic += b2(u);
        }
        magnetic /= grid.size() * b0 * b0;
        // A rotating section through the cube center, sampled at the closest cells.
        double const tilt = std::sin(std::numbers::pi * t / 10.);
        double const angle = std::numbers::pi / 6 * (tilt * tilt);
        double const cosine = std::cos(angle), sine = std::sin(angle);
        for (int j = 0; j < n; ++j) {
            double const y = j + .5 - n / 2;
            int const iy = int(n / 2 + y * cosine);
            int const iz = int(n / 2 + y * sine);
            for (int i = 0; i < n; ++i) {
                auto const &u = grid.state((i * n + iy) * n + iz);
                plane[j * n + i] = u[6] / b0;
                plane[n * n + j * n + i] = b2(u) / (b0 * b0);
            }
        }
        sample(out, {t, magnetic, angle}, plane);
        std::printf("sheet n=%d t=%.9g magnetic=%.9g divB=%.6g\n", n, t, magnetic, div);
    });
}
} // namespace

int main(int argc, char **argv) {
    std::string const problem = argc >= 2 ? argv[1] : "";
    if ((problem != "mach" && problem != "sheet") ||
        !(argc == 2 || (argc == 3 && std::string(argv[2]) == "--preview"))) {
        std::fprintf(stderr, "Usage: wavefronts mach|sheet [--preview]\n");
        return 2;
    }
    bool const preview = argc == 3;
    bool const shock = problem == "mach";
    int const base = preview ? (shock ? 16 : 8) : (shock ? 120 : 32);
    for (int n : {base, 2 * base}) {
        std::ofstream out;
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out.open(problem + std::to_string(n) + ".bin", std::ios::binary);
        (shock ? mach : sheet)(n, preview ? 12 : 144, out);
        out.close();
    }
}
