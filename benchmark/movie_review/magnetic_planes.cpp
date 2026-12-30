// Matched pressure and magnetic components from the same 3D constrained-transport state.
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

#include "mhd_volume_ct.hpp"
#include "options.hpp"

namespace volume = mhd::volume;

int main(int argc, char **argv) {
    static_assert(std::endian::native == std::endian::little);
    if (argc != 3)
        throw std::invalid_argument("Usage: magnetic_planes CASE WIDTH");
    std::string const name = argv[1];
    int const n = std::stoi(argv[2]);
    bool const sheet = name == "current_sheet_3d", rotor = name == "mhd_rotor_3d";
    bool const vortex = name == "orszag_tang_3d";
    if (!(rotor || vortex || sheet || name == "mhd_blast_3d") ||
        !(sheet ? n == 32 || n == 64 : n == 40 || (!vortex && n == 80)))
        throw std::invalid_argument("Unknown gallery case or width");
    globalOptions.hydro.gamma = rotor ? 1.4 : 5. / 3.;
    globalOptions.hydro.mhdSolver = RiemannSolver::hlld;
    globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    volume::ConstrainedGrid grid(sheet ? volume::Shock::sheet : volume::identify(name), n);
    double const end = sheet ? 10. : (vortex ? .5 : (rotor ? .15 : .2));
    int const size = n * n, mid = n / 2;
    std::vector<float> data((sheet ? 4 : 9) * size);
    std::ofstream file;
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file.open(name + "." + std::to_string(n) + ".bin", std::ios::binary);
    double t = 0;
    int frame = 0, step = 0;
    auto const record = [&]() {
        auto const total = grid.totals();
        for (int f = 0; f < volume::State::kPsi; ++f) {
            double const initial = grid.expected()[f];
            if (!(std::abs(total[f] - initial) <= 1.e-10 * std::max(1., std::abs(initial))))
                throw std::runtime_error("Volume MHD conservation failed");
        }
        double const div = grid.maxDivergence();
        if (!(div * grid.width() < 1.e-9))
            throw std::runtime_error("Volume MHD divergence failed");
        double const tilt = sheet ? std::sin(std::numbers::pi * t / 10.) : 0.;
        double const angle = std::numbers::pi / 6 * (tilt * tilt);
        double const a = std::cos(angle), b = std::sin(angle);
        auto const b2 = [](auto const &u) { return u[5] * u[5] + u[6] * u[6] + u[7] * u[7]; };
        double energy = 0;
        constexpr double unit = mhd::literature::fieldUnit;
        if (sheet) {
            for (int p = 0; p < grid.size(); ++p)
                energy += b2(grid.state(p));
            energy /= grid.size() * unit * unit;
        }
        auto const state = [&](int x, int y, int z) -> auto const & {
            return grid.state((x * n + y) * n + z);
        };
        for (int j = 0; j < n; ++j) {
            for (int i = 0; i < n; ++i) {
                int const p = j * n + i;
                if (sheet) {
                    double const y = j + .5 - mid;
                    auto const &u = state(i, int(mid + y * a), int(mid + y * b));
                    data[p] = u[6] / unit;
                    data[size + p] = b2(u) / (unit * unit);
                    data[2 * size + p] = u[5] / unit;
                    data[3 * size + p] = (a * u[6] + b * u[7]) / unit;
                } else {
                    auto const plane = [&](int k, auto const &u, int x, int y) {
                        data[k * size + p] = u.getPressure();
                        data[(3 + 2 * k) * size + p] = u[5 + x];
                        data[(4 + 2 * k) * size + p] = u[5 + y];
                    };
                    plane(0, state(i, j, mid), 0, 1);
                    plane(1, state(i, mid, j), 0, 2);
                    plane(2, state(mid, i, j), 1, 2);
                }
            }
        }
        std::array<double, 3> const header{t, energy, angle};
        file.write(reinterpret_cast<char const *>(header.data()), sizeof(header));
        file.write(reinterpret_cast<char const *>(data.data()), data.size() * sizeof(float));
        std::printf("%s %d frame=%d step=%d t=%.15g max_divB=%.5g\n",
            name.c_str(), n, frame++, step, t, div);
        std::fflush(stdout);
    };
    auto const advance = [&](double target) {
        double const dt = grid.advance(target - t);
        if (!(t + dt > t && dt <= target - t))
            throw std::runtime_error("Invalid volume MHD step");
        t = dt == target - t ? target : t + dt;
        ++step;
    };
    record();
    if (sheet) {
        for (int f = 1; f <= 144; ++f) {
            double const target = end * f / 144;
            while (t < target)
                advance(target);
            record();
        }
    } else {
        while (t < end) {
            advance(end);
            if (t >= end || (n == 80 ? t >= end * frame / 90 : step % (vortex ? 7 : 2) == 0))
                record();
        }
    }
}
