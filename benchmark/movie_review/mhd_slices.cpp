// Three central pressure cuts from the same constrained-transport update as the CLI.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "mhd_volume_ct.hpp"
#include "options.hpp"

namespace volume = mhd::volume;

int main(int argc, char **argv) {
    static_assert(std::endian::native == std::endian::little);
    std::string const name = argc == 2 ? argv[1] : "";
    if (name != "mhd_rotor_3d" && name != "mhd_blast_3d") {
        std::fprintf(stderr, "Choose mhd_rotor_3d or mhd_blast_3d\n");
        return 2;
    }
    auto const kind = volume::identify(name);
    bool const rotor = kind == volume::Shock::rotor;
    globalOptions.hydro.gamma = rotor ? 1.4 : 5. / 3;
    globalOptions.hydro.mhdSolver = RiemannSolver::hlld;
    globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    double const end = rotor ? 0.15 : 0.2;
    constexpr int n = 80, plane = n * n, frames = 90;
    volume::ConstrainedGrid grid(kind, n);
    std::vector<float> data(3 * plane);
    auto const pressure = [&](int x, int y, int z) {
        // ConstrainedGrid stores z fastest. Each output plane stores its horizontal axis fastest.
        return float(grid.state((x * n + y) * n + z).getPressure());
    };
    double t = 0;
    int step = 0, frame = 0;
    while (true) {
        if (t >= end * frame / frames || t >= end) {
            auto const total = grid.totals();
            auto const &expected = grid.expected();
            for (int f = 0; f < volume::State::kPsi; ++f) {
                if (!(std::abs(total[f] - expected[f]) <= 1.e-10 * std::max(1., std::abs(expected[f])))) {
                    throw std::runtime_error("MHD conservation failed for " + volume::State::getFieldNames()[f]);
                }
            }
            double const div = grid.maxDivergence();
            if (!(div * grid.width() < 1.e-9)) {
                throw std::runtime_error("MHD face-divergence check failed");
            }
            for (int j = 0; j < n; ++j) {
                for (int i = 0; i < n; ++i) {
                    int const p = j * n + i;
                    data[p] = pressure(i, j, n / 2);
                    data[plane + p] = pressure(i, n / 2, j);
                    data[2 * plane + p] = pressure(n / 2, i, j);
                }
            }
            for (float p : data) {
                if (!(p > 0 && std::isfinite(p))) {
                    throw std::runtime_error("Invalid gas pressure in MHD slice");
                }
            }
            std::ofstream out;
            out.exceptions(std::ios::failbit | std::ios::badbit);
            out.open(name + "." + std::to_string(step) + ".xy.bin", std::ios::binary);
            out.write(reinterpret_cast<char const *>(&t), sizeof(t));
            out.write(reinterpret_cast<char const *>(data.data()), data.size() * sizeof(float));
            out.close();
            std::printf("%s %dx%dx%d step=%d t=%.15g mass=%.12g energy=%.12g divB_face_max=%.10g\n",
                name.c_str(), n, n, n, step, t, total[3], total[4], div);
            std::fflush(stdout);
            ++frame;
        }
        if (t >= end) {
            break;
        }
        double const dt = grid.advance(end - t);
        if (!(t + dt > t)) {
            throw std::runtime_error("3D MHD time step stalled");
        }
        t = dt == end - t ? end : t + dt;
        ++step;
    }
}
