// Compare complete AMR steps. Pass a dump path to check both clocks and
// restoration, or a positive repeat count after --time for a timed run.
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "amr_hydro.hpp"

namespace {

using Clock = std::chrono::steady_clock;
using Gas = EulerStateHLLC<double, 3>;

Gas wave(std::array<double, 3> const &x) {
    double const rho = 1. + .05 * std::sin(6.283185307179586 * (x[0] + x[1] - x[2]));
    Gas u;
    u.setDensity(rho);
    u.setMomentum({.25 * rho, -.125 * rho, .0625 * rho});
    u.setEnergy(1.5 + .5 * rho * (21. / 256));
    u.setTau(Gas::entropyTracer(1.5));
    return u;
}

template <typename Mesh>
void sample(char const *name, bool rotate, bool subcycle, int repeats, std::ofstream &dump) {
    Options::Grid::Omega const omega = rotate ? Options::Grid::Omega{.2, -.1, .3} :
                                               Options::Grid::Omega{};
    auto const mode = amr::LayoutMode::octree;
    auto const stepping = subcycle ? amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
    Mesh mesh(8, 1, mode, 4, omega);
    mesh.reset(amr::makeLayout<3>(8, {{{1, 1, 1}}}, mode, 4));
    mesh.initialize(wave);
    auto const initial = mesh.totals();
    double const t = mesh.advance(0, 1, stepping);
    if (repeats) {
        double time = t;
        auto const start = Clock::now();
        for (int i = 0; i < repeats; ++i)
            time += mesh.advance(time, 1, stepping);
        double const ms = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
        if (!(time > t && time < 1))
            throw std::runtime_error("Invalid timing interval");
        std::printf("%s,%d,%d,%.6f\n", name, int(rotate), int(subcycle), ms / repeats);
        return;
    }
    std::vector<typename Mesh::Fields> saved;
    for (std::size_t p = 0; p < mesh.size(); ++p)
        saved.push_back(mesh.state(p));
    Mesh restarted(8, 1, mode, 4, omega);
    restarted.restore(mesh.layout(), saved, true);
    double const dt = mesh.advance(t, 1, stepping);
    if (!(t > 0 && dt > 0 && t + dt < 1) || restarted.advance(t, 1, stepping) != dt)
        throw std::runtime_error("Restart timestep mismatch");
    dump.write(reinterpret_cast<char const *>(&t), sizeof(t));
    dump.write(reinterpret_cast<char const *>(&dt), sizeof(dt));
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &a = mesh.state(p);
        auto const &b = restarted.state(p);
        for (std::size_t f = 0; f < a.size(); ++f)
            for (std::size_t m = 0; m < a[f].size(); ++m) {
                auto const bytes = a[f][m].size() * sizeof(double);
                if (std::memcmp(&a[f][m][0], &b[f][m][0], bytes))
                    throw std::runtime_error("Restart coefficient mismatch");
                dump.write(reinterpret_cast<char const *>(&a[f][m][0]), bytes);
            }
    }
    auto const final = mesh.totals();
    for (std::size_t f = 0; f < final.size(); ++f) {
        // Momentum components are expressed in rotating axes.
        if (rotate && f < 3)
            continue;
        if (!(std::abs(final[f] - initial[f]) < 1.e-12))
            throw std::runtime_error("Conservation check failed");
    }
    restarted.state(0)[3][0][0] = -1.;
    try {
        restarted.advance(t + dt, 1, stepping);
        throw std::runtime_error("Nonpositive mean accepted");
    } catch (typename Mesh::Grid::InvalidMean const &) {
    }
    std::printf("%s,%d,%d,%a,%a\n", name, int(rotate), int(subcycle), t, dt);
}

}    // namespace

int main(int argc, char **argv) {
    globalOptions.amr.parallel = false;
    std::ofstream dump;
    int repeats = 0;
    if (argc == 2) {
        dump.exceptions(std::ios::badbit | std::ios::failbit);
        dump.open(argv[1], std::ios::binary);
    } else if (argc != 3 || std::string(argv[1]) != "--time" || (repeats = std::stoi(argv[2])) <= 0) {
        return 1;
    }
    for (bool rotate : {false, true})
        for (bool subcycle : {false, true}) {
            sample<amr::Hydro3D>("rk", rotate, subcycle, repeats, dump);
            sample<amr::AderHydro3D>("ader", rotate, subcycle, repeats, dump);
        }
    if (dump.is_open())
        dump.close();
}
