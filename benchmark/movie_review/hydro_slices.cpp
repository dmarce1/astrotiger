// Record only the movie planes from the same finite-volume update as the CLI.
#include <bit>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "literature_hydro_fv.hpp"

using namespace problems::literature_hydro;

template <class State>
void record(std::string const &name, Domain const &d, double end, int frames) {
    static_assert(std::endian::native == std::endian::little);
    Grid<State> grid(d);
    bool const velocity = d.name == "kelvin_helmholtz";
    auto const plane = size_t(d.nx) * d.ny;
    std::vector<float> data(plane * (velocity ? 2 : 1));
    double t = 0;
    size_t step = 0;
    int frame = 0;
    double initialMass = 0, initialEnergy = 0;
    while (true) {
        if (t >= end * frame / frames || t >= end) {
            double mass = 0, energy = 0;
            for (auto const &s : grid.cells) {
                mass += s.getDensity();
                energy += s.getEnergy();
            }
            mass *= d.volume();
            energy *= d.volume();
            if (!frame) {
                initialMass = mass;
                initialEnergy = energy;
            }
            double const dm = mass - initialMass - grid.balance.mass;
            double const de = energy - initialEnergy - grid.balance.energy - grid.balance.work;
            if (!(std::abs(dm) < 1e-8 && std::abs(de) < 1e-8)) {
                throw std::runtime_error("Hydro movie failed mass or energy budget");
            }
            for (size_t p = 0; p < plane; ++p) {
                auto const &s = grid.cells[p + (d.nz / 2) * plane];
                data[p] = s.getDensity();
                if (velocity) {
                    data[plane + p] = s[1] / s.getDensity();
                }
            }
            std::ofstream out;
            out.exceptions(std::ios::failbit | std::ios::badbit);
            out.open(name + "." + std::to_string(step) + ".xy.bin", std::ios::binary);
            out.write(reinterpret_cast<char const *>(&t), sizeof(t));
            out.write(reinterpret_cast<char const *>(data.data()), data.size() * sizeof(float));
            out.close();
            std::printf("%s %dx%dx%d step=%zu t=%.15g mass=%.12g dm=%.4g de=%.4g\n",
                name.c_str(), d.nx, d.ny, d.nz, step, t, mass, dm, de);
            std::fflush(stdout);
            ++frame;
        }
        if (t >= end) {
            break;
        }
        double const dt = grid.advance(t, end - t, 2);
        t = dt >= end - t ? end : t + dt;
        ++step;
    }
}

int main(int argc, char **argv) {
    std::string const name = argc == 2 ? argv[1] : "";
    if (name == "noh_corner") {
        record<Monatomic>(name, Domain(name, 144), 2.4, 120);
    } else if (name == "noh_3d") {
        record<VolumeMonatomic>(name, Domain(name, 64), 0.6, 80);
    } else if (name == "kelvin_helmholtz_3d") {
        record<VolumeMonatomic>(name, Domain(name, 250, 40), 1.5, 120);
    } else if (name == "rayleigh_taylor_3d") {
        record<VolumeMonatomic>(name, Domain(name, 250, 40, 5), 5, 160);
    } else {
        std::fprintf(stderr, "Choose noh_corner, noh_3d, kelvin_helmholtz_3d or rayleigh_taylor_3d\n");
        return 2;
    }
}
