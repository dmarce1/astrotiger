// Shared serial and patch-owner initial data.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#ifdef OCTOII_HELMHOLTZ
#include "helmholtz_state.hpp"
#endif
#include "hydro_problems.hpp"
#include "euler_state.hpp"
#include "options.hpp"
#include "species.hpp"
#include "srhd_problems.hpp"
#include "volume_hydro.hpp"

namespace problems {

inline std::optional<int> volumeWave(std::string_view name) {
    if (name == "acoustic_left_3d") return -1;
    if (name == "acoustic_right_3d") return 1;
    if (name == "acoustic_standing_3d") return 0;
    return std::nullopt;
}

inline void initializeSpecies(auto& grid) {
    auto const& o = getOptions();
    if (o.abel.hydro) {
        grid.initializeSpecies(o.hydro.species, [&](auto const&, std::span<double> x) {
            std::ranges::copy(o.abel.initial, x.begin());
        });
    } else if (o.starFormation.ionizationChemistry) {
        auto const &s = o.starFormation;
        grid.initializeSpecies(o.hydro.species, [&](auto const&, std::span<double> x) {
            std::ranges::fill(x, 0.);
            double const hydrogen = 1 - s.heliumFraction;
            x[0] = hydrogen * (1 - s.initialIonizedFraction);
            x[1] = hydrogen * s.initialIonizedFraction;
            if (s.heliumFraction) x[2] = s.heliumFraction;
        });
    } else if (o.hydro.species && !o.hydro.localPlasma()) {
        grid.initializeSpecies(o.hydro.species);
    }
}

template <class Grid>
inline void initializeEuler(Grid &grid, std::string_view name, int width) {
    // Resident meshes expose State directly. Uniform HyperSubgrid has State<T>.
    if constexpr (requires { requires std::is_same_v<typename Grid::State, literature_hydro::Air>; }) {
        using State = literature_hydro::Air;
        if (name == "isentropic_vortex") {
            // Zhao, Pan & Wang (2017), §4.1. Project point values on [0,10]^2.
            grid.initialize([](auto const &q) {
                double const x = 10 * q[0] - 5, y = 10 * q[1] - 5;
                double const w = 5 / (2 * std::numbers::pi) * std::exp(0.5 * (1 - x * x - y * y));
                double const T = 1 - State::kGammaMinusOne * w * w / (2 * State::kGamma);
                double const rho = std::pow(T, State::kInverseGammaMinusOne);
                return literature_hydro::gas<State>(rho, 1 - w * y, 1 + w * x, rho * T);
            });
        } else if (name == "advected_square" || name == "advected_square_slow") {
            // Hopkins (2015), §4.2.2, Fig. 3 and the slower literature_hydro variant.
            bool const slow = name == "advected_square_slow";
            auto const state = [slow](double rho) {
                return literature_hydro::gas<State>(rho, slow ? 1. : 142.3, slow ? -1. : -31.4, 2.5);
            };
            grid.initialize([inner = state(4), outer = state(1)](auto const &q) {
                return std::abs(q[0] - 0.5) < 0.25 && std::abs(q[1] - 0.5) < 0.25 ? inner : outer;
            });
        } else {
            throw std::invalid_argument("No 2D air initial data for " + std::string(name));
        }
    } else if (name == "advected_square" || name == "advected_square_slow" || name == "isentropic_vortex") {
        throw std::invalid_argument("Planar advection requires the gamma=1.4 air model");
    } else if (name == "sedov") {
        grid.initialize([&](auto const& x) { return sedov(x, width); });
    } else if (name == "kelvin_helmholtz") {
        grid.initialize(kelvinHelmholtz);
    } else if (name == "gresho") {
        grid.initialize(gresho);
    } else {
        grid.initialize(initSodShockTube<double, 2>);
    }
}

inline void initializeSrhd(auto &grid, std::string_view name, int width) {
    if (name == "sedov") {
        grid.initialize([&](auto const &x) { return srhdSedov(x, width); });
    } else if (name == "kelvin_helmholtz") {
        grid.initialize(srhdKelvinHelmholtz);
    } else if (name == "gresho") {
        grid.initialize(srhdGresho);
    } else if (name == "sod") {
        grid.initialize(srhdSod);
    } else {
        throw std::invalid_argument("No SRHD initial data for " + std::string(name));
    }
}

template <typename Mesh>
void initializeVolume(Mesh &grid, std::string_view name, int width) {
    using State = typename Mesh::State;
    if (name == "sod_3d") {
        auto const left = State::fromPrimitive(1, {}, 1);
        auto const right = State::fromPrimitive(0.125, {}, 0.1);
        grid.initialize([&](auto const &x) { return x[0] < 0.25 || x[0] > 0.75 ? left : right; });
    } else {
        auto const ambient = State::fromPrimitive(1, {}, 1.e-4);
        auto hot = ambient;
        hot.back() += 0.125 * width * width * width;
        grid.initialize([&](auto const &x) {
            return std::ranges::all_of(x, [&](double r) {
                return std::abs(r - 0.5) * width < 1;
            }) ? hot : ambient;
        });
    }
}

#ifdef OCTOII_HELMHOLTZ
void reportHelmholtz();

template <int D>
void initializeHelmholtz(auto &grid, std::string_view name, int width) {
    auto const &h = getOptions().hydro;
    // The initial tracers are exact band averages. A stripe can be narrower
    // than a cell. Use the same overlaps for the initial pressure inversion.
    using Fluid = HelmholtzState<double, D>;
    bool striped = h.localPlasma();
#ifdef OCTOII_REACTIVE_HYDRO
    // A uniform fuel needs only one composition and pressure inversion
    // per primitive state, independent of the number of grid cells.
    striped = striped && !getOptions().burn.hydro;
#endif
    int const count = striped ? width : 1;
    std::vector<stellar_eos::PlasmaSamples<double, 1>> samples(count);
    std::vector<double> x(h.localPlasma() ? h.species : 0);
    for (int i = 0; i < count; ++i) {
        if (h.localPlasma()) {
            std::ranges::fill(x, 0.);
#ifdef OCTOII_REACTIVE_HYDRO
            nuclear::initializeMixture(i, count, x);
#else
            species::bands(i, count, x);
#endif
        }
        samples[i] = stellar_eos::projectPlasma<double, 1>(
            [&](int s) { return std::array{x[s]}; });
    }
    auto const plasma = [&](int i) { return samples[i][0]; };
    auto const stripe = [count](auto const& x) { return std::min(count - 1, int(x[0] * count)); };
    if (name == "sod" || name == "sod_3d") {
        std::vector<std::array<Fluid, 2>> states(count);
        for (int i = 0; i < count; ++i) {
            states[i] = {Fluid::fromPrimitive(1, {}, 1, plasma(i)),
                Fluid::fromPrimitive(0.125, {}, 0.1, plasma(i))};
        }
        grid.initialize([&](auto const& x) {
            return states[stripe(x)][x[0] >= 0.25 && x[0] <= 0.75];
        });
    } else if (name == "sedov" || name == "sedov_3d") {
        std::vector<Fluid> ambient(count);
        for (int i = 0; i < count; ++i)
            ambient[i] = Fluid::fromPrimitive(1, {}, 1e-4, plasma(i));
        grid.initialize([&](auto const& x) {
            auto state = ambient[stripe(x)];
            if (std::ranges::all_of(x, [&](double r) { return std::abs(r - 0.5) * width < 1; }))
                state.back() += D == 2 ? 0.25 * width * width :
                                        0.125 * width * width * width;
            return state;
        });
    } else if constexpr (D == 2) {
        grid.initialize([&](auto const& x) {
            auto const make = [&](double rho, double vx, double vy, double p) {
                return Fluid::fromPrimitive(rho, {vx, vy}, p, plasma(stripe(x)));
            };
            if (name == "kelvin_helmholtz")
                return kelvinHelmholtzProfile(x, make);
            if (name == "gresho")
                return greshoProfile(x, make);
            throw std::invalid_argument("No Helmholtz initial data for " + std::string(name));
        });
    }
}
#endif

template <typename Mesh>
void initializePatchGas(Mesh &mesh, std::string_view name) {
    int const width = mesh.baseWidth();
    if (name == "blast") name = "sedov";
    if (name == "blast_3d") name = "sedov_3d";
#ifdef OCTOII_HELMHOLTZ
    if constexpr (Mesh::isHelmholtz) {
        initializeHelmholtz<Mesh::dimensions>(mesh, name, width);
    } else
#endif
    if constexpr (Mesh::isSrhd) {
        if constexpr (Mesh::dimensions == 2) initializeSrhd(mesh, name, width);
        else initializeVolume(mesh, name, width);
    } else if constexpr (Mesh::dimensions == 2) {
        initializeEuler(mesh, name, width);
    } else {
        using State = typename Mesh::State;
        if constexpr (std::is_same_v<State, literature_hydro::VolumeAir>) {
            if (name == "isentropic_vortex_3d") {
                mesh.initialize([](auto const &q) {
                    return literature_hydro::tiltedVortex<State>(false, 10 * q[0], 10 * q[1], 10 * q[2], 0.);
                });
            } else if (name == "advected_square_3d" || name == "advected_square_slow_3d") {
                if (width % 4)
                    throw std::invalid_argument("Advected cube needs a width divisible by four");
                bool const slow = name == "advected_square_slow_3d";
                auto const state = [slow](double rho) {
                    return literature_hydro::gas<State>(rho, slow ? 1 : 142.3, slow ? -1 : -31.4, 2.5, 1);
                };
                auto const inside = state(4), outside = state(1);
                mesh.initialize([&](auto const &q) {
                    return std::ranges::all_of(q, [](double x) { return x > 0.25 && x < 0.75; })
                        ? inside : outside;
                });
            } else {
                throw std::invalid_argument("No 3D air initial data for " + std::string(name));
            }
        } else if (name == "sedov_3d") {
            mesh.initialize([&](auto const &x) { return sedov3D(x, width); });
        } else if (name == "sod_3d") {
            mesh.initialize(initSodShockTube<double, 3>);
        } else if (auto const wave = volumeWave(name)) {
            // q = X / sqrt(3), so the physical phase coordinate is sum(q).
            double const drift = *wave == 0 ? -1 : 0;
            double const sign = *wave < 0 ? -1 : 1;
            mesh.initialize([=](auto const &q) {
                double const s = q[0] + q[1] + q[2];
                double const delta = 1.e-6 * std::sin(2 * std::numbers::pi * s);
                double const u = (drift + sign * delta) / std::numbers::sqrt3;
                return literature_hydro::gas<State>(1 + delta, u, u, 0.6 + delta, u);
            });
        } else if (name == "kelvin_helmholtz_3d") {
            // Sample the FV profile at the DG projection nodes, before averaging.
            mesh.initialize([](auto const &x) {
                return kelvinHelmholtzProfile({x[0], x[1]}, [&](double rho, double u, double v, double p) {
                    return literature_hydro::gas<State>(rho, u, v * std::cos(2 * std::numbers::pi * x[2]), p);
                });
            });
        } else if (name == "gresho_3d") {
            mesh.initialize([](auto const &x) {
                return literature_hydro::tiltedVortex<State>(true, x[0], x[1], x[2], 0.);
            });
        } else {
            throw std::invalid_argument("No 3D Euler initial data for " + std::string(name));
        }
    }
    initializeSpecies(mesh);
}

}    // namespace problems
