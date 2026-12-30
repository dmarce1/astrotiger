#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_diffusion_run.hpp"
#include "amr_gaussian_fv.hpp"
#include "amr_gaussian_moments.hpp"
#include "amr_gray_slab.hpp"
#include "amr_ratio.hpp"
#include "compton_gas.hpp"
#include "constants.hpp"
#include "gaussian_pulse.hpp"
#include "gray_exchange.hpp"
#include "gray_exchange_step.hpp"
#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "lepton_transport.hpp"
#include "m2_state.hpp"
#include "m3_state.hpp"
#include "m4_state.hpp"
#include "multigroup_dg.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "radiation_problems.hpp"
#include "radiation_spectrum.hpp"
#include "radiation_state.hpp"
#include "scattering.hpp"
#include "srhd_state.hpp"

namespace problems {
namespace {

    constexpr int width = kSlab.width;
    constexpr double dx = 1.0 / width;

    std::ofstream profile(Run const& run, std::string const& fields) {
        std::ofstream file;
        if (run.output) {
            file.exceptions(std::ios::badbit | std::ios::failbit);
            file.open(std::string(run.name) + ".csv");
            file << "x,E,F" << fields << '\n' << std::setprecision(17);
        }
        return file;
    }

    int advance(double finalTime, double maxStep, auto step) {
        maxStep *= getOptions().radiation.clightRsla;
        double time = 0;
        int steps = 0;
        while (time < finalTime) {
            double const dt = std::min(finalTime - time, maxStep);
            if (!(time + dt > time)) {
                throw std::runtime_error("Radiation time step stalled");
            }
            step(dt);
            time += dt;
            ++steps;
        }
        return steps;
    }

    void checkEnergy(double energy, double expected, double scale = 0) {
        if (!(std::abs(energy - expected) <= 1e-10 * std::max(std::abs(expected), scale))) {
            throw std::runtime_error("Radiation energy budget failed");
        }
    }

    template <template <typename, int> typename State>
    State<double, 1> isotropic(double e) {
        State<double, 1> u({e, 0, 0, 0, e / 3, 0, 0, e / 3, 0});
        if constexpr (State<double, 1>::kMomentOrder == 4) {
            radiation::setIsotropicFourth(u);
        }
        return u;
    }

    template <template <typename, int> typename State>
    constexpr int momentOrder = [] {
        if constexpr (requires { State<double, 1>::kMomentOrder; }) {
            return State<double, 1>::kMomentOrder;
        } else {
            return 1;
        }
    }();

    template <template <typename, int> typename State, int order = kPulse.order>
    void gaussian(Run const& run) {
        constexpr int rank = momentOrder<State>;
        // Isotropic initial data and stationary scattering preserve rotations
        // about x. Evolve each independent power of mu only once.
        constexpr bool axial = rank > 1;
        constexpr int energyIndex = rank > 1 ? 0 : 1, fluxIndex = 1 - energyIndex;
        constexpr double chi = kGaussianOpacities.chi;
        HyperSubgrid<double, 1, width, order, ImexTransport<order>, State> grid;
        grid.initialize([](auto const& x) {
            double const e = GaussianPulse::energy(x[0]);
            if constexpr (axial) {
                State<double, 1> u{};
                u[0] = e;
                u[2] = e / 3;
                if constexpr (rank == 4) {
                    u[4] = e / 5;
                }
                return u;
            } else {
                return State<double, 1>({0, e});
            }
        });
        auto const& u = grid.state();
        double const initial = u[energyIndex][0].sum();
        Scattering<order, 1, rank, axial> scattering;
        int const steps = advance(run.finalTime, 0.6 * dx / (2 * order - 1),
            [&](double dt) { scattering.advance(grid, dt, chi, chi * dx); });
        checkEnergy(u[energyIndex][0].sum(), initial);
        GaussianPulse const reference(run.finalTime / getOptions().radiation.clightRsla, dx);
        auto file = profile(run,
            rank == 4     ? ",Pxx,Qxxx,Rxxxx,E_telegraph,F_telegraph" :
                rank == 3 ? ",Pxx,Qxxx,E_telegraph,F_telegraph" :
                rank == 2 ? ",Pxx,E_telegraph,F_telegraph" :
                            ",E_telegraph,F_telegraph");
        double e2 = 0, f2 = 0;
        for (int i = 0; i < width; ++i) {
            double const x = (i + 0.5) * dx;
            auto const [e, f] = reference(x);
            double const energy = u[energyIndex][0][i], flux = u[fluxIndex][0][i];
            if (!(energy > 0 && std::abs(flux) <= energy)) {
                throw std::runtime_error("Invalid Gaussian pulse moments");
            }
            e2 += sqr(energy - e);
            f2 += sqr(flux - f);
            if (run.output) {
                file << x << ',' << energy << ',' << flux << ',';
                for (int degree = 2; degree <= rank; ++degree) {
                    file << u[degree][0][i] << ',';
                }
                file << e << ',' << f << '\n';
            }
        }
        if (run.output) {
            file.close();
        }
        std::printf("steps=%d telegraph_l2_E=%.12g telegraph_l2_F=%.12g\n", steps,
            std::sqrt(dx * e2), std::sqrt(dx * f2));
    }

    // A single Fourier series per contiguous run of like-sized leaves.
    // The telegraph solution is exact for P1 and a comparison for M1.
    template <class State>
    void pulseAverages(PulseMesh<State>& mesh, int n, double time, auto const& visit) {
        std::optional<GaussianPulse> reference;
        int previous = -1;
        double h = 0;
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto const& [level, box] = mesh.region(p);
            if (level != previous) {
                h = 1. / (n * amr::refinementPower(level));
                reference.emplace(time, h);
                previous = level;
            }
            forEach(box, [&](auto const& index) {
                double const x = (index[0] + .5) * h;
                visit(mesh.state(p)[box.flatten(index)], x, (*reference)(x), level, h);
            });
        }
    }

    template <class State>
    void adaptiveGaussian(Run const& run) {
        auto const& options = getOptions().amr;
        auto const mode = options.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
        PulseMesh<State> mesh(run.width, options.levels, mode, options.blockSize);
        GaussianPulse const initial(0., 1. / run.width);
        mesh.initialize([&](auto const& i) {
            return State({0., initial((i[0] + .5) / run.width)[0]});
        });
        auto const steps = evolveGaussianFV<State>(run, mesh, [](PulseMesh<State>& leaves, int n) {
            pulseAverages(leaves, n, 0., [](State& u, double, auto const& ef, int, double) {
                u = State({0., ef[0]});
            });
        });

        auto file = profile(run, ",E_telegraph,F_telegraph,level,dx");
        long double energy = 0, flux = 0;
        double e2 = 0, f2 = 0;
        double const time = run.finalTime / getOptions().radiation.clightRsla;
        pulseAverages(mesh, run.width, time,
            [&](State const& u, double x, auto const& ef, int level, double h) {
#ifndef NDEBUG
                if (!std::isfinite(u[1]) || !u.sanityCheck()) {
                    throw std::runtime_error("Invalid adaptive Gaussian pulse moments");
                }
#endif
                energy += h * u[1];
                flux += h * u[0];
                e2 += h * sqr(u[1] - ef[0]);
                f2 += h * sqr(u[0] - ef[1]);
                if (run.output) {
                    file << x << ',' << u[1] << ',' << u[0] << ',' << ef[0] << ',' << ef[1]
                         << ',' << level << ',' << h << '\n';
                }
            });
        if (run.output) file.close();
        checkEnergy(static_cast<double>(energy), GaussianPulse(0., 1.)(.5)[0]);
        // Scattering damps flux on each level's own clock. Only energy
        // is conserved for arbitrary asymmetric, subcycled layouts.
        std::printf("steps=%zu energy=%.15Lg flux=%.15Lg telegraph_l2_E=%.12g telegraph_l2_F=%.12g\n",
            steps, energy, flux, std::sqrt(e2), std::sqrt(f2));
    }

    std::vector<double> initialPairBins(Options::Radiation const& options,
        radiation::PairModel const& model) {
        if (model.gammas.empty()) {
            return {};
        }
        // The pressure calculation precedes construction of the exchange solver.
        for (double g : model.gammas) {
            if (g < 1) {
                throw std::invalid_argument("Pair Lorentz factors must be at least one");
            }
        }
        auto bins = groupValues(options.pairWeights);
        if (bins.empty()) {
            bins.resize(model.gammas.size());
            bins.front() = options.pairFraction;
            return bins;
        }
        if (bins.size() != model.gammas.size()) {
            throw std::invalid_argument("Expected one pair weight per Lorentz factor");
        }
        // Scale first so even a sum of very large finite weights is representable.
        double const peak = *std::max_element(bins.begin(), bins.end());
        if (peak == 0) {
            throw std::invalid_argument("Expected at least one positive pair weight");
        }
        double sum = 0;
        for (auto& z : bins) {
            z /= peak;
            sum += z;
        }
        for (auto& z : bins) {
            z = (z / sum) * options.pairFraction;
        }
        return bins;
    }

    template <int order, template <typename, int> typename State>
    void movingMaterial(Run const& run) {
        // One radiation subcycle with local gas exchange. No hydro fluxes.
        constexpr int n = kExchange.width;
        constexpr double spacing = 1.0 / n;
        constexpr double gamma = 5.0 / 3;
        constexpr double radiationFraction = 1.e-4, specificEnergy = .01;
        static constexpr Opacities opacity{10, 40, 30};
        double const ratio = getOptions().radiation.clightRsla;
        auto const c = getCodeConstants();
        // Keep the dimensionless slab and its gas/radiation energy ratio
        // unchanged when choosing a physical temperature. Never change global units.
        auto const& options = getOptions().radiation;
        bool const full = options.compton == radiation::Compton::full;
        bool const relativistic = full || options.compton == radiation::Compton::relativistic;
        double const velocity = full ? options.gasBeta : 0.01;
        bool const compton = options.compton != radiation::Compton::none;
        double const reference = options.gasTemperature > 0 ? options.gasTemperature :
            (relativistic ? 1.e9 : compton ? 1.e7 : std::sqrt(std::sqrt(radiationFraction / c.aR)));
        // Range-check before narrowing. With floating-point traps enabled,
        // T^4 alone can overflow even for a representable aR T^4.
        long double const t = reference;
        long double const scaled = compton || options.gasTemperature > 0 ?
            c.aR * t * t * t * t : radiationFraction;
        if (!(scaled >= std::numeric_limits<double>::min() &&
                scaled < radiationFraction * std::numeric_limits<double>::max())) {
            throw std::invalid_argument("Initial radiation temperature outside code-unit range");
        }
        double const background = static_cast<double>(scaled);
        double const rho = background / radiationFraction, heat = specificEnergy * rho;
        double const mu = reference * c.kB / ((gamma - 1) * c.amu * specificEnergy);
        radiation::PairModel const pairModel{groupValues(options.pairGammas),
            options.threePhoton ? options.threePhotonCutoff : 0., options.positronium,
            options.inverseThreePhoton, options.nonthermalCompton, options.excitedPositronium,
            options.photoionization, options.anisotropicThreePhoton, options.higherPositronium,
            options.relativisticPositronium, options.anisotropicLeptons,
            options.leptonTransport, options.leptonScattering};
        std::array<double, 4> excited{};
        if (!options.excitedFractions.empty()) {
            auto const values = groupValues(options.excitedFractions);
            if (values.size() != excited.size()) {
                throw std::invalid_argument("Expected four finite nonnegative excited Ps fractions");
            }
            std::copy(values.begin(), values.end(), excited.begin());
        }
        std::array<double, 6> third{};
        if (!options.thirdFractions.empty()) {
            auto const values = groupValues(options.thirdFractions);
            if (values.size() != third.size()) {
                throw std::invalid_argument("Expected six finite nonnegative n=3 Ps fractions");
            }
            std::copy(values.begin(), values.end(), third.begin());
        }
        std::array const bound{options.paraFraction, options.orthoFraction};
        auto const pairBins = initialPairBins(options, pairModel);
        std::array initialGas{rho * velocity, 0., 0., heat + 0.5 * rho * sqr(velocity)};
        if (full) {
            // Hold D = rho and thermal temperature fixed. Nonthermal bins
            // supply their own pressure in addition to the background gas.
            double const proper = std::sqrt(1 - sqr(velocity));
            auto const bins = pairBins.empty() ? std::span(&options.pairFraction, 1) :
                                                 std::span(pairBins);
            double const b = radiation::pairMassUnit(mu, c);
            auto mix = options.leptonTransport ? radiation::PairMaterial{} :
                radiation::pairMaterial(bins, pairModel.gammas, b, gamma);
            if (options.relativisticPositronium) {
                std::array<double, 12> atoms{};
                std::copy(bound.begin(), bound.end(), atoms.begin());
                std::copy(excited.begin(), excited.end(), atoms.begin() + 2);
                std::copy(third.begin(), third.end(), atoms.begin() + 6);
                mix.mass += b * radiation::boundMass(atoms, true);
            } else {
                mix.mass += b * (radiation::boundMass(bound) + radiation::excitedPsMass *
                    (excited[0] + excited[1] + excited[2] + excited[3]));
                for (double z : third) {
                    mix.mass += b * radiation::thirdPsMass * z;
                }
            }
            double const pressure = (gamma - 1) * proper * specificEnergy / sqr(c.c) *
                (1 + mix.thermal) + proper * mix.pressure;
            auto const fluid = SRHDState<double, 3>::fromPrimitive(
                proper * (1 + mix.mass), {velocity, 0, 0}, pressure, gamma);
            initialGas[0] = rho * c.c * fluid.getMomentum(0);
            initialGas[3] = rho * sqr(c.c) * (fluid.getEnergy() + mix.mass);
            if (options.leptonTransport) {
                for (std::size_t k = 0; k < bins.size(); ++k) {
                    double const g = pairModel.gammas[k];
                    double const unit = 2 * b * rho * c.c * bins[k];
                    initialGas[0] += unit * radiation::leptons::momentum(g) * options.leptonFlux;
                    initialGas[3] += unit * g * c.c;
                }
            }
        }
        auto const energy = [background](double x) {
            return background * (1 + 0.25 * std::cos(2 * std::numbers::pi * x));
        };
        constexpr int rank = momentOrder<State>;
        bool const grouped = getOptions().radiation.grouped();
        Spectrum const spectrum = grouped ? Spectrum(options, reference, background) : Spectrum{};
        std::string fields = rank == 4 ? ",Pxx,Qxxx,Rxxxx,gas_energy,gas_momentum" :
            rank == 3 ? ",Pxx,Qxxx,gas_energy,gas_momentum" : ",Pxx,gas_energy,gas_momentum";
        if (grouped) {
            if (options.pairs) {
                fields += ",pair_fraction";
                std::printf("radiation.pairs=true radiation.pairFraction=%.15g\n", options.pairFraction);
                if (options.positronium) {
                    fields += ",ps_para,ps_ortho";
                    std::printf("radiation.positronium=true radiation.paraFraction=%.15g "
                                "radiation.orthoFraction=%.15g\n", bound[0], bound[1]);
                }
                if (options.excitedPositronium) {
                    fields += ",ps_2s_para,ps_2s_ortho,ps_2p_para,ps_2p_ortho";
                    std::printf("radiation.excitedPositronium=true radiation.excitedFractions="
                                "%.15g,%.15g,%.15g,%.15g\n", excited[0], excited[1], excited[2], excited[3]);
                }
                if (options.higherPositronium) {
                    fields += ",ps_3s_para,ps_3s_ortho,ps_3p_para,ps_3p_ortho,ps_3d_para,ps_3d_ortho";
                    std::printf("radiation.higherPositronium=true radiation.thirdFractions="
                                "%.15g,%.15g,%.15g,%.15g,%.15g,%.15g\n",
                        third[0], third[1], third[2], third[3], third[4], third[5]);
                }
                if (options.relativisticPositronium) {
                    std::printf("radiation.relativisticPositronium=true\n");
                }
                if (options.anisotropicLeptons) {
                    std::printf("radiation.anisotropicLeptons=true\n");
                }
                if (options.photoionization) {
                    std::printf("radiation.photoionization=true\n");
                }
                if (options.anisotropicThreePhoton) {
                    std::printf("radiation.anisotropicThreePhoton=true\n");
                }
                if (options.nonthermalCompton) {
                    std::printf("radiation.nonthermalCompton=true\n");
                }
                if (options.inverseThreePhoton) {
                    std::printf("radiation.inverseThreePhoton=true\n");
                }
                if (options.threePhoton) {
                    std::printf("radiation.threePhoton=true radiation.threePhotonCutoff=%.15g\n",
                        pairModel.cutoff);
                }
                if (!pairBins.empty()) {
                    std::printf("radiation.pairGammas=%s\n", options.pairGammas.c_str());
                    for (std::size_t k = 0; k < pairBins.size(); ++k) {
                        fields += ",pair_z" + std::to_string(k);
                    }
                    if (options.leptonTransport) {
                        std::printf("radiation.leptonTransport=true radiation.leptonFlux=%.15g "
                                    "radiation.leptonScattering=%.15g\n",
                            options.leptonFlux, options.leptonScattering);
                        for (std::size_t k = 0; k < pairBins.size(); ++k) {
                            for (char d : {'x', 'y', 'z'}) {
                                fields += std::string(",pair_h") + d + std::to_string(k);
                            }
                            constexpr std::array names{"pxx", "qxxx", "rxxxx"};
                            for (int j = 2; j <= rank; ++j) {
                                fields += std::string(",pair_") + names[j - 2] + std::to_string(k);
                            }
                        }
                    }
                }
            }
            std::printf("radiation_groups=%zu\n", spectrum.bands.size());
            if (spectrum.bands.size() > 1) {
                std::printf("radiation.redistribution=%s\n",
                    full ? "lorentz" : options.redistribution.c_str());
                if (compton || options.gasTemperature > 0) {
                    std::printf("radiation.compton=%s radiation.gasTemperature=%.15g\n",
                        full ? "full" : relativistic ? "relativistic" : compton ? "true" : "false",
                        reference);
                    if (full) {
                        std::printf("radiation.gasBeta=%.15g\n", velocity);
                    }
                }
            }
            for (std::size_t g = 0; g < spectrum.bands.size(); ++g) {
                std::string const suffix = "_g" + std::to_string(g);
                fields += ",E" + suffix + ",F" + suffix + ",Pxx" + suffix;
                if constexpr (rank >= 3) {
                    fields += ",Qxxx" + suffix;
                }
                if constexpr (rank == 4) {
                    fields += ",Rxxxx" + suffix;
                }
            }
        }
        std::ofstream file;
        double total = 0, momentum = 0;
        auto const record = [&](int i, double e, double f, double p, double eg, double mx,
                                double q = 0, double r = 0) {
            momentum += spacing * (mx + ratio * f / c.c);
            total += spacing * (eg + ratio * e);
            if (run.output) {
                // Preserve an earlier profile if setup or evolution fails.
                if (i == 0) {
                    file = profile(run, fields);
                }
                file << (i + 0.5) * spacing << ',' << e << ',' << f << ',' << p << ',';
                if constexpr (rank >= 3) {
                    file << q << ',';
                }
                if constexpr (rank == 4) {
                    file << r << ',';
                }
                file << eg << ',' << mx;
                if (!grouped) {
                    file << '\n';
                }
            }
        };
        int steps;
        if (grouped) {
            auto const recordGroups = [&](int i, auto const& exchange, auto const& sample) {
                std::array<double, 5> sum{};
                for (std::size_t g = 0; g < spectrum.bands.size(); ++g) {
                    auto const values = sample(g);
                    for (int f = 0; f < 5; ++f) {
                        sum[f] += values[f];
                    }
                }
                record(i, sum[0], sum[1], sum[2], exchange.gas[3][0][i], exchange.gas[0][0][i],
                    sum[3], sum[4]);
                if (run.output) {
                    if (options.pairs) {
                        file << ',' << exchange.pairFraction(i);
                        if (options.positronium) {
                            for (auto k = pairModel.freeBins(); k < pairModel.counts(); ++k) {
                                file << ',' << exchange.pairBin(i, k);
                            }
                        }
                        for (std::size_t k = 0; k < pairBins.size(); ++k) {
                            file << ',' << exchange.pairBin(i, k);
                        }
                        if (options.leptonTransport) {
                            for (std::size_t k = 0; k < pairBins.size(); ++k) {
                                for (int d = 0; d < 3; ++d) {
                                    file << ',' << exchange.pairFlux(i, k, d);
                                }
                                for (int j = 2; j <= rank; ++j) {
                                    file << ',' << exchange.pairMoment(i, k, j * j);
                                }
                            }
                        }
                    }
                    for (std::size_t g = 0; g < spectrum.bands.size(); ++g) {
                        auto const values = sample(g);
                        for (int f = 0; f < std::max(3, rank + 1); ++f) {
                            file << ',' << values[f];
                        }
                    }
                    file << '\n';
                }
            };
            using Grid = HyperSubgrid<double, 1, n, order, ImexTransport<order>, State>;
            std::vector<Grid> grids(spectrum.bands.size());
            for (std::size_t g = 0; g < grids.size(); ++g) {
                grids[g].initialize([&](auto const& x) {
                    double const e = energy(x[0]) * spectrum.fractions[g];
                    if constexpr (rank == 1) {
                        return State<double, 1>({0, e});
                    } else {
                        return isotropic<State>(e);
                    }
                });
            }
            auto const mode = options.redistribution == "none" ? radiation::Redistribution::none :
                                                                 radiation::Redistribution::doppler;
            MultigroupDG<order, 1, rank> exchange(n, initialGas, spectrum.bands, mode,
                options.compton, options.pairs ? std::optional{options.pairFraction} : std::nullopt,
                pairModel, pairBins, bound, excited, third, options.leptonFlux);
            constexpr double cfl = rank == 1 && order == 1 ? 0.8 : 0.6;
            steps = advance(run.finalTime, cfl * spacing / (2 * order - 1),
                [&](double dt) { exchange.advance(grids, dt, rho, mu, gamma, ratio, spacing); });
            for (int i = 0; i < n; ++i) {
                recordGroups(i, exchange, [&](std::size_t g) {
                    auto const& u = grids[g].state();
                    if constexpr (rank == 1) {
                        State<double, 1> const mean({u[0][0][i], u[1][0][i]});
                        return std::array{mean[1], mean[0], mean.flux(0)[0], 0., 0.};
                    } else {
                        return std::array{u[0][0][i], u[1][0][i], u[4][0][i],
                            rank >= 3 ? u[9][0][i] : 0., rank == 4 ? u[16][0][i] : 0.};
                    }
                });
            }
        } else if constexpr (rank > 1) {
            HyperSubgrid<double, 1, n, order, ImexTransport<order>, State> grid;
            grid.initialize([&](auto const& x) { return isotropic<State>(energy(x[0])); });
            GrayExchange<order, 1, rank> exchange;
            exchange.initialize(n, initialGas);
            steps = advance(run.finalTime, 0.6 * spacing / (2 * order - 1), [&](double dt) {
                exchange.advance(grid, dt, rho, mu, opacity, gamma, ratio, opacity.chi * spacing);
            });
            auto const& u = grid.state();
            for (int i = 0; i < n; ++i) {
                record(i, u[0][0][i], u[1][0][i], u[4][0][i], exchange.gas[3][0][i],
                    exchange.gas[0][0][i], rank >= 3 ? u[9][0][i] : 0,
                    rank == 4 ? u[16][0][i] : 0);
            }
        } else {
            std::array<State<double, 3>, n> old, next;
            std::array<std::array<double, 4>, n> gas;
            gas.fill(initialGas);
            for (int i = 0; i < n; ++i) {
                old[i] = State<double, 3>({0, 0, 0, energy((i + 0.5) * spacing)});
            }
            auto* current = &old;
            auto* result = &next;
            steps = advance(run.finalTime, 0.8 * spacing, [&](double dt) {
                auto const& u = *current;
                auto& v = *result;
                auto const face = [&](int i, int j) {
                    return solveRiemannProblem(u[i], u[j], 0, opacity.chi * spacing);
                };
                radiation::detail::M1Step const exchange(rho, mu, opacity, gamma, dt,
                    getOptions().radiation.clightRsla);
                auto const periodic = face(n - 1, 0);
                auto left = periodic;
                for (int i = 0; i < n; ++i) {
                    auto const right = i + 1 == n ? periodic : face(i, i + 1);
                    v[i] = u[i] + (dt / (ratio * spacing)) * (left - right);
                    exchange.solve(v[i], gas[i], nullptr);
                    left = right;
                }
                std::swap(current, result);
            });
            for (int i = 0; i < n; ++i) {
                auto const& u = (*current)[i];
                record(i, u[3], u[0], u.flux(0)[0], gas[i][3], gas[i][0]);
            }
        }
        if (run.output) {
            file.close();
        }
        checkEnergy(total, initialGas[3] + ratio * background);
        checkEnergy(momentum, initialGas[0], full ? ratio * background / c.c : 0.);
        std::printf("steps=%d radiation.clightRsla=%g energy=%.15g momentum=%.15g\n", steps, ratio,
            total, momentum);
    }

}    // namespace

void runRadiationM1(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        gray_slab::adaptive(run, 1, profile);
        return;
    }
    constexpr std::array solve{movingMaterial<1, RadiationState>, movingMaterial<2, RadiationState>,
        movingMaterial<3, RadiationState>, movingMaterial<4, RadiationState>};
    solve.at(run.order - 1)(run);
}

void runRadiationM2(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        gray_slab::adaptive(run, 2, profile);
        return;
    }
    constexpr std::array solve{movingMaterial<1, M2State>, movingMaterial<2, M2State>,
        movingMaterial<3, M2State>, movingMaterial<4, M2State>};
    solve.at(run.order - 1)(run);
}

void runRadiationM3(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        gray_slab::adaptive(run, 3, profile);
        return;
    }
    constexpr std::array solve{movingMaterial<1, M3State>, movingMaterial<2, M3State>,
        movingMaterial<3, M3State>, movingMaterial<4, M3State>};
    solve.at(run.order - 1)(run);
}

void runRadiationM4(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        gray_slab::adaptive(run, 4, profile);
        return;
    }
    constexpr std::array solve{movingMaterial<1, M4State>, movingMaterial<2, M4State>,
        movingMaterial<3, M4State>, movingMaterial<4, M4State>};
    solve.at(run.order - 1)(run);
}

void runGaussian(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        adaptiveGaussian<P1State<double, 1>>(run);
        return;
    }
    gaussian<P1State>(run);
}

void runGaussianM1(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        adaptiveGaussian<Moments>(run);
        return;
    }
    gaussian<RadiationState>(run);
}

void runGaussianM2(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        moment_pulse::adaptive(run, 2, profile);
        return;
    }
    constexpr std::array solve{
        gaussian<AxialM2State, 1>, gaussian<AxialM2State, 2>,
        gaussian<AxialM2State, 3>, gaussian<AxialM2State, 4>};
    solve.at(run.order - 1)(run);
}

void runGaussianM3(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        moment_pulse::adaptive(run, 3, profile);
        return;
    }
    constexpr std::array solve{
        gaussian<AxialM3State, 1>, gaussian<AxialM3State, 2>,
        gaussian<AxialM3State, 3>, gaussian<AxialM3State, 4>};
    solve.at(run.order - 1)(run);
}

void runGaussianM4(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        moment_pulse::adaptive(run, 4, profile);
        return;
    }
    constexpr std::array solve{
        gaussian<AxialM4State, 1>, gaussian<AxialM4State, 2>,
        gaussian<AxialM4State, 3>, gaussian<AxialM4State, 4>};
    solve.at(run.order - 1)(run);
}

void runFront(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        runPeriodicRadiation(run);
        return;
    }
    HyperSubgrid<double, 1, width, 1, ImexTransport<1>, RadiationState> grid;
    double const hot = getCodeConstants().aR * sqr(sqr(5000.0));
    grid.initialize([hot](auto const& x) { return radiationFront(x[0], hot); });
    auto const& u = grid.state();
    double const initial = u[1][0].sum();
    Scattering<1, 1> transport;
    int const steps =
        advance(run.finalTime, 0.4 * dx, [&](double dt) { transport.advance(grid, dt, 0, 0); });
    checkEnergy(u[1][0].sum(), initial);
    checkEnergy(u[0][0].sum(), 0.45 * width * hot);
    auto file = profile(run, "");
    for (int i = 0; i < width; ++i) {
        double const energy = u[1][0][i], flux = u[0][0][i];
        if (!(energy > 0 && std::abs(flux) <= energy)) {
            throw std::runtime_error("Invalid M1 front moments");
        }
        if (run.output) {
            file << (i + 0.5) * dx << ',' << energy << ',' << flux << '\n';
        }
    }
    if (run.output) {
        file.close();
    }
    std::printf(
        "steps=%d energy=%.15g flux=%.15g\n", steps, dx * u[1][0].sum(), dx * u[0][0].sum());
}

namespace marshak_fv {
    void adaptive(Run const& run, int degree);
}

void runMarshak(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        marshak_fv::adaptive(run, 1);
        return;
    }
    constexpr double cold = 1e-12;
    std::array<Moments, width> radiation;
    std::array<double, width> material;
    radiation.fill(Moments({0, cold}));
    material.fill(cold);
    double injected = 0;
    double const ratio = getOptions().radiation.clightRsla;
    int const steps = advance(run.finalTime, 0.4 * dx, [&](double dt) {
        // First-order HLL with physical end faces. Carry the shared face forward
        // so the old cell can be overwritten immediately after its last use.
        auto left = marshakFlux(radiation.front(), -1, 4);
        auto const right = marshakFlux(radiation.back(), 1, cold);
        injected += dt * (left[1] - right[1]);
        for (int i = 0; i < width; ++i) {
            auto& u = radiation[i];
            auto const face = i + 1 == width ?
                right :
                solveRiemannProblem(u, radiation[i + 1], 0, kMarshakOpacities.chi * dx);
            for (int f = 0; f < 2; ++f) {
                u[f] += (dt / (ratio * dx)) * (left[f] - face[f]);
            }
            marshakExchange(u, material[i], dt);
            if (!(u.sanityCheck() && material[i] > 0)) {
                throw std::runtime_error("Invalid Marshak state");
            }
            left = face;
        }
    });

    auto file = profile(run, ",material");
    double total = 0;
    for (int i = 0; i < width; ++i) {
        auto const& u = radiation[i];
        total += dx * (ratio * u[1] + material[i]);
        if (run.output) {
            file << (i + 0.5) * dx << ',' << u[1] << ',' << u[0] << ',' << material[i] << '\n';
        }
    }
    if (run.output) {
        file.close();
    }
    checkEnergy(total, (1 + ratio) * cold + injected);
    std::printf(
        "steps=%d energy=%.15g net_incident=%.15g material_left=%.15g material_right=%.15g\n",
        steps, total, injected, material.front(), material.back());
}

void runDiffusion(Run const& run) {
    if (getOptions().amr.levels || getOptions().amr.layout == "octree")
        return amr_diffusion::launch(run);
    constexpr int n = kDiffusion.width, order = kDiffusion.order;
    constexpr double tau = 1e4;
    HyperSubgrid<double, 3, n, order, ImexTransport<order>, RadiationState> grid;
    diffusion::initialize(grid, n * tau);
    if (run.output) {
        grid.output(run.name.data(), 0, 0);
    }
    Scattering<order, 3> scattering;
    constexpr double maxStep = 0.8 / (std::numbers::sqrt3 * n * (2 * order - 1));
    int const steps = [&] {
#ifdef OCTOII_CUDA
        double const ratio = getOptions().radiation.clightRsla;
        if (run.finalTime > 0 && std::isfinite(run.finalTime) && ratio >= 1 &&
            std::isfinite(ratio) && astro_cuda::enabled(n * n * n)) {
            // Use the same rounded sequence, including the shortened final
            // step. There is no output or external source between steps.
            double first = 0, last = 0;
            int const count = advance(run.finalTime, maxStep, [&](double dt) {
                if (!first) {
                    first = dt;
                }
                last = dt;
            });
            if (last / ratio > 0 &&
                grid.tryCudaScattering(first / ratio, n * tau, tau, count, last / ratio)) {
                return count;
            }
        }
#endif
        return advance(run.finalTime, maxStep,
            [&](double dt) { scattering.advance(grid, dt, n * tau, tau); });
    }();
    auto const& energy = grid.state()[3][0];
    checkEnergy(energy.sum(), n * n * n);
    if (run.output) {
        grid.output(run.name.data(), steps, run.finalTime);
    }
    std::printf("steps=%d tau=%g energy_min=%.15g energy_max=%.15g\n", steps, tau, energy.min(),
        energy.max());
}

}    // namespace problems
