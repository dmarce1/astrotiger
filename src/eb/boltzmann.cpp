/*
CosmicTiger - A cosmological N-Body code
Copyright (C) 2021  Dominic C. Marcello

Distributed under the Boost Software License, Version 1.0.
See LICENSE_1_0.txt or https://www.boost.org/LICENSE_1_0.txt.
*/

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "boltzmann.hpp"
#include "solve.hpp"

namespace cosmology {
namespace eb_detail {

    // Ma & Bertschinger (1995), synchronous gauge, x=ln(a). The photon/baryon velocities are
    // represented by their combined momentum and slip, avoiding subtraction of
    // enormous Thomson drag coefficients in the tight-coupling limit.
    enum Field {
        HPrime,
        DeltaCdm,
        DeltaBaryon,
        Velocity,
        DeltaPhoton,
        Slip,
        PhotonQuadrupole,
        Polarization0,
        Polarization1,
        Polarization2,
        DeltaNeutrino,
        VelocityNeutrino,
        NeutrinoQuadrupole,
        ScaledCurvature,
        CoreSize
    };

    using CoreMatrix = Matrix<CoreSize>;
    constexpr std::array<int, 3> kQuadrupoles = {
        PhotonQuadrupole, Polarization2, NeutrinoQuadrupole};

    struct LinearState {
        std::vector<double> values;
        double tau = 0.0;

        explicit LinearState(std::size_t size)
          : values(size) {}
    };

    struct Background {
        double expansion;
        double eps;
        double cdm;
        double baryon;
        double photon;
        double neutrino;
        double soundSpeed2;
        double opacity;
        double baryonWeight;
        double photonWeight;
        double drag;
        double metricFriction;
    };

    class BoltzmannIntegrator {
        BoltzmannBackground const& universe_;
        double k_;
        BoltzmannSolverOptions options_;
        int tailSize_;
        int species_;
        std::size_t accepted_ = 0;
        std::size_t rejected_ = 0;

        // Per-mode workspace, reused for all stages and rejected attempts.
        LinearState first, second;
        std::vector<double> recurrence;

        /// Map a species and multipole ell >= 3 into the hierarchy-tail storage.
        std::size_t tailIndex(int species, int ell) const {
            return CoreSize + species * tailSize_ + ell - 3;
        }

        /// Evaluate expansion, density fractions, sound speed, and collision coefficients
        /// at logarithmic scale.
        Background background(double logScale) const {
            double const a = std::exp(logScale);
            double const matter = universe_.params.omegaC + universe_.params.omegaB;
            double const radiation = universe_.omegaGam + universe_.omegaNu;
            Background bg{};
            bg.expansion = a * universe_.hubble(a);
            bg.eps = k_ / bg.expansion;
            double const lambda = 1.0 - matter - radiation;
            double const matterDenominator = radiation / a + matter + a * a * a * lambda;
            double const radiationDenominator = radiation + a * matter + a * a * a * a * lambda;
            bg.cdm = universe_.params.omegaC / matterDenominator;
            bg.baryon = universe_.params.omegaB / matterDenominator;
            bg.photon = universe_.omegaGam / radiationDenominator;
            bg.neutrino = universe_.omegaNu / radiationDenominator;
            auto const thermal = universe_.thermal(logScale);
            bg.soundSpeed2 = thermal.soundSpeed2;
            bg.opacity = thermal.opacity;
            double const ratio = 4.0 * universe_.omegaGam / (3.0 * universe_.params.omegaB * a);
            bg.baryonWeight = 1.0 / (1.0 + ratio);
            bg.photonWeight = ratio / (1.0 + ratio);
            bg.drag = (1.0 + ratio) * bg.opacity;
            bg.metricFriction = 0.5 * (bg.cdm + bg.baryon) +
                2.0 * (1.0 - bg.cdm - bg.baryon - bg.photon - bg.neutrino);
            if (!(bg.opacity >= 0.0) || !(bg.soundSpeed2 >= 0.0) ||
#ifndef NDEBUG
                !std::isfinite(bg.opacity) ||
#endif
                !std::isfinite(bg.soundSpeed2) || !std::isfinite(bg.expansion) ||
                !(bg.expansion > 0.0) || !std::isfinite(bg.eps) || !std::isfinite(bg.drag)) {
                throw std::runtime_error("Invalid Boltzmann background coefficient");
            }
            return bg;
        }

        /// Evaluate the metric eta derivative from the coupled fluid velocities and
        /// background fractions.
        double etaPrime(LinearState const& state, Background const& bg) const {
            return (1.5 * (bg.baryon + 4.0 * bg.photon / 3.0) * state.values[Velocity] +
                       2.0 * bg.neutrino * state.values[VelocityNeutrino]) /
                bg.eps;
        }

        /// Assemble the coupled metric, fluid, and quadrupole evolution matrix.
        CoreMatrix coreOperator(Background const& bg) const {
            CoreMatrix matrix{};
            matrix[HPrime][HPrime] = -bg.metricFriction;
            matrix[HPrime][DeltaCdm] = -3.0 * bg.cdm;
            matrix[HPrime][DeltaBaryon] = -3.0 * bg.baryon;
            matrix[HPrime][DeltaPhoton] = -6.0 * bg.photon;
            matrix[HPrime][DeltaNeutrino] = -6.0 * bg.neutrino;
            matrix[DeltaCdm][HPrime] = -0.5;
            matrix[DeltaBaryon][HPrime] = -0.5;
            matrix[DeltaBaryon][Velocity] = -bg.eps;
            matrix[DeltaBaryon][Slip] = -bg.eps * bg.photonWeight;
            matrix[DeltaPhoton][HPrime] = -2.0 / 3.0;
            matrix[DeltaPhoton][Velocity] = -4.0 * bg.eps / 3.0;
            matrix[DeltaPhoton][Slip] = 4.0 * bg.eps * bg.baryonWeight / 3.0;

            // v=(v_b+R v_gamma)/(1+R), s=v_b-v_gamma, R'= -R.
            // The R' contribution cancels the slip term in v', exactly.
            matrix[Velocity][Velocity] = -bg.baryonWeight;
            matrix[Velocity][DeltaBaryon] = bg.baryonWeight * bg.soundSpeed2 * bg.eps;
            matrix[Velocity][DeltaPhoton] = bg.photonWeight * bg.eps / 4.0;
            matrix[Velocity][PhotonQuadrupole] = -bg.photonWeight * bg.eps / 2.0;
            matrix[Slip][Velocity] = -1.0;
            matrix[Slip][DeltaBaryon] = bg.soundSpeed2 * bg.eps;
            matrix[Slip][DeltaPhoton] = -bg.eps / 4.0;
            matrix[Slip][PhotonQuadrupole] = bg.eps / 2.0;
            matrix[Slip][Slip] = -bg.photonWeight - bg.drag;

            double const etaVelocity = 1.5 * (bg.baryon + 4.0 * bg.photon / 3.0) / bg.eps;
            double const etaNeutrino = 2.0 * bg.neutrino / bg.eps;
            matrix[PhotonQuadrupole][HPrime] = 4.0 / 15.0;
            matrix[PhotonQuadrupole][Velocity] = 8.0 * bg.eps / 15.0 + 8.0 * etaVelocity / 5.0;
            matrix[PhotonQuadrupole][Slip] = -8.0 * bg.eps * bg.baryonWeight / 15.0;
            matrix[PhotonQuadrupole][VelocityNeutrino] = 8.0 * etaNeutrino / 5.0;
            matrix[PhotonQuadrupole][PhotonQuadrupole] = -0.9 * bg.opacity;
            matrix[PhotonQuadrupole][Polarization0] = bg.opacity / 10.0;
            matrix[PhotonQuadrupole][Polarization2] = bg.opacity / 10.0;
            matrix[Polarization0][Polarization1] = -bg.eps;
            matrix[Polarization0][PhotonQuadrupole] = bg.opacity / 2.0;
            matrix[Polarization0][Polarization0] = -bg.opacity / 2.0;
            matrix[Polarization0][Polarization2] = bg.opacity / 2.0;
            matrix[Polarization1][Polarization0] = bg.eps / 3.0;
            matrix[Polarization1][Polarization1] = -bg.opacity;
            matrix[Polarization1][Polarization2] = -2.0 * bg.eps / 3.0;
            matrix[Polarization2][Polarization1] = 2.0 * bg.eps / 5.0;
            matrix[Polarization2][PhotonQuadrupole] = bg.opacity / 10.0;
            matrix[Polarization2][Polarization0] = bg.opacity / 10.0;
            matrix[Polarization2][Polarization2] = -0.9 * bg.opacity;
            if (species_ == 3) {
                matrix[DeltaNeutrino][HPrime] = -2.0 / 3.0;
                matrix[DeltaNeutrino][VelocityNeutrino] = -4.0 * bg.eps / 3.0;
                matrix[VelocityNeutrino][DeltaNeutrino] = bg.eps / 4.0;
                matrix[VelocityNeutrino][NeutrinoQuadrupole] = -bg.eps / 2.0;
                matrix[NeutrinoQuadrupole][HPrime] = 4.0 / 15.0;
                matrix[NeutrinoQuadrupole][Velocity] = 8.0 * etaVelocity / 5.0;
                matrix[NeutrinoQuadrupole][VelocityNeutrino] =
                    8.0 * bg.eps / 15.0 + 8.0 * etaNeutrino / 5.0;
            }
            // E=(k/Hc)^2 eta keeps curvature comparable to the fluid amplitudes
            // even far outside the horizon. Hc'/Hc=metricFriction-1.
            matrix[ScaledCurvature][ScaledCurvature] = 2.0 * (1.0 - bg.metricFriction);
            matrix[ScaledCurvature][Velocity] = bg.eps * bg.eps * etaVelocity;
            matrix[ScaledCurvature][VelocityNeutrino] = bg.eps * bg.eps * etaNeutrino;
            // Use the Hamiltonian constraint (Ma & Bertschinger (1995), equation 21a) for h' in
            // the fluid equations. Evolving eta with equation 21b of Ma & Bertschinger (1995)
            // then feeds the metric back into the fluid solution without subtracting an accumulated
            // O(1) curvature error from a tiny late-time eta at large k.
            // HPrime remains an independently evolved (Ma & Bertschinger (1995), equations 21c+21a)
            // trace check.
            for (int row = 1; row < CoreSize; ++row) {
                double const metric = matrix[row][HPrime];
                matrix[row][HPrime] = 0.0;
                matrix[row][ScaledCurvature] += metric * 2.0;
                matrix[row][DeltaCdm] += metric * 3.0 * bg.cdm;
                matrix[row][DeltaBaryon] += metric * 3.0 * bg.baryon;
                matrix[row][DeltaPhoton] += metric * 3.0 * bg.photon;
                matrix[row][DeltaNeutrino] += metric * 3.0 * bg.neutrino;
            }
            return matrix;
        }

        /// Solve an implicit stage by eliminating hierarchy tails, solving the core, and
        /// back-substituting.
        void implicitStage(LinearState& result, Background const& bg, double weight) {
            result.tau += weight / bg.expansion;
            CoreMatrix matrix = coreOperator(bg);
            std::array<double, CoreSize> coreRhs{};
            for (int row = 0; row < CoreSize; ++row) {
                coreRhs[row] = result.values[row];
                for (int col = 0; col < CoreSize; ++col) {
                    matrix[row][col] *= -weight;
                }
                matrix[row][row] += 1.0;
            }
            // Eliminate each tridiagonal tail back to its quadrupole. Ma & Bertschinger (1995),
            // equations 51 and 65 give F_L'=eps F_(L-1)-(L+1)/(tau Hc)F_L, plus photon opacity.
            for (int species = 0; species < species_; ++species) {
                double const opacity = species < 2 ? bg.opacity : 0.0;
                double const baseDiagonal = std::fma(weight, opacity, 1.0);
                for (int ell = options_.maxMultipole; ell >= 3; --ell) {
                    std::size_t const index = tailIndex(species, ell);
                    bool const last = ell == options_.maxMultipole;
                    double const lower =
                        -weight * bg.eps * (last ? 1.0 : double(ell) / (2 * ell + 1));
                    double const upper = weight * bg.eps * (ell + 1) / (2 * ell + 1);
                    double diagonal = baseDiagonal;
                    double value = result.values[index];
                    if (last) {
                        diagonal += weight * (ell + 1) / (result.tau * bg.expansion);
                    } else {
                        diagonal = std::fma(upper, recurrence[index + 1 - CoreSize], diagonal);
                        value = std::fma(-upper, result.values[index + 1], value);
                    }
                    recurrence[index - CoreSize] = -lower / diagonal;
                    result.values[index] = value / diagonal;
                }
                int const quadrupole = kQuadrupoles[species];
                std::size_t const firstTail = tailIndex(species, 3);
                double const upper = weight * 3.0 * bg.eps / 5.0;
                auto& diagonal = matrix[quadrupole][quadrupole];
                diagonal = std::fma(upper, recurrence[firstTail - CoreSize], diagonal);
                coreRhs[quadrupole] = std::fma(-upper, result.values[firstTail], coreRhs[quadrupole]);
            }

            if (!solvePivoted(matrix, coreRhs, 0.0)) {
                throw std::runtime_error("Singular or non-finite Boltzmann stage");
            }
            std::copy(coreRhs.begin(), coreRhs.end(), result.values.begin());
            for (int species = 0; species < species_; ++species) {
                double previous = result.values[kQuadrupoles[species]];
                for (int ell = 3; ell <= options_.maxMultipole; ++ell) {
                    std::size_t const index = tailIndex(species, ell);
                    result.values[index] =
                        std::fma(recurrence[index - CoreSize], previous, result.values[index]);
                    previous = result.values[index];
                }
            }
        }

        /// Advance the coupled linear system with the third-order L-stable SDIRK stages.
        void step(LinearState const& start, double logScale, double stepSize, LinearState& result) {
            // Alexander's three-stage, third-order, stiffly accurate SDIRK.
            // Its L-stability damps unresolved collision and hierarchy modes;
            // transport, metric and Thomson terms all share the same stages.
            double const gamma = 0.43586652150845899942;
            double const a21 = 0.5 * (1.0 - gamma);
            double const a31 = -1.5 * gamma * gamma + 4.0 * gamma - 0.25;
            double const a32 = 1.5 * gamma * gamma - 5.0 * gamma + 1.25;
            Background const firstBg = background(logScale + gamma * stepSize);
            Background const secondBg = background(logScale + (a21 + gamma) * stepSize);
            Background const thirdBg = background(logScale + stepSize);
            first = start;
            implicitStage(first, firstBg, gamma * stepSize);

            // Save stage two's RHS in the output buffer. The final combination
            // needs the difference between its implicit solution and that RHS.
            for (std::size_t i = 0; i < start.values.size(); ++i) {
                result.values[i] =
                    std::fma(a21 / gamma, first.values[i] - start.values[i], start.values[i]);
            }
            result.tau = start.tau + a21 * stepSize / firstBg.expansion;
            second = result;
            implicitStage(second, secondBg, gamma * stepSize);
            for (std::size_t i = 0; i < start.values.size(); ++i) {
                result.values[i] = start.values[i] +
                    std::fma(a32 / gamma, second.values[i] - result.values[i],
                        a31 / gamma * (first.values[i] - start.values[i]));
            }
            result.tau =
                start.tau + stepSize * (a31 / firstBg.expansion + a32 / secondBg.expansion);
            implicitStage(result, thirdBg, gamma * stepSize);
        }

        /// Estimate normalized step-doubling error using a shared amplitude floor near
        /// acoustic zeros.
        double error(
            LinearState const& start, LinearState const& full, LinearState const& half) const {
            if (!std::isfinite(full.tau) || !std::isfinite(half.tau) || !(full.tau > 0.0) ||
                !(half.tau > 0.0)) {
                throw std::runtime_error("Invalid Boltzmann conformal time");
            }
            double norm = 0.0;
            // A common amplitude floor avoids resolving meaningless relative errors
            // at acoustic zeros, while resolving the growing mode from the start.
            double amplitude = 0.0;
            for (int field : {HPrime, DeltaCdm, DeltaBaryon, DeltaPhoton, DeltaNeutrino}) {
                amplitude = std::max(amplitude,
                    std::max(std::abs(start.values[field]), std::abs(half.values[field])));
            }
            for (std::size_t field = 0; field < start.values.size(); ++field) {
                if (!std::isfinite(half.values[field]) || !std::isfinite(full.values[field])) {
                    throw std::runtime_error("Nonfinite Boltzmann stage");
                }
                double const scale = options_.absoluteTolerance +
                    options_.relativeTolerance *
                        std::max({std::abs(start.values[field]), std::abs(half.values[field]),
                            0.01 * amplitude});
                norm = std::max(
                    norm, std::abs(half.values[field] - full.values[field]) / (7.0 * scale));
            }
            norm = std::max(norm,
                std::abs(half.tau - full.tau) / (7.0 * options_.relativeTolerance * half.tau));
            return norm;
        }

    public:
        /// Retain the background, wavenumber, and integration controls and size the
        /// hierarchy tails.
        BoltzmannIntegrator(
            BoltzmannBackground const& universe, double k, BoltzmannSolverOptions options)
          : universe_(universe)
          , k_(k)
          , options_(options)
          , tailSize_(options.maxMultipole - 2)
          , species_(universe.omegaNu > 0.0 ? 3 : 2)
          , first(CoreSize + species_ * tailSize_)
          , second(first.values.size())
          , recurrence(first.values.size() - CoreSize) {
            if (universe.samples.empty()) {
                throw std::invalid_argument("Empty Boltzmann background");
            }
        }

        /// Initialize the adiabatic mode and adaptively integrate transfers at the
        /// requested scale factors.
        std::vector<BoltzmannTransfer> solve(std::vector<double> const& scales) {
            double const radiation = universe_.omegaGam + universe_.omegaNu;
            double const matter = universe_.params.omegaB + universe_.params.omegaC;
            double const aInitial = universe_.amin;
            double logScale = std::log(aInitial);
            // Radiation+matter conformal age; Lambda is negligible at this start.
            double const tau = 2.0 * aInitial /
                (universe_.hubbleToday *
                    (std::sqrt(radiation + matter * aInitial) + std::sqrt(radiation)));
            double const kt = k_ * tau;
            if (kt > 0.05 || matter * aInitial / radiation > 1.e-3) {
                throw std::invalid_argument(
                    "Boltzmann background must start in the superhorizon radiation era");
            }
            double const rnu = universe_.omegaNu / radiation;
            // Rescale by (k tau_initial)^2 to keep initial fluid amplitudes O(1).
            // The returned transfers restore this factor and have C=1/2 of Ma & Bertschinger
            // (1995).
            double const normalization = kt * kt;
            if (
#ifndef NDEBUG
                !std::isfinite(normalization) ||
#endif
                !(normalization > std::numeric_limits<double>::min())) {
                throw std::invalid_argument(
                    "Boltzmann wavenumber is outside the representable range");
            }
            double const initialEta =
                1.0 / normalization - (5.0 + 4.0 * rnu) / (12.0 * (15.0 + 4.0 * rnu));
            auto const size = first.values.size();
            LinearState state(size), full(size), firstHalf(size), half(size);
            state.tau = tau;
            Background const initialBg = background(logScale);
            state.values[HPrime] = 1.0 / (tau * initialBg.expansion);
            state.values[DeltaCdm] = state.values[DeltaBaryon] = -0.25;
            state.values[DeltaPhoton] = -1.0 / 3.0;
            state.values[Velocity] = -kt / 36.0;
            if (species_ == 3) {
                state.values[DeltaNeutrino] = -1.0 / 3.0;
                state.values[VelocityNeutrino] =
                    (23.0 + 4.0 * rnu) / (15.0 + 4.0 * rnu) * state.values[Velocity];
                state.values[NeutrinoQuadrupole] = 4.0 / (3.0 * (15.0 + 4.0 * rnu));
            }
            // Equation 96 of Ma & Bertschinger (1995) is a radiation-era series. At a finite start
            // there is a small matter fraction: enforce equation 21a of Ma & Bertschinger (1995)
            // once, then normalize the initial curvature back to the series value. Eta is
            // subsequently evolved independently using equation 21b of Ma & Bertschinger (1995),
            // never projected onto equation 21a.
            double const initialDensity = initialBg.cdm * state.values[DeltaCdm] +
                initialBg.baryon * state.values[DeltaBaryon] +
                initialBg.photon * state.values[DeltaPhoton] +
                initialBg.neutrino * state.values[DeltaNeutrino];
            double const constrainedEta = (0.5 * state.values[HPrime] - 1.5 * initialDensity) /
                (initialBg.eps * initialBg.eps);
            double const initialAmplitude = initialEta / constrainedEta;
            for (double& value : state.values) {
                value *= initialAmplitude;
            }
            state.values[ScaledCurvature] = initialBg.eps * initialBg.eps * initialEta;
            std::vector<BoltzmannTransfer> transfers;
            transfers.reserve(scales.size());
            double stepSize = std::min(0.01, options_.maxLogStep);
            for (double scaleFactor : scales) {
                double const target = std::log(scaleFactor);
                while (logScale < target) {
                    if (accepted_ + rejected_ >= options_.maxSteps) {
                        throw std::runtime_error("Boltzmann solver exceeded its step limit");
                    }
                    double const stepValue = std::min(stepSize, target - logScale);
                    if (logScale + stepValue == logScale) {
                        throw std::runtime_error("Boltzmann timestep underflow");
                    }
                    step(state, logScale, stepValue, full);
                    step(state, logScale, 0.5 * stepValue, firstHalf);
                    step(firstHalf, logScale + 0.5 * stepValue, 0.5 * stepValue, half);
                    double const estimate = error(state, full, half);
                    if (!std::isfinite(estimate)) {
                        throw std::runtime_error("Nonfinite Boltzmann integration error");
                    }
                    if (estimate <= 1.0) {
                        std::swap(state, half);
                        logScale = std::min(logScale + stepValue, target);
                        ++accepted_;
                    } else {
                        ++rejected_;
                    }
                    double const factor = estimate == 0.0 ?
                        3.0 :
                        std::clamp(0.85 * std::pow(estimate, -0.25), 0.2, 3.0);
                    stepSize = std::min(options_.maxLogStep, stepValue * factor);
                }
                Background const bg = background(target);
                double const density = bg.cdm * state.values[DeltaCdm] +
                    bg.baryon * state.values[DeltaBaryon] + bg.photon * state.values[DeltaPhoton] +
                    bg.neutrino * state.values[DeltaNeutrino];
                double const constraint =
                    state.values[ScaledCurvature] - 0.5 * state.values[HPrime] + 1.5 * density;
                double const denominator = std::abs(state.values[ScaledCurvature]) +
                    0.5 * std::abs(state.values[HPrime]) + 1.5 * std::abs(density);
                BoltzmannTransfer transfer;
                transfer.scaleFactor = scaleFactor;
                transfer.deltaCdm = normalization * state.values[DeltaCdm];
                transfer.deltaBaryon = normalization * state.values[DeltaBaryon];
                transfer.deltaNeutrino = normalization * state.values[DeltaNeutrino];
                transfer.thetaBaryonOverK =
                    normalization * (state.values[Velocity] + bg.photonWeight * state.values[Slip]);
                transfer.hPrime =
                    normalization * (2.0 * state.values[ScaledCurvature] + 3.0 * density);
                transfer.eta = normalization * state.values[ScaledCurvature] / (bg.eps * bg.eps);
                transfer.etaPrime = normalization * etaPrime(state, bg);
                transfer.photonShear = 0.5 * normalization * state.values[PhotonQuadrupole];
                transfer.neutrinoShear = 0.5 * normalization * state.values[NeutrinoQuadrupole];
                transfer.conformalTime = state.tau;
                transfer.constraintResidual =
                    constraint / std::max(denominator, std::numeric_limits<double>::min());
                transfer.acceptedSteps = accepted_;
                transfer.rejectedSteps = rejected_;
                transfers.push_back(transfer);
            }
            return transfers;
        }
    };

}    // namespace eb_detail

/// Validate the background and ordered sample scales before solving one wavenumber's
/// transfers.
std::vector<BoltzmannTransfer> solveBoltzmannTransfers(BoltzmannBackground const& universe,
    double k, std::vector<double> const& scaleFactors, BoltzmannSolverOptions const& options) {
    if (!(k > 0.0) || !std::isfinite(k)) {
        throw std::invalid_argument("Invalid Boltzmann wavenumber");
    }
    if (!(options.relativeTolerance > 0.0) || !(options.absoluteTolerance > 0.0) ||
        !(options.maxLogStep > 0.0) || !std::isfinite(options.relativeTolerance) ||
        !std::isfinite(options.absoluteTolerance) || !std::isfinite(options.maxLogStep) ||
        options.maxMultipole < 3 || options.maxMultipole > 4096 || options.maxSteps == 0) {
        throw std::invalid_argument("Invalid Boltzmann integration options");
    }
    double previous = universe.minScaleFactor();
    for (double scale : scaleFactors) {
        if (!std::isfinite(scale) || scale < previous || scale > universe.maxScaleFactor()) {
            throw std::invalid_argument(
                "Boltzmann output scales must be ordered and inside the background");
        }
        previous = scale;
    }
    return eb_detail::BoltzmannIntegrator(universe, k, options).solve(scaleFactors);
}

}    // namespace cosmology
