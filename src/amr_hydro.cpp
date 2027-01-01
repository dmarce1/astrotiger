#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <functional>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <utility>
#include <valarray>
#include <vector>

#include "amr_apex.hpp"
#include "amr_hydro.hpp"
#include "amr_hydro_vote.hpp"
#include "amr_moment_sum.hpp"
#include "amr_parallel.hpp"
#include "amr_patch_time.hpp"
#include "amr_simd.hpp"
#include "amr_transfer.hpp"
#ifdef OCTOII_CUDA
#include "amr_profile.hpp"
#include "cuda_hydro.hpp"
#include "species_positivity.hpp"
#endif
#ifdef OCTOII_REACTIVE_HYDRO
#include "detonation_amr.hpp"
#endif
#ifdef OCTOII_HELMHOLTZ
#include "helmholtz_state.hpp"
#endif
#include "srhd_state.hpp"
#include "weno_amr.hpp"
// Keep these template definitions in dependency order before explicit instantiation.
// clang-format off
#include "amr_hydro_mesh.ipp"
#include "amr_hydro_limiter.ipp"
#include "amr_hydro_shocks.ipp"
#include "amr_hydro_flux.ipp"
#include "amr_hydro_diode.ipp"
#include "amr_hydro_step.ipp"
#ifdef OCTOII_CUDA
#include "amr_hydro_endpoint.ipp"
#endif
// clang-format on

namespace amr {

#ifdef OCTOII_REACTIVE_HYDRO
template <typename I, int D, template <typename, int> class Model>
std::vector<std::vector<double>> HydroImpl<I, D, Model>::guardedRates(
    Kick const &kick, double half) requires(isHelmholtz) {
    // At each synchronized burn boundary the RK start buffer is scratch.
    // The unsplit state for retries lives separately in rollback_.
    detonation::Rates rates;
    checkedPhase([&] {
        detonation::detail::checkMixture(*this);
        rates.resize(size());
        if (half && kick.apply)
            onOwners([&](size_t p) { kick.apply(p, state(p), half); });
        onOwners([&](size_t p) {
            auto &row = rates[p];
            row.resize(region(p).box.volume());
            int const scale = refinementPower(region(p).level);
            detonation::detail::inspectPatch(*this, p, sourceScratch(p)[D][0],
                [&](Cell c, auto const &gas, double, auto, int) {
                    row[c.index] = gas.sound * width_ * scale;
                });
        });
    });
    // Every owner, including an idle one, has passed the kick and EOS vote.
    // Send one pressure and one velocity vector per distinct mortar donor.
    // Both sides test the same oriented subface without a second mask halo.
    auto const pressure = [&](Cell c) -> double & {
        return sourceScratch(c.patch)[D][0][c.index];
    };
    if (partition_)
        partition_->template halos<distributed::HaloStencil::interfaces>(0, layout_, D + 1, 0,
            [&](Cell c, bool, auto const &transfer) {
                transfer(pressure(c));
                if (owns(c.patch)) {
                    for (int d = 0; d < D; ++d) {
                        double v = detonation::detail::velocity(*this, c, d);
                        transfer(v);
                    }
                } else {
                    for (int d = 0; d < D; ++d)
                        transfer(sourceScratch(c.patch)[d][0][c.index]);
                }
            });
    detonation::detail::inspectFaces(*this, pressure,
        [&](Cell c, int d) {
            return owns(c.patch) ? detonation::detail::velocity(*this, c, d) :
                                   sourceScratch(c.patch)[d][0][c.index];
        },
        [&](Cell a, Cell b, bool blocked) {
            if (!blocked) return;
            if (owns(a.patch)) rates[a.patch][a.index] = 0;
            if (owns(b.patch)) rates[b.patch][b.index] = 0;
        });
    return rates;
}
#endif

template <typename I, int D, template <typename, int> class Model>
double HydroImpl<I, D, Model>::advance(
    double time, double finalTime, TimeStepping stepping, Kick const &kick) {
    return advanceImpl(time, finalTime, stepping, kick, nullptr);
}

template <typename I, int D, template <typename, int> class Model>
double HydroImpl<I, D, Model>::advanceImpl(double time, double finalTime, TimeStepping stepping,
    Kick const &kick, bool *carry) {
    OCTOII_APEX_PHASE(advanceTime, "hydro.advance");
    if (!std::isfinite(time) || !std::isfinite(finalTime)) {
        throw std::invalid_argument("Invalid AMR hydro step time");
    }
    if (kick.apply && !(kick.maxAcceleration >= 0 && std::isfinite(kick.maxAcceleration))) {
        throw std::invalid_argument("Invalid AMR acceleration bound");
    }
    bool const patchTime = stepping == TimeStepping::patch;
    if (patchTime && (!kAder || partition_ || refinementRatio() != 2 ||
            getOptions().hydro.reconstruction != "modal" || reacting() ||
            omega_.rotating() || scale_.enabled() || speciesCount_ || kick.apply || kick.recordMass))
        throw std::invalid_argument("Patch time stepping requires local dyadic modal ADER gas without split sources");
    int coarsest = 0, finest = 0;
    if (!patchTime) {
        coarsest = levels_;
        for (auto const &patch : layout_) {
            coarsest = std::min(coarsest, patch.level);
            finest = std::max(finest, patch.level);
        }
        if (stepping == TimeStepping::synchronized)
            coarsest = finest;
    }
    bool const local = finest > coarsest;
    size_t cellUpdates = 0;
    bool const scaled = D == 3 && scale_.enabled();
    auto const start = kick.accepted ? kick.accepted->start :
        scaled ? scale_.at(time) : cosmology::State{1, 0};
    bool const varying = varyingRotation();
    auto const initial = omega_.rotating() ? solverOmega(start.a) : omega_;
    bool distributedGpu = false;
    bool const saveFluxes = kick.recordMass || speciesCount_ > 1;
    bool const reactions = reacting();
    bool const weno = getOptions().hydro.weno();
    auto const beginMassFluxes = [&] {
        interfaceMass_.assign(exchange_.interfaces.size(), 0.);
        // Allocate within the first checked phase. An owner that cannot fit
        // its mixture must fail collectively before any neighbor enters a halo.
        if constexpr (isHelmholtz && D == 3)
            if (partition_ && diode_.enabled)
                diode_.transfer.reserve(diode_.faces * (1 + size_t(speciesCount_)));
        if (speciesCount_ > 1) {
            if (interfaceMass_.size() > speciesMass_.max_size() / speciesCount_)
                throw std::length_error("Invalid species interface count");
            speciesMass_.assign(interfaceMass_.size() * speciesCount_, 0.);
            if (local && !kAder) {
                if (corrections_.empty())
                    corrections_.resize(std::count_if(exchange_.interfaces.begin(),
                        exchange_.interfaces.end(), [](Interface const& f) { return f.half >= 0; }));
                if (corrections_.size() > speciesCorrections_.max_size() / speciesCount_)
                    throw std::length_error("Invalid species correction count");
                speciesCorrections_.resize(corrections_.size() * speciesCount_);
            }
        }
        onOwners([&](size_t p) {
            using Scratch = species::Block::Scratch;
            auto plan = Scratch::full;
#ifndef OCTOII_CUDA
            if constexpr (isHelmholtz && D == 3 && order == 3) {
                // The split source saves the complete polynomial for retry.
                // Keep both predictor increments on every waiting level.
                if (reactions && !partition_ && !weno)
                    plan = !local || region(p).level == finest ? Scratch::leaf : Scratch::parent;
            }
#endif
            grids_[p].species_.begin(D, 0, region(p).box.volume(), plan);
        });
    };
    auto const fraction = [&]() -> double {
#ifdef OCTOII_REACTIVE_HYDRO
        if constexpr (isHelmholtz)
            return crossingFraction_;
#endif
        return 0;
    }();
    // Build each mask from a single synchronized snapshot. No owner may
    // start changing abundances while another is still reading neighbors.
    auto const reactionRates = [&]([[maybe_unused]] double half = 0.) -> std::vector<std::vector<double>> {
#ifdef OCTOII_REACTIVE_HYDRO
        if constexpr (isHelmholtz)
            if (fraction)
                return guardedRates(kick, half);
#endif
        return {};
    };
    auto const patchGuard = [&](auto const &field, size_t p) {
        return fraction ? detonation::Patch{field[p], fraction} : detonation::Patch{};
    };
    std::vector<species::Field> savedSpecies;
    int reactionRetries = 0;
    bool const split = kick.apply || reactions;
    // WENO evolves means. Rebuild the polynomial before computing the CFL
    // rate, including after a restart or an external source update.
    bool const saveSpeeds = isHelmholtz && carry && !split && !weno && order > 1;
    bool const reuse = carry && std::exchange(*carry, false) && saveSpeeds;
#ifdef OCTOII_CUDA
    if constexpr (hasTracer && !isAir) {
        if (!patchTime && !partition_ && (!local || (kAder && speciesCount_ < 2)) &&
            !scaled && !split && !weno && !omega_.rotating() &&
            !kick.recordMass && refinementRatio() == 2) {
            if (double const accepted = advanceEndpoint(time, finalTime, coarsest, finest); accepted > 0)
                return accepted;
        }
        // Host operators, other schedules, rejection and CPU fallback need the
        // last accepted fields before sampling speeds or saving a rollback.
        hostState();
        if (cudaBatch_.batch.use_count() > 1) cudaBatch_.batch.reset();
    }
#endif
    auto const reconstruct = [&](bool saveStart) {
        if (weno) {
            exchangeTraces(-1, Trace::state);
            checkedPhase([&] {
                limit(0, {0, -1});
                if constexpr (isHelmholtz)
                    onOwners([&](size_t p) { grids_[p].enforceRealizability(); });
                if constexpr (!kAder)
                    if (saveStart)
                        onOwners([&](size_t p) {
                            if (region(p).level <= coarsest)
                                grids_[p].nState_.swap(state(p));
                        });
            });
        }
    };
    reconstruct(false);
    auto const sample = [&] {
        OCTOII_APEX_PHASE(sampleTime, "hydro.cfl");
        hydro_detail::Vote rates{};
        if ((local || split) && !kAder && rollback_.empty())
            rollback_.resize(size());
        if (reactions)
            savedSpecies.resize(size());
        if (saveFluxes) {
            beginMassFluxes();
        } else if (!interfaceMass_.empty()) {
            clearMassFluxes();
        }
#ifdef OCTOII_CUDA
        if constexpr (!isAir && !isHelmholtz && (!isSrhd || D == 2)) {
            if (partition_) {
                std::size_t owned = 0;
                for (size_t p = 0; p < size(); ++p)
                    if (owns(p)) owned += region(p).box.volume();
                distributedGpu = refinementRatio() == 2 && !weno && owned && astro_cuda::enabled(owned * std::max(1, speciesCount_)) &&
                    (!kAder || omega_.rotating() || Grid::kPredictorMeans);
                rates.back() = hydro_detail::deviceVote(owned != 0, distributedGpu);
            }
        }
#endif
        onOwners([&](size_t p) {
            auto &grid = grids_[p];
            // Allocate before the existing owner vote so no peer can
            // enter trace exchange if another owner ran out of storage.
            if (!kAder && (region(p).level > coarsest || split) && rollback_[p][0][0].size() == 0)
                rollback_[p] = Grid::createSubgrid(region(p).box.volume());
            // Both reaction halves update the transported field in place.
            // The gas snapshot already includes energy and the entropy tracer.
            if (reactions)
                savedSpecies[p] = grid.species_;
            if constexpr (isHelmholtz) {
                if (reuse) {
                    grid.nState_ = grid.np1State_;
                    return;
                }
            }
            grid.checkMeans();
            if constexpr (D == 3 && hasTracer) {
                if (varying) {
                    grid.motion_.omega = initial;
                }
            }
            speeds_[p] = grid.snapshotSpeeds();
            // After the CFL estimate, reuse one lane for this patch's limit.
            if constexpr (kAder)
                if (patchTime) speeds_[p][0] = grid.waveTimeStep(speeds_[p]);
        });
        if constexpr (kAder)
            if (patchTime) return rates;
        // Only a completed owner pass has valid speeds. Count work on the
        // full layout and update the frame of remote traces as before.
        for (size_t p = 0; p < size(); ++p) {
            int const count = local ? refinementPower(region(p).level - coarsest) : 1;
            cellUpdates += count * size_t(region(p).box.volume());
            if (!owns(p)) {
                if constexpr (D == 3 && hasTracer) {
                    if (varying) {
                        grids_[p].motion_.omega = initial;
                    }
                }
                continue;
            }
            auto const &grid = grids_[p];
            auto const &speeds = speeds_[p];
            for (int d = 0; d < D; ++d) {
                rates[d] = std::max(rates[d], speeds[d] / (grid.cellWidth_ * count));
            }
        }
        return rates;
    };
    auto const rates = partition_ ?
        hydro_detail::checkedMaximum<typename Grid::InvalidMean>(sample, distributed::maximum) :
        sample();
#ifdef OCTOII_CUDA
    if (partition_) {
        bool const accepted = rates.back() == hydro_detail::ready;
        distributedGpu = distributedGpu && accepted;
        // Idle sites must also use the device protocol to propagate local
        // failures, even though they own no cells and launch no kernels.
        deviceComposition_ = !isHelmholtz && (!isSrhd || D == 2) && speciesCount_ > 1 && accepted;
    }
#endif
    double rate = (2 * order - 1) * std::accumulate(rates.begin(), rates.begin() + D, 0.0);
    if constexpr (D == 3) {
        if (omega_.rotating()) {
            // Bound the explicit momentum source by |omega| dt <= 1 even in comoving flow.
            double spin = I::cfl() * std::hypot(initial.x, initial.y, initial.z);
            if (varying) {
                // Above a0, |H| <= frequency. Below a0, |d(a²)/dt| <= 2 frequency a0².
                // The step cap gives a²/a0² <= exp(0.2) < 1.25 even through turnaround.
                // Tighten the bound for short drifts before adding the speed change
                // to the initial relative waves. A larger speed alone can cancel u.
                double const maxDt = std::min(finalTime - time,
                    1.25 * start.a * start.a * (I::cfl() / std::max(rate, spin)));
                double const change = std::expm1(2 * std::min(scale_.maxStepFraction,
                    scale_.stepFrequency(start.a) * maxDt));
                // On the unit cube sum_d max |w_d| <= sum_i |omega_i|.
                double const speed = std::abs(initial.x) + std::abs(initial.y) + std::abs(initial.z);
                rate += (2 * order - 1) * (width_ * refinementPower(coarsest)) * change * speed;
                spin *= 1 + change;
            }
            rate = std::max(rate, spin);
        }
    }
    if (kick.apply) {
        // The initial half-kick shifts all velocities. Solve the quadratic
        // CFL bound (rate + beta dt) dt <= CFL before any patch is changed.
        // A scaled kick uses the drift-weighted mean a. Allow headroom
        // for growth over the background step cap (maxStepFraction = 0.1).
        double const beta = 0.5 * (2 * order - 1) * (width_ * refinementPower(coarsest)) * kick.maxAcceleration *
            (scaled ? 1.25 * start.a : 1.);
        rate = 0.5 * (rate + std::hypot(rate, std::sqrt(4 * I::cfl() * beta)));
    }
    // For a monatomic gas the supercomoving Euler equations have no
    // expansion source. Split the drift integral into r equal parts per level.
    double cfl = patchTime ? 0. : I::cfl() / rate;
    if constexpr (Grid::kReactive) {
        // Keep coupled gravity and physical-clock intervals unchanged.
        if (reactions && !scaled && !kick.apply && !kick.accepted && !kick.recordMass && kick.length == 1.)
            cfl = Grid::reactionCfl(cfl);
    }
    double dt = std::min(finalTime - time, cfl);
    std::vector<std::uint8_t> bins;
    if constexpr (kAder) {
        if (patchTime) {
            bins.resize(size());
            auto const interval = hydro_detail::patchInterval(exchange_, bins, finalTime - time,
                [&](size_t p) { return speeds_[p][0]; });
            coarsest = 0;
            finest = interval.depth;
            dt = interval.dt;
            for (size_t p = 0; p < size(); ++p)
                cellUpdates += size_t(region(p).box.volume()) << bins[p];
        }
    }
    double drift = dt;
    cosmology::Interval interval{};
    if (scaled) {
        double const limit = cfl * kick.length;
        interval = scale_.step(start, finalTime - time,
            kick.accepted ? std::min(limit, kick.accepted->particleLimit) : limit);
        AmrFrame::supercomovingFactors(interval.end.a);
        dt = interval.physical;
        drift = interval.supercomoving / kick.length;
    }
    if ((local || split) && !kAder) {
        // Substeps and split kicks both replace RK's initial state. Keep a
        // pristine copy so a retry can apply the new half-step exactly once.
        for (size_t p = 0; p < size(); ++p) {
            if (owns(p) && (region(p).level > coarsest || split)) {
                rollback_[p].swap(grids_[p].nState_);
            }
        }
    }
    auto const restore = [&] {
        if constexpr (isHelmholtz && D == 3)
            if (diode_.enabled) {
                diode_.loss = {};
                diode_.angular = 0.;
            }
        if (saveFluxes) {
            beginMassFluxes();
        }
        onOwners([&](size_t p) {
            if constexpr (Grid::kReactive) {
                if (reactions) {
                    static_cast<species::Field&>(grids_[p].species_) = savedSpecies[p];
                    grids_[p].sourceHeat_ = 0;
                }
            }
            if constexpr (kAder) {
                grids_[p].np1State_ = grids_[p].nState_;
            } else if (region(p).level > coarsest || split) {
                grids_[p].np1State_ = rollback_[p];
            } else {
                grids_[p].prepareStage(0);
            }
        });
    };
    // This choice follows the attempt across HPX suspensions.
    bool replayCpu = false;
    while (time + dt > time) {
        double firstKick = 0;
        std::exception_ptr failure;
        bool retry = false, replay = false;
        try {
            if (split) {
                // v_s = a v_pec. Gravity acts over integral dt/a, chemistry
                // over physical dt. CFL and transport use integral dt/a^2.
                // Match the particle solver's physical midpoint on every trial.
                firstKick = kick.accepted && kick.accepted->mixed ?
                    scale_.advance(start, 0.5 * dt).conformal : 0.5 * (scaled ? interval.conformal : dt);
                // Split about the full synchronization interval. The transport
                // subcycles share one conservative species reflux and commit.
                checkedPhase([&] {
                    auto const field = reactionRates(firstKick);
                    onOwners([&](size_t p) {
                        if (!fraction && kick.apply)
                            kick.apply(p, state(p), firstKick);
                        if constexpr (Grid::kReactive) {
                            if (reactions) {
                                int const steps = local ? refinementPower(region(p).level - coarsest) : 1;
                                grids_[p].sourceHeat_ =
                                    grids_[p].halfSourceStep(drift, steps, patchGuard(field, p),
                                        scaled ? dt : dt * kick.length, start.a);
                            }
                        }
                        // FV must reconstruct the kicked means before saving them.
                        // Fine RK patches swap at the start of each substep.
                        if (!weno && !kAder && region(p).level <= coarsest)
                            grids_[p].nState_.swap(state(p));
                    });
                });
                reconstruct(true);
            }
            attempt(drift, coarsest, finest, start, distributedGpu, kick.recordMass, replayCpu, saveSpeeds,
                patchTime ? bins.data() : nullptr);
            if (speciesCount_) {
                advectSpecies(kick.recordMass, saveSpeeds);
                if (speciesCount_ > 1)
                    reconstruct(false);
            }
            if constexpr (Grid::kReactive) {
                if (reactions) {
                    checkedPhase([&] {
                        auto const field = reactionRates();
                        onOwners([&](size_t p) {
                            grids_[p].sourceHeat_ +=
                                grids_[p].halfSourceStep(drift, 0, patchGuard(field, p),
                                    scaled ? dt : dt * kick.length, scaled ? interval.end.a : 1.);
                        });
                    });
                }
            }
#ifdef OCTOII_CUDA
        } catch (ReplayLocalHydro const &) {
            // No intermediate RK increments or complete ADER predictors
            // were published. Reconstruct from the last synchronization
            // at the same dt before deciding whether a retry is required.
            replay = true;
#endif
        } catch (typename Grid::InvalidMean const&) {
            if (reactions && ++reactionRetries > 24)
                failure = std::current_exception();
            else
                retry = true;
        } catch (...) {
            failure = std::current_exception();
        }
        // Restoring can resume on another HPX worker. Leave the handler first.
        if (failure || replay || retry) {
            restore();
            if (failure)
                std::rethrow_exception(failure);
            if (replay) {
                replayCpu = true;
                continue;
            }
            drift *= 0.5;
            if (scaled) {
                interval = scale_.advance(start, 0.5 * interval.supercomoving, cosmology::Clock::supercomoving);
                drift = interval.supercomoving / kick.length;
                AmrFrame::supercomovingFactors(interval.end.a);
                dt = interval.physical;
            } else {
                dt = drift;
            }
            continue;
        }
        if (kick.accepted) {
            kick.accepted->interval = interval;
            kick.accepted->firstKick = firstKick;
        }
        lastFineSteps_ = refinementPower(finest - coarsest);
        lastCellUpdates_ = cellUpdates;
        if (carry)
            *carry = saveSpeeds;
        return dt;
    }
    throw std::runtime_error("AMR hydro time step stalled");
}

#ifdef OCTOII_HELMHOLTZ
template class HydroImpl<Hydro::RK, 2, HelmholtzState>;
template class HydroImpl<Hydro::RK, 3, HelmholtzState>;
#endif
template class HydroImpl<Hydro::RK, 3, SRHDStateHLL>;
template class HydroImpl<Hydro::RK, 3, SRHDStateHLLC>;
template class HydroImpl<Hydro::RK, 2, SRHDStateHLL>;
template class HydroImpl<Hydro::RK, 2, SRHDStateHLLC>;
template class HydroImpl<Hydro::RK, 2, AirState>;
template class HydroImpl<Hydro::RK, 3, AirState>;
template class HydroImpl<Hydro::RK>;
template class HydroImpl<Ader>;
template class HydroImpl<Hydro::RK, 3>;
template class HydroImpl<Ader, 3>;

}    // namespace amr
