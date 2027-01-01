#pragma once

namespace amr {

namespace {

// The rotation integrated over a face must agree for a coarse step and
// its fine steps. Keep the exact endpoint rates and make the interior
// quadrature reproduce the physical angle Omega_t * delta_t. This avoids
// introducing a density jump in stationary gas at a subcycled interface.
template <class Schedule>
void sampleRotation(std::span<Schedule> levels, cosmology::ScaleFactor const& scale,
    cosmology::State start, double offset, std::span<double const> steps) {
    constexpr auto clock = cosmology::Clock::supercomoving;
    auto const begin = offset == 0 ? start : scale.advance(start, offset, clock).end;
    auto const factor = [a = start.a](cosmology::State state) {
        double const ratio = state.a / a;
        return ratio * ratio;
    };
    double const initial = factor(begin);
    for (auto& level : levels) {
        double const ds = steps.front();
        steps = steps.subspan(1);
        auto const interval = scale.advance(begin, ds, clock);
        double const mean = (interval.physical / ds) / (start.a * start.a);
        auto& w = level.factor;
        w[0] = initial;
        if constexpr (std::is_same_v<Schedule, RkRotation>) {
            // SSPRK3 visits the left endpoint, right endpoint, then midpoint.
            using RK = Hydro::RK;
            static_assert(RK::stageCount() == 3 && RK::c(1) == 1 && RK::c(2) == 0.5);
            w[1] = factor(interval.end);
            w[2] = (mean - RK::b(0) * w[0] - RK::b(1) * w[1]) / RK::b(2);
        } else {
            // Four-point Lobatto weights on [0,1] are (1,5,5,1)/12.
            static_assert(std::is_same_v<Schedule, RotationProfile<3>>);
            w[3] = factor(interval.end);
            for (int t = 1; t <= 2; ++t) {
                double const z = getQuadraturePoint<double, 1, 3, kSolverQuadrature>(t)[0];
                w[t] = factor(scale.advance(begin, 0.5 * (1 + z) * ds, clock).end);
            }
            double const correction = (12 * mean - w[0] - w[3] - 5 * (w[1] + w[2])) / 10;
            w[1] += correction;
            w[2] += correction;
            level.project();
        }
    }
}

// The schedule is local to each worker. Both orders use the same HPX
// generations and payloads, even on a locality with no active patches.
bool overlapHydro(bool ader, bool helmholtz) {
    auto const setting = std::getenv("OCTOII_AMR_HYDRO_OVERLAP");
    if (setting && std::string_view(setting) == "0") return false;
    if (setting && std::string_view(setting) == "1") return true;
    // Only single-worker RK consistently reduced evolution time in the
    // 3D comparisons. Keep either ordering selectable for both schemes.
    // Helmholtz checks each node as it evaluates the local flux. Publish
    // traces afterwards so remote faces see the same fallback as local ones.
    // Explicit overlap still uses the separate pre-exchange check.
    return !ader && !helmholtz && patchWorkers() == 1;
}

#ifdef OCTOII_CUDA
// A GPU limiter can decline a numerically marginal stencil that the
// production host transform can resolve without reducing the time step.
struct ReplayLocalHydro {};
#endif

}    // namespace

// The face schedule passes references into exchange_.interfaces and only
// one task touches a given face at a time. Store one integral per mortar.
template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::recordMass(Interface const& face, double mass) {
    interfaceMass_[&face - exchange_.interfaces.data()] += mass;
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::clearMassFluxes() {
    std::vector<double>().swap(interfaceMass_);
    for (auto &grid : grids_)
        if (!grid.species_.remote)
            std::vector<double>().swap(grid.species_.storage);
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::advectSpecies(bool retainMass, bool saveSpeeds) {
    auto const blocks = [&](auto const& apply) {
        for (size_t p = 0; p < size(); ++p)
            if (owns(p))
                apply(grids_[p].species_, grids_[p].state().getDensity()[0]);
    };
    double const fraction = levels_ ? 1. / refinementPower(D) : 1.;
    auto const faces = [&](auto const& visit) {
        for (size_t p = 0; p < size(); ++p) {
            if (!owns(p))
                continue;
            auto& grid = grids_[p];
            grid.species_.template faces<true>(
                grid.interior, false, PeriodicDomain::physical, visit);
        }
        for (size_t k = 0; k < interfaceMass_.size(); ++k) {
            auto const& [left, right, axis, half] = exchange_.interfaces[k];
            auto& l = grids_[left.patch];
            auto& r = grids_[right.patch];
            double const transfer = interfaceMass_[k] / std::min(l.cellWidth_, r.cellWidth_);
            double const coarse = transfer * fraction;
            visit(l.species_, left.index, l.cellWidth_ > r.cellWidth_ ? coarse : transfer,
                r.species_, right.index, r.cellWidth_ > l.cellWidth_ ? coarse : transfer,
                species::Transfer{speciesMass_.data() + k * speciesCount_, 1,
                    l.cellWidth_ > r.cellWidth_ ? fraction : 1.,
                    r.cellWidth_ > l.cellWidth_ ? fraction : 1.});
        }
        if constexpr (isHelmholtz && D == 3) {
            // The absent side of a physical face has zero weight, including
            // in the donor and antidiffusion sweeps after a limited stage.
            if (diode_.enabled)
                diodeFaces(0, [&](Cell c, int, int sign, double *transfer) {
                    auto &b = grids_[c.patch].species_;
                    visit(b, c.index, sign > 0 ? *transfer : 0., b, c.index, sign < 0 ? *transfer : 0.,
                        species::Transfer{transfer + 1, 1, double(sign > 0), double(sign < 0)});
                });
        }
    };
    // Both owners form the same signed correction. Only the two cells
    // touching each interface participate, even at a coarse/fine boundary.
    auto const coordinate = [&](species::Phase phase, double value,
                                std::function<void(double)> const &prepare = {}) {
        if (!partition_) {
            if (prepare && value > 0) prepare(value);
            return value;
        }
        using enum species::Phase;
        if (phase == trouble || phase == balance)
            return distributed::maximum({value, 0., 0., 0.})[0];
        if (phase == donor) {
            value = -distributed::maximum({-value, 0., 0., 0.})[0];
            if (!(value > 0))
                return value;
            if (prepare) prepare(value);
        }
        auto const exchange = [&](Cell c, bool, auto const& transfer) {
            auto& b = grids_[c.patch].species_;
            for (size_t i = c.index; i < b.density.size(); i += b.cells) {
                if (phase == budget || (prepare && !b.remote)) {
                    transfer(b.increments[0].density[i]);
                } else if (b.remote) {
                    // The predictor is dead. Reuse its reference means.
                    transfer(b.density[i]);
                } else {
                    double x = species::transport::fraction(b.trial.density[i], b.total()[c.index], value);
                    transfer(x);
                }
            }
        };
        partition_->template halos<distributed::HaloStencil::interfaces>(0, layout_, speciesCount_, 0, exchange);
        return value;
    };
    auto const validate = [&] {
        if constexpr (isHelmholtz) {
            if (getOptions().hydro.localPlasma()) {
                checkedPhase([&] {
                    onOwners([&](size_t p) {
                        if constexpr (D == 3) {
                            if (diode_.preserveRotation && !saveSpeeds) {
                                grids_[p].template checkSpeciesEndpoint<true>();
                                return;
                            }
                        }
                        grids_[p].checkSpeciesEndpoint(saveSpeeds ? &speeds_[p] : nullptr);
                    });
                });
            }
        }
    };
#ifdef OCTOII_CUDA
    if (deviceComposition_) {
        astro_cuda::species_device::advect(speciesCount_, blocks, faces, retainMass, coordinate,
            validate, [&] {
                onOwners([&](size_t p) {
                    astro_cuda::species_device::limit<D, order, Degree::total>(
                        grids_[p].species_.trial, speciesCount_, grids_[p].state().getDensity());
                });
            });
        if (!retainMass)
            interfaceMass_.clear();
        return;
    }
#endif
    species::advect(speciesCount_, blocks, faces, retainMass, coordinate, validate);
    if (!retainMass)
        interfaceMass_.clear();
    // The fused endpoint already performed the post-balance projection.
    if (saveSpeeds && speciesCount_ > 1 && getOptions().hydro.localPlasma())
        return;
    onOwners([&](size_t p) {
        grids_[p].species_.template limit<D, order, Degree::total>(
            speciesCount_, grids_[p].state().getDensity());
    });
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::attempt(
    double dt, int coarsest, int finest, cosmology::State startScale,
    [[maybe_unused]] bool distributedGpu, [[maybe_unused]] bool retainMass,
    [[maybe_unused]] bool replayCpu, [[maybe_unused]] bool saveSpeeds,
    std::uint8_t const *bins) {
    if constexpr (isHelmholtz && D == 3) {
        if (diode_.enabled) {
            diode_.loss = {};
            diode_.angular = 0;
            diode_.transfer.assign(diode_.faces * (1 + size_t(speciesCount_)), 0.);
        }
    }
    bool const local = finest > coarsest;
    bool const overlap = partition_ && !distributedGpu && overlapHydro(kAder, isHelmholtz);
    bool const varying = varyingRotation();
    // The spatial fluxes already balance the first moments across mortars.
    // A local space-time predictor or asynchronous RK stages, however, need
    // not integrate the conserved total momentum. Sum the volume discrepancy
    // over one drift (after any first half kick), discarding it on a retry.
    // A rotating basis has its own velocity and source terms.
    bool const weno = getOptions().hydro.weno();
    bool const drift = !weno && hasTracer && (local || kAder) && !omega_.rotating();
    if constexpr (hasTracer) {
        if (!weno)
            moments_.assign(size(), {});
        if (drift) {
            onOwners([&](size_t p) {
                auto const &grid = grids_[p];
                bool const saved = !kAder && region(p).level <= coarsest;
                moments_[p].drift(saved ? grid.nState_ : grid.np1State_,
                    dt * Moments::volume(grid.cellWidth_));
            });
        }
    }
    auto const batchRate = omega_.rotating() ? solverOmega(startScale.a) : omega_;
    // A synchronized step uses one schedule even when the mesh has many levels.
    auto const slot = [&](int level) { return local ? level : finest; };
    // The mesh permits levels 0 through 14. Scale each duration directly
    // from the synchronized step to avoid compounding rounding errors.
    std::array<double, 15> steps;
    for (int level = coarsest; level <= finest; ++level)
        steps[level] = dt / refinementPower(level - coarsest);
    auto const stepSize = [&](int level) { return steps[slot(level)]; };
    if (varying && !(stepSize(finest) > 0)) {
        throw std::runtime_error("AMR angular step underflow in supercomoving time");
    }
#ifdef OCTOII_CUDA
    static_assert(order == 3);
    using Batch = astro_cuda::hydro::Batch<D, isSrhd>;
    std::optional<Batch> scratch;
    Batch *batch = nullptr;
    // Pressure recovery supports SRHD only in two dimensions.
    // Device Euler kernels assume a monatomic gas.
    constexpr bool supportsBatch = !isAir && !isHelmholtz && (!isSrhd || D == 2);
    auto const prepareBatch = [&] {
        if (refinementRatio() != 2)
            return;
        if constexpr (supportsBatch) {
            constexpr bool hllc = !std::is_same_v<State, SRHDStateHLL<double, D>>;
            auto const *owners = partition_ ? &*partition_ : nullptr;
            if (!owners) {
                auto const count = cells();
                if (count > std::numeric_limits<int>::max() ||
                    !astro_cuda::enabled(count * std::max(1, speciesCount_)))
                    return;
            }
            if (local && !owners) {
                auto &saved = cudaBatch_.batch;
                if (!saved || !saved->compatible(coarsest)) {
                    saved.reset();
                    saved = std::make_shared<Batch>(layout_, exchange_.interfaces, coarsest,
                        width_, batchRate, hllc, stepSize, 0, nullptr, exchange_.halos, true, kAder,
                        nullptr, speciesCount_);
                } else {
                    // A rejected attempt may have left a fine-only prefix selected.
                    saved->select(coarsest, coarsest);
                    saved->setRate(batchRate);
                    saved->refresh(dt);
                }
                batch = saved.get();
            } else if (local) {
                cudaBatch_.batch.reset();
                auto &candidate = scratch.emplace(layout_, exchange_.interfaces, coarsest, width_,
                    batchRate, hllc, stepSize, 0, nullptr, exchange_.halos, true, kAder, owners);
                if (candidate) batch = &candidate;
            } else {
                batch = &astro_cuda::hydro::resident<D, isSrhd>(cudaBatch_, layout_,
                    exchange_.interfaces, width_, batchRate, hllc, dt, 0, nullptr,
                    exchange_.halos, kAder, owners, speciesCount_);
            }
            if (batch && *batch) {
                batch->beginMassFluxes(retainMass || speciesCount_ > 1);
                batch->setMixture(speciesCount_, kAder, local);
            }
        }
    };
    // The CUDA mixture solver builds DG stage polynomials internally.
    // WENO partial densities still use the patch reconstruction schedule.
    if (!bins && !replayCpu && !partition_ && (!weno || speciesCount_ < 2) &&
        (!kAder || !drift || Grid::kPredictorMeans)) {
        prepareBatch();
    }
    // Construct distributed storage in the first checked phase. An allocation
    // failure must reach every rank before the next trace exchange.
    auto const preparePartition = [&](int start, int finish) {
        if (!distributedGpu || batch) return;
        prepareBatch();
        if (!batch || !*batch)
            throw std::length_error("Distributed CUDA batch exceeds cell index range");
        if (local) batch->select(start, finish);
    };
    if (!partition_)
        deviceComposition_ = speciesCount_ > 1 && batch;
    int waitingTicks = 0;
    // A WENO stage must publish its new means to the patch stencil before
    // the next flux solve. Keep the RK increments for mixed-level predictors.
    bool const combined = !weno && (batch || distributedGpu) && !kAder && !local;
    auto const composition = [](Grid &g) -> auto & { return g.species_; };
    bool const closed = !weno && batch && speciesCount_ < 2 && !local && batch->closedStencil();
    if (!batch && !distributedGpu)
#endif
    {
        if (local && !kAder && corrections_.empty()) {
            corrections_.resize(std::count_if(exchange_.interfaces.begin(),
                exchange_.interfaces.end(), [](Interface const &face) { return face.half >= 0; }));
        }
    }
    // At fine tick i, level l starts iff r^(finest-l) divides i.
    // The next base-r digit locates the first active level in its parent.
    auto const stageAt = [&](int tick) -> Stage {
        if (!local)
            return {0, -1};
        int const first = firstActiveLevel(tick, coarsest, finest);
        int const child = first == coarsest ? 0 :
            (tick / refinementPower(finest - first)) % refinementRatio();
        return {0, first, child, bins};
    };
    int const fineSteps = refinementPower(finest - coarsest);
    Stage initial = stageAt(0);
    for (int tick = 0; tick < fineSteps; ++tick) {
        Stage const endpoint = stageAt(tick + 1);
        int const start = initial.firstLevel;
        int const finish = endpoint.firstLevel;
#ifdef OCTOII_CUDA
        if (batch && local) {
            batch->select(start, finish);
            if (distributed::profile::enabled) waitingTicks += batch->waitingOnly();
        }
#endif
        using Schedule = std::conditional_t<kAder, RotationProfile<order>, RkRotation>;
        std::array<Schedule, steps.size()> profiles;
        int const first = slot(start);
        auto const active = std::span(profiles).subspan(first, varying ? finest - first + 1 : 0);
        if (varying) {
            sampleRotation(active, scale_, startScale, tick * stepSize(finest),
                std::span(steps).subspan(first));
        }
        bool endpointLimited = false;
#ifdef OCTOII_CUDA
        constexpr auto limiter = isSrhd ? astro_cuda::hydro::Limiter::component :
                                         astro_cuda::hydro::Limiter::moments;
        auto const target = [](Grid &g) -> Fields & { return g.np1State_; };
        auto const finishLimiter = [&](auto *batch) {
            if (weno || !batch || !*batch)
                return;
            if (!endpointLimited && !(kAder && closed)) {
                if (local) batch->select(finish, finish);
                endpointLimited = batch->limited(grids_, target, limiter, true, hasTracer, false);
            }
            if constexpr (hasTracer) {
                if (endpointLimited) {
                    auto const collect = [&](std::size_t p) {
                        if (owns(p) && region(p).level >= finish) {
                            grids_[p].collectLimited(limiterStorage(p, RK::stageCount() - 1),
                                moments_[p], *batch, p, tick + 1 == fineSteps);
                        }
                    };
                    if (kAder && local && !partition_ && speciesCount_ < 2)
                        batch->template endpointPatches<true>(size(), collect);
                    else
                        for (std::size_t p = 0; p < size(); ++p) collect(p);
                }
            }
        };
        if (!weno && local && batch && !partition_ && speciesCount_ < 2) {
            if constexpr (supportsBatch) {
                auto const addDrift = [&](size_t p, int s, Fields const &fields) {
                    if constexpr (hasTracer) {
                        double const weight = kAder ? 1. : RK::b(s);
                        moments_[p].drift(fields, -weight * stepSize(region(p).level) *
                            Moments::volume(grids_[p].cellWidth_));
                    }
                };
                if constexpr (!kAder) {
                    onOwners([&](size_t p) {
                        if constexpr (isSrhd)
                            if (tick) return;    // fully resident until synchronization
                        int const level = region(p).level;
                        if (level < start) return;
                        auto &grid = grids_[p];
                        if (level > coarsest) grid.nState_.swap(grid.np1State_);
                        grid.prepareStage(0);
                        if (drift) addDrift(p, 0, grid.np1State_);
                        if constexpr (D == 3 && hasTracer) {
                            if (varying) {
                                double const w = profiles[level].factor[2];
                                grid.motion_.omega = {batchRate.x * w, batchRate.y * w,
                                    batchRate.z * w, RotationClock::supercomoving};
                            }
                        }
                    });
                }
                // synchronizeTau needs just the energy mean at the waiting
                // parent's midpoint. Keep its two coefficients in the usual
                // predictor slots, including donors seen only across corners.
                auto const saveEnergy = [&](int p, int i, double a, double b) {
                    if constexpr (kAder) {
                        using Basis = ader::Basis<D, order, Degree::total>;
                        int const zero = Basis::average[0];
                        int const two = Basis::time[Basis::time[zero].higher].higher;
                        auto &energy = grids_[p].spaceTime_[D + 1];
                        energy[zero][i] = a;
                        energy[two][i] = b;
                    } else if constexpr (hasTracer) {
                        auto &stages = grids_[p].stageStates_;
                        stages[0][D + 1][0][i] = a;
                        stages[1][D + 1][0][i] = b;
                    }
                };
                if (!batch->template subcycle<kAder>(grids_, target, finish, drift,
                        active, addDrift, saveEnergy))
                    throw ReplayLocalHydro{};
                endpointLimited = true;
                finishLimiter(batch);
            }
        } else
#endif
        if constexpr (kAder) {
            auto const sample = [&](int level) -> RotationSample<order> {
                return {.profile = varying ? &profiles[slot(level)] : nullptr};
            };
            // The synchronized start was reconstructed before the CFL
            // snapshot (and again after split sources). At subsequent
            // ticks only newly active patches can overwrite predictors.
            if (weno && tick)
                exchangeTraces(start, Trace::state);
            // ADER normally needs only the remote predictor. Refresh just
            // the incident means after split sources and tau synchronization.
            // WENO already published those means for reconstruction.
            if (partition_ && !weno)
                partition_->template halos<distributed::HaloStencil::interfaces>(
                    start, layout_, Grid::kFieldCount, 0, [&](Cell c, bool, auto const &transfer) {
                        for (auto &field : grids_[c.patch].np1State_)
                            transfer(field[0][c.index]);
                    });
            checkedPhase([&] {
                OCTOII_APEX_PHASE(predictTime, "hydro.ader.predict");
#ifdef OCTOII_CUDA
                if (!batch || distributedGpu)
#endif
                    detectShocks(initial);
                if (weno && tick)
                    limit(0, initial);
#ifdef OCTOII_CUDA
                preparePartition(start, finish);
                if (batch) {
                    batch->startMixture(grids_, composition, true);
                    endpointLimited = batch->predict(grids_, target,
                        [](Grid &grid) -> auto & { return grid.spaceTime_; }, active, drift,
                        weno ? astro_cuda::hydro::AderEndpoint::host :
                               astro_cuda::hydro::AderEndpoint::patch);
                    batch->exportPrediction(grids_, composition);
                    return;
                }
#endif
                onOwners([&](size_t p) {
                    int const level = initial.level(layout_, p);
                    if (level >= start) {
                        if (overlap)
                            grids_[p].template aderVolume<true>(stepSize(level), nullptr, sample(level));
                        else
                            grids_[p].aderPredict(stepSize(level), nullptr, sample(level));
                    }
                });
            });
            // Publish predictors before solving internal faces. Keep the
            // shared interfaces after unpack, for every fine substep.
            auto const interiors = [&] {
                onOwners([&](size_t p) {
                    int const level = initial.level(layout_, p);
                    if (level < start) return;
                    auto &grid = grids_[p];
                    if (overlap) grid.aderInterior(stepSize(level), sample(level));
                    if (drift)
                        moments_[p].drift(grid.spaceTime_,
                            -stepSize(level) * Moments::volume(grid.cellWidth_));
                });
            };
            checkedPhase([&] {
                distributed::InteriorWork const work(interiors);
                exchangeTraces(start, Trace::predictor, overlap ? &work : nullptr);
                if (!overlap && drift) interiors();
#ifdef OCTOII_CUDA
                if (batch) {
                    if (distributedGpu) batch->shockNormals(grids_);
                    batch->importMixture(grids_, composition, -1);
                    if (distributedGpu)
                        batch->correct(grids_, target, [](Grid &grid) -> auto & {
                            return grid.spaceTime_;
                        }, varying);
                    batch->finishMixture(grids_, composition, -1);
                    return;
                }
#endif
                OCTOII_APEX_PHASE(fluxTime, "hydro.ader.faces");
                faces_.forFaces(layout_, exchange_.interfaces, [&](Interface const &face, size_t) {
                    int const left = initial.level(layout_, face.left.patch);
                    int const right = initial.level(layout_, face.right.patch);
                    int const level = std::max(left, right);
                    if (level >= start) {
                        int const timeChild = local && left != right ?
                            initial.substep(std::min(left, right)) : -1;
                        MassModes mass;
                        auto const flux = aderFlux(
                            face, timeChild, right - left, sample(level), speciesCount_ > 1 ? &mass : nullptr);
                        if (speciesCount_ > 1)
                            transportSpecies(face, mass, stepSize(level), initial, timeChild);
                        if (!interfaceMass_.empty())
                            recordMass(face, stepSize(level) * flux[D][0]);
                        lift(face, 1, flux, stepSize(level), 0);
                        lift(face, -1, flux, stepSize(level), 0);
                    }
                });
            });
#ifdef OCTOII_CUDA
            if (!distributedGpu) finishLimiter(batch);
#endif
        } else {
            if (local) {
                onOwners([&](size_t p) {
                    int const level = region(p).level;
                    if (level >= start && level > coarsest) {
                        grids_[p].nState_.swap(grids_[p].np1State_);
                    }
                });
            }
#ifdef OCTOII_CUDA
            if constexpr (supportsBatch) {
                if (closed) {
                    // No pending coarse predictor or
                    // interlevel flux register can observe these stages.
                    for (auto &grid : grids_)
                        grid.prepareStage(0);
                    endpointLimited = batch->limited(grids_, target, limiter, true,
                        hasTracer, true, active);
                    if constexpr (D == 3 && hasTracer) {
                        if (endpointLimited && varying) {
                            double const w = active[0].factor[2];
                            for (auto &grid : grids_)
                                grid.motion_.omega = {batchRate.x * w, batchRate.y * w,
                                    batchRate.z * w, RotationClock::supercomoving};
                        }
                    }
                }
            }
#endif
            for (int s = 0; !endpointLimited && s < RK::stageCount(); ++s) {
                OCTOII_APEX_PHASE(stageTime, "hydro.rk.stage");
                Stage const stage{s, start, initial.waitingStep};
                std::array<Options::Grid::Omega, steps.size()> rates;
                if (varying) {
                    for (int level = first; level <= finest; ++level) {
                        double const w = profiles[level].factor[s];
                        rates[level] = {batchRate.x * w, batchRate.y * w, batchRate.z * w,
                            RotationClock::supercomoving};
                    }
                }
                if constexpr (D == 3 && hasTracer) {
                    if (varying && partition_) {
                        // Both sides solve a shared face. The remote fine owner
                        // and the coarse provisional trace need their own rates.
                        for (size_t p = 0; p < size(); ++p) {
                            if (!owns(p) && region(p).level >= start) {
                                grids_[p].motion_.omega = rates[slot(region(p).level)];
                            }
                        }
                    }
                }
                onOwners([&](size_t p) {
                    if (region(p).level >= start) {
                        if constexpr (D == 3 && hasTracer) {
                            if (varying) {
                                grids_[p].motion_.omega = rates[slot(region(p).level)];
                            }
                        }
#ifdef OCTOII_CUDA
                        if (!combined || (s == 0 && !closed))
#endif
                            grids_[p].prepareStage(s);
                        // Stage zero uses the accepted (or previous substep)
                        // polynomial. Later stages need means before exchange.
                        if (weno && s && speciesCount_ > 1) {
                            auto &b = grids_[p].species_;
                            b.template prepare<D, order, Degree::total, RK>(s);
                            weno::boundSpeciesMeans(b, state(p).getDensity());
                        }
                        if constexpr (hasTracer) {
                            if (drift) {
                                moments_[p].drift(state(p), -RK::b(s) * stepSize(region(p).level) *
                                    Moments::volume(grids_[p].cellWidth_));
                            }
                        }
                    }
                });
                bool const reconstruct = !weno || tick || s;
                if (reconstruct)
                    exchangeTraces(start, !local ? Trace::state : s == 0 ? Trace::rkStart :
                            s == 1 ? Trace::rkFirst : Trace::rkSecond);
#ifdef OCTOII_CUDA
                bool limitedStage = false;
                auto const increment = [&](Grid &grid) -> Fields & {
                    return combined ? grid.np1State_ : grid.stageStates_[s];
                };
#endif
                checkedPhase([&] {
                    if constexpr (hasTracer) {
#ifdef OCTOII_CUDA
                        if (!batch || distributedGpu)
#endif
                            detectShocks(stage);
                    }
#ifdef OCTOII_CUDA
                    if constexpr (supportsBatch) {
                        preparePartition(start, finish);
                        if (!weno && batch && s == 0) {
                            batch->startMixture(grids_, composition, false);
                            if (combined) batch->begin(grids_);
                            else batch->saveBoundary(grids_);
                        }
                        if (distributedGpu && local) {
                            batch->importHistory(grids_, [&](Grid const &grid) -> Fields const & {
                                return s ? grid.stageStates_[s - 1] : grid.nState_;
                            }, s);
                        }
                        if (!weno && batch && batch->limited(grids_, target, limiter, true, false,
                                false, {}, s)) {
                            limitedStage = true;
                            batch->prepareMixture(grids_, composition, s);
                            if (!distributedGpu)
                                batch->applyLimited(grids_, increment, s, active);
                            return;
                        }
                    }
#endif
                    if (reconstruct)
                        limit(s, stage, s != 0);
                    OCTOII_APEX_PHASE(derivativeTime, "hydro.rk.derivative");
#ifdef OCTOII_CUDA
                    if (batch) {
                        if constexpr (supportsBatch) {
                            if (distributedGpu) {
                                // Host fallback must also publish the final admissible trace.
                                onOwners([&](size_t p) {
                                    if (region(p).level >= start) grids_[p].enforceRealizability();
                                });
                                if (speciesCount_ > 1) {
                                    batch->pack(grids_, true, combined ? s : -1);
                                    batch->prepareMixture(grids_, composition, s);
                                }
                                return;
                            }
                            if (combined) {
                                for (auto &grid : grids_)
                                    grid.enforceRealizability();
                                batch->advanceStage(grids_,
                                    [](Grid &grid) -> Fields & { return grid.np1State_; }, s, active);
                                return;
                            }
                            if (weno && local && !s) {
                                // Match the admissible start used by the host halo
                                // predictor and the device mortar predictor. Save only
                                // active levels so waiting parents retain their history.
                                if (tick || !hasTracer)
                                    onOwners([&](size_t p) {
                                        if (region(p).level >= start)
                                            grids_[p].nState_ = state(p);
                                    });
                                batch->saveBoundary(grids_);
                            }
                            batch->derivative(grids_, increment, weno, active, s);
                        }
                    } else
#endif
                    {
                        onOwners([&](size_t p) {
                            int const level = region(p).level;
                            if (level >= start) {
                                auto &grid = grids_[p];
                                if (overlap) {
                                    if constexpr (!isHelmholtz)
                                        grid.enforceRealizability();
                                    grid.prepareDerivative(stepSize(level), s);
                                    if constexpr (isHelmholtz)
                                        grid.enforceRealizability();
                                } else {
                                    grid.stageDerivative(stepSize(level), s);
                                }
                                // Mixed predictors on local and remote owners must
                                // use the same admissible start (including tau).
                                if (weno && local && !s && (tick || !hasTracer))
                                    grid.nState_ = grid.np1State_;
                            }
                        });
                    }
                });
                // Send only admissible traces. The remaining local derivative
                // writes this stage's increment and leaves those traces intact.
                // Drain the exchange before the existing face failure vote.
                auto const interiors = [&] {
                    onOwners([&](size_t p) {
                        int const level = region(p).level;
                        if (level >= start) {
                            auto &grid = grids_[p];
                            grid.computeTimeDerivative(stepSize(level), grid.stageStates_[s], false);
                        }
                    });
                };
                checkedPhase([&] {
                    distributed::InteriorWork const work(interiors);
                    exchangeTraces(start, s ? Trace::limited : Trace::limitedStart,
                        overlap ? &work : nullptr);
#ifdef OCTOII_CUDA
                    if (batch) {
                        if constexpr (supportsBatch) {
                            if (distributedGpu) {
                                if constexpr (hasTracer) batch->shockNormals(grids_);
                                batch->importMixture(grids_, composition, s);
                                if (limitedStage)
                                    batch->applyLimited(grids_, increment, s, active);
                                else if (combined)
                                    batch->advanceStage(grids_, target, s, active);
                                else
                                    batch->derivative(grids_, increment, true, active, s);
                            }
                            batch->finishMixture(grids_, composition, s);
                        }
                        return;
                    }
#endif
                    OCTOII_APEX_PHASE(fluxTime, "hydro.rk.faces");
                    if constexpr (isHelmholtz && D == 3)
                        if (diode_.enabled)
                            diodeFaces(start, [&](Cell c, int axis, int sign, double *transfer) {
                                diodeFlux(c, axis, sign, transfer, stepSize(region(c.patch).level), s);
                            });
                    faces_.forFaces(layout_, exchange_.interfaces, [&](Interface const &face, size_t mixed) {
                        int const level =
                            std::max(region(face.left.patch).level, region(face.right.patch).level);
                        if (local && face.half >= 0) {
                            if (level >= start) {
                                subcycleFlux(face, corrections_[mixed], stepSize(level), stage);
                            }
                        } else if (level >= start) {
                            auto const flux = solve(face, {}, {});
                            if (!interfaceMass_.empty())
                                recordMass(face, RK::b(s) * stepSize(level) * flux[D][0]);
                            if (speciesCount_ > 1)
                                transportSpecies(face, flux[D], stepSize(level), stage);
                            lift(face, 1, flux, stepSize(level), s);
                            lift(face, -1, flux, stepSize(level), s);
                        }
                    });
                });
            }
            OCTOII_APEX_PHASE(combineTime, "hydro.rk.combine");
            onOwners([&](size_t p) {
#ifdef OCTOII_CUDA
                if (combined) return;
#endif
                if (region(p).level >= finish) {
                    grids_[p].combineStages(RK::stageCount(), RK::b);
                }
            });
#ifdef OCTOII_CUDA
            if constexpr (supportsBatch)
                if (!distributedGpu) finishLimiter(batch);
#endif
        }
        OCTOII_APEX_PHASE(endpointTime, "hydro.endpoint");
        exchangeTraces(finish, Trace::endpoint);
        constexpr int scratch = RK::stageCount() - 1;
        bool const synchronized = !weno && hasTracer && tick + 1 == fineSteps;
        // A distributed limiter reads the new neighbor state, so it must
        // follow the endpoint exchange and share the usual failure reduction.
        auto const limitEndpoint = [&] {
#ifdef OCTOII_CUDA
            if constexpr (supportsBatch)
                if (distributedGpu) finishLimiter(batch);
#endif
            if (!endpointLimited) limit(scratch, endpoint, true, moments_, synchronized);
        };
        // Finish the failure reduction before any site starts collecting
        // moment sums. A waiting parent still needs its predictor storage.
        if constexpr (hasTracer) {
            if (synchronized) {
                if (!endpointLimited)
                    checkedPhase(limitEndpoint);
                restoreMoments(scratch, moments_);
            }
        }
        checkedPhase([&] {
            if (!synchronized && !endpointLimited) {
                limitEndpoint();
            }
#ifdef OCTOII_CUDA
            if constexpr (supportsBatch) {
                if ((retainMass || speciesCount_ > 1) && batch && tick + 1 == fineSteps) {
                    batch->exportMixtureTransfers(grids_, layout_, exchange_.interfaces,
                        speciesMass_, composition, local);
                    batch->exportMassFluxes(grids_, layout_, exchange_.interfaces, interfaceMass_,
                        [](Grid &grid, int d) { return grid.species_.flux(d); }, local);
                }
            }
#endif
            onOwners([&](size_t p) {
                if (endpoint.level(layout_, p) >= finish) {
                    bool const local = isHelmholtz && speciesCount_ > 1 && getOptions().hydro.localPlasma();
                    if constexpr (!hasTracer) {
                        if (!endpointLimited && !local) {
                            if constexpr (isHelmholtz) {
                                if (saveSpeeds && tick + 1 == fineSteps) {
                                    speeds_[p] = grids_[p].checkEndpointSpeeds();
                                    return;
                                }
                            }
                            grids_[p].enforceRealizability();
                        }
                    } else {
                        synchronizeTau(p, endpoint);
                    }
                    if (speciesCount_ > 1 && tick + 1 < fineSteps) {
                        auto& b = grids_[p].species_;
                        if (local)
                            for (auto rho : state(p).getDensity()[0])
                                if (!(rho > 0))
                                    throw typename Grid::InvalidMean();
#ifdef OCTOII_CUDA
                        if (deviceComposition_) {
                            b.limited |= astro_cuda::species_device::limit<D, order, Degree::total>(
                                b.trial, speciesCount_, state(p).getDensity(), &b.initial());
                            return;
                        }
#endif
                        b.limited |=
                            std::ranges::any_of(b.trial.density, [](double x) { return x < 0; });
                        b.trial.template limit<D, order, Degree::total>(
                            speciesCount_, state(p).getDensity(), &b.initial());
                        if (local) {
                            if constexpr (isHelmholtz && D == 3) {
                                if (diode_.preserveRotation) {
                                    Grid::template checkPlasma<true, true>(state(p), region(p).box, b.trial);
                                    return;
                                }
                            }
                            grids_[p].enforceRealizability();
                        }
                    }
                }
            });
        });
        initial = endpoint;
    }
#ifdef OCTOII_CUDA
    if constexpr (Grid::kSpeciesDevice) {
        if (partition_ && speciesCount_ > 1 && distributed::profile::enabled) {
            size_t cells = 0;
            for (size_t p = 0; p < size(); ++p)
                if (owns(p) && (deviceComposition_ || grids_[p].deviceSpecies_.active))
                    cells += grids_[p].species_.cells;
            if (cells)
                std::fprintf(stderr, "amr_cuda_species site=%zu owned=%zu coupled=%d\n",
                    distributed::rank(), cells, int(deviceComposition_));
        }
    }
    if (distributedGpu && distributed::profile::enabled)
        std::fprintf(stderr, "amr_cuda_hydro site=%zu owned=%zu imported=%d waiting_ticks=%d\n",
            distributed::rank(), batch->ownedCells(), batch->importedCells(), waitingTicks);
#endif
}

}    // namespace amr
