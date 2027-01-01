// Included inside HyperSubgrid. ADER and Runge–Kutta integration, source terms and retry.

#ifdef OCTOII_CUDA
private:
    // Only the mean derivative is defined for a uniform finite-volume
    // stage. IMEX callers may add a source to this buffer before combining.
    static void clearWenoIncrements(Subgrid &stage) {
        for (int f = 0; f < kFieldCount; ++f)
            for (int m = 1; m < kModeVolume; ++m)
                stage[f][m] = kZero;
    }

    // A standalone predictor exposes its unlimited update. A complete
    // source-free step can instead keep the entire corrector resident.
    template <bool needMeans>
    bool tryCudaAder(Type dt, Moments *budget = nullptr) requires(kAder) {
        bool const weno = getOptions().hydro.weno();
        // WENO needs its own endpoint reconstruction and species start.
        if (weno && (budget || species_.count > 1))
            return false;
        if constexpr (interiorWidth > 0 && kModeCount == 3 && degree == Degree::total &&
            !kPhysical && (!needMeans || kPredictorMeans) &&
            std::is_same_v<ShockControl, TransverseShocks<kDimensionCount>> &&
            !kSRHD && astro_cuda::hydro::uniformSupported<kDimensionCount, State<Type>>) {
            if (interior.volume() <= std::numeric_limits<int>::max() &&
                astro_cuda::enabled(interior.volume() * std::max(1, species_.count))) {
                if (weno)
                    reconstructWeno();
                using Endpoint = astro_cuda::hydro::AderEndpoint;
                ShockControl shocks;
                detectShocks(shocks, spaceTime_, false);
                auto &batch = astro_cuda::hydro::uniformBatch<kDimensionCount, State<Type>>(
                    cudaBatch_, kInteriorWidth, dt, cellWidth_, shocks.empty() ? nullptr : &shocks,
                    species_.count);
                std::span grids(this, 1);
                startUniformMixture(batch, grids);
                bool const limited = batch.predict(grids, [](auto &g) -> auto & { return g.np1State_; },
                    [](auto &g) -> auto & { return g.spaceTime_; }, {}, needMeans,
                    budget ? Endpoint::uniform : Endpoint::host);
                finishUniformMixture(batch, grids);
                if constexpr (needMeans && kConserveMoments) {
                    if (budget) {
                        // The projection weights reuse the space-time mean rows.
                        budget->drift(spaceTime_, -dt * Moments::volume(cellWidth_));
                        if (limited) {
                            collectLimited(spaceTime_, *budget, batch, 0, true);
                            projectLimited(spaceTime_, *budget);
                        } else {
                            limit<true>(spaceTime_, *budget);
                        }
                    }
                }
                return true;
            }
        }
        return false;
    }
public:
#endif
    // Each cell predicts independently, then the corrector integrates both
    // sides of every internal face. A patch delegates its exterior to AMR.
    template <bool useLimiter = true, typename Source = std::nullptr_t, bool needMeans = false>
    void aderPredict(Type dt, Source const& source = nullptr,
        amr::RotationSample<kModeCount> sample = {})
        requires(kAder)
    {
#ifdef OCTOII_CUDA
        if constexpr (std::is_same_v<Source, std::nullptr_t>) {
            if ((useLimiter || species_.count > 1) && tryCudaAder<needMeans>(dt))
                return;
        }
#endif
        if constexpr (interiorWidth > 0)
            if (getOptions().hydro.weno())
                reconstructWeno();
        // Read the old means before the volume update. The predictor overwrites
        // the pressure scratch row, leaving only the directional flags live.
        ShockControl shocks;
        if constexpr (kShockControl)
            detectShocks(shocks, spaceTime_, false);
        aderVolume<useLimiter>(dt, source, sample);
        aderInterior(dt, sample, shocks);
    }
private:
    // The predictor determines every outgoing trace. Interior faces
    // update the trial state without modifying the space-time modes.
    template <bool useLimiter, typename Source>
    void aderVolume(Type dt, Source const& source, amr::RotationSample<kModeCount> sample)
        requires(kAder)
    {
        Type const scale = kTwo * dt / cellWidth_;
        if constexpr (interiorWidth > 0)
            species_.begin(kDimensionCount, kPhysical ? interior.volume() / interiorWidth : 0);
        if (!species_.storage.empty())
            species_.weight = dt / cellWidth_;
        if (species_.count > 1) {
            if constexpr (interiorWidth > 0 && kSpecies)
                reconstructSpecies();
            species_.start(kModeVolume, 1, kModeSize<kDimensionCount + 1, kModeCount, degree>);
        }
#ifdef OCTOII_CUDA
        beginSpeciesTransport();
#endif
        forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
            using Local = ader::Predictor<V, kDimensionCount, kModeCount, degree, State>;
            size_t const i = interior.flatten(point);
            Modes<V> update;
            for (int f = 0; f < kFieldCount; ++f) {
                update[f] = cell_simd::load<V>(np1State_[f], i);
            }
            withMotion<V>(i, [&](auto const& motion) {
                auto const q = [&] {
                    if constexpr (std::is_same_v<Source, std::nullptr_t>) {
                        return Local::template predict<useLimiter>(
                            update, dt, cellWidth_, nullptr, motion);
                    } else {
                        return Local::template predict<useLimiter>(update, dt, cellWidth_,
                            [&](auto& nodes) { source(point, nodes); }, motion);
                    }
                }();
                // Constant test functions have no volume flux derivative.
                // Moving frames and species still consume the local update.
                if (!getOptions().hydro.weno() || species_.count > 1 ||
                    !std::is_same_v<std::remove_cvref_t<decltype(motion)>, std::nullptr_t>)
                    Local::addVolume(update, q, scale, motion, dt);
                if constexpr (kSpecies) {
                    if (species_.count > 1) {
                        // Solve only the departure from the cell's uniform
                        // mixture. Its constant part follows the gas predictor
                        // exactly, including any positivity rescaling.
                        auto const rho = cell_simd::load<V>(np1State_.getDensity(), i);
                        species::AderCell<V, kDimensionCount, kModeCount, degree, State> const
                            local(q, dt / cellWidth_, motion);
                        int hostCount = species_.count;
#ifdef OCTOII_CUDA
                        if constexpr (kSpeciesDevice && kModeCount > 1) {
                            if (deviceSpecies_.active) {
                                hostCount = 0;
                                for (int d = 0; d < kDimensionCount; ++d)
                                    deviceSpecies_.volume.template capture<V>(species_, scale, i, d,
                                        [&](int j) { return local.velocity(d, j); },
                                        rho, update[kDimensionCount], q[kDimensionCount]);
                            }
                        }
#endif
                        for (int s = 0; s < hostCount; ++s) {
                            auto value = species_.initial().template load<V, kModeVolume>(s, i);
                            V const fraction = value[0] / rho[0];
                            for (int m = 0; m < kModeVolume; ++m)
                                value[m] -= fraction * rho[m];
                            auto st = local.predict(value);
                            for (int m = 0; m < kModeVolume; ++m)
                                value[m] += fraction * update[kDimensionCount][m];
                            for (size_t m = 0; m < st.size(); ++m)
                                st[m] += fraction * q[kDimensionCount][m];
                            species_.increments[0].store(s, i, st);
                            species_.trial.store(s, i, value);
                        }
                    }
                }
                for (int f = 0; f < kFieldCount; ++f) {
                    cell_simd::store(spaceTime_[f], i, q[f]);
                    cell_simd::store(np1State_[f], i, update[f]);
                }
            }, sample);
        });
    }
    void aderInterior(Type dt, amr::RotationSample<kModeCount> sample,
        ShockControl const &shocks = {}) requires(kAder) {
        Type const scale = kTwo * dt / cellWidth_;
        for (int dim = 0; dim < kDimensionCount; ++dim) {
            auto const stride = interior.strides()[dim];
            aderFaces(dim, interior.shrink(dim, {1, 0}), -stride, scale, shocks, sample);
            if constexpr (interiorWidth > 0) {
                aderFaces(dim, interior.slice(dim, 0), (kInteriorWidth - 1) * stride, scale, shocks);
            }
        }
#ifdef OCTOII_CUDA
        finishSpeciesTransport(scale);
#endif
    }
public:
    template <bool useLimiter = true, typename Source = std::nullptr_t>
    Subgrid& aderStep(Type dt, Source const& source = nullptr)
        requires(kAder && interiorWidth > 0)
    {
        Moments moments;
        constexpr bool drift = kConserveMoments && useLimiter &&
            std::is_same_v<Source, std::nullptr_t>;
        if constexpr (drift) {
            if (!getOptions().hydro.weno())
                moments.drift(np1State_, dt * Moments::volume(cellWidth_));
#ifdef OCTOII_CUDA
            if constexpr (std::is_void_v<PressureLimiter>) {
                if (tryCudaAder<true>(dt, &moments)) {
                    synchronizeTau(spaceTime_);
                    advectSpecies();
                    return np1State_;
                }
            }
#endif
        }
        aderPredict<useLimiter, Source, drift>(dt, source);
        if (getOptions().hydro.weno()) {
            reconstructWeno();
        } else if constexpr (useLimiter) {
            // Correct only the integrated volume term. The face moments
            // already include the jump in position across a periodic seam.
            if constexpr (drift) {
                moments.drift(spaceTime_, -dt * Moments::volume(cellWidth_));
            }
            limit<kConserveMoments>(spaceTime_, moments);
        } else {
            checkMeans();
        }
        synchronizeTau(spaceTime_);
        advectSpecies();
        return np1State_;
    }

    // A coupled integrator can solve its local source between forming the
    // stage state and evaluating transport.
    Subgrid& prepareStage(int stageIndex) {
        combineStages(stageIndex, [stageIndex](int j) { return kButcherTable.a(stageIndex, j); });
        // IMEX callers need reconstructed data before their local source solve.
        if constexpr (interiorWidth > 0)
            if (getOptions().hydro.weno())
                reconstructWeno();
        return np1State_;
    }
    // Forward any uniform face data (e.g. optical depth) to the state's Riemann solver.
    Subgrid& stageDerivative(Type const& timeStepSize, int stageIndex, auto const&... faceData) {
        if constexpr (kHelmholtz && kModeVolume > 1) {
            // The gas limiter is finished. Form and bound this stage's partial
            // densities before projecting the mixture at means and flux nodes.
            prepareDerivative(timeStepSize, stageIndex);
            auto &stage = stageStates_[stageIndex];
            checkPlasmaStorage(interior, stageSpecies());
            checkMeans(np1State_, &stage, &stageSpecies());
            computeDerivative(&np1State_, timeStepSize, stage, false, faceData...);
            return stage;
        } else {
            return stageDerivativeWithScaling(timeStepSize, stageIndex, [](auto, auto) {}, faceData...);
        }
    }
    // A source cached before limiting must follow the same higher-mode
    // rescaling as the state, including any fallback to the mean.
    Subgrid& stageDerivativeWithScaling(Type const& timeStepSize, int stageIndex,
        auto const& onScale, auto const&... faceData) {
#ifdef OCTOII_CUDA
        if constexpr (kCudaM1 && sizeof...(faceData) <= 1) {
            if (interior.volume() <= std::numeric_limits<int>::max() &&
                astro_cuda::enabled(interior.volume()) &&
                astro_cuda::limitedM1(cudaBatch_, astro_cuda::hydro::basis<kDimensionCount>(), np1State_,
                    &stageStates_[stageIndex], kInteriorWidth, int(interior.volume()),
                    kTwo * timeStepSize / cellWidth_, (0. + ... + faceData), onScale)) {
                if (getOptions().hydro.weno())
                    clearWenoIncrements(stageStates_[stageIndex]);
                return stageStates_[stageIndex];
            }
        }
#endif
        if constexpr (!kHelmholtz)
            enforceRealizability(np1State_, onScale);
#ifdef OCTOII_CUDA
        if constexpr (interiorWidth > 0 && kModeCount == 3 && degree == Degree::total &&
            !kPhysical && sizeof...(faceData) == 0 &&
            std::is_same_v<ShockControl, TransverseShocks<kDimensionCount>> &&
            astro_cuda::hydro::uniformSupported<kDimensionCount, State<Type>>) {
            if ((!getOptions().hydro.weno() || species_.count <= 1) &&
                (!species_.count || std::is_same_v<Integrator, Rk3Stage3<double>>) &&
                interior.volume() <= std::numeric_limits<int>::max() &&
                astro_cuda::enabled(interior.volume() * std::max(1, species_.count))) {
                auto& stage = stageStates_[stageIndex];
                ShockControl shocks;
                if constexpr (kShockControl) {
                    detectShocks(shocks, stage, false);
                }
                auto &batch = astro_cuda::hydro::uniformBatch<kDimensionCount, State<Type>>(
                    cudaBatch_, kInteriorWidth, timeStepSize, cellWidth_, &shocks, species_.count);
                std::span grids(this, 1);
                if (stageIndex == 0)
                    startUniformMixture(batch, grids);
                batch.derivative(grids, [&](auto &) -> auto & { return stage; }, true, {},
                    species_.count > 1 ? stageIndex : 0);
                if (getOptions().hydro.weno())
                    clearWenoIncrements(stage);
                if (stageIndex == 2)
                    finishUniformMixture(batch, grids);
                return stage;
            }
        }
#endif
        prepareDerivative(timeStepSize, stageIndex);
        if constexpr (kHelmholtz)
            enforceRealizability(np1State_, onScale);
        computeTimeDerivative(timeStepSize, stageStates_[stageIndex], false, faceData...);
        return stageStates_[stageIndex];
    }
private:
    void prepareDerivative(Type const& timeStepSize, int stageIndex) {
        if constexpr (kMHD) {
            ct_.start(stageIndex);
        }
        if constexpr (kSpecies && requires { kButcherTable.b(stageIndex); }) {
            if constexpr (interiorWidth > 0) {
                if (stageIndex == 0 && species_.count > 1)
                    species_.begin(
                        kDimensionCount, kPhysical ? interior.volume() / interiorWidth : 0);
            }
            if (!species_.storage.empty())
                species_.weight = kButcherTable.b(stageIndex) * timeStepSize / cellWidth_;
            if constexpr (kHelmholtz) {
                if (species_.count > 1) {
                    for (auto rho : np1State_.getDensity()[0])
                        if (!(rho > 0))
                            throw InvalidMean();
                }
            }
            if (species_.count > 1) {
                if constexpr (interiorWidth > 0) {
                    if (getOptions().hydro.weno()) {
                        weno::prepareSpecies<dimensionCount, modeCount, degree, interiorWidth, Integrator>(
                            species_, stageIndex, interior, domain, np1State_.getDensity());
                        return;
                    }
                }
                if (interiorWidth || !getOptions().hydro.weno() || !stageIndex)
                    species_.template prepare<dimensionCount, kModeCount, degree, Integrator>(stageIndex);
#ifdef OCTOII_CUDA
                if constexpr (kSpeciesDevice) {
                    if (astro_cuda::enabled(species_.density.size())) {
                        astro_cuda::species_device::limit<dimensionCount, kModeCount, degree>(
                            species_.trial, species_.count, np1State_.getDensity(), &species_.initial());
                        return;
                    }
                }
#endif
                species_.trial.template limit<dimensionCount, kModeCount, degree>(
                    species_.count, np1State_.getDensity(), &species_.initial());
            }
        }
    }
public:
    template <bool useLimiter = true>
    Subgrid& subStep(Type const& timeStepSize, int stageIndex, auto const&... faceData) {
        prepareStage(stageIndex);
        bool const checkInFlux = reusePlasma();
        if (checkInFlux)
            checkMeans(np1State_, &stageStates_[stageIndex]);
        if constexpr (useLimiter) {
            // This stage's increment is still free for the limiter's directional sums.
            if (!getOptions().hydro.weno())
                limit(stageStates_[stageIndex], {}, !checkInFlux);
        } else if constexpr (requires { np1State_.getTau(); }) {
            checkMeans(np1State_);
        }
        if constexpr (kHelmholtz) {
            if (checkInFlux) {
                prepareDerivative(timeStepSize, stageIndex);
                auto &stage = stageStates_[stageIndex];
                computeDerivative(&np1State_, timeStepSize, stage, false, faceData...);
                return stage;
            }
        }
        return stageDerivative(timeStepSize, stageIndex, faceData...);
    }
    template <bool useLimiter = true>
    Subgrid& endStep(auto const&... finish) {
        return completeStep<useLimiter>(nullptr, finish...);
    }
private:
    template <bool useLimiter>
    Subgrid &completeStep(Type *nextCfl, auto const &...finish) {
        combineStages(kRkStageCount, [](int j) { return kButcherTable.b(j); });
        (finish(np1State_), ...);
        bool const mixture = kHelmholtz && nextCfl && species_.count > 1;
        auto& result = finishStep<useLimiter>(mixture ? nullptr : nextCfl);
        if constexpr (interiorWidth > 0)
            advectSpecies(mixture ? nextCfl : nullptr);
        return result;
    }
    template <bool useLimiter>
    Subgrid& finishStep(Type *nextCfl = nullptr) {
        if (nextCfl)
            checkMeans(np1State_, &stageStates_.back());
        bool const weno = getOptions().hydro.weno();
        if (weno) {
            if constexpr (interiorWidth > 0)
                reconstructWeno();
        } else if constexpr (useLimiter) {
            limit<kConserveMoments>(stageStates_.back(), {}, !nextCfl);
        }
        if constexpr (requires { np1State_.getTau(); }) {
            if constexpr (!useLimiter) {
#ifdef NDEBUG
                // reconstructWeno checks these means and only writes higher modes.
                if (interiorWidth == 0 || !weno)
#endif
                    checkMeans(np1State_);
            }
            synchronizeTau(stageStates_.back());
        }
        if constexpr (kHelmholtz) {
            if (nextCfl) {
                *nextCfl = waveTimeStep(signalSpeeds(&np1State_));
                return np1State_;
            }
        }
        // The conservative donor correction may change the endpoint mixture.
        if (!kHelmholtz || !species_.started || !getOptions().hydro.localPlasma())
            enforceRealizability();
        if constexpr (kMHD) {
            cleaningSpeed_ = kZero;
        }
        return np1State_;
    }
public:
    template <bool conserve = true>
    void applyLimiter() {
        if constexpr (kModeVolume > 1) {
            if constexpr (kAder) {
                limit<conserve && kConserveMoments>(spaceTime_);
            } else {
                // No live RK increments during initialization.
                limit<conserve && kConserveMoments>(stageStates_.back());
            }
            enforceRealizability();
            if constexpr (kSpecies) {
                if (species_.count)
                    species_.template limit<kDimensionCount, kModeCount, degree>(
                        species_.count, np1State_.getDensity());
            }
        } else {
            checkMeans(np1State_);
        }
    }

    // Physical constraints apply even when smooth transport bypasses slope limiting.
    void enforceRealizability() {
#ifdef OCTOII_CUDA
        if constexpr (kCudaM1) {
            if (!getOptions().hydro.weno() &&
                interior.volume() <= std::numeric_limits<int>::max() &&
                astro_cuda::enabled(interior.volume()) &&
                astro_cuda::limitedM1(cudaBatch_, astro_cuda::hydro::basis<kDimensionCount>(), np1State_,
                    static_cast<Subgrid *>(nullptr), kInteriorWidth, int(interior.volume()), 0., 0.))
                return;
        }
#endif
        enforceRealizability(np1State_);
    }

    // beginStep() saved a common start state for every participating grid.
    // A bad mean cannot be repaired by shrinking nonconstant modes.
    Type advanceRadiation(Type time, Type dt, auto const &attempt, auto *...coupled) {
        if (!std::isfinite(time) || !std::isfinite(dt) ||
            (time > kZero && dt > std::numeric_limits<Type>::max() - time)) {
            throw std::invalid_argument("Invalid radiation step time");
        }
        auto const restore = [&] {
            np1State_ = nState_;
            (coupled->prepareStage(0), ...);
        };
        while (time + dt > time) {
            try {
                attempt(dt);
                return dt;
            } catch (InvalidMean const &) {
                restore();
                dt *= kHalf;
            } catch (...) {
                restore();
                throw;
            }
        }
        throw std::runtime_error("Radiation time step stalled");
    }

    // Adding the rounded remainder can miss the requested checkpoint time by one ulp.
    static Type stepEndTime(Type time, Type dt, Type finalTime) {
        return dt == finalTime - time ? finalTime : time + dt;
    }

    // Use for consecutive advances only. Start a new loop after an external
    // state or EOS change. The grid itself never retains a stale CFL estimate.
    auto hydroStepper() & {
        return [this, next = kZero](Type time, Type stop) mutable {
            if constexpr (kHelmholtz) {
                auto const &h = getOptions().hydro;
                bool mixture = !kSource && kModeVolume > 1 && species_.count > 1 &&
                    h.localPlasma() && !h.weno() && !reacting();
#ifdef OCTOII_CUDA
                if constexpr (kSpeciesDevice)
                    if (mixture && astro_cuda::enabled(species_.density.size()))
                        mixture = false;
#endif
                if (reusePlasma() || mixture)
                    return advanceHydroImpl<true>(time, stop, &next);
                next = kZero;
            }
            return advanceHydro(time, stop);
        };
    }

    template <bool useLimiter = true>
    Type advanceHydro(Type time, Type finalTime) {
        return advanceHydroImpl<useLimiter>(time, finalTime, nullptr);
    }

private:
    // Allow for sound-speed growth before transport. The first half source
    // can add half the energy budget. For a general EOS this is an estimate,
    // so halfSourceStep still checks the actual post-reaction CFL.
    static double reactionCfl(double cfl) requires(kReactive) {
        double fraction;
        if constexpr (kAbel)
            fraction = getOptions().abel.maxEnergyFraction;
#ifdef OCTOII_REACTIVE_HYDRO
        else
            fraction = getOptions().burn.maxEnergyFraction;
#endif
        return cfl / std::sqrt(1. + 0.5 * fraction);
    }

    // Stage zero rebuilds the state from the snapshot even on a retry.
    template <bool useLimiter>
    Type advanceHydroImpl(Type time, Type finalTime, Type *nextCfl) {
        if (!std::isfinite(time) || !std::isfinite(finalTime)) {
            throw std::invalid_argument("Invalid hydro step time");
        }
        if constexpr (kAder) {
            checkMeans();
        }
        Type dt;
        if (nextCfl && *nextCfl > kZero) {
            nState_ = np1State_;
            dt = std::exchange(*nextCfl, kZero);
        } else {
            dt = beginStep();
        }
        if constexpr (!useLimiter) {
            // The SSP coefficient alone does not bound unlimited DG modes.
            // Use the linear-advection safeguards in benchmark/hydro_comparison.md.
            // Keep beginStep() unscaled for callers choosing their own CFL.
            if constexpr (kAder && kModeCount == 3)
                dt *= Type(0.8);
            if constexpr (kAder && kModeCount == 4)
                dt *= Type(0.65);
            if constexpr (kModeCount == 4 && std::is_same_v<Integrator, Rk10Stage4<Type>>)
                dt *= Type(0.45);
        }
        // RK recombines from nState_, so preserve just the fields replaced
        // by the first source. ADER predicts from np1State_ and leaves the
        // original gas snapshot intact. Neither transport keeps the old mixture.
        struct Original {
            using Field = std::array<std::valarray<Type>, kModeVolume>;
            std::array<Field, kAder ? 0 : (kAbel ? 2 : 1)> thermal;
            species::Field mixture;
            int retries = 0;
        };
        std::conditional_t<kReactive, std::optional<Original>, std::nullptr_t> original{};
        if constexpr (kReactive) {
            sourceHeat_ = 0.;
            if (reacting()) {
                if constexpr (!kSource)
                    dt = reactionCfl(dt);
                original.emplace();
                for (size_t f = 0; f < original->thermal.size(); ++f)
                    original->thermal[f] = nState_[kDimensionCount + 1 + f];
                original->mixture = species_;
            }
        }
        dt = std::min(dt, finalTime - time);
        Type savedTime = time;
        if constexpr (kSource) {
            savedTime = domain.time;
        }
        auto const restore = [&] {
            if constexpr (kReactive) {
                if (original) {
                    for (size_t f = 0; f < original->thermal.size(); ++f)
                        nState_[kDimensionCount + 1 + f] = original->thermal[f];
                    static_cast<species::Field&>(species_) = original->mixture;
                    species_.started = species_.limited = species_.substep = false;
                    sourceHeat_ = 0.;
                }
            }
            np1State_ = nState_;
            if constexpr (kSource) {
                domain.time = savedTime;
            }
            if constexpr (kMHD) {
                ct_.restore();
                cleaningSpeed_ = kZero;
            }
        };
        while (time + dt > time) {
            int stage = 0;
            Type work = kZero;
            auto const accept = [&] {
                // The conservative species update has now committed for both
                // RK and ADER. Account external work only on accepted steps.
                if constexpr (kReactive) {
                    if (original)
                        sourceHeat_ += halfSourceStep(dt);
                }
                if constexpr (kSource) {
                    domain.work += work;
                }
                return dt;
            };
            try {
                if constexpr (kReactive) {
                    if (original) {
                        sourceHeat_ = halfSourceStep(dt, 1);
                        for (size_t f = 0; f < original->thermal.size(); ++f)
                            nState_[kDimensionCount + 1 + f] = np1State_[kDimensionCount + 1 + f];
                    }
                }
#ifdef OCTOII_CUDA
                if constexpr (interiorWidth > 0 && kModeCount == 3 && degree == Degree::total &&
                    !kPhysical && !kSource && std::is_same_v<Integrator, Rk3Stage3<double>> &&
                    std::is_same_v<ShockControl, TransverseShocks<kDimensionCount>> &&
                    astro_cuda::hydro::uniformSupported<kDimensionCount, State<Type>>) {
                    if (!getOptions().hydro.weno() &&
                        interior.volume() <= std::numeric_limits<int>::max() &&
                        astro_cuda::enabled(interior.volume() * std::max(1, species_.count))) {
                        std::span grids(this, 1);
                        auto &batch = astro_cuda::hydro::uniformBatch<kDimensionCount, State<Type>>(
                            cudaBatch_, kInteriorWidth, dt, cellWidth_, nullptr, species_.count);
                        prepareStage(0);
                        startUniformMixture(batch, grids);
                        if constexpr (useLimiter && std::is_void_v<PressureLimiter>) {
                            using L = astro_cuda::hydro::Limiter;
                            constexpr auto kind = kSRHD ? L::component : L::moments;
                            if (batch.limited(grids, [](auto &g) -> auto & { return g.np1State_; },
                                    kind, false, kConserveMoments, true)) {
                                stage = kRkStageCount;
                                if constexpr (kConserveMoments) {
                                    auto &scratch = stageStates_.back();
                                    Moments budget;
                                    collectLimited(scratch, budget, batch, 0, true);
                                    projectLimited(scratch, budget);
                                    synchronizeTau(scratch);
                                }
                                finishUniformMixture(batch, grids);
                                advectSpecies();
                                return accept();
                            }
                            // A failed fused attempt may have accumulated face registers.
                            if (species_.count > 1)
                                startUniformMixture(batch, grids);
                        }
                        batch.begin(grids);
                        for (; stage < kRkStageCount; ++stage) {
                            auto &scratch = stageStates_[stage];
                            if constexpr (useLimiter)
                                limit(scratch);
                            else if constexpr (requires { np1State_.getTau(); })
                                checkMeans(np1State_);
                            enforceRealizability();
                            if constexpr (kShockControl) {
                                ShockControl shocks;
                                detectShocks(shocks, scratch, false);
                                batch.refresh(dt, &shocks);
                            }
                            batch.advanceStage(grids, [](auto &g) -> auto & { return g.np1State_; },
                                stage);
                        }
                        finishUniformMixture(batch, grids);
                        finishStep<useLimiter>();
                        advectSpecies();
                        return accept();
                    }
                }
#endif
                if constexpr (kAder) {
                    aderStep<useLimiter>(dt);
                } else {
                    for (; stage < kRkStageCount; ++stage) {
                        if constexpr (kSource) {
                            domain.time = stepEndTime(time, kButcherTable.c(stage) * dt, finalTime);
                        }
                        auto& increment = subStep<useLimiter>(dt, stage);
                        if constexpr (kSource) {
                            work += kButcherTable.b(stage) * domain.addSource(increment, np1State_, dt);
                        }
                    }
                    if constexpr (kSource) {
                        domain.time = stepEndTime(time, dt, finalTime);
                    }
                    completeStep<useLimiter>(nextCfl);
                }
                return accept();
            } catch (InvalidMean const &) {
                if constexpr (kReactive) {
                    if (original) {
                        restore();
                        if (++original->retries > 24)
                            throw;
                        dt *= kHalf;
                        continue;
                    }
                }
                if constexpr (kAder) {
                    restore();
                } else if (stage == 0) {
                    restore();
                    throw;
                }
                dt *= kHalf;
            } catch (...) {
                restore();
                throw;
            }
        }
        restore();
        throw std::runtime_error("Hydro time step stalled");
    }
