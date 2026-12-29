// Included inside HyperSubgrid. Step snapshots, boundary data, signal speeds and diagnostics.

private:
    void resetStepData(double time) {
        if constexpr (kSource) {
            domain.time = time;
            domain.work = kZero;
        }
        if constexpr (kMHD) {
            cleaningSpeed_ = kZero;
        }
    }

    template <bool forPadding>
    auto boundaryHandle(FaceType const face) const {
        // Construct on demand so copies and moves always fetch their own boundary data.
        return [this, face](int const modes = kModeVolume) {
            if constexpr (!forPadding) {
                if (modes < 0 || modes > kModeVolume) {
                    throw std::out_of_range("Invalid boundary mode count");
                }
            }
            return hpx::async([this, face, modes]() {
                auto const dim = face.dimension();
                bool const physical = forPadding && domain.physical(dim);
                auto const sourceFace = forPadding && !physical ? face.flip() : face;
                auto const edge =
                    interior.slice(dim, sourceFace.direction() < 0 ? 0 : kInteriorWidth - 1);
                auto const slice = storageSlice(interior, edge);
                Subgrid bndState = createSubgrid(edge.volume(), modes);
                for (int field = 0; field < kFieldCount; field++) {
                    for (int mode = 0; mode < modes; mode++) {
                        int const source = forPadding ? paddedMode(dim, modes, mode) : mode;
                        bndState[field][mode] = np1State_[field][source][slice];
                    }
                }
                if constexpr (kPhysical) {
                    if (physical) {
                        auto const powers = [=](int mode) {
                            int index = paddedMode(dim, modes, mode);
                            if constexpr (degree == Degree::total) {
                                return dg_detail::gradedPowers<kDimensionCount, kModeCount>[index];
                            } else {
                                std::array<int, kDimensionCount> p;
                                for (int d = kDimensionCount - 1; d >= 0; --d) {
                                    p[d] = index % kModeCount;
                                    index /= kModeCount;
                                }
                                return p;
                            }
                        };
                        int const side = face.direction();
                        if constexpr (requires { domain.ghost(bndState, dim, side, cellWidth_,
                                                   modes, powers); }) {
                            domain.ghost(bndState, dim, side, cellWidth_, modes, powers);
                        } else {
                            domain.ghost(bndState, dim, side, cellWidth_, modes);
                        }
                    }
                }
                return bndState;
            });
        };
    }

    auto maximumSpeeds() const {
        return signalSpeeds(nullptr);
    }

    auto signalSpeeds(Subgrid *trial, species::Field *partial = nullptr) const {
        using std::abs;
        using std::max;
        std::array<Type, kDimensionCount> maximum{};
        forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
            size_t const i = interior.flatten(point);
            auto nodes = solutionNodes<V>(i);
            constexpr int kSpeedNodes = kModeCount == 1 && !kMHD ? 1 : kNodeVolume;
            auto const closures = [&] {
                if constexpr (kHelmholtz)
                    return plasmaClosures<V, true>(trial, stageStates_.back(),
                        partial ? *partial : static_cast<species::Field const &>(species_), i, nodes, partial);
                else
                    return std::array<V, 0>{};
            }();
            std::array<V, kDimensionCount> speeds{};
            withMotion<V>(i, [&]<typename Motion>(Motion const& motion) {
                for (int node = 0; node < kSpeedNodes; ++node) {
                    auto const state = nodeState(nodes, node);
                    auto const accumulate = [&](auto const &...gas) {
                        for (int dim = 0; dim < kDimensionCount; ++dim) {
                            auto const waves = state.eigenvalues(dim, gas...);
                            V lower = waves.lower(), upper = waves.upper();
                            if constexpr (!std::is_same_v<Motion, std::nullptr_t>) {
                                auto const w = motion.template speed<false>(dim, node);
                                lower -= w;
                                upper -= w;
                            }
                            speeds[dim] = max(speeds[dim], max(abs(lower), abs(upper)));
                        }
                    };
                    if constexpr (kHelmholtz) {
                        accumulate(closures[node]);
                    } else if constexpr (kSRHD) {
                        accumulate(state.primitive());
                    } else if constexpr (kMHD) {
                        accumulate(state.getPressure());
                    } else if constexpr (requires { state.acoustics(); }) {
                        accumulate(state.acoustics());
                    } else {
                        accumulate();
                    }
                }
            });
            for (int dim = 0; dim < kDimensionCount; ++dim) {
                V const speed = speeds[dim];
                if constexpr (std::experimental::is_simd_v<V>) {
                    maximum[dim] = std::max(maximum[dim], hmax(speed));
                } else {
                    maximum[dim] = std::max(maximum[dim], speed);
                }
            }
        });
        return maximum;
    }

    auto snapshotSpeeds() {
        nState_ = np1State_;
        return maximumSpeeds();
    }

    Type estimateTimeStep() {
        if constexpr (kGray) {
            // All directions use the unit light-speed bound.
            return cellWidth_ * kButcherTable.cfl() / Type((2 * kModeCount - 1) * kDimensionCount);
        }
        auto const maximum = maximumSpeeds();
        if constexpr (kMHD) {
            if (!ct_) {
                // One GLM speed throughout the step, including all RK retries.
                // The two cleaning waves travel in every coordinate direction.
                cleaningSpeed_ = *std::max_element(maximum.begin(), maximum.end());
                // Budget for the explicit relaxation as well as transport. With
                // just the transport CFL a grid-scale psi oscillation can grow.
                Type const rate =
                    Type((2 * kModeCount - 1) * kDimensionCount) + State<Type>::kDamping;
                return cellWidth_ * kButcherTable.cfl() / (rate * cleaningSpeed_);
            }
        }
        return waveTimeStep(maximum);
    }

    Type waveTimeStep(std::array<Type, kDimensionCount> const &maximum) const {
        Type sum = kZero;
        for (Type const speed : maximum) {
            sum += speed;
        }
        return cellWidth_ * kButcherTable.cfl() / (Type(2 * kModeCount - 1) * sum);
    }
public:
    Type beginStep() {
        nState_ = np1State_;
        if constexpr (kMHD) {
            ct_.save();
        }
        return estimateTimeStep();
    }
#ifdef OCTOII_REACTIVE_HYDRO
    double lastNuclearHeat() const requires(kHelmholtz) {
        return lastSourceHeat();
    }
#endif
    double lastSourceHeat() const requires(kReactive) {
        return sourceHeat_;    // Sum of energy density changes over cell means.
    }
    Subgrid const& state() const {
        return np1State_;
    }
#ifdef OCTOII_CUDA
    // Only for complete, uncoupled stationary-scattering steps. The caller
    // supplies reduced-light-speed time intervals, as in Scattering::update.
    bool tryCudaScattering(Type dt, Type chi, Type faceDepth, int steps = 1, Type lastDt = 0) {
        if (getOptions().hydro.weno())
            return false;
        if constexpr (kCudaM1 && std::is_same_v<RungeKutta, ImexTransport<3>>) {
            if (lastDt == 0) {
                lastDt = dt;
            }
            if (steps > 0 && dt > 0 && std::isfinite(dt) && lastDt > 0 && lastDt <= dt &&
                chi >= 0 && std::isfinite(chi) && faceDepth >= 0 && std::isfinite(faceDepth) &&
                cellWidth_ > 0 && std::isfinite(cellWidth_) &&
                interior.volume() <= std::numeric_limits<int>::max() &&
                astro_cuda::enabled(interior.volume())) {
                // Do not keep split-stage scratch alongside the five resident rows.
                cudaBatch_.reset();
                return astro_cuda::uniformScattering(astro_cuda::hydro::basis<kDimensionCount>(),
                    np1State_, kInteriorWidth, int(interior.volume()), cellWidth_, dt, chi,
                    faceDepth, steps, lastDt);
            }
        }
        return false;
    }
#endif
    auto magneticNodes(int cell) const requires(kMHD) {
        auto const nodes = solutionNodes<Type>(cell);
        std::array<std::array<Type, kNodeVolume>, kDimensionCount> result;
        for (int d = 0; d < kDimensionCount; ++d) {
            result[d] = nodes[5 + d];
        }
        return result;
    }
    // Maximum absolute Legendre coefficient of the physical divergence.
    Type maxMagneticDivergence() const requires(kMHD) {
        if (ct_) {
            return ct_.maxDivergence(cellWidth_);
        }
        Type result = 0;
        for (int c = 0; c < interior.volume(); ++c) {
            std::array<Type, kSquareSize<kDimensionCount, kModeCount>> div{};
            for (int m = 0; m < kModeVolume; ++m) {
                int t = m;
                if constexpr (degree == Degree::total) {
                    t = 0;
                    for (int p : dg_detail::gradedPowers<kDimensionCount, kModeCount>[m]) {
                        t = t * kModeCount + p;
                    }
                }
                for (int d = 0; d < kDimensionCount; ++d) {
                    int const s = ipow(kModeCount, kDimensionCount - 1 - d);
                    int const k = t / s % kModeCount;
                    for (int l = k - 1; l >= 0; l -= 2) {
                        div[t - (k - l) * s] += (2 * l + 1) * np1State_[5 + d][m][c];
                    }
                }
            }
            for (Type x : div) {
                result = std::max(result, std::abs(x));
            }
        }
        return kTwo * result / cellWidth_;
    }
