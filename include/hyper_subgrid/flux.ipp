// Included inside HyperSubgrid. DG volume and face terms and assembly of the spatial derivative.

    template <typename V>
    auto aderTrace(size_t cell, dg::Face face) const {
        std::array<std::array<V, kNodeVolume>, kFieldCount> nodes;
        for (int f = 0; f < kFieldCount; ++f) {
            DgModalKernels<V, kDimensionCount + 1, kModeCount, degree>::trace(face,
                cell_simd::load<V>(spaceTime_[f], cell),
                std::span(nodes[f]).template first<kModeVolume>());
            dgSynthesizeInPlace<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>(nodes[f]);
        }
        return nodes;
    }

    template <typename V>
    auto patchShock(size_t left, size_t right, int axis) const {
        if constexpr (!kPatchShocks) {
            return false;
        } else {
            using Mask = decltype(V{} < V{});
            if (shockFlags_.empty()) return Mask(false);
            auto const marked = [&](size_t lane) {
                return ((shockFlags_[left + lane] | shockFlags_[right + lane]) & ~(1u << axis)) != 0;
            };
            if constexpr (std::experimental::is_simd_v<V>) {
                Mask mask(false);
                for (size_t i = 0; i < V::size(); ++i)
                    mask[i] = marked(i);
                return mask;
            } else {
                return marked(0);
            }
        }
    }

    template <int dimensions, typename V, size_t count, typename Mask = bool>
    void projectEulerFlux(std::array<std::array<V, count>, kFieldCount>& left,
        std::array<std::array<V, count>, kFieldCount> const& right, int dim, size_t cell,
        amr::RotationSample<kModeCount> sample = {},
        std::type_identity_t<stellar_eos::PlasmaSamples<double, count>> const* facePlasma = nullptr,
        Mask const &shock = false) const {
        withMotion<V>(cell, [&]<typename Motion>(Motion const& motion) {
            auto const solve = [&]<typename T>(State<T> const &l, State<T> const &r, size_t q) {
                if constexpr (kHelmholtz) {
                    auto const plasma = [&](int side) {
                        if (!facePlasma)
                            return stellar_eos::fixedPlasma<T>();
                        return facePlasma[side].template pack<T>(q);
                    };
                    auto const a = l.recover(plasma(0));
                    auto const b = r.recover(plasma(1));
                    if (!std::experimental::all_of(a.pressure > 0 && b.pressure > 0)) {
                        throw InvalidMean();
                    }
                    return solveRiemannProblem(l, r, dim, a, b);
                } else if constexpr (std::is_same_v<Motion, std::nullptr_t>) {
                    if constexpr (kPatchShocks)
                        return solveRiemannProblem(l, r, dim, shock);
                    else
                        return solveRiemannProblem(l, r, dim);
                } else if constexpr (std::is_same_v<T, V>) {
                    return solveRiemannProblem(l, r, dim, shock, motion.template speed<true>(dim, q));
                } else {
                    // An isolated mortar packs adjacent nodes of one face. Each
                    // lane has its own tangential position in the rotating mesh.
                    T const speed([&](auto lane) { return motion.template speed<true>(dim, q + lane); });
                    return solveRiemannProblem(l, r, dim, shock, speed);
                }
            };
            if constexpr (kInteriorWidth == 0 && !std::experimental::is_simd_v<V>) {
                amr::simd_detail::faceFlux<State>(left, left, right, solve);
            } else {
                // Interior faces are already packed across cells.
                for (size_t node = 0; node < count; ++node) {
                    auto const flux = solve(nodeState(left, node), nodeState(right, node), node);
                    for (int f = 0; f < kFieldCount; ++f)
                        left[f][node] = flux[f];
                }
            }
        }, sample);
        if constexpr (kModeCount > 1) {
            for (auto& field : left) {
                dgAnalyzeInPlace<V, dimensions, kModeCount, kSolverQuadrature, degree>(field);
            }
        }
    }

    void aderFaces(int dim, CellBox const& faces, std::ptrdiff_t leftOffset, Type scale,
        ShockControl const &shocks, amr::RotationSample<kModeCount> sample = {}) {
        using FaceBasis = ader::Basis<kDimensionCount - 1, kModeCount, degree>;
        forEachSimd<Type>(faces, [&]<typename V>(auto const& point) {
            auto const rightCell = interior.flatten(point);
            auto const leftCell = rightCell + leftOffset;
            auto left = aderTrace<V>(leftCell, dg::toFace(dim + 1, +1));
            auto const right = aderTrace<V>(rightCell, dg::toFace(dim + 1, -1));
            if constexpr (kShockControl) {
                // One flag per spatial face, shared by all space-time nodes.
                projectFlux<kDimensionCount>(left, right, dim, leftCell,
                    shocks.template face<V>(leftCell, dim));
            } else {
                projectEulerFlux<kDimensionCount>(left, right, dim, rightCell, sample, nullptr,
                    patchShock<V>(leftCell, rightCell, dim));
            }
            static_assert(FaceBasis::average[0] == 0);
            recordMass<true>(dim, leftCell, left, leftCell, rightCell, scale);
            for (int f = 0; f < kFieldCount; ++f) {
                if (getOptions().hydro.weno()) {
                    V const amount = (scale * kHalf) * left[f][0];
                    auto& row = np1State_[f][0];
                    cell_simd::store(row, leftCell, cell_simd::load<V>(row, leftCell) - amount);
                    cell_simd::store(row, rightCell, cell_simd::load<V>(row, rightCell) + amount);
                    continue;
                }
                std::array<V, kModeSurface> average;
                for (int m = 0; m < kModeSurface; ++m) {
                    average[m] = left[f][FaceBasis::average[m]];
                }
                // Neighboring SIMD packs may overlap. Finish the left update
                // before reading the right pack.
                auto const apply = [&](size_t cell, dg::Sign sign) {
                    auto const lift = dgLift<V, kDimensionCount, kModeCount, degree>(
                        dg::toFace(dim, sign), average);
                    for (int m = 0; m < kModeVolume; ++m) {
                        auto& row = np1State_[f][m];
                        cell_simd::store(
                            row, cell, cell_simd::load<V>(row, cell) - (sign * scale) * lift[m]);
                    }
                };
                apply(leftCell, +1);
                apply(rightCell, -1);
            }
        });
    }

    template <typename V>
    using FaceValues = std::array<std::array<V, kNodeSurface>, kFaceFields>;

    // Use the unused stage mean row for pressure unless adding to a live residual.
    void detectShocks(ShockControl &shocks, auto &stage, bool accumulate) const {
        std::valarray<Type> scratch(accumulate ? interior.volume() : 0);
        auto& pressure = accumulate ? scratch : stage[0][0];
        forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
            size_t const i = interior.flatten(point);
            State<V> mean;
            for (int f = 0; f < kFieldCount; ++f) {
                mean[f] = cell_simd::load<V>(np1State_[f][0], i);
            }
            cell_simd::store(pressure, i, mean.getPressure());
        });
        auto const &density = np1State_.getDensity()[0];
        auto const velocity = [&](size_t i, int d) { return np1State_[d][0][i] / density[i]; };
        auto const sound = [&](size_t i) {
            return std::sqrt(State<Type>::kGamma * pressure[i] / density[i]);
        };
        if constexpr (kPhysical) {
            unsigned mask = 0;
            for (int d = 0; d < kDimensionCount; ++d) {
                mask |= unsigned(domain.physical(d)) << d;
            }
            shocks.detect(kInteriorWidth, interior.volume(), pressure, velocity, sound, mask);
        } else {
            shocks.detect(kInteriorWidth, interior.volume(), pressure, velocity, sound);
        }
    }

    template <typename V>
    void projectInterface(FaceValues<V>& left, FaceValues<V> const& right, int dim,
        ShockControl const &shocks, size_t leftCell, auto const &...faceData) {
        if constexpr (kShockControl) {
            projectFlux(left, right, dim, leftCell, shocks.template face<V>(leftCell, dim));
        } else if constexpr (kMHD) {
            projectFlux(left, right, dim, leftCell, cleaningSpeed_);
        } else if constexpr (patchFlux) {
            projectEulerFlux<kDimensionCount - 1>(left, right, dim, leftCell, {}, nullptr,
                patchShock<V>(leftCell, leftCell + interior.strides()[dim], dim));
        } else {
            projectFlux(left, right, dim, leftCell, faceData...);
        }
    }

    // Replace the left state with the modal flux shared by both neighbors.
    template <int dimensions = kDimensionCount - 1, typename V, size_t nodes>
    void projectFlux(std::array<std::array<V, nodes>, kFaceFields> &left,
        std::array<std::array<V, nodes>, kFaceFields> const &right, int dim,
        size_t leftCell, auto const &...faceData) {
        for (size_t node = 0; node < nodes; ++node) {
            if constexpr (kGray) {
                // Each strip already holds its half of the numerical flux.
                for (int f = 0; f < kFieldCount; ++f) {
                    left[f][node] += right[f][node];
                }
            } else {
                auto const f = [&] {
                    if constexpr (kHelmholtz) {
                        auto const gas = [node](auto const &side) {
                            return typename State<V>::Closure{
                                side[kFieldCount][node], side[kFieldCount + 1][node]};
                        };
                        return solveRiemannProblem(nodeState(left, node), nodeState(right, node),
                            dim, gas(left), gas(right));
                    } else {
                        return solveRiemannProblem(
                            nodeState(left, node), nodeState(right, node), dim, faceData...);
                    }
                }();
                for (int field = 0; field < kFieldCount; ++field) {
                    left[field][node] = f[field];
                }
            }
        }
        if constexpr (kMHD && kDimensionCount > 1) {
            if (ct_) {
                for (int j = 0; j < kDimensionCount; ++j) {
                    if (j != dim) {
                        ct_.face(leftCell, dim, j, left[5 + j]);
                    }
                }
            }
        }
        if constexpr (kModeCount > 1 || (kMHD && kDimensionCount > 1)) {
            for (int f = 0; f < kFieldCount; ++f) {
                if (ctField(f)) {
                    continue;
                }
                dgAnalyzeInPlace<V, dimensions, kModeCount, kSolverQuadrature, degree>(left[f]);
            }
        }
    }

    // Project the prescribed or reflected flux with the interior face rule.
    // Each physical face has its own flux, even on the same grid row.
    void projectBoundary(FaceValues<Type>& face, size_t cell, int dim, int side) const {
        static_assert(kDimensionCount == 1 || kDimensionCount == 2);
        std::array<Type, kDimensionCount> center;
        if constexpr (kDimensionCount == 2) {
            center[0] = cellCenter(origin_[0], int(cell / kInteriorWidth));
            center[1] = cellCenter(origin_[1], int(cell % kInteriorWidth));
        }
        for (int q = 0; q < kNodeSurface; ++q) {
            auto const flux = [&] {
                auto const inside = nodeState(face, q);
                if constexpr (kDimensionCount == 1) {
                    if constexpr (requires { domain.flux(inside, cleaningSpeed_, side); }) {
                        return domain.flux(inside, cleaningSpeed_, side);
                    } else {
                        return domain.flux(inside, cleaningSpeed_);
                    }
                } else {
                    Type const xi = kModeCount == 1 ? kZero :
                        getQuadraturePoint<Type, 1, kModeCount, kSolverQuadrature>(q)[0];
                    std::array<Type, 2> x;
                    x[dim] = center[dim] + side * kHalf * cellWidth_;
                    x[1 - dim] = center[1 - dim] + xi * kHalf * cellWidth_;
                    return domain.flux(inside, x, dim, side);
                }
            }();
            for (int f = 0; f < kFieldCount; ++f) {
                face[f][q] = flux[f];
            }
        }
        if constexpr (kModeCount > 1) {
            for (auto& field : face) {
                dgAnalyzeInPlace<Type, kDimensionCount - 1, kModeCount, kSolverQuadrature, degree>(
                    field);
            }
        }
    }

    template <typename V>
    static void addFluxDifference(Type scale, auto& dest, size_t i, int dim,
        std::array<V, kModeSurface> const& high, std::array<V, kModeSurface> const& low) {
        if constexpr (interiorWidth > 0) {
            if (getOptions().hydro.weno()) {
                auto const prior = cell_simd::load<V>(dest[0], i);
                cell_simd::store(dest[0], i, prior - (scale * kHalf) * (high[0] - low[0]));
                return;
            }
        }
        auto const plus = dgLift<V, kDimensionCount, kModeCount, degree>(FaceType(dim, +1), high);
        auto const minus = dgLift<V, kDimensionCount, kModeCount, degree>(FaceType(dim, -1), low);
        for (int mode = 0; mode < kModeVolume; ++mode) {
            V const prior = cell_simd::load<V>(dest[mode], i);
            cell_simd::store(dest[mode], i, prior - scale * (plus[mode] - minus[mode]));
        }
    }

    template <typename V, typename Motion>
    void volumeTerms(Type scale, Subgrid& stage, size_t i, bool accumulate,
        std::array<std::array<V, kNodeVolume>, kFieldCount> const &nodes, auto const &closures,
        Motion const& motion) {
        // Constant test functions need only the face integral, including
        // partial densities. CT, GLM and AMR dense output keep volume terms.
        if constexpr (interiorWidth > 0 && !kMHD) {
            if (getOptions().hydro.weno()) {
                if (!accumulate)
                    for (int f = 0; f < kFieldCount; ++f)
                        for (auto &mode : stage[f])
                            cell_simd::store(mode, i, V(kZero));
                return;
            }
        }
        std::array<std::array<V, kModeVolume>, kFieldCount> increment{};
        if (accumulate) {
            for (int field = 0; field < kFieldCount; ++field) {
                increment[field] = cell_simd::load<V>(stage[field], i);
            }
        }
        if constexpr (kMHD && kDimensionCount > 1 && kModeCount == 1) {
            if (ct_) {
                for (int d = 0; d < kDimensionCount; ++d) {
                    for (int j = d + 1; j < kDimensionCount; ++j) {
                        std::array<V, kNodeVolume> flux;
                        for (int q = 0; q < kNodeVolume; ++q) {
                            flux[q] = nodeState(nodes, q).flux(d, kZero)[5 + j];
                        }
                        ct_.volume(i, d, j, flux);
                    }
                }
            }
        }
        auto const storeIncrement = [&] {
            for (int field = 0; field < kFieldCount; ++field) {
                cell_simd::store(stage[field], i, increment[field]);
            }
        };
        if constexpr (kModeCount > 1) {
            using Row = std::array<V, kNodeVolume>;
            auto const project = [&](int dim, int field, Row& values) {
                auto const& delta = dgAnalyzeDerivativeInPlace<V, kDimensionCount, kModeCount,
                    kSolverQuadrature, degree>(dim, values);
                for (int low = 0; low < kLowerModes; ++low) {
                    increment[field][ModeTable::pairs[dim][low].high] += scale * delta[low];
                }
            };

            // Recover pressure once per node on stationary Euler RK grids.
            // Mass flux is the original momentum in each direction.
            // Reuse five rows of the ordinary flux buffer for all directions.
            State<Row> flux;
            constexpr bool stationaryEuler = std::is_same_v<Motion, std::nullptr_t> &&
                std::is_same_v<State<V>, EulerStateHLLC<V, kDimensionCount>>;
            if constexpr (!patchFlux && interiorWidth > 0 && kDimensionCount > 1 && stationaryEuler) {
                auto& inverse = flux[0];
                auto& pressure = flux[1];
                auto& enthalpy = flux[2];
                auto const prepare = [&] {
                    constexpr Type halfMax = std::numeric_limits<Type>::max() / 2;
                    for (int q = 0; q < kNodeVolume; ++q) {
                        auto const state = nodeState(nodes, q);
                        inverse[q] = kOne / state.getDensity();
                        pressure[q] = state.getPressure(inverse[q]);
                        // Delegate the entire pack to EulerState::flux if any
                        // lane needs its scaled energy flux to avoid overflow.
                        if (std::experimental::any_of(
                                state.getEnergy() > halfMax || pressure[q] > halfMax))
                            return false;
                        enthalpy[q] = state.getEnergy() + pressure[q];
                    }
                    return true;
                };
                if (!species_.started && prepare()) {
                    auto& velocity = flux[3];
                    auto& values = flux[4];
                    for (int dim = 0; dim < kDimensionCount; ++dim) {
                        for (int q = 0; q < kNodeVolume; ++q)
                            velocity[q] = nodes[dim][q] * inverse[q];
                        for (int f = 0; f < kDimensionCount; ++f) {
                            for (int q = 0; q < kNodeVolume; ++q) {
                                values[q] = velocity[q] * nodes[f][q];
                                if (f == dim)
                                    values[q] += pressure[q];
                            }
                            project(dim, f, values);
                        }
                        values = nodes[dim];
                        project(dim, kDimensionCount, values);
                        for (int q = 0; q < kNodeVolume; ++q)
                            values[q] = velocity[q] * enthalpy[q];
                        project(dim, kDimensionCount + 1, values);
                        for (int q = 0; q < kNodeVolume; ++q)
                            values[q] = velocity[q] * nodes.back()[q];
                        project(dim, kFieldCount - 1, values);
                    }
                    storeIncrement();
                    return;
                }
            }
            constexpr bool reuseSpecies = kSpecies && (kHelmholtz || stationaryEuler) &&
                kDimensionCount == 3 && kModeCount == 3 && degree == Degree::total;
            // Reuse the nonlinear SRHD pressure solve across all directions.
            std::array<V, kSRHD ? kNodeVolume : 0> pressure;
            if constexpr (kSRHD) {
                for (int q = 0; q < kNodeVolume; ++q) {
                    pressure[q] = nodeState(nodes, q).getPressure();
                }
            }
#pragma GCC unroll 3
            for (int dim = 0; dim < kDimensionCount; ++dim) {
                for (int node = 0; node < kNodeVolume; ++node) {
                    auto const state = nodeState(nodes, node);
                    auto const f = [&] {
                        if constexpr (kSRHD) {
                            return state.flux(dim, pressure[node]);
                        } else if constexpr (kGray || kHelmholtz) {
                            return state.flux(dim, closures[node]);
                        } else if constexpr (kMHD) {
                            return state.flux(dim, cleaningSpeed_);
                        } else if constexpr (!std::is_same_v<Motion, std::nullptr_t>) {
                            return state.movingFlux(dim, motion.template speed<false>(dim, node));
                        } else {
                            return state.flux(dim);
                        }
                    }();
                    for (int field = 0; field < kFieldCount; ++field) {
                        flux[field][node] = f[field];
                    }
                }
                if constexpr (kMHD && kDimensionCount > 1) {
                    if (ct_) {
                        for (int j = dim + 1; j < kDimensionCount; ++j) {
                            ct_.volume(i, dim, j, flux[5 + j]);
                        }
                    }
                }
                if constexpr (kSpecies) {
                    if (species_.started) {
                        auto& out = species_.increments[species_.stage];
                        int hostCount = reuseSpecies ? 0 : species_.count;
#ifdef OCTOII_CUDA
                        if constexpr (kSpeciesDevice) {
                            if (deviceSpecies_.active) {
                                hostCount = 0;
                                deviceSpecies_.volume.template capture<V>(species_, scale, i, dim,
                                    [&](int q) {
                                        return flux[kDimensionCount][q] / nodes[kDimensionCount][q];
                                    });
                            }
                        }
#endif
                        for (int s = 0; s < hostCount; ++s) {
                            auto values =
                                dgSynthesize<V, kDimensionCount, kModeCount, kSolverQuadrature,
                                    degree>(species_.trial.template load<V, kModeVolume>(s, i));
                            for (int q = 0; q < kNodeVolume; ++q)
                                values[q] *= flux[kDimensionCount][q] / nodes[kDimensionCount][q];
                            dgAnalyzeDerivativeInPlace<V, kDimensionCount, kModeCount,
                                kSolverQuadrature, degree>(dim, values);
                            auto terms = out.template load<V, kModeVolume>(s, i);
                            for (int low = 0; low < kLowerModes; ++low)
                                terms[ModeTable::pairs[dim][low].high] += scale * values[low];
                            out.store(s, i, terms);
                        }
                    }
                }
                for (int field = 0; field < kFieldCount; ++field) {
                    if (ctField(field)) {
                        continue;
                    }
                    project(dim, field, flux[field]);
                }
            }
            if constexpr (reuseSpecies) {
                if (species_.started
#ifdef OCTOII_CUDA
                    && !deviceSpecies_.active
#endif
                ) {
                    // Both paths use normal momentum as mass flux. After gas
                    // projection, reuse its rows for velocity, one synthesis
                    // per species and the three derivative transforms.
                    for (int d = 0; d < kDimensionCount; ++d)
                        for (int q = 0; q < kNodeVolume; ++q)
                            flux[d][q] = nodes[d][q] / nodes[kDimensionCount][q];
                    auto &out = species_.increments[species_.stage];
                    auto &partial = flux[kDimensionCount];
                    auto &values = flux[kDimensionCount + 1];
                    for (int s = 0; s < species_.count; ++s) {
                        DgKernels<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>::synthesize(
                            species_.trial.template load<V, kModeVolume>(s, i), partial);
                        auto terms = out.template load<V, kModeVolume>(s, i);
                        for (int d = 0; d < kDimensionCount; ++d) {
                            for (int q = 0; q < kNodeVolume; ++q)
                                values[q] = partial[q] * flux[d][q];
                            dgAnalyzeDerivativeInPlace<V, kDimensionCount, kModeCount,
                                kSolverQuadrature, degree>(d, values);
                            for (int low = 0; low < kLowerModes; ++low)
                                terms[ModeTable::pairs[d][low].high] += scale * values[low];
                        }
                        out.store(s, i, terms);
                    }
                }
            }
        }
        if constexpr (!std::is_same_v<Motion, std::nullptr_t>) {
            Type const dt = kHalf * scale * cellWidth_;
            for (int m = 0; m < kModeVolume; ++m) {
                motion.addSource(increment, m, dt, cell_simd::load<V>(np1State_[0][m], i),
                    cell_simd::load<V>(np1State_[1][m], i), cell_simd::load<V>(np1State_[2][m], i));
            }
        }
        if constexpr (kMHD) {
            // Linear GLM relaxation acts diagonally on the modes. Incorporate
            // it in each stage so rejected steps also roll back the damping.
            constexpr int psi = State<Type>::kPsi;
            Type const damping = kHalf * scale * cleaningSpeed_ * State<Type>::kDamping;
            for (int m = 0; m < kModeVolume; ++m) {
                increment[psi][m] -= damping * cell_simd::load<V>(np1State_[psi][m], i);
            }
        }
        storeIncrement();
    }

    // The last axis needs one row. On each slower axis keep the preceding
    // positive face and the first negative face until the periodic wrap.
    static constexpr int kLast = kDimensionCount - 1;
    struct FaceStrip {
        size_t slots;
        std::valarray<Type> data;

        explicit FaceStrip(size_t count)
          : slots(count)
          , data(kFaceFields * kNodeSurface * count) {}

        template <typename V, int count = kNodeSurface>
        auto load(size_t index) const {
            std::array<std::array<V, count>, kFaceFields> result;
            for (int field = 0; field < kFaceFields; ++field) {
                for (int q = 0; q < count; ++q) {
                    result[field][q] =
                        cell_simd::load<V>(data, index + (field * kNodeSurface + q) * slots);
                }
            }
            return result;
        }

        template <int count = kNodeSurface, typename V>
        void store(size_t index, FaceValues<V> const& face) {
            for (int field = 0; field < kFaceFields; ++field) {
                for (int q = 0; q < count; ++q) {
                    cell_simd::store(
                        data, index + (field * kNodeSurface + q) * slots, face[field][q]);
                }
            }
        }
    };

    template <typename V>
    static FaceValues<V> endpoints(
        std::array<std::array<V, kNodeVolume>, kFieldCount> const& nodes, dg::Face face,
        auto const& closures, auto const&... faceData) {
        FaceValues<V> result;
        for (int j = 0; j < kNodeSurface; ++j) {
            int const q = dgLobattoFaceIndex<kDimensionCount, kModeCount>(face, j);
            if constexpr (kGray) {
                auto const split = nodeState(nodes, q).template splitFlux<true>(
                    dg::face2axis(face), dg::face2sign(face), closures[kModeCount == 1 ? 0 : q],
                    faceData...);
                for (int f = 0; f < kFieldCount; ++f) {
                    result[f][j] = split[f];
                }
            } else {
                for (int field = 0; field < kFieldCount; ++field) {
                    result[field][j] = nodes[field][q];
                }
                if constexpr (kHelmholtz) {
                    auto const &gas = closures[kModeCount == 1 ? 0 : q];
                    result[kFieldCount][j] = gas.pressure;
                    result[kFieldCount + 1][j] = gas.sound;
                }
            }
        }
        return result;
    }

    template <typename V>
    void addInterface(Type scale, Subgrid& stage, int dim, size_t leftCell, size_t rightCell,
        FaceValues<V>& left, FaceValues<V> const& right,
        ShockControl const &shocks, auto const&... faceData) {
        projectInterface(left, right, dim, shocks, leftCell, faceData...);
        recordMass(dim, leftCell, left, leftCell, rightCell, scale);
        for (int field = 0; field < kFieldCount; ++field) {
            if (ctField(field)) {
                continue;
            }
            if constexpr (interiorWidth > 0) {
                if (getOptions().hydro.weno()) {
                    auto& dest = stage[field][0];
                    V const amount = (scale * kHalf) * left[field][0];
                    cell_simd::store(dest, leftCell, cell_simd::load<V>(dest, leftCell) - amount);
                    cell_simd::store(dest, rightCell, cell_simd::load<V>(dest, rightCell) + amount);
                    continue;
                }
            }
            auto const flux = std::span(left[field]).template first<kModeSurface>();
            using Kernels = DgModalKernels<V, kDimensionCount, kModeCount, degree>;
            std::array<V, kModeVolume> plus, minus;
            Kernels::lift(FaceType(dim, +1), flux, plus);
            Kernels::lift(FaceType(dim, -1), flux, minus);
            for (int mode = 0; mode < kModeVolume; ++mode) {
                auto& dest = stage[field][mode];
                cell_simd::store(
                    dest, leftCell, cell_simd::load<V>(dest, leftCell) - scale * plus[mode]);
                cell_simd::store(
                    dest, rightCell, cell_simd::load<V>(dest, rightCell) + scale * minus[mode]);
            }
        }
    }

public:
    void computeTimeDerivative(
        Type timeStepSize, Subgrid& stage, bool accumulate = true, auto const&... faceData) {
        computeDerivative(nullptr, timeStepSize, stage, accumulate, faceData...);
    }

private:
    void computeDerivative(Subgrid *trial, Type timeStepSize, Subgrid &stage, bool accumulate,
        auto const &...faceData) {
        if constexpr (kMHD) {
            // Direct residual evaluations can bypass beginStep().
            if (ct_) {
                ct_.clear();
            } else if (cleaningSpeed_ == kZero) {
                estimateTimeStep();
            }
        }
        Type const scale = kTwo * timeStepSize / cellWidth_;
#ifdef OCTOII_CUDA
        beginSpeciesTransport();
#endif
#ifdef OCTOII_NUCLEAR_CUDA
        auto const recovered = deviceClosures();
        auto const *device = recovered.get();
#else
        [[maybe_unused]] constexpr double const *device = nullptr;
#endif
        auto const strides = interior.strides();
        ShockControl shocks;
        if constexpr (kShockControl) {
            detectShocks(shocks, stage, accumulate);
        }
        int const width = int(interior.span(kLast));
        size_t slots = size_t(width) + 1;
        for (int d = 0; d < kLast; ++d) {
            slots += strides[d];
        }
        FaceStrip positive(slots), negative(interiorWidth ? slots : size_t(width) + 1);
        Box<1, int> const row(width);
        bool const wrap = interiorWidth > 0 && !domain.physical(kLast);
        Box<1, int> const interfaces(width - int(!wrap));
        forEach(interior.slice(kLast, 0), [&](auto const& point) {
            size_t const start = interior.flatten(point);
            forEachSimd<Type>(row, [&]<typename V>(auto const& x) {
                size_t const i = start + x[0];
                auto nodes = solutionNodes<V>(i);
                // Lobatto endpoints are volume nodes. Keep one closure solve
                // per distinct node, local to this pack of cells.
                auto const closures = [&] {
                    if constexpr (kHelmholtz) {
                        // A failed gas cell must also drop the predictor modes
                        // used by species volume terms, faces and AMR traces.
                        return plasmaClosures<V>(trial, stage, stageSpecies(), i, nodes,
                            species_.count > 1 && getOptions().hydro.localPlasma() ?
                                &species_.trial : nullptr, device);
                    } else if constexpr (kGray) {
                        constexpr int count = kModeCount == 1 ? 1 : kNodeVolume;
                        std::array<typename State<V>::Closure, count> values;
                        for (int q = 0; q < count; ++q)
                            values[q] = nodeState(nodes, q).close();
                        return values;
                    } else {
                        return std::array<V, 0>{};
                    }
                }();
                withMotion<V>(i, [&](auto const& motion) {
                    volumeTerms(scale, stage, i, accumulate, nodes, closures, motion);
                });
                positive.store(x[0],
                    endpoints(nodes, dg::toFace(kLast, +1), closures, faceData...));
                negative.store(x[0],
                    endpoints(nodes, dg::toFace(kLast, -1), closures, faceData...));
                size_t offset = size_t(width) + 1;
                for (int dim = 0; dim < kLast; ++dim) {
                    size_t const stride = strides[dim];
                    size_t const slot = offset + i % stride;
                    auto const low = endpoints(nodes, dg::toFace(dim, -1), closures, faceData...);
                    if (point[dim] == 0) {
                        if constexpr (interiorWidth > 0) {
                            negative.store(slot, low);
                        }
                    } else {
                        auto left = positive.template load<V>(slot);
                        addInterface(scale, stage, dim, i - stride, i, left, low, shocks, faceData...);
                    }
                    auto high = endpoints(nodes, dg::toFace(dim, +1), closures, faceData...);
                    if (point[dim] == interior.span(dim) - 1 && !domain.physical(dim)) {
                        if constexpr (interiorWidth > 0) {
                            size_t const first = i - (kInteriorWidth - 1) * stride;
                            addInterface(scale, stage, dim, i, first, high,
                                negative.template load<V>(slot), shocks, faceData...);
                        }
                    } else {
                        positive.store(slot, high);
                    }
                    offset += stride;
                }
            });
            // Shift the right states by one across SIMD packs. Reuse their
            // slots for the modal flux, including a copy at the periodic seam.
            if (wrap) {
                negative.store(width, negative.template load<Type>(0));
            }
            forEachSimd<Type>(interfaces, [&]<typename V>(auto const& x) {
                size_t const j = x[0];
                auto left = positive.template load<V>(j);
                projectInterface(left, negative.template load<V>(j + 1), kLast, shocks, start + j,
                    faceData...);
                recordMass(kLast, start + j, left, start + j, start + j + 1, scale);
                negative.template store<kModeSurface>(j + 1, left);
            });
            if (wrap) {
                negative.template store<kModeSurface>(0, negative.template load<Type>(width));
            } else if constexpr (interiorWidth == 0) {
                // AMR supplies both exterior fluxes. The final slot stays zero.
                negative.template store<kModeSurface>(0, FaceValues<Type>{});
            } else if constexpr (kPhysical) {
                auto low = negative.template load<Type>(0);
                auto high = positive.template load<Type>(width - 1);
                projectBoundary(low, start, kLast, -1);
                projectBoundary(high, start + width - 1, kLast, +1);
                recordMass(kDimensionCount, (kLast * interior.volume() + start) / width, low, start,
                    start, scale, -1);
                recordMass(
                    kLast, start + width - 1, high, start + width - 1, start + width - 1, scale, 1);
                negative.template store<kModeSurface>(0, low);
                negative.template store<kModeSurface>(width, high);
            }
            forEachSimd<Type>(row, [&]<typename V>(auto const& x) {
                size_t const j = x[0];
                auto const high = negative.template load<V, kModeSurface>(j + 1);
                auto const low = negative.template load<V, kModeSurface>(j);
                for (int field = 0; field < kFieldCount; ++field) {
                    if (ctField(field)) {
                        continue;
                    }
                    addFluxDifference(
                        scale, stage[field], start + j, kLast, high[field], low[field]);
                }
            });
        });
        if constexpr (kPhysical && kDimensionCount == 2) {
            // In 2D the first and last x traces are still in the two strips.
            if (domain.physical(0)) {
                for (int side : {-1, +1}) {
                    auto const& strip = side < 0 ? negative : positive;
                    size_t const start = side < 0 ? 0 : interior.volume() - kInteriorWidth;
                    for (int j = 0; j < kInteriorWidth; ++j) {
                        auto face = strip.template load<Type>(kInteriorWidth + 1 + j);
                        projectBoundary(face, start + j, 0, side);
                        recordMass(side < 0 ? kDimensionCount : 0, start + j, face, start + j,
                            start + j, scale, side);
                        for (int f = 0; f < kFieldCount; ++f) {
                            if (getOptions().hydro.weno()) {
                                stage[f][0][start + j] -= (side * scale * kHalf) * face[f][0];
                                continue;
                            }
                            auto const flux = std::span(face[f]).template first<kModeSurface>();
                            std::array<Type, kModeVolume> lift;
                            DgModalKernels<Type, 2, kModeCount, degree>::lift(
                                FaceType(0, side), flux, lift);
                            for (int m = 0; m < kModeVolume; ++m) {
                                stage[f][m][start + j] -= side * scale * lift[m];
                            }
                        }
                    }
                }
            }
        }
#ifdef OCTOII_CUDA
        finishSpeciesTransport(scale);
#endif
        if constexpr (kMHD) {
            if (ct_) {
                ct_.finish(kHalf * scale, stage, accumulate);
            }
        }
    }
