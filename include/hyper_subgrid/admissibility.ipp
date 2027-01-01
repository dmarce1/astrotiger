// Included inside HyperSubgrid. Modal evaluation, physical bounds and entropy synchronization.

private:
    template <typename V>
    using Modes = State<std::array<V, kModeVolume>>;

    // A custom pressure limiter must also give the admissible size of
    // a change to the linear modes before enabling the projection.
    static constexpr bool kConserveMoments = kModeCount > 1 &&
        useMomentLimiter && !kHelmholtz &&
        (std::is_void_v<PressureLimiter> ||
            requires(State<Type> const &mean, Modes<Type> const &modes, Type &room) {
                PressureLimiter::limit(mean, modes, kOne, &room);
            });

    template <typename V>
    static auto readModes(Subgrid const& grid, size_t i) {
        return [&grid, i](int field) { return cell_simd::load<V>(grid[field], i); };
    }

    template <typename V, size_t count, size_t fields>
    static State<V> nodeState(
        std::array<std::array<V, count>, fields> const& nodes, int node) {
        State<V> state;
        for (int field = 0; field < kFieldCount; ++field) {
            state[field] = nodes[field][node];
        }
        return state;
    }

    template <typename V>
    static auto volumeNodes(auto const &read, bool staggered = false) {
        std::array<std::array<V, kNodeVolume>, kFieldCount> nodes;
        for (int field = 0; field < kFieldCount; ++field) {
            if constexpr (kMHD) {
                if (staggered && field >= 5 && field < 5 + kDimensionCount) {
                    nodes[field].fill(V(kZero));
                    continue;
                }
            }
            if constexpr (kModeCount == 1) {
                nodes[field].fill(read(field)[0]);
            } else {
                DgKernels<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>::synthesize(
                    read(field), nodes[field]);
            }
        }
        return nodes;
    }

    template <typename V>
    auto solutionNodes(size_t i) const {
        auto nodes = volumeNodes<V>(readModes<V>(np1State_, i), ctField(5));
        if constexpr (kMHD) {
            if (ct_) {
                ct_.template nodes<V>(i, nodes);
            }
        }
        return nodes;
    }

    void combineStages(int count, auto weight) {
        if constexpr (kSpecies && !kAder) {
            if (species_.count > 1 && !species_.deviceStages && count == kRkStageCount) {
                if (interiorWidth && getOptions().hydro.weno())
                    weno::combineSpecies(species_, count, weight);
                else
                    species_.combine(count, weight);
            }
        }
        if constexpr (kMHD) {
            if (ct_) {
                ct_.combine(count, weight, np1State_);
            }
        }
        for (int field = 0; field < kFieldCount; ++field) {
            if (ctField(field)) {
                continue;
            }
            int const modes = interiorWidth && getOptions().hydro.weno() ? 1 : kModeVolume;
            for (int mode = 0; mode < modes; ++mode) {
                forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                    size_t const i = interior.flatten(point);
                    auto value = cell_simd::load<V>(nState_[field][mode], i);
                    for (int j = 0; j < count; ++j) {
                        value += weight(j) * cell_simd::load<V>(stageStates_[j][field][mode], i);
                    }
                    cell_simd::store(np1State_[field][mode], i, value);
                });
            }
        }
    }

    static void checkRestartNodes(Subgrid const& grid, CellBox const& box) {
        forEachSimd<Type>(box, [&]<typename V>(auto const& point) {
            auto const nodes = volumeNodes<V>(readModes<V>(grid, box.flatten(point)));
            for (int q = 0; q < kNodeVolume; ++q) {
                if (!nodeState(nodes, q).sanityCheck()) {
                    throw std::runtime_error("Inadmissible hydro node in checkpoint");
                }
            }
        });
    }

    void checkMeans() const {
        checkMeans(np1State_);
    }

    void checkMeans(Subgrid const& grid, Subgrid *saved = nullptr,
        species::Field const *predictor = nullptr) const {
        if constexpr (requires { grid.getTau(); }) {
            forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
                size_t const i = interior.flatten(point);
                State<V> mean;
                mean.setDensity(cell_simd::load<V>(grid.getDensity()[0], i));
                mean.setEnergy(cell_simd::load<V>(grid.getEnergy()[0], i));
                mean.setTau(cell_simd::load<V>(grid.getTau()[0], i));
                if (!mean.sanityCheck()) {
                    throw InvalidMean();
                }
                if constexpr (requires { PressureLimiter::checkMean(mean); }) {
                    for (int d = 0; d < kDimensionCount; ++d) {
                        mean[d] = cell_simd::load<V>(grid[d][0], i);
                    }
                    PressureLimiter::checkMean(mean);
                }
            });
        } else if constexpr (kHelmholtz) {
            auto const &field = predictor ? *predictor : static_cast<species::Field const &>(species_);
            forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                size_t const i = interior.flatten(point);
                State<V> mean;
                for (int f = 0; f < kFieldCount; ++f)
                    mean[f] = cell_simd::load<V>(grid[f][0], i);
                auto const average = plasmaMean<V>(field, i);
                auto const gas = mean.recover(average[0]);
                if (!std::experimental::all_of(gas.pressure > kZero))
                    throw InvalidMean();
                if (saved) {
                    // The primitive limiter uses only higher rows. Reuse two
                    // dead mean rows until the flux overwrites this increment.
                    cell_simd::store((*saved)[0][0], i, gas.pressure);
                    cell_simd::store((*saved)[1][0], i, gas.sound);
                }
            });
        } else if constexpr (kM1 || kComponentBasis) {
            forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                checkedMean<V>(grid, interior.flatten(point));
            });
        }
    }

    template <typename V>
    static State<V> checkedMean(Subgrid const &grid, size_t i) {
        State<V> mean;
        for (int f = 0; f < kFieldCount; ++f) {
            mean[f] = cell_simd::load<V>(grid[f][0], i);
        }
        if (!mean.sanityCheck()) {
            throw InvalidMean();
        }
        return mean;
    }

    bool ctField(int f) const {
        if constexpr (kMHD) {
            return ct_ && f >= 5 && f < 5 + kDimensionCount;
        }
        return false;
    }

    // Independent cell rescalings of the face field would destroy normal
    // continuity. Check the actual RT field at flux nodes and scale only
    // fluid and out-of-plane modes, leaving that field fixed. A failed
    // mean anchor uses the same step rejection as an inadmissible mean.
    void limitCtNodes(Subgrid &grid, auto const &...onScale) const requires(kMHD) {
        forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
            using std::experimental::all_of;
            using std::min;
            size_t const i = interior.flatten(point);
            auto const mean = checkedMean<V>(grid, i);
            auto nodes = volumeNodes<V>(readModes<V>(grid, i), true);
            ct_.template nodes<V>(i, nodes);
            V theta(kOne);
            for (int q = 0; q < kNodeVolume; ++q) {
                auto const state = nodeState(nodes, q);
                auto const good = state.interior(mean);
                if (!all_of(good)) {
                    auto anchor = mean;
                    for (int d = 0; d < kDimensionCount; ++d) {
                        std::experimental::where(!good, anchor[5 + d]) = state[5 + d];
                    }
                    if (!anchor.sanityCheck()) {
                        throw InvalidMean();
                    }
                    theta = min(theta, findPositivityPreservingTheta(anchor, state));
                }
            }
            if (!all_of(theta == V(kOne))) {
                for (int f = 0; f < kFieldCount; ++f) {
                    if (!ctField(f)) {
                        auto modes = cell_simd::load<V>(grid[f], i);
                        for (int m = 1; m < kModeVolume; ++m) {
                            modes[m] *= theta;
                            cell_simd::store(grid[f][m], i, modes[m]);
                        }
                        if constexpr (kModeCount > 1) {
                            DgKernels<V, kDimensionCount, kModeCount, kSolverQuadrature,
                                degree>::synthesize(modes, nodes[f]);
                        }
                    }
                }
                // A previously healthy node can lose pressure when energy
                // modes shrink but the staggered field stays fixed.
                for (int q = 0; q < kNodeVolume; ++q) {
                    if (!nodeState(nodes, q).sanityCheck()) {
                        throw InvalidMean();
                    }
                }
                (onScale(i, theta), ...);
            }
        });
    }

    // Only an uncoupled fixed-composition step can save the mean before
    // limiting. Other stages wait for the matching partial-density predictor.
    bool reusePlasma() const {
        if constexpr (kHelmholtz && interiorWidth > 0 && !kSource && kModeVolume > 1) {
            auto const &h = getOptions().hydro;
            return !species_.count && !h.localPlasma() && !h.localSaha && !h.weno() && !reacting();
        }
        return false;
    }

#include "cuda_helmholtz.ipp"

    // A non-null trial requests the admissibility check in the consumer's
    // pass. Keep the recovered pressure and sound speed in this pack only.
    template <typename V, bool endpoint = false>
    static auto plasmaClosures(Subgrid *trial, Subgrid const &saved,
        species::Field const &field, size_t i, auto &nodes, species::Field *partial,
        [[maybe_unused]] double const *device = nullptr) requires(kHelmholtz)
    {
        constexpr int count = kModeCount == 1 ? 1 : kNodeVolume;
        std::array<typename State<V>::Closure, count> gas;
        auto const plasma = [&] {
#ifdef OCTOII_NUCLEAR_CUDA
            if constexpr (!endpoint)
                if (device) return decltype(plasmaNodes<V>(field, i)){};
#endif
            return plasmaNodes<V>(field, i);
        }();
        if (!trial && !device) {
            for (int q = 0; q < count; ++q)
                gas[q] = nodeState(nodes, q).close(plasma[q]);
            return gas;
        }

        using Mask = decltype(V{} > kZero);
        Mask valid(true);
        for (int q = 0; q < count; ++q) {
#ifdef OCTOII_NUCLEAR_CUDA
            if (device) {
                auto const *in = device + field.cells * q + i;
                gas[q] = {cell_simd::load<V>(in), cell_simd::load<V>(in + count * field.cells)};
            } else
#endif
                gas[q] = nodeState(nodes, q).recover(plasma[q]);
            valid = valid && gas[q].pressure > kZero;
        }
        if (!std::experimental::all_of(valid)) {
            if (!trial) throw std::domain_error("Inadmissible Helmholtz flux state");
            // A single bad node resets the entire cell. Both the transport
            // state and its closure must follow the same per-lane decision.
            State<V> mean;
            for (int f = 0; f < kFieldCount; ++f)
                mean[f] = cell_simd::load<V>((*trial)[f][0], i);
            V const pressure = cell_simd::load<V>(saved[0][0], i);
            V const sound = cell_simd::load<V>(saved[1][0], i);
            V keep(kOne);
            std::experimental::where(!valid, keep) = V(kZero);
            clearPlasmaModes(*trial, i, keep);
            if (partial)
                clearPartialModes(*partial, i, keep);
            for (int q = 0; q < count; ++q) {
                for (int f = 0; f < kFieldCount; ++f)
                    std::experimental::where(!valid, nodes[f][q]) = mean[f];
                std::experimental::where(!valid, gas[q].pressure) = pressure;
                std::experimental::where(!valid, gas[q].sound) = sound;
            }
        }
        if constexpr (endpoint) {
            if (partial) {
                // The final species projection can round higher modes even
                // after balancing. Do it once here while the checked nodes
                // are live. Refresh only changed EOS inputs, including Saha.
                size_t lanes = 1;
                if constexpr (std::experimental::is_simd_v<V>)
                    lanes = V::size();
                partial->template limitCells<kDimensionCount, kModeCount, degree>(
                    int(getOptions().hydro.composition.size()), trial->getDensity(), i, i + lanes);
                auto const final = plasmaNodes<V>(*partial, i);
                for (int q = 0; q < count; ++q) {
                    auto const a = plasma[q], b = final[q];
                    if (!std::experimental::all_of(a.abar == b.abar && a.zbar == b.zbar) ||
                        !std::ranges::equal(a.elements, b.elements))
                        gas[q] = nodeState(nodes, q).close(b);
                }
            }
        }
        return gas;
    }

    template <typename V>
    static void clearPlasmaModes(Subgrid &grid, size_t i, V const &keep) {
        for (auto &values : grid)
            for (int m = 1; m < kModeVolume; ++m)
                cell_simd::store(values[m], i, keep * cell_simd::load<V>(values[m], i));
    }

    static bool checkPlasmaStorage(CellBox const &box, species::Field const &field) {
        auto const& h = getOptions().hydro;
        bool const mixture = h.localPlasma() && h.composition.size() > 1;
        if (mixture && (field.cells != size_t(box.volume()) ||
                field.density.size() != field.cells * h.composition.size() ||
                field.higher.size() != field.density.size() * (kModeVolume - 1)))
            throw std::invalid_argument("Inconsistent local EOS species storage");
        return mixture;
    }

    template <typename V>
    static void clearPartialModes(species::Field &field, size_t i, V const &keep) {
        for (size_t offset = i; offset < field.higher.size(); offset += field.cells) {
            auto *plane = &field.higher[offset];
            cell_simd::store(plane, keep * cell_simd::load<V>(plane));
        }
    }

    // For each plane (a,b), only p_b[x_a] - p_a[x_b] contributes to
    // angular momentum within a cube. Keep the skew part of the P1 block.
    template <typename V>
    static std::array<V, 3> rotation(Subgrid const &u, size_t i) requires(kHelmholtz && kDimensionCount == 3) {
        std::array<V, 3> spin;
        int k = 0;
        for (int a = 0; a < 3; ++a)
            for (int b = a + 1; b < 3; ++b) {
                auto const x = ModeTable::pairs[a][0].high;
                auto const y = ModeTable::pairs[b][0].high;
                spin[k++] = Type(.5) * (cell_simd::load<V>(u[b][x], i) - cell_simd::load<V>(u[a][y], i));
            }
        return spin;
    }

    // Companion energy slopes keep delta(E - v_mean.p) zero. All means,
    // density, species and higher moments are unchanged. This alone does
    // not guarantee a valid nodal temperature, so the EOS check must follow.
    template <typename V>
    static void addRotation(Subgrid &u, Subgrid const &means, size_t i, std::array<V, 3> const &spin)
        requires(kHelmholtz && kDimensionCount == 3) {
        auto const add = [&](int f, int m, V change) {
            auto &row = u[f][m];
            cell_simd::store(row, i, cell_simd::load<V>(row, i) + change);
        };
        auto const rho = cell_simd::load<V>(means[3][0], i);
        int k = 0;
        for (int a = 0; a < 3; ++a)
            for (int b = a + 1; b < 3; ++b) {
                auto const x = ModeTable::pairs[a][0].high;
                auto const y = ModeTable::pairs[b][0].high;
                auto const dp = spin[k++];
                add(b, x, dp);
                add(a, y, -dp);
                auto const dv = dp / rho;
                add(4, x, dv * cell_simd::load<V>(means[b][0], i));
                add(4, y, -dv * cell_simd::load<V>(means[a][0], i));
            }
    }

    // Orthogonal projection of the limiter *change* onto symmetric
    // momentum slopes. This is only for modal DG endpoints.
    void preserveRotation(Subgrid &change) const requires(kHelmholtz && kDimensionCount == 3) {
        forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
            size_t const i = interior.flatten(point);
            auto spin = rotation<V>(change, i);
            if (std::experimental::all_of((spin[0] == kZero) && (spin[1] == kZero) && (spin[2] == kZero)))
                return;
            for (auto &p : spin) p = -p;
            addRotation(change, np1State_, i, spin);
        });
    }

    template <bool checkNodes = true, bool preserveSpin = false>
    static void checkPlasma(Subgrid& grid, CellBox const& box, species::Field& field,
        auto const&... onScale) requires(kHelmholtz)
    {
        bool const mixture = checkPlasmaStorage(box, field);
        forEachSimd<Type>(box, [&]<typename V>(auto const& point) {
            size_t const i = box.flatten(point);
            State<V> mean;
            for (int f = 0; f < kFieldCount; ++f)
                mean[f] = cell_simd::load<V>(grid[f][0], i);
            auto const average = plasmaMean<V>(field, i);
            if (!mean.sanityCheck(average[0]))
                throw InvalidMean();
            if constexpr (checkNodes && kModeVolume > 1) {
                auto const plasma = plasmaNodes<V>(field, i);
                auto const nodes = volumeNodes<V>(readModes<V>(grid, i));
                V keep(kOne);
                for (int q = 0; q < kNodeVolume; ++q) {
                    auto const u = nodeState(nodes, q);
                    std::experimental::where(!u.realizable(plasma[q]), keep) = V(kZero);
                }
                if (std::experimental::all_of(keep == kOne))
                    return;
                (onScale(i, keep), ...);
                auto const flatten = [&] {
                    clearPlasmaModes(grid, i, keep);
                    // For a single species the accepted modes remain untouched
                    // during RK stages and are copied from density on commit.
                    if (mixture)
                        clearPartialModes(field, i, keep);
                };
                if constexpr (preserveSpin) {
                    // If an endpoint failed, try its rotation alone on the
                    // flattened mixture. Check the new polynomial at every
                    // volume node. Fall back to the mean if still inadmissible.
                    auto spin = rotation<V>(grid, i);
                    flatten();
                    for (auto &p : spin) p *= V(kOne) - keep;
                    addRotation(grid, grid, i, spin);
                    auto const fresh = volumeNodes<V>(readModes<V>(grid, i));
                    auto const composition = plasmaNodes<V>(field, i);
                    V valid(kOne);
                    for (int q = 0; q < kNodeVolume; ++q)
                        std::experimental::where(!nodeState(fresh, q).realizable(composition[q]), valid) = V(kZero);
                    if (!std::experimental::all_of(valid == kOne))
                        clearPlasmaModes(grid, i, valid);
                } else {
                    flatten();
                }
            }
        });
    }

    using Speeds = std::array<Type, kDimensionCount>;

    Speeds checkEndpointSpeeds(species::Field *partial = nullptr) requires(kHelmholtz) {
        checkPlasmaStorage(interior, stageSpecies());
        checkMeans(np1State_, &stageStates_.back(), partial);
        return signalSpeeds(&np1State_, partial);
    }

    template <bool preserveSpin = false>
    void checkSpeciesEndpoint(Speeds *next = nullptr) {
        if constexpr (kHelmholtz) {
            if (getOptions().hydro.localPlasma()) {
                for (auto rho : np1State_.getDensity()[0])
                    if (!(rho > 0))
                        throw InvalidMean();
                species_.trial.template limit<kDimensionCount, kModeCount, degree>(
                    species_.count, np1State_.getDensity());
                if (next)
                    *next = checkEndpointSpeeds(&species_.trial);
                else
                    checkPlasma<true, preserveSpin>(np1State_, interior, species_.trial);
            }
        }
    }

    void enforceRealizability(Subgrid &grid, auto const &...onScale) {
        if constexpr (kMHD && kDimensionCount > 1) {
            if (ct_) {
                limitCtNodes(grid, onScale...);
                return;
            }
        }
        if constexpr (kM1) {
            limitRadiation(grid, onScale...);
        } else if constexpr (kHelmholtz) {
            checkPlasma(grid, interior, species_.started ? species_.trial : species_, onScale...);
        } else if constexpr (kComponentBasis) {
            limitAdmissibleModes(grid, onScale...);
        }
    }

    // Matched Bernstein controls bound the entire polynomial. Use a common
    // factor for all fields of a state with a convex admissible set.
    void limitAdmissibleModes(Subgrid &grid, auto const&... onScale) const {
        forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
            using std::min;
            using std::experimental::all_of;
            size_t const i = interior.flatten(point);
            auto const mean = checkedMean<V>(grid, i);
            if constexpr (kModeVolume > 1) {
                V theta(kOne);
                bool interior = true;
                dg_detail::visitValues<V, kDimensionCount, kModeCount, degree,
                    dg_detail::Basis<kModeCount>::bernstein, kFieldCount>(
                    [&](int f, int m) {
                        return m == 0 ? mean[f] : cell_simd::load<V>(grid[f][m], i);
                    },
                    [&](auto const &slice) {
                        State<V> control;
                        for (int f = 0; f < kFieldCount; ++f) {
                            control[f] = slice[f][0];
                        }
                        if (!all_of(control.interior(mean))) {
                            interior = false;
                            theta = min(theta, findPositivityPreservingTheta(mean, control));
                        }
                    });
                if (!interior) {
                    scaleAndCheckNodes(grid, i, theta, onScale...);
                }
            }
        });
    }

    // The M1 cone is convex. Compare energy and the full flux vector at
    // matching Bernstein indices, then use one factor for every field.
    void limitRadiation(Subgrid &grid, auto const&... onScale) const {
        forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
            using std::experimental::all_of;
            using std::experimental::where;
            size_t const i = interior.flatten(point);
            auto const mean = checkedMean<V>(grid, i);
            if constexpr (kModeVolume > 1) {
                auto const read = [&](int f, int m) {
                    return m == 0 ? mean[f] : cell_simd::load<V>(grid[f][m], i);
                };
                auto const bound = dgM1MinimumTheta<V, kDimensionCount, kModeCount, degree>(read);
                if (bound.interior) {
                    return;
                }
                // Recheck scaled M1 controls near a beam.
                V theta = bound.theta;
                if (!all_of(theta == V(kOne))) {
                    V const factor = theta;
                    dg_detail::m1Controls<V, kDimensionCount, kModeCount, degree>(
                        [&](int f, int m) { return m == 0 ? mean[f] : factor * read(f, m); },
                        [&](auto const &control) {
                            where(!control.realizable(), theta) = V(kZero);
                        });
                }
                scaleAndCheckNodes(grid, i, theta, onScale...);
            }
        });
    }

    // The two transforms can round in different directions near the cone.
    // Retain just the mean in lanes that still fail at a flux node.
    template <typename V>
    static void scaleAndCheckNodes(Subgrid &grid, size_t i, V theta, auto const&... onScale) {
        using std::experimental::all_of;
        using std::experimental::where;
        auto const scaled = [&](int field) {
            auto modes = cell_simd::load<V>(grid[field], i);
            for (int m = 1; m < kModeVolume; ++m) {
                modes[m] *= theta;
            }
            return modes;
        };
        auto const nodes = volumeNodes<V>(scaled);
        for (int q = 0; q < kNodeVolume; ++q) {
            where(!nodeState(nodes, q).realizable(), theta) = V(kZero);
        }
        if (all_of(theta == V(kOne))) {
            return;
        }
        (onScale(i, theta), ...);
        for (auto &field : grid) {
            for (int m = 1; m < kModeVolume; ++m) {
                cell_simd::store(field[m], i, theta * cell_simd::load<V>(field[m], i));
            }
        }
    }

    template <typename V, size_t count>
    static V bernsteinMinimum(std::array<V, count> const &modes) {
        auto const input = std::span(modes).template first<kModeVolume>();
        return dgBernsteinMinimum<V, kDimensionCount, kModeCount, degree>(input);
    }

    // A three-point maximum along each axis includes all 3^D neighbors.
    // At physical faces use only the in-domain energies.
    // The last stage is spent, so its mean rows can hold the intermediate maxima.
    void synchronizeTau(auto& scratch) {
        auto const* energy = &np1State_.getEnergy()[0];
        for (int d = 0; d < kDimensionCount; ++d) {
            auto& maximum = scratch[d % 2][0];
            amr::simd_detail::directionalMaximum(
                *energy, maximum, interior.span(d), interior.strides()[d], domain.physical(d));
            energy = &maximum;
        }
        updateTau(*energy);
    }

    void updateTau(std::valarray<Type> const& energy) {
        forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
            using std::experimental::where;
            size_t const i = interior.flatten(point);
            auto const maximum = cell_simd::load<V>(energy, i);
            auto nodes = volumeNodes<V>(readModes<V>(np1State_, i));
            auto& tau = nodes.back();
            decltype(maximum != maximum) changed(false);
            for (int q = 0; q < kNodeVolume; ++q) {
                V const updated = nodeState(nodes, q).synchronizedTau(maximum);
                changed = changed || updated != tau[q];
                tau[q] = updated;
            }
            if (!std::experimental::any_of(changed)) {
                return;
            }
            dgAnalyzeInPlace<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>(tau);
            if constexpr (kModeVolume > 1) {
                // Projection can make tau negative at a pressure-recovery node
                // even when smooth transport bypasses slope limiting.
                V const theta = State<V>::positiveTheta(tau[0], bernsteinMinimum(tau));
                for (int m = 1; m < kModeVolume; ++m) {
                    tau[m] *= theta;
                }
            }
            for (int m = 0; m < kModeVolume; ++m) {
                auto& row = np1State_.getTau()[m];
                where(!changed, tau[m]) = cell_simd::load<V>(row, i);
                cell_simd::store(row, i, tau[m]);
            }
        });
    }
