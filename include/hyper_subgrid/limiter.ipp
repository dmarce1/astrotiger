// Included inside HyperSubgrid. Slope limiting, moment projection and positivity scaling.

    // Finite-volume evolution owns only the means. Discard the preceding
    // polynomial, including any DG increments left in its higher modes.
    void wenoModes(auto const& input, auto& output) const {
        weno::block<Type, dimensionCount, modeCount, degree, interiorWidth, kPhysical, State>(
            interior, cellWidth_, domain, input, output, [&](int f) { return ctField(f); });
    }

    void reconstructWeno() requires(interiorWidth > 0) {
        if constexpr (requires { np1State_.getTau(); })
            checkMeans();
        if constexpr (kModeVolume > 1) {
            wenoModes(np1State_, np1State_);
            // Keep the Bernstein bounds without projecting DG moment losses.
            if constexpr (requires { np1State_.getTau(); })
                applySums(np1State_);
        }
    }

    template <bool conserve = false>
    void limit(auto& alpha, Moments moments = {}, bool check = true) {
        if constexpr (interiorWidth > 0) {
            if (getOptions().hydro.weno()) {
                reconstructWeno();
                return;
            }
        }
        if constexpr (useMomentLimiter) {
            limiterSums(alpha, nullptr, check);
        } else {
            // Componentwise limiters check means afterwards in limitAdmissibleModes.
            if constexpr (!kComponentBasis) {
                checkMeans(np1State_);
            }
            if constexpr (kModeVolume > 1) {
                clearLimiterSums(alpha);
                // Keep all neighbors unchanged until every direction has contributed.
                for (int dim = 0; dim < kDimensionCount; ++dim) {
                    limitUniformDirection(alpha, dim);
                }
            }
        }
        if constexpr (conserve) {
            applySums(alpha, &moments);
            projectLimited(alpha, moments);
        } else {
            applySums(alpha);
        }
    }

    void projectLimited(auto &scratch, Moments const &moments) requires(kConserveMoments) {
        if (moments.changed()) {
            typename Moments::Projection projection;
            if (!moments.project(projection)) {
                throw InvalidMean("Insufficient admissible slopes for Euler moment correction");
            }
            restoreMoments(scratch, projection);
        }
    }

#ifdef OCTOII_CUDA
    // Retain the host's cell order and its global projection.
    // The final limiter exported only the lost linear moments and the two
    // lower bounds. No other pre-limiter coefficients are needed here.
    void collectLimited(auto &scratch, Moments &budget, auto const &batch, std::size_t patch,
        bool collectWeights) requires(kConserveMoments) {
        Moments removed;
        forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
            std::size_t const i = interior.flatten(point);
            auto const gather = [&](auto read) -> V {
                if constexpr (std::experimental::is_simd_v<V>)
                    return V([&](auto lane) { return read(batch.loss(patch, i + lane)); });
                else
                    return read(batch.loss(patch, i));
            };
            for (int k = 0; k < Moments::count; ++k) {
                auto const value = gather([k](auto const &loss) { return loss.removed[k]; });
                removed.accumulate(k, value);
            }
            if (collectWeights) {
                State<V> mean;
                for (int f = 0; f < kFieldCount; ++f)
                    mean[f] = cell_simd::load<V>(np1State_[f][0], i);
                auto const rho = gather([](auto const &loss) { return loss.density; });
                auto const energy = gather([](auto const &loss) { return loss.energy; });
                removed.capacity(scratch, i, mean, rho, energy, densityFraction(), V(kOne));
            }
        });
        budget.add(removed, cellWidth_ * Moments::volume(cellWidth_));
    }
#endif

    static void clearLimiterSums(auto& alpha) {
        for (auto& field : alpha) {
            for (int mode = 1; mode < kModeVolume; ++mode) {
                field[mode] = kZero;
            }
        }
    }

    // Peeling both endpoints costs a whole SIMD pack on a packed row.
    // On long rows the extra wrap checks cost more than that pack saves.
    static constexpr bool kWrapLimiter = [] {
        constexpr int lanes = std::experimental::native_simd<Type>::size();
        return !kPhysical && kInteriorWidth > 0 && kInteriorWidth <= 4 * lanes &&
            kInteriorWidth % lanes == 0;
    }();

    // Across a patch hierarchy all directions must read the same stage snapshot.
    void limiterSums(auto& alpha, auto const& pad, bool check = true) {
        // The Helmholtz pressure check needs the matching RK partial-density
        // predictor, prepared immediately after the primitive-jump sweep.
        if (check && !(kHelmholtz && getOptions().hydro.localPlasma())) {
            checkMeans();
        }
        if constexpr (kModeVolume > 1) {
            Type const threshold = Type(getOptions().hydro.fuShuThreshold);
            if constexpr (interiorWidth > 0) {
                // Only physical boundaries need storage. Both sides participate
                // in the same sweep, including when the domain is one cell wide.
                std::conditional_t<kPhysical, std::array<Subgrid, 2 * kDimensionCount>,
                    std::nullptr_t> edges{};
                if constexpr (kPhysical) {
                    for (int d = 0; d < kDimensionCount; ++d) {
                        if (domain.physical(d)) {
                            for (int side : {-1, 1}) {
                                edges[2 * d + (side > 0)] =
                                    boundaryHandle<true>(FaceType(d, side))().get();
                            }
                        }
                    }
                }
                auto const sweep = [&](CellBox const& cells) {
                    forEachSimd<Type>(cells, [&]<typename V>(auto const& point) {
                        limitHydro<V>(alpha, np1State_, edges, point, threshold);
                    });
                };
                if constexpr (kWrapLimiter) {
                    sweep(interior);
                } else {
                    // Keep shifted loads inside the row and handle endpoints separately.
                    sweep(interior.slice(kLast, 0));
                    if constexpr (kInteriorWidth > 2) {
                        sweep(interior.shrink(kLast, {1, 1}));
                    }
                    if constexpr (kInteriorWidth > 1) {
                        sweep(interior.slice(kLast, kInteriorWidth - 1));
                    }
                }
            } else {
                // Patch ghosts have already been transferred to this cell scale.
                auto const padded = pad();
                if (getOptions().hydro.weno()) {
                    wenoModes(padded, alpha);
                    return;
                }
                amr::simd_detail::LimiterLayout<kDimensionCount> const layout(interior);
                if constexpr (useMomentLimiter) {
                    forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                        limitHydro<V>(alpha, padded, layout, point, threshold);
                    });
                } else {
                    // SRHD uses the uniform component limiter.
                    clearLimiterSums(alpha);
                    for (int dim = 0; dim < kDimensionCount; ++dim) {
                        forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                            size_t const center = layout.rows.flatten(point);
                            limitDirection<V>(alpha, dim, interior.flatten(point),
                                {padded, layout.neighbor(point, center, dim, -1), true},
                                {padded, layout.neighbor(point, center, dim, 1), true});
                        });
                    }
                }
            }
        }
    }

    // Every lower mode precedes its child in both DG layouts. Build one
    // stencil per mode, then visit all modes of a given total degree together.
    struct Bound {
        int axis, low;
        Type factor;
    };
    struct HydroMoment {
        int high, power, count;
        std::array<Bound, kDimensionCount> bounds;
    };
    static constexpr auto kHydroMoments = [] {
        std::array<HydroMoment, kModeVolume> moments{};
        for (int d = 0; d < kDimensionCount; ++d) {
            for (int j = 0; j < kLowerModes; ++j) {
                auto const [high, factor] = ModeTable::pairs[d][j];
                auto& m = moments[high];
                m.bounds[m.count++] = {d, ModeTable::lowIndex(d, j), factor};
            }
        }
        for (int high = 1; high < kModeVolume; ++high) {
            auto& m = moments[high];
            m.high = high;
            m.power = moments[m.bounds[0].low].power + 1;
        }
        std::sort(moments.begin(), moments.end(),
            [](auto const& a, auto const& b) { return a.power > b.power; });
        return moments;
    }();

    // Kochi & Ramakrishna, arXiv:2309.11973, Eqs. (9)-(11), FS2.
    // Extend the target onto each face neighbor. Integrating in the
    // tangential directions leaves only pure normal Legendre modes.
    // The right weights are integral_1^3 P_n(x) dx / 2, the left (-1)^n
    // times these weights. AMR donors already represent target-sized cells.
    static constexpr auto kExtension = [] {
        struct Term {
            int mode;
            Type weight;
        };
        std::array<std::array<Term, kModeCount>, kDimensionCount> table{};
        for (int d = 0; d < kDimensionCount; ++d) {
            for (int n = 1; n < kModeCount; ++n) {
                int m;
                if constexpr (degree == Degree::total) {
                    std::array<int, kDimensionCount> powers{};
                    powers[d] = n;
                    m = dg_detail::gradedIndex(powers);
                } else {
                    m = n * ipow(kModeCount, kDimensionCount - d - 1);
                }
                auto const integral = dg_detail::legendre(n + 1, 3) - dg_detail::legendre(n - 1, 3);
                table[d][n] = {m, Type(integral / (2 * (2 * n + 1)))};
            }
        }
        return table;
    }();

    template <typename V>
    auto fuShu(std::size_t i, int f, V center, Type threshold, auto const &read) const {
        using std::abs;
        using std::max;
        V error(kZero);
        V scale = abs(center);
        for (int d = 0; d < kDimensionCount; ++d) {
            V even(kZero), odd(kZero);
            for (int n = 1; n < kModeCount; ++n) {
                auto const [mode, weight] = kExtension[d][n];
                (n % 2 ? odd : even) += weight * cell_simd::load<V>(np1State_[f][mode], i);
            }
            auto const l = read(d, false, f, 0);
            auto const r = read(d, true, f, 0);
            error += abs((center - l) + (even - odd)) + abs((center - r) + (even + odd));
            scale = max(scale, max(abs(l), abs(r)));
        }
        // Cross multiplication also handles an identically zero field.
        return error > threshold * scale;
    }

    // Biswas, Devine & Flaherty, Appl. Numer. Math. 14 (1994), 255-283.
    // Rossmanith, RMMC 2010, slide 16 (total-degree groups and mixed modes).
    // https://faculty.sites.iastate.edu/rossmani/files/inline-files/lecture5.pdf#page=18
    // Gryngarten, Smith & Menon (2012), Appendix A, Eqs. (54)-(55).
    // https://msp.org/camcos/2012/7-2/camcos-v7-n2-p01-s.pdf#page=40
    template <typename V>
    void limitHydro(auto& corrections, Subgrid const& neighbors, auto const& layout,
        typename CellBox::Point const& point, Type threshold) const {
        using std::abs;
        using std::copysign;
        using std::max;
        using std::experimental::where;
        auto const i = interior.flatten(point);
        typename CellBox::Extents left, right;
        std::conditional_t<kPhysical, std::array<Subgrid const *, 2 * kDimensionCount>,
            std::nullptr_t> faces{};
        if constexpr (interiorWidth > 0) {
            for (int d = 0; d < kDimensionCount; ++d) {
                auto const stride = interior.strides()[d];
                bool const lo = point[d] == 0;
                bool const hi = point[d] == kInteriorWidth - 1;
                left[d] = i + (lo ? kInteriorWidth - 1 : -1) * stride;
                right[d] = i + (hi ? 1 - kInteriorWidth : 1) * stride;
                if constexpr (kPhysical) {
                    if ((lo || hi) && domain.physical(d)) {
                        auto const j = interior.slice(d, point[d]).flatten(point);
                        if (lo) {
                            left[d] = j;
                            faces[2 * d] = &layout[2 * d];
                        }
                        if (hi) {
                            right[d] = j;
                            faces[2 * d + 1] = &layout[2 * d + 1];
                        }
                    }
                }
            }
        } else {
            auto const center = layout.rows.flatten(point);
            for (int d = 0; d < kDimensionCount; ++d) {
                left[d] = layout.neighbor(point, center, d, -1);
                right[d] = layout.neighbor(point, center, d, 1);
            }
        }
        auto const read = [&](int d, bool plus, int f, int m) {
            auto const j = plus ? right[d] : left[d];
            if constexpr (kPhysical) {
                if (auto const *edge = faces[2 * d + plus])
                    return cell_simd::load<V>((*edge)[f][m], j);
            }
            if constexpr (kWrapLimiter && std::experimental::is_simd_v<V>) {
                // Only a pack touching the periodic seam needs a wrapped lane.
                // Build it in bounds, including when one pack spans the whole row.
                if (d == kLast && (plus ? point.back() + V::size() == kInteriorWidth :
                                          point.back() == 0)) {
                    size_t const first = i - point.back();
                    return V([&](auto lane) {
                        size_t const x = point.back() + lane;
                        size_t const neighbor = plus ? (x + 1 == kInteriorWidth ? 0 : x + 1) :
                                                       (x == 0 ? kInteriorWidth - 1 : x - 1);
                        return neighbors[f][m][first + neighbor];
                    });
                }
            }
            return cell_simd::load<V>(neighbors[f][m], j);
        };
        using Mask = decltype(V{} == V{});
        Mask troubled(true);
        State<V> mean;
        for (int f = 0; f < kFieldCount; ++f)
            mean[f] = cell_simd::load<V>(np1State_[f][0], i);
        if (threshold > kZero) {
            constexpr int rho = kDimensionCount;
            troubled = fuShu(i, rho, mean[rho], threshold, read) ||
                fuShu(i, rho + 1, mean[rho + 1], threshold, read);
            // The scratch rows may contain old RK increments. Clear skipped
            // corrections so applySums still enforces the physical bounds.
            if (std::experimental::none_of(troubled)) {
                for (auto &field : corrections)
                    for (int m = 1; m < kModeVolume; ++m)
                        cell_simd::store(field[m], i, V(kZero));
                return;
            }
        }
        if constexpr (kHelmholtz) {
            // Stage compositions may not yet be available for full recovery.
            if (!std::experimental::all_of(mean.getDensity() > kZero))
                throw InvalidMean();
        }
        typename State<V>::PrimitiveJumps const frame(mean);
        // A stationary transverse component can acquire projection noise
        // from the moving flow. Use one scale for the momentum vector when
        // deciding whether a higher-mode correction should limit slopes.
        V momentumScale = abs(mean[0]);
        if constexpr (!kHelmholtz)
            for (int d = 1; d < kDimensionCount; ++d)
                momentumScale = max(momentumScale, abs(mean[d]));
        std::array<Mask, kFieldCount> active, changed;
        active.fill(troubled);
        changed.fill(Mask(false));
        // The mean is the final entry and serves only as the end of degree one.
        for (int n = 0; n < kModeVolume - 1; ++n) {
            auto const& m = kHydroMoments[n];
            State<V> original;
            for (int f = 0; f < kFieldCount; ++f) {
                original[f] = cell_simd::load<V>(np1State_[f][m.high], i);
            }
            auto const a = frame.decompose(original);
            auto means = a;
            auto faces = a;
            // Fold all 1 + 2*count inputs in the same frozen primitive frame.
            // Each bound reads the original polynomial, including the lower mode.
            for (int j = 0; j < m.count; ++j) {
                auto const [d, low, factor] = m.bounds[j];
                State<V> dl, dr, fl, fr;
                for (int f = 0; f < kFieldCount; ++f) {
                    auto const mid = cell_simd::load<V>(np1State_[f][low], i);
                    dl[f] = (mid - read(d, false, f, low)) * factor;
                    dr[f] = (read(d, true, f, low) - mid) * factor;
                    // As in RKDGFMM without gravity, subtract the facing
                    // neighbor moment on both sides after scaling by 1/(2k-1).
                    fl[f] = dl[f] - read(d, false, f, m.high);
                    fr[f] = dr[f] - read(d, true, f, m.high);
                }
                auto const l = frame.decompose(dl);
                auto const r = frame.decompose(dr);
                auto const lf = frame.decompose(fl);
                auto const rf = frame.decompose(fr);
                for (int f = 0; f < kFieldCount; ++f) {
                    means[f] = minmod(means[f], minmod(l[f], r[f]));
                    faces[f] = minmod(faces[f], minmod(lf[f], rf[f]));
                }
            }
            // Apply the 1D face relaxation once to the two joint candidates.
            // Burbeau, Sagaut & Bruneau, ECCOMAS 2000, Eqs. (14)-(24).
            // https://congress2.cimne.com/eccomas/proceedings/eccomas2000/pdf/93.pdf#page=8
            State<V> delta{};
            for (int f = 0; f < kFieldCount; ++f) {
                V const kept = copysign(max(abs(means[f]), abs(faces[f])), a[f]);
                where(active[f], delta[f]) = kept - a[f];
                // The stencil subtracts neighboring values. Even a vanishing
                // high mode inherits roundoff at the scale of the cell mean.
                // Keep the correction, but do not cascade that noise to slopes.
                auto const scale = max(!kHelmholtz && f < kDimensionCount ?
                    momentumScale : abs(mean[f]), abs(a[f]));
                changed[f] = changed[f] ||
                    (abs(delta[f]) > std::numeric_limits<Type>::epsilon() * scale);
            }
            // Store only the change. Untouched modes avoid a primitive round trip.
            auto const change = frame.recompose(delta);
            for (int f = 0; f < kFieldCount; ++f) {
                cell_simd::store(corrections[f][m.high], i, change[f]);
            }
            if (m.power != kHydroMoments[n + 1].power) {
                // Stop independently for each primitive component and cell.
                for (int f = 0; f < kFieldCount; ++f) {
                    active[f] = active[f] && changed[f];
                }
                changed.fill(Mask(false));
            }
        }
    }

    template <typename V>
    static V positiveScale(State<V> const& mean, Modes<V> const& modes) requires(kSRHD) {
        // Regridding and coarse-fine predictors need the full momentum cone.
        using std::min;
        if (!mean.sanityCheck()) {
            throw InvalidMean();
        }
        V theta(kOne);
        dg_detail::visitValues<V, kDimensionCount, kModeCount, degree,
            dg_detail::Basis<kModeCount>::bernstein, kFieldCount>(
            [&](int f, int m) { return modes[f][m]; },
            [&](auto const& slice) {
                State<V> control;
                for (int f = 0; f < kFieldCount; ++f) {
                    control[f] = slice[f][0];
                }
                if (!std::experimental::all_of(control.interior(mean))) {
                    theta = min(theta, findPositivityPreservingTheta(mean, control));
                }
            });
        return theta;
    }

    template <typename V>
    static V positiveScale(State<V> const& mean, Modes<V> const& modes,
        chemistry::Plasma<V> plasma = stellar_eos::fixedPlasma<V>()) requires(kHelmholtz)
    {
        if (!mean.sanityCheck(plasma)) {
            throw InvalidMean();
        }
        // Hanging faces sample points between the coarse Lobatto nodes.
        // Fall back to the invertible mean for an invalid control state.
        bool valid = true;
        dg_detail::visitValues<V, kDimensionCount, kModeCount, degree,
            dg_detail::Basis<kModeCount>::bernstein, kFieldCount>(
            [&](int f, int m) { return modes[f][m]; },
            [&](auto const &slice) {
                State<V> control;
                for (int f = 0; f < kFieldCount; ++f) {
                    control[f] = slice[f][0];
                }
                valid = valid && control.sanityCheck(plasma);
            });
        return valid ? V(kOne) : V(kZero);
    }

    template <typename V>
    static State<V> lowerBounds(Modes<V> const& modes) {
        State<V> lower;
        lower.setDensity(bernsteinMinimum(modes.getDensity()));
        lower.setEnergy(bernsteinMinimum(modes.getEnergy()));
        lower.setTau(bernsteinMinimum(modes.getTau()));
        return lower;
    }

    static Type densityFraction() {
        return kMovingPatch ? Type(0.1) : std::sqrt(std::numeric_limits<Type>::epsilon());
    }

    template <typename V>
    static V positiveScale(State<V> const& mean, Modes<V> const& modes) requires(!kSRHD && !kHelmholtz) {
        return hydroScale(mean, lowerBounds<V>(modes));
    }

    template <typename V>
    static V hydroScale(State<V> const& mean, State<V> const& lower) {
        // A small positive density at a corner can give enormous m/rho even
        // with valid cell means. On 3D patches bound rho relative to its own
        // mean before sampling either the fixed or the rotating CFL speed.
        Type const margin = std::sqrt(std::numeric_limits<Type>::epsilon());
        auto theta = findPositivityPreservingTheta(mean, lower, densityFraction());
        // Retain the mean-only fallback for unresolved or negative densities.
        std::experimental::where(lower.getDensity() < margin * mean.getDensity(), theta) = kZero;
        return theta;
    }

    void restoreMoments(auto const &scratch, typename Moments::Projection const &projection)
        requires(kConserveMoments)
    {
        forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
            projection.template apply<V>(np1State_, scratch, interior.flatten(point));
        });
    }

    void applySums(auto& alpha, Moments *budget = nullptr, bool collectWeights = true,
        Subgrid *restart = nullptr) {
        auto &target = restart ? *restart : np1State_;
        if constexpr (kModeVolume > 1) {
            Moments removed;
            bool const reconstructed = getOptions().hydro.weno();
            if (reconstructed)
                budget = nullptr;
            forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                size_t const i = interior.flatten(point);
                Modes<V> modes;
                State<V> mean;
                for (int field = 0; field < kFieldCount; ++field) {
                    modes[field] = cell_simd::load<V>(target[field], i);
                    mean[field] = modes[field][0];
                    for (int mode = 1; mode < kModeVolume; ++mode) {
                        auto const change = cell_simd::load<V>(alpha[field][mode], i);
                        if constexpr (useMomentLimiter) {
                            modes[field][mode] = reconstructed ? change : modes[field][mode] + change;
                        } else {
                            modes[field][mode] = change;
                        }
                    }
                }
                V theta(kOne);
                if constexpr (requires { modes.getTau(); }) {
                    auto const lower = lowerBounds<V>(modes);
                    V thermalRoom(kOne);
                    if constexpr (useMomentLimiter) {
                        // A WENO stencil across a curved contact can also give
                        // a negative density control. Keeping it just above zero
                        // would make the sound speed dominate the next CFL step.
                        theta = hydroScale(mean, lower);
                    } else {
                        theta = findPositivityPreservingTheta(mean, lower);
                    }
                    if constexpr (!std::is_void_v<PressureLimiter> && kConserveMoments) {
                        theta = PressureLimiter::limit(mean, modes, theta,
                            budget && collectWeights ? &thermalRoom : nullptr);
                    } else if constexpr (!std::is_void_v<PressureLimiter>) {
                        theta = PressureLimiter::limit(mean, modes, theta);
                    }
                    if constexpr (kConserveMoments) {
                        if (budget) {
                            removed.accumulateLoss([&](int f, int m) {
                                return cell_simd::load<V>(target[f][m], i) - theta * modes[f][m];
                            });
                            if (collectWeights) {
                                auto const scaled = [&](int f) {
                                    return mean[f] + theta * (lower[f] - mean[f]);
                                };
                                removed.capacity(alpha, i, mean, scaled(kDimensionCount),
                                    scaled(kDimensionCount + 1), densityFraction(), thermalRoom);
                            }
                        }
                    }
                }
                for (int field = 0; field < kFieldCount; ++field) {
                    for (int mode = 1; mode < kModeVolume; ++mode) {
                        cell_simd::store(target[field][mode], i, modes[field][mode] * theta);
                    }
                }
            });
            if constexpr (kConserveMoments) {
                if (budget) {
                    budget->add(removed, cellWidth_ * Moments::volume(cellWidth_));
                }
            }
            if constexpr (kMHD) {
                if (ct_) {
                    if (!reconstructed)
                        ct_.limit(target);
                }
            }
        }
    }

    struct LimiterSource {
        Subgrid const &values;
        size_t index;
        bool compact = false;    // Only derivative modes, packed along the current axis.
    };

    // Local and wrapped neighbors already live in np1State_. A physical
    // boundary supplies one face of lower modes without copying the volume.
    void limitUniformDirection(Subgrid &alpha, int dim) const requires(interiorWidth > 0) {
        size_t const stride = interior.strides()[dim];
        size_t const wrap = (kInteriorWidth - 1) * stride;
        auto const sweep = [&](CellBox const &cells, Subgrid const *lo = nullptr,
                               Subgrid const *hi = nullptr) {
            forEachSimd<Type>(cells, [&]<typename V>(auto const &point) {
                size_t const i = interior.flatten(point);
                auto const source = [&](Subgrid const *face, size_t j) -> LimiterSource {
                    if constexpr (kPhysical) {
                        if (face) return {*face, size_t(cells.flatten(point)), true};
                    }
                    return {np1State_, j};
                };
                limitDirection<V>(alpha, dim, i,
                    source(lo, point[dim] == 0 ? i + wrap : i - stride),
                    source(hi, point[dim] == kInteriorWidth - 1 ? i - wrap : i + stride));
            });
        };

        // Isolate endpoints so no shifted SIMD load straddles the last-axis seam.
        // Slower periodic axes can use a single sweep for all rows.
        bool const physical = domain.physical(dim);
        if (!physical && dim != kLast) {
            sweep(interior);
            return;
        }
        if constexpr (kInteriorWidth > 2) {
            sweep(interior.shrink(dim, {1, 1}));
        }
        if constexpr (kPhysical) {
            if (physical) {
                auto const edge = [&](int side) {
                    return boundaryHandle<true>(FaceType(dim, side))(kLowerModes).get();
                };
                if constexpr (kInteriorWidth == 1) {
                    auto const lower = edge(-1);
                    auto const upper = edge(1);
                    sweep(interior, &lower, &upper);
                } else {
                    for (int side : {-1, 1}) {
                        auto const face = edge(side);
                        sweep(interior.slice(dim, side < 0 ? 0 : kInteriorWidth - 1),
                            side < 0 ? &face : nullptr, side > 0 ? &face : nullptr);
                    }
                }
                return;
            }
        }
        sweep(interior.slice(dim, 0));
        if constexpr (kInteriorWidth > 1) {
            sweep(interior.slice(dim, kInteriorWidth - 1));
        }
    }

    template <typename V>
    void limitDirection(Subgrid &alpha, int dim, size_t i, LimiterSource left,
        LimiterSource right) const {
        using std::experimental::where;
        auto const system = [&] {
            if constexpr (kComponentBasis) {
                return typename State<V>::ComponentBasis{};
            } else {
                State<V> mean;
                for (int field = 0; field < kFieldCount; ++field) {
                    mean[field] = cell_simd::load<V>(np1State_[field][0], i);
                }
                return mean.eigenSystem(dim);
            }
        }();
        for (int low = 0; low < kLowerModes; ++low) {
            auto const [high, factor] = ModeTable::pairs[dim][low];
            int const mode = ModeTable::lowIndex(dim, low);
            int const l = left.compact ? low : mode;
            int const r = right.compact ? low : mode;
            State<V> slope, original;
            for (int field = 0; field < kFieldCount; ++field) {
                auto const mid = cell_simd::load<V>(np1State_[field][mode], i);
                slope[field] = minmod(cell_simd::load<V>(right.values[field][r], right.index) - mid,
                    mid - cell_simd::load<V>(left.values[field][l], left.index));
                original[field] = cell_simd::load<V>(np1State_[field][high], i);
            }
            auto const bounds = system.con2char(slope);
            auto waves = system.con2char(original);
            for (int field = 0; field < kFieldCount; ++field) {
                waves[field] = minmod(waves[field], bounds[field] * factor);
            }
            auto const limited = system.char2con(waves);
            for (int field = 0; field < kFieldCount; ++field) {
                // Average the retained coefficients directly. Dividing by a
                // nearly cancelled original slope can overflow the ratio.
                V candidate = limited[field];
                if constexpr (!kComponentBasis) {
                    auto const sameSign = (original[field] > kZero && candidate > kZero) ||
                        (original[field] < kZero && candidate < kZero);
                    where(!sameSign, candidate) = kZero;
                }
                auto& sums = alpha[field][high];
                candidate /= Type(ModeTable::directionCount[high]);
                cell_simd::store(sums, i, cell_simd::load<V>(sums, i) + candidate);
            }
        }
    }
