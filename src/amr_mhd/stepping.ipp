// Runge-Kutta and ADER stages, subcycling, reflux and interval retries.
// Included inside namespace amr by amr_mhd.cpp.

template <int D, int N>
void MHD<D, N>::stage(Workspace &work, double dt, double weight) {
#ifdef ASTROTIGER_CUDA
    if (deviceTerms(work, -1, -1, nullptr)) {
        faces<true>([&](Interface const &f) {
            if (!deviceInterior(f, work.batches.size() == 1)) {
                interface(f);
            }
        });
    } else
#endif
    {
        patchTerms(first_, last_);
        for (auto const &face : plan_.interfaces) {
            interface(face);
        }
    }
    if (ct_)
        synchronize(emf_, TraceAction::electric);
    update(-1, -1, dt, weight);
    finishStage(-1);
}

template <int D, int N>
void MHD<D, N>::update(int first, int last, double step, double weight) {
    forPatches(size(), [&](int p) {
        int const l = region(p).level;
        if (first >= 0 && (l < first || l > last))
            return;
        double const dt = first < 0 ? step : std::ldexp(step, first - l);
        for (int f = 0; f < F; ++f)
            if (!staggered(f))
                for (int m = 0; m < evolvedModes(); ++m)
                    simd_detail::update(u_[p][f][m], saved_[p][f][m], rhs_[p][f][m], dt, weight);
        if (ct_)
            for (int c = 0; c < region(p).box.volume(); ++c)
                simd_detail::update(a_[p][c], savedA_[p][c], emf_[p][c], dt, weight);
    });
}

template <int D, int N>
void MHD<D, N>::finishStage(int level, int tick) {
    if (limited_) {
        limit(level, tick);
    } else if (ct_) {
        synchronize(a_, TraceAction::potential, level);
        projectMagnetic(level, true);
    }
    checkNodes(level, tick);
}

// Mark both rings of a level interface once per layout. The corner-only
// neighbors contribute to the CT edge even without a mixed Riemann face.
template <int D, int N>
void MHD<D, N>::markInterfaces(Subcycling &work) const {
    work.bands.resize(last_ + 1);
    work.mask.resize(size());
    for (size_t p = 0; p < size(); ++p)
        work.mask[p].resize(region(p).box.volume());
    auto mark = [&](Cell c, int l) {
        auto &flag = work.mask[c.patch][c.index];
        auto &band = work.bands[l];
        if (region(c.patch).level == l) {
            if (!(flag & 1))
                band.coarse.push_back(c);
            flag |= 1;
        } else {
            if (!(flag & 2))
                band.fine.push_back(c);
            flag |= 2;
        }
    };
    for (auto const &face : plan_.interfaces)
        if (face.half >= 0) {
            int const i = face.axis;
            bool const left = region(face.left.patch).level < region(face.right.patch).level;
            Cell const c = left ? face.left : face.right;
            int const l = region(c.patch).level;
            mark(c, l);
            mark(left ? face.right : face.left, l);
            // Exactly one subface per parent face lists its interior moments.
            if (ct_ && face.half == 0)
                for (int j = 0; j < D; ++j)
                    if (i != j)
                        for (int m = 1; m < N; ++m)
                            for (int k = 0; k < Basis::depth; ++k) {
                                int const e = left ? N : 0;
                                int const index = i < j ? Basis::index(i, j, e, m, k) :
                                                          Basis::index(j, i, m, e, k);
                                work.bands[l].shared.push_back({c, index, 0, 0});
                            }
        }
    for (size_t i = 0; i < edges_.size();) {
        size_t const start = i;
        int lo = last_, hi = first_;
        for (int q = 0; q < 4;) {
            auto const &e = edges_[i++];
            int const l = region(e.cell.patch).level;
            lo = std::min(lo, l);
            hi = std::max(hi, l);
            if (e.half != 0)
                ++q;
        }
        if (lo == hi)
            continue;
        for (size_t j = start; j < i; ++j) {
            auto const &e = edges_[j];
            mark(e.cell, lo);
            // Bits 0 and 1 mark the two donor rings. The remaining bits
            // select high faces incident on this mixed edge, separately
            // for a coarse donor (2..4) and a fine donor (5..7).
            bool const coarse = region(e.cell.patch).level == lo;
            work.mask[e.cell.patch][e.cell.index] |=
                Basis::upperFaces(e.slot) << (coarse ? 2 : 5);
            if (coarse)
                for (int k = 0; k < Basis::depth; ++k)
                    work.bands[lo].shared.push_back({e.cell, e.slot + k, 0, 0});
        }
    }
}

template <int D, int N>
void MHD<D, N>::prepareSubcycling() {
    auto &work = local_;
    if (!work.bands.empty())
        return;
    markInterfaces(work);
    for (auto &band : work.bands) {
        band.coarseTraces = band.coarse.size();
        band.fineTraces = band.fine.size();
    }
    if (weno_)
        extendWenoBands(work);
    work.rollback.resize(size());
    if (ct_)
        work.rollbackA.resize(size());
    work.flux.resize(coarseFineFaces());
    size_t const stride = (ct_ ? F - D - 1 : F) * evolvedModes();
    size_t const magnetic = ct_ ? std::tuple_size_v<Potential> : 0;
    size_t n = 0;
    for (auto &band : work.bands) {
        for (auto &data : band.dense)
            data.resize(band.coarse.size() * stride + band.coarseTraces * magnetic);
        n = std::max(n, band.fine.size() * stride + band.fineTraces * magnetic);
    }
    work.temporary.resize(n);
}

// Stage zero starts every descendant step sharing this time. Later
// derivatives evaluate just one level and the two adjacent boundary rings.
// A fine substep needs the coarse-coarse face terms in the four-quadrant
// EMF. No inactive cell advances its fluid state during this evaluation.
template <int D, int N>
void MHD<D, N>::derivatives(Workspace &work, int first, int last, double dt, int stage) {
    // Provisional fine and dense parent values change the WENO stencil.
    // Refresh both donor rings before the stage, coarse before fine.
    if (weno_ && (first > first_ || last < last_)) {
        for (int l = std::max(first_, first - 1); l <= std::min(last_, last + 1); ++l) {
            if (l < first || l > last)
                projectMagnetic(l);
            checkNodes(l);
        }
    }
    auto const selected = [&](Cell c) {
        int const l = region(c.patch).level;
        if (l >= first && l <= last)
            return true;
        auto const mask = local_.mask[c.patch][c.index];
        return ct_ && ((l == first - 1 && (mask & 1)) || (l == last + 1 && (mask & 2)));
    };
#ifdef ASTROTIGER_CUDA
    bool const offload = deviceTerms(work, first, last, nullptr);
#else
    constexpr bool offload = false;
#endif
    if (!offload) {
        patchTerms(first, last);
    }
    double const b = N == 2 ? 0.5 : (stage == 2 ? 2. / 3 : 1. / 6);
    size_t index = 0;
    auto const solve = [&](Interface const &face) {
        if (face.half < 0) {
            int const l = region(face.left.patch).level;
            bool const active = l >= first && l <= last;
            if (!active) {
                // Two donors can be adjacent along a hanging line whose
                // electric field will be overwritten by the parent trace.
                // Only actual four-quadrant edges need this Riemann solve.
                if (!ct_ || l < first - 1 || l > last + 1)
                    return;
                auto const mask = local_.mask[face.left.patch][face.left.index];
                if (!(mask & (1u << (face.axis + (l < first ? 2 : 5)))))
                    return;
                assert(selected(face.right));
            }
#ifdef ASTROTIGER_CUDA
            if (offload && active && deviceInterior(face, work.batches.size() == 1))
                return;
#endif
            interface(face, nullptr, 0, active, active);
            return;
        }
        int const l = std::min(region(face.left.patch).level, region(face.right.patch).level);
        auto &reg = local_.flux[index++];
        if (l < first - 1 || l > last)
            return;
        // Register the fine time integral minus the provisional parent
        // integral. At a joint start they share a solve, dt_f=dt_c/2.
        double weight = dt * b;
        if (l >= first) {
            if (stage == 0) {
                reg = {};
                weight = -std::ldexp(weight, first - l - 1);
            } else
                weight = -weight;
        }
        bool const left = region(face.left.patch).level == l;
        interface(face, &reg, weight, left ? l >= first : l < last, left ? l < last : l >= first);
    };
    // Only inactive CT donors and any faces cut by CUDA batch boundaries
    // remain. Each donor patch finishes its volumes before its own faces.
    if (offload || (ct_ && (first > first_ || last < last_))) {
        forPatches(size(), [&](int p) {
            int const l = region(p).level;
            if (offload && l >= first && l <= last) {
                interiorFaces(p, solve);
            } else if (ct_ && (l == first - 1 || l == last + 1)) {
                for (int c = 0; c < region(p).box.volume(); ++c) {
                    if (selected({p, c})) {
                        emf_[p][c] = {};
                        volume({p, c}, true);
                    }
                }
                interiorFaces(p, solve);
            }
        });
    }
    for (auto const &face : plan_.interfaces) {
        solve(face);
    }
    if (ct_)
        synchronize(emf_, TraceAction::electric);
}

template <int D, int N>
void MHD<D, N>::reflux(int level) {
    size_t index = 0;
    for (auto const &face : plan_.interfaces)
        if (face.half >= 0) {
            auto const &reg = local_.flux[index++];
            int const sign =
                region(face.left.patch).level < region(face.right.patch).level ? 1 : -1;
            Cell const c = sign > 0 ? face.left : face.right;
            if (region(c.patch).level != level)
                continue;
            double const scale = 2 * sign / h(c.patch);
            for (int f = 0; f < F; ++f)
                if (!staggered(f)) {
                    if (weno_) {
                        u_[c.patch][f][0][c.index] -= sign * reg[f][0] /
                            ((1 << (D - 1)) * h(c.patch));
                        continue;
                    }
                    auto const modes = restrictChild<D - 1, N>(reg[f], face.half);
                    auto const lift = dgLift<double, D, N>(dg::toFace(face.axis, sign), modes);
                    for (int m = 0; m < M; ++m)
                        u_[c.patch][f][m][c.index] -= scale * lift[m];
                }
        }
}

template <int D, int N>
void MHD<D, N>::saveRates(int level, int stage, double dt) {
    auto &band = local_.bands[level];
    boundaryDofs<true>(band, [&](size_t i, double const &, double const &, double rate) {
        band.dense[stage][i] = dt * rate;
    });
}

// Stage-matched SSPRK interpolation, Hoang et al. (2019) eq. (3.3).
// A shared trace is an independent unknown on the fine clock. Integrate
// its parent representation with the same Shu-Osher weights and EMF as
// the fine subfaces, including both halves of every split edge.
template <int D, int N>
void MHD<D, N>::parentStage(int level, int next, bool secondHalf, double dt, double weight) {
    auto &band = local_.bands[level - 1];
    bool const beginning = weight == 0;
    bool const endpoint = next == N;
    double k0 = 0, k1 = 0;
    if constexpr (N == 2)
        k0 = secondHalf ? 1. : 0.5;
    else if (next == 1) {
        k0 = secondHalf ? 5. / 8 : 0.5;
        k1 = secondHalf ? 3. / 8 : 0;
    } else if (next == 2) {
        k0 = secondHalf ? 7. / 16 : 3. / 16;
        k1 = secondHalf ? 5. / 16 : 1. / 16;
    } else {
        k0 = 3. / 8;
        k1 = 1. / 8;
    }
    for (auto &s : band.shared) {
        auto const [p, c] = s.cell;
        if (beginning)
            s.base = savedA_[p][c][s.index];
        else
            s.value = s.base + weight * ((a_[p][c][s.index] - s.base) + dt * emf_[p][c][s.index]);
    }
    auto &data = band.dense;
    boundaryDofs<true>(band, [&](size_t i, double &value, double base, double const &) {
        if (beginning)
            data.back()[i] = value;
        if (secondHalf && endpoint)
            value = data.back()[i];
        else {
            value = base + k0 * data[0][i];
            if constexpr (N == 3)
                value += k1 * data[1][i];
        }
    });
    if (!beginning)
        for (auto &s : band.shared) {
            a_[s.cell.patch][s.cell.index][s.index] = s.value;
            if (endpoint && !secondHalf)
                s.base = s.value;
        }
}

// A joint Euler derivative already put fine donors at U + dt_f L.
// For the provisional coarse Euler solve extrapolate to U + 2 dt_f L.
// At the next (half-time) stage use the original fine Euler state.
// Restore the donor cells and any WENO stencil means before recursion.
template <int D, int N>
void MHD<D, N>::provisional(int level, Prediction operation) {
    auto const &band = local_.bands[level];
    auto &tmp = local_.temporary;
    boundaryDofs<false>(band, [&](size_t i, double &v, double base, double const &) {
        if (operation == Prediction::restore)
            v = tmp[i];
        else {
            tmp[i] = v;
            if (operation == Prediction::euler)
                v += v - base;
        }
    });
    if (ct_ && operation != Prediction::restore)
        synchronize(a_, TraceAction::potential, level + 1, true);
}

template <int D, int N>
void MHD<D, N>::startSteps(Workspace &work, int level, double dt) {
    // A second half-step starts at a new synchronized time for all
    // descendants. Keep the outer interval's rollback snapshot intact.
    if (level > first_)
        for (size_t p = 0; p < size(); ++p)
            if (region(p).level >= level) {
                for (int f = 0; f < F; ++f)
                    if (!staggered(f))
                        for (int m = 0; m < evolvedModes(); ++m)
                            saved_[p][f][m] = u_[p][f][m];
                if (ct_)
                    savedA_[p] = a_[p];
            }
    derivatives(work, level, last_, dt, 0);
    for (int l = level; l < last_; ++l)
        saveRates(l, 0, std::ldexp(dt, level - l));
    update(level, last_, dt, 1);
}

// All starting levels have already taken their first Euler stage. First
// complete the provisional parent RK polynomial, then advance its children
// twice. The parent limiter sees the corrected conservative endpoint.
template <int D, int N>
void MHD<D, N>::finishStep(Workspace &work, int level, double dt, bool secondHalf) {
    if (level > first_)
        parentStage(level, 1, secondHalf, dt, secondHalf ? 1 : 0);
    for (int s = 1; s < N; ++s) {
        finishStage(level);
        if (level < last_)
            provisional(level, s == 1 ? Prediction::euler : Prediction::midpoint);
        derivatives(work, level, level, dt, s);
        if (level < last_) {
            provisional(level, Prediction::restore);
            if (s == 1 && N == 3)
                saveRates(level, s, dt);
        }
        double const weight = N == 2 ? 0.5 : (s == 1 ? 0.25 : 2. / 3);
        update(level, level, dt, weight);
        if (level > first_)
            parentStage(level, s + 1, secondHalf, dt, weight);
    }
    if (level < last_) {
        finishStep(work, level + 1, 0.5 * dt, false);
        startSteps(work, level + 1, 0.5 * dt);
        finishStep(work, level + 1, 0.5 * dt, true);
        reflux(level);
    }
    finishStage(level);
    // Limiting the parent replaces its face-interior potential. Update the
    // dependent children before the next group of levels starts together.
    if (limited_ && ct_ && level < last_) {
        synchronize(a_, TraceAction::potential, level + 1, true);
        projectMagnetic(level + 1);
        checkNodes(level + 1);
    }
}

// Continuous local ADER prediction in the style of Balsara et al.
// (2009), arXiv:0811.2200. The first Picard integral is s*dt*L(U).
// For N=3 integrate the linear-in-time change of L on that predictor.
// Total degree two leaves only a spatial constant multiplying s^2.
template <int D, int N>
void MHD<D, N>::predict(Cell c, double dt) {
    static_assert(N == 2 || N == 3);
    using Table = DgModeTable<double, D, N, Degree::total>;
    double const scale = dt / h(c.patch);
    auto const derivative = [&](double s) {
        auto const values = nodes(c, s);
        TimeModes result{};
        for (int d = 0; d < D; ++d) {
            Nodes flux;
            cell_simd::forEachPack<double, ipow(Q, D)>([&]<typename V>(size_t q) {
                auto const u = simd_detail::loadNode<Node<V>>(values, q);
                if (!u.sanityCheck()) {
                    throw BadState{};
                }
                simd_detail::storeNode(flux, q, u.flux(d, ch_));
            });
            for (int f = 0; f < F; ++f) {
                auto const modal = dgAnalyze<double, D, N, lobatto>(flux[f]);
                for (int m = 0; m < linear; ++m) {
                    // P1' = P0 and P2' = 3 P1.
                    auto const [high, inverse] = Table::pairs[d][m];
                    result[f][m] -= (2 * scale / inverse) * modal[high];
                }
            }
        }
        if (!ct_) {
            auto const psi = dgAnalyze<double, D, N, lobatto>(values[State::kPsi]);
            double const damping = scale * State::kDamping * ch_;
            for (int m = 0; m < linear; ++m) {
                result[State::kPsi][m] -= damping * psi[m];
            }
        }
        return result;
    };
    auto &q = prediction_[c.patch][c.index];
    q = derivative(0.);
    if constexpr (N == 3) {
        auto const end = derivative(1.);
        for (int f = 0; f < F; ++f) {
            q[f][linear] = 0.5 * (end[f][0] - q[f][0]);
        }
    }
}

template <int D, int N>
int MHD<D, N>::ticks(int p) const {
    return lastFineSteps_ == 1 ? 1 : 1 << (last_ - region(p).level);
}

template <int D, int N>
double MHD<D, N>::fraction(int p, int tick, int span, int point) const {
    // Two-point Gauss rule on the overlap of the two local time intervals.
    constexpr double offset = 0.28867513459481288225;
    int const period = ticks(p);
    // Both clocks are powers of two. Scaling either Gauss node by span
    // is exact, so fusion preserves the original rounding of the sum.
    int const phase = tick & (period - 1);
    double const node = point == 0 ? 0.5 - offset : 0.5 + offset;
    return std::fma(double(span), node, double(phase)) / period;
}

template <int D, int N>
void MHD<D, N>::aderStep(double dt) {
    prediction_.resize(size());
    if (ct_ && lastFineSteps_ > 1) {
        predictorA_.resize(size());
    }
    double const fineDt = dt / lastFineSteps_;
    for (int tick = 0; tick < lastFineSteps_; ++tick) {
        patchTerms(first_, last_, tick, fineDt);
        for (auto const &face : plan_.interfaces) {
            interface<true>(face, nullptr, 0, true, true, tick);
        }
        // A constrained electric edge belongs to all four quadrants. Keep
        // its quadrature and its circulation on the finest clock, even when
        // one of those cells uses a longer fluid predictor. GLM has no such
        // constraint and integrates each face on its own overlap interval.
        if (ct_) {
            synchronize(emf_, TraceAction::electric);
        }
        forPatches(size(), [&](int p) {
            if (ct_) {
                for (size_t c = 0; c < a_[p].size(); ++c) {
                    auto &a = a_[p][c];
                    simd_detail::update(a, a, emf_[p][c], fineDt, 1.);
                }
            }
            if ((tick + 1) % ticks(p) == 0) {
                for (int f = 0; f < F; ++f) {
                    if (!staggered(f)) {
                        for (int m = 0; m < evolvedModes(); ++m) {
                            auto &row = u_[p][f][m];
                            simd_detail::update(row, row, rhs_[p][f][m], fineDt, 1.);
                        }
                    }
                }
            }
        });
        if (tick + 1 == lastFineSteps_) {
            finishStage(-1);
        } else {
            for (int level = first_ + 1; level <= last_; ++level) {
                if ((tick + 1) % (1 << (last_ - level)) == 0) {
                    finishStage(level, tick + 1);
                }
            }
        }
    }
}

template <int D, int N>
double MHD<D, N>::advance(double time, double finalTime, TimeStepping stepping) {
    if (!(time < finalTime))
        throw std::invalid_argument("AMR MHD requires an increasing time interval");
    first_ = levels_;
    last_ = 0;
    for (auto const &patch : layout_) {
        first_ = std::min(first_, patch.level);
        last_ = std::max(last_, patch.level);
    }
    bool const local = stepping == TimeStepping::subcycle && last_ > first_;
    lastFineSteps_ = local ? 1 << (last_ - first_) : 1;
    lastCellUpdates_ = 0;
    for (auto const &patch : layout_)
        lastCellUpdates_ += size_t(patch.box.volume()) << (local ? patch.level - first_ : 0);
    traffic_ = {};
    bool const ader = getOptions().hydro.integrator == "ader";
    size_t const sites = getOptions().amr.distributed ? distributed::sites() : 1;
    // CT ADER evaluates every interior on the finest clock. Other
    // subcycled solvers visit deeper patches twice as often per level.
    bool const weighted = local && !(ct_ && ader);
    if (sites != ownerSites_ || weighted != weightByLevel_) {
        if (sites > 1) {
            owners_ = distributed::partition<D>(layout_, levels_, sites, weighted);
        } else {
            owners_.clear();
        }
        ownerSites_ = sites;
        weightByLevel_ = weighted;
    }
#ifdef ASTROTIGER_CUDA
    // The public state() accessor may have been used between advances,
    // including through a reference obtained before the previous step.
    Workspace host;
    auto &cache = scratch_.value;
    // Resident DG kernels evolve spatial modes, not FV cell averages.
    bool const gpu = !weno_ && owners_.empty() && astro_cuda::enabled(cells());
    if (gpu && !cache) {
        int const index = astro_cuda::deviceIndex();
        cache.reset(new Workspace);
        cache->index = index;
    }
    if (!gpu && cache)
        cache->invalidate();
    Workspace &work = gpu ? *cache : host;
    work.wantStages = gpu;
#else
    Workspace work;
#endif
    // External callers can change cell averages through state().
    if (weno_)
        checkNodes();
    double dt = std::min(timeStep(work) * lastFineSteps_, finalTime - time);
#ifdef ASTROTIGER_CUDA
    if (work.wantStages && work.staged && time + dt > time && residentStep(work, dt))
        return dt;
#endif
    // The projected magnetic modes are derived from A. Never allocate
    // residual or rollback buffers for them on the CT path.
    saved_.resize(size());
    auto copyFluid = [&](auto &destination, auto const &source) {
        forPatches(size(), [&](size_t p) {
            for (int f = 0; f < F; ++f) {
                if (!staggered(f)) {
                    for (int m = 0; m < evolvedModes(); ++m)
                        destination[p][f][m] = source[p][f][m];
                }
            }
        });
    };
    copyFluid(saved_, u_);
    savedA_ = a_;
    if (rhs_.empty())
        rhs_ = saved_;
    if (ct_ && emf_.empty())
        emf_ = a_;
#ifdef ASTROTIGER_CUDA
    if (ader)
        work.invalidate();
#endif
    if (local && !ader) {
        prepareSubcycling();
        for (size_t p = 0; p < size(); ++p)
            if (region(p).level > first_) {
                local_.rollback[p] = saved_[p];
                if (ct_)
                    local_.rollbackA[p] = savedA_[p];
            }
    }
    for (int attempt = 0; attempt < 12 && time + dt > time; ++attempt) {
        try {
            if (ader) {
                aderStep(dt);
                return dt;
            }
            if (local) {
                startSteps(work, first_, dt);
                finishStep(work, first_, dt, false);
                if (weno_)
                    checkNodes();
                return dt;
            }
            stage(work, dt, 1);
            if constexpr (N == 2)
                stage(work, dt, 0.5);
            else {
                stage(work, dt, 0.25);
                stage(work, dt, 2. / 3);
            }
            return dt;
        } catch (BadState const &) {
#ifdef ASTROTIGER_CUDA
            work.invalidate();
#endif
            if (local && !ader) {
                for (size_t p = 0; p < size(); ++p)
                    if (region(p).level > first_) {
                        saved_[p] = local_.rollback[p];
                        if (ct_)
                            savedA_[p] = local_.rollbackA[p];
                    }
            }
            copyFluid(u_, saved_);
            a_ = savedA_;
            projectMagnetic();
            if (weno_)
                checkNodes();
            dt *= 0.5;
        }
    }
    throw std::runtime_error("No admissible patch MHD timestep");
}
