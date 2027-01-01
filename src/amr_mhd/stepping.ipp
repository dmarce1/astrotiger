// Runge-Kutta and ADER stages, subcycling, reflux and interval retries.
// Included inside namespace amr by amr_mhd.cpp.

template <int D, int N>
void MHD<D, N>::stage(Workspace &work, double dt, double weight) {
    if (mass_)
        mass_->weight = dt * (N == 2 ? 0.5 : (weight == 2. / 3 ? 2. / 3 : 1. / 6));
#ifdef OCTOII_CUDA
    if (deviceTerms(work, -1, -1, nullptr)) {
        faces<true>([&](Interface const &f) {
            if (!deviceInterior(f, work.batches.size() == 1)) {
                interface(f);
            }
        });
    } else
#endif
    {
        patchTerms(work, first_, last_);
        for (auto const &face : plan_.interfaces) {
            interface(face, nullptr, 0, true, true, 0, &work.faces);
        }
    }
    if (ct_)
        synchronizeElectric(work, first_, last_);
    update(-1, -1, dt, weight);
    finishStage(-1);
}

template <int D, int N>
void MHD<D, N>::update(int first, int last, double step, double weight) {
    forPatches(size(), [&](int p) {
        int const l = region(p).level;
        if (first >= 0 && (l < first || l > last))
            return;
        double const dt = first < 0 ? step : step / refinementPower(l - first);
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
            if (e.completesQuadrant())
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
    if (ct_)
        planTraceCopies(work);
}

// A dense parent or provisional child changes just one ring. A potential
// line on its outer rim is shared with cells outside that ring. Keep all
// copies on the donor clock without predicting the other cells' interiors.
// The map depends only on the mesh. An edge can have diagonal copies that
// cannot be reached by copying just the two cells of a face.
template <int D, int N>
void MHD<D, N>::planTraceCopies(Subcycling &work) const {
    auto const mask = [&](Cell c) { return work.mask[c.patch][c.index]; };
    for (auto &band : work.bands)
        for (auto c : band.coarse)
            if (mask(c) & 2) {
                band.overlapsParent = true;
                break;
            }
    auto const copies = [&](int level, int bit) -> std::vector<TraceCopy> & {
        return bit == 1 ? work.bands[level].coarseCopies : work.bands[level - 1].fineCopies;
    };
    faces([&](Interface const &f) {
        if (f.half >= 0)
            return;
        int const different = (mask(f.left) ^ mask(f.right)) & 3;
        for (int bit : {1, 2}) {
            if (!(different & bit))
                continue;
            bool const left = mask(f.left) & bit;
            auto &list = copies(region(f.left.patch).level, bit);
            for (int t = 0; t < D; ++t)
                if (t != f.axis)
                    for (int m = 1; m < N; ++m) {
                        auto const slot = [&](int e) {
                            return f.axis < t ? Basis::index(f.axis, t, e, m) :
                                                Basis::index(t, f.axis, m, e);
                        };
                        list.push_back({left ? f.left : f.right, left ? f.right : f.left,
                            slot(left ? N : 0), slot(left ? 0 : N)});
                    }
        }
    });
    for (size_t i = 0; i < edges_.size();) {
        size_t const begin = i;
        int level = last_;
        for (int q = 0; q < 4;) {
            auto const &e = edges_[i++];
            level = std::min(level, region(e.cell.patch).level);
            if (e.completesQuadrant())
                ++q;
        }
        // For split edges only the coarsest copies are independent.
        // The hanging segments follow by prolongation after this pass.
        for (int bit : {1, 2}) {
            Edge const *source = nullptr;
            for (size_t j = begin; j < i; ++j) {
                auto const &e = edges_[j];
                if (region(e.cell.patch).level == level && (mask(e.cell) & bit))
                    source = &e;
            }
            if (!source)
                continue;
            for (size_t j = begin; j < i; ++j) {
                auto const &e = edges_[j];
                if (region(e.cell.patch).level == level && !(mask(e.cell) & bit))
                    copies(level, bit).push_back({source->cell, e.cell, source->slot, e.slot});
            }
        }
    }
}

template <int D, int N>
void MHD<D, N>::copyTraces(std::vector<TraceCopy> const &copies) {
    for (auto const &link : copies)
        std::copy_n(a_[link.from.patch][link.from.index].begin() + link.source, Basis::depth,
            a_[link.to.patch][link.to.index].begin() + link.target);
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
    if (work.checks)
        measureCT(work.checks->stages);
    double const b = N == 2 ? 0.5 : (stage == 2 ? 2. / 3 : 1. / 6);
    if (mass_) {
        mass_->first = first;
        mass_->weight = dt * b;
    }
    // Provisional fine and dense parent values change the WENO stencil.
    // Refresh both donor rings before the stage, coarse before fine.
    if (weno_ && (first > first_ || last < last_)) {
        for (int l = std::max(first_, first - 1); l <= std::min(last_, last + 1); ++l) {
            if (l < first || l > last)
                projectMagnetic(l);
            int const donorBit = l < first ? 1 : l > last ? 2 : 0;
            checkNodes(l, 0, ct_ ? donorBit : 0);
        }
    }
    auto const selected = [&](Cell c) {
        int const l = region(c.patch).level;
        if (l >= first && l <= last)
            return true;
        auto const mask = local_.mask[c.patch][c.index];
        return ct_ && ((l == first - 1 && (mask & 1)) || (l == last + 1 && (mask & 2)));
    };
#ifdef OCTOII_CUDA
    bool const offload = deviceTerms(work, first, last, nullptr);
#else
    constexpr bool offload = false;
#endif
    if (!offload) {
        patchTerms(work, first, last);
    }
    size_t index = 0;
    auto const solve = [&](Interface const &face, FacePlan *plan = nullptr) {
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
#ifdef OCTOII_CUDA
            if (offload && active && deviceInterior(face, work.batches.size() == 1))
                return;
#endif
            interface(face, nullptr, 0, active, active, 0, plan);
            return;
        }
        int const l = std::min(region(face.left.patch).level, region(face.right.patch).level);
        auto &reg = local_.flux[index++];
        if (l < first - 1 || l > last)
            return;
        // Register the fine time integral minus the provisional parent
        // integral. At a joint start one solve has weight b * (dt_f - dt_c).
        double weight = dt * b;
        if (l >= first) {
            if (stage == 0) {
                reg = {};
                weight /= refinementPower(l - first);
                weight = weight / refinementRatio() - weight;
            } else
                weight = -weight;
        }
        bool const left = region(face.left.patch).level == l;
        interface(face, &reg, weight, left ? l >= first : l < last,
            left ? l < last : l >= first, 0, plan);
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
        solve(face, &work.faces);
    }
    if (ct_)
        synchronizeElectric(work, first, last);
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
                            (refinementPower(D - 1) * h(c.patch));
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

// Hoang et al. (2019), arXiv:1905.09705, (3.2)-(3.3). In terms of
// the saved coarse increments K0 and K1, the SSPRK3 predictor is
// U + theta K0 + curvature (K1 - K0). The curvature differs between
// Euler, midpoint and the start of the next fine substep.
// A shared CT trace is an independent unknown on the fine clock.
template <int D, int N>
void MHD<D, N>::parentStage(int level, int next, int substep, double dt, double weight) {
    auto &band = local_.bands[level - 1];
    bool const beginning = weight == 0;
    bool const endpoint = next == N;
    int const r = refinementRatio();
    bool const restore = endpoint && substep + 1 == r;
    double const step = substep;
    double theta = (step + 1) / r, k1 = 0;
    if constexpr (N == 3) {
        if (next == 1) {
            k1 = step * (step + 2) / (2. * r * r);
        } else if (next == 2) {
            theta = (step + 0.5) / r;
            k1 = (2 * step * (step + 1) + 1) / (4. * r * r);
        } else {
            k1 = 0.5 * theta * theta;
        }
    }
    double const k0 = theta - k1;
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
        if (restore)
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
            if (endpoint && !restore)
                s.base = s.value;
        }
    if (ct_)
        refreshDonorTraces<true>(level - 1, restore);
}

// Only the trace prefix has a predicted potential. In limited 2D WENO
// the positivity anchor assumes an affine curl. Impose the parent corners
// before rebuilding the bilinear potential and exporting the ring traces.
// Restoration must copy back the original traces without limiting them.
template <int D, int N>
template <bool coarse>
void MHD<D, N>::refreshDonorTraces(int level, bool restore) {
    auto const &band = local_.bands[coarse ? level : level - 1];
    auto const &copies = coarse ? band.coarseCopies : band.fineCopies;
    bool const close = limited_ && weno_ && !restore;
    if (!close)
        copyTraces(copies);
    // A one-cell-wide parent can also border its own parent.
    if (coarse ? band.overlapsParent : !restore)
        synchronize(a_, TraceAction::potential, level, true);
    if (close) {
        auto const &cells = coarse ? band.coarse : band.fine;
        size_t const traces = coarse ? band.coarseTraces : band.fineTraces;
        for (size_t i = 0; i < traces; ++i) {
            auto const [p, c] = cells[i];
            bilinearPotential(a_[p][c]);
        }
        copyTraces(copies);
    }
}

// A joint Euler derivative already put fine donors at U + dt_f L.
// Extrapolate the increment to dt_c = r dt_f or the coarse midpoint.
// At ratio two the fine Euler state is already at that midpoint.
// Restore the donor cells and any WENO stencil means before recursion.
template <int D, int N>
void MHD<D, N>::provisional(int level, Prediction operation) {
    auto const &band = local_.bands[level];
    auto &tmp = local_.temporary;
    double const extra = (operation == Prediction::euler ? 1. : 0.5) * refinementRatio() - 1;
    boundaryDofs<false>(band, [&](size_t i, double &v, double base, double const &) {
        if (operation == Prediction::restore)
            v = tmp[i];
        else {
            tmp[i] = v;
            if (extra != 0)
                v += extra * (v - base);
        }
    });
    if (!ct_)
        return;
    refreshDonorTraces<false>(level + 1, operation == Prediction::restore);
    if (operation != Prediction::restore) {
        // The joint Euler update used a different dt on each descendant.
        // Constrain waiting interfaces too. At the midpoint only a thin
        // overlapping child ring can change another mixed trace.
        if (operation == Prediction::euler) {
            for (int l = level + 2; l <= last_; ++l)
                synchronize(a_, TraceAction::potential, l, true);
        } else if (local_.bands[level + 1].overlapsParent) {
            synchronize(a_, TraceAction::potential, level + 2, true);
        }
    }
}

template <int D, int N>
void MHD<D, N>::startSteps(Workspace &work, int level, double dt) {
    // Each subsequent substep starts at a new synchronized time for all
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
        saveRates(l, 0, dt / refinementPower(l - level));
    update(level, last_, dt, 1);
}

// All starting levels have already taken their first Euler stage. First
// complete the provisional parent RK polynomial, then advance the finer
// level r times. The limiter sees the corrected conservative endpoint.
template <int D, int N>
void MHD<D, N>::finishStep(Workspace &work, int level, double dt, int substep) {
    if (level > first_)
        parentStage(level, 1, substep, dt, substep ? 1 : 0);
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
            parentStage(level, s + 1, substep, dt, weight);
    }
    if (level < last_) {
        int const r = refinementRatio();
        double const fineDt = dt / r;
        for (int child = 0; child < r; ++child) {
            if (child)
                startSteps(work, level + 1, fineDt);
            finishStep(work, level + 1, fineDt, child);
        }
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
    if (work.checks && level > first_)
        measureCT(substep + 1 == refinementRatio() ? work.checks->closing :
                                                     work.checks->intermediate);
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
    return lastFineSteps_ == 1 ? 1 : refinementPower(last_ - region(p).level);
}

template <int D, int N>
double MHD<D, N>::fraction(int p, int tick, int span, int point) const {
    // Two-point Gauss rule on the overlap of the two local time intervals.
    constexpr double offset = 0.28867513459481288225;
    int const period = ticks(p);
    int const phase = period == 1 ? 0 : tick % period;
    double const node = point == 0 ? 0.5 - offset : 0.5 + offset;
    return std::fma(double(span), node, double(phase)) / period;
}

template <int D, int N>
void MHD<D, N>::aderStep([[maybe_unused]] Workspace &work, double dt) {
    prediction_.resize(size());
    if (ct_ && lastFineSteps_ > 1) {
        predictorA_.resize(size());
    }
    double const fineDt = dt / lastFineSteps_;
    if (mass_)
        mass_->weight = fineDt;
    for (int tick = 0; tick < lastFineSteps_; ++tick) {
        if (work.checks)
            measureCT(work.checks->stages);
        // Only intervals beginning on this tick need a new polynomial.
        // Waiting parents keep their predictor and frozen CT potential.
        bool predicted = false;
#ifdef OCTOII_CUDA
        if (weno_ && work.index >= 0) {
            int const start = firstActiveLevel(tick, first_, last_);
            predicted = deviceTerms(work, start, last_, nullptr, fineDt);
        }
#endif
        patchTerms(work, first_, last_, tick, fineDt, predicted);
        for (auto const &face : plan_.interfaces) {
            interface<true>(face, nullptr, 0, true, true, tick, &work.faces);
        }
        // A constrained electric edge belongs to all four quadrants. Keep
        // its quadrature and its circulation on the finest clock, even when
        // one of those cells uses a longer fluid predictor. GLM has no such
        // constraint and integrates each face on its own overlap interval.
        if (ct_) {
            synchronizeElectric(work, first_, last_);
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
            int const start = firstActiveLevel(tick + 1, first_, last_);
            for (int level = start; level <= last_; ++level)
                finishStage(level, tick + 1);
        }
        if (work.checks)
            measureCT((tick + 1) % refinementRatio() ? work.checks->intermediate :
                                                       work.checks->closing);
    }
}

template <int D, int N>
double MHD<D, N>::advance(double time, double finalTime, TimeStepping stepping, CTChecks *checks) {
    // The integrators need the proposed fine clock during the attempt,
    // but observers must see the last accepted interval after any failure.
    int const steps = lastFineSteps_;
    size_t const updates = lastCellUpdates_;
    try {
        return advanceInterval(time, finalTime, stepping, checks);
    } catch (...) {
        lastFineSteps_ = steps;
        lastCellUpdates_ = updates;
        throw;
    }
}

template <int D, int N>
double MHD<D, N>::advanceInterval(
    double time, double finalTime, TimeStepping stepping, CTChecks *checks) {
    if (!(time < finalTime))
        throw std::invalid_argument("AMR MHD requires an increasing time interval");
    first_ = levels_;
    last_ = 0;
    for (auto const &patch : layout_) {
        first_ = std::min(first_, patch.level);
        last_ = std::max(last_, patch.level);
    }
    bool const local = stepping == TimeStepping::subcycle && last_ > first_;
    if (checks && (!ct_ || !local))
        throw std::invalid_argument("CT substep checks require a subcycled CT hierarchy");
    lastFineSteps_ = local ? refinementPower(last_ - first_) : 1;
    lastCellUpdates_ = 0;
    for (auto const &patch : layout_)
        lastCellUpdates_ += size_t(patch.box.volume()) *
            (local ? refinementPower(patch.level - first_) : 1);
    traffic_ = {};
    bool const ader = getOptions().hydro.integrator == "ader";
    size_t const sites = getOptions().amr.distributed ? distributed::sites() : 1;
    if (diffusivity_ && (ader || sites > 1))
        throw std::invalid_argument("Resistive MHD requires single-locality RK stepping");
    // CT ADER evaluates every interior on the finest clock. Other
    // subcycled solvers visit deeper patches r times as often per level.
    bool const weighted = local && !(ct_ && ader);
    if (checks && !checks->owners.empty()) {
        auto const cut = checks->owners;
        if (sites < 2 || cut.size() != size() ||
            std::ranges::any_of(cut, [sites](size_t i) {
                return i >= sites || !std::in_range<std::uint32_t>(i);
            }))
            throw std::invalid_argument("Invalid MHD audit owner map");
        owners_.assign(cut.begin(), cut.end());
        ownerSites_ = sites;
        explicitOwners_ = true;
    } else if (explicitOwners_ || sites != ownerSites_ || weighted != weightByLevel_) {
        if (sites > 1) {
            owners_ = distributed::partition<D, std::uint32_t>(layout_, levels_, sites, weighted);
        } else {
            owners_.clear();
        }
        ownerSites_ = sites;
        weightByLevel_ = weighted;
        explicitOwners_ = false;
    }
#ifdef OCTOII_CUDA
    // The public state() accessor may have been used between advances,
    // including through a reference obtained before the previous step.
    Workspace host;
    auto &cache = scratch_.value;
    // Resident and streaming MHD kernels both encode binary subfaces.
    // An explicit audit needs the live potential before each solve. Keep
    // the ordinary resident path free of intermediate device transfers.
    bool const gpu = !mass_ && !checks && !diffusivity_ && refinementRatio() == 2 && owners_.empty() &&
        astro_cuda::enabled(cells());
    if (gpu && !cache) {
        int const index = astro_cuda::deviceIndex();
        cache.reset(new Workspace);
        cache->index = index;
    }
    if (!gpu && cache)
        cache->invalidate();
    Workspace &work = gpu ? *cache : host;
    // The host rebuilds WENO modes between stages and subcycle ticks.
    work.wantStages = gpu && !weno_;
#else
    Workspace work;
#endif
    work.checks = checks;
    // External callers can change cell averages through state().
    if (weno_)
        checkNodes();
    double limit = timeStep(work) * lastFineSteps_;
    if (mass_ && mass_->acceleration > 0) {
        // A half-kick changes the signal speeds. Bound the extra CFL rate
        // by beta * dt on the coarsest active clock, including GLM damping.
        double const waves = ct_ ? 2 * N - 1 : D * (2 * N - 1) + State::kDamping;
        double const beta = 0.5 * waves * (width_ * refinementPower(last_) / lastFineSteps_) *
            mass_->acceleration;
        double const rate = 1. / limit;
        limit = 2. / (rate + std::hypot(rate, 2 * std::sqrt(beta)));
    }
    double dt = std::min(limit, finalTime - time);
#ifdef OCTOII_CUDA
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
#ifdef OCTOII_CUDA
    if (ader && !weno_)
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
    if (mass_) {
        mass_->interior.resize(size());
        mass_->mortar.resize(plan_.interfaces.size());
        local_.rollback.resize(size());
        for (size_t p = 0; p < size(); ++p) {
            mass_->interior[p].resize(interiorCount(p));
            if (!local || ader || region(p).level == first_)
                local_.rollback[p] = saved_[p];
        }
    }
    for (int attempt = 0; attempt < 12 && time + dt > time; ++attempt) {
        std::exception_ptr error;
        try {
            if (mass_) {
                // Preserve the unforced endpoint separately. SSP stages
                // combine against the kicked state, retries never do.
                std::ranges::fill(mass_->mortar, 0.);
                forPatches(size(), [&](size_t p) {
                    std::ranges::fill(mass_->interior[p], 0.);
                    mass_->kick(p, u_[p], 0.5 * dt);
                });
                if (weno_)
                    checkNodes();
                if (!ct_)
                    timeStep(work);
                if (!ader)
                    copyFluid(saved_, u_);
            }
            if (checks)
                checks->stages = checks->intermediate = checks->closing = {};
            if (ader) {
                aderStep(work, dt);
                return dt;
            }
            if (local) {
                startSteps(work, first_, dt);
                finishStep(work, first_, dt, 0);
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
            // Retry a physical veto, including an empty owner reply.
        } catch (...) {
            error = std::current_exception();
        }
        // HPX can suspend during restoration. Leave the handler first.
#ifdef OCTOII_CUDA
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
        copyFluid(u_, mass_ ? local_.rollback : saved_);
        a_ = savedA_;
        projectMagnetic();
        if (weno_)
            checkNodes();
        if (error)
            std::rethrow_exception(error);
        dt *= 0.5;
    }
    throw std::runtime_error("No admissible patch MHD timestep");
}
