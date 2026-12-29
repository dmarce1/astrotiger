// Per-layout workspace and CUDA staging for global and subcycled steps.
// Included inside namespace amr by amr_mhd.cpp.

// Basis, topology and allocations belong to one solver layout. A CFL
// state is valid only until the first derivative of the same advance.
template <int D, int N>
struct MHD<D, N>::Workspace {
    CTChecks *checks = nullptr;
    FacePlan faces;
#ifdef OCTOII_CUDA
    int index = -1;
    std::unique_ptr<astro_cuda::mhd::Device<D, N>> device;
    std::vector<std::vector<Cell>> batches;
    std::vector<double> packed;
    bool wantStages = false, assessed = false, staged = false, canLimit = true;
    bool subcyclingReady = false;

    void invalidate() {
        if (device)
            device->invalidate();
    }
#endif
};

template <int D, int N>
void MHD<D, N>::release(Workspace *workspace) {
    delete workspace;
}

#ifdef OCTOII_CUDA
namespace {
    // The streaming fallback splits oversize patches only at multiples
    // of this bound. A full resident layout has no internal batch cuts.
    constexpr int batchLimit = 4096;

    bool deviceInterior(Interface const &f, bool single) {
        return f.left.patch == f.right.patch && f.right.index > f.left.index &&
            (single || f.left.index / batchLimit == f.right.index / batchLimit);
    }
}    // namespace

// Convert topology to compact offsets only once per complete device layout.
// No values from the evolving solution enter this exchange plan.
template <int D, int N>
void MHD<D, N>::prepareStages(Workspace &work) const {
    using Gpu = astro_cuda::mhd::Device<D, N>;
    astro_cuda::mhd::StagePlan plan;
    auto const &packed = work.batches.front();
    plan.levels.resize(last_ - first_ + 2);
    for (auto const &cell : packed)
        ++plan.levels[region(cell.patch).level - first_ + 1];
    for (size_t i = 1; i < plan.levels.size(); ++i)
        plan.levels[i] += plan.levels[i - 1];
    std::vector<int> start(size());
    for (int i = 0; i < int(packed.size()); ++i)
        if (!packed[i].index)
            start[packed[i].patch] = i;
    auto const id = [&](Cell c) { return start[c.patch] + c.index; };
    if (ct_) {
        auto const offset = [&](Cell c) { return id(c) * Gpu::ctSize + (8 - D) * M; };
        faces([&](Interface const &f) {
            for (int t = 0; t < D; ++t) {
                if (t == f.axis)
                    continue;
                auto const index = [&](int side, int m) {
                    return f.axis < t ? Basis::index(f.axis, t, side, m) :
                                        Basis::index(t, f.axis, m, side);
                };
                if (f.half < 0) {
                    for (int m = 1; m < N; ++m)
                        plan.copies.push_back({offset(f.left) + index(N, m),
                            offset(f.right) + index(0, m)});
                } else {
                    bool const left = region(f.left.patch).level < region(f.right.patch).level;
                    int const src = offset(left ? f.left : f.right) + index(left ? N : 0, 0);
                    int const dst = offset(left ? f.right : f.left) + index(left ? 0 : N, 0);
                    int const step = index(0, 1) - index(0, 0);
                    plan.hanging.push_back({src, dst, step, facePart(f.axis, t, f.half),
                        D == 3 ? facePart(f.axis, 3 - f.axis - t, f.half) : 0});
                }
            }
        });
        astro_cuda::mhd::scheduleTraces<N>(plan);
        plan.members.reserve(edges_.size());
        size_t first = 0;
        while (first < edges_.size()) {
            int const begin = int(first);
            int lowest = levels_ + 1, source = -1;
            for (int quadrants = 0; quadrants < 4;) {
                auto const &edge = edges_[first++];
                if (edge.completesQuadrant())
                    ++quadrants;
                int const slot = offset(edge.cell) + edge.slot;
                plan.members.push_back({slot, edge.half});
                int const level = region(edge.cell.patch).level;
                if (level <= lowest) {
                    lowest = level;
                    source = slot;
                }
            }
            plan.groups.push_back({begin, int(first), source});
        }
    }
    if constexpr (D == 2 && N == 2) {
        // setLimited may change between steps, so retain only the donor
        // indices. Restricted means are evaluated from current stage data.
        plan.stencils.resize(packed.size());
        for (int p = 0; p < int(size()); ++p) {
            auto const &[level, box] = region(p);
            int const n = width_ << level;
            forEach(box, [&](Point const &x) {
                auto &stencil = plan.stencils[start[p] + box.flatten(x)];
                for (int d = 0; d < D; ++d)
                    for (int side = 0; side < 2; ++side) {
                        Point y = x;
                        y[d] = (x[d] + n + (side ? 1 : -1)) % n;
                        Cell const donor = plan_.locate(layout_, level, y);
                        if (region(donor.patch).level <= level) {
                            stencil.donor[d][side] = id(donor);
                        } else {
                            stencil.donor[d][side] = -1 - int(plan.fine.size());
                            auto &fine = plan.fine.emplace_back();
                            for (int j = 0; j < 4; ++j) {
                                Cell const child = plan_.locate(layout_, level + 1, childPoint(y, j));
                                if (region(child.patch).level != level + 1)
                                    work.canLimit = false;
                                fine.cells[j] = id(child);
                            }
                        }
                    }
            });
        }
    }
    work.device->prepare(plan,
        astro_cuda::mhd::makeFacePlan<D, N>(layout_, plan_.interfaces, packed, ct_));
    work.staged = true;
}

template <int D, int N>
void MHD<D, N>::prepareLocalStages(Workspace &work) const {
    // Reuse the host topology walk without allocating its stage histories,
    // rollback fields or flux registers. Only mixed rings need dense output.
    Subcycling rings;
    markInterfaces(rings);
    astro_cuda::mhd::SubcyclePlan plan;
    auto const &packed = work.batches.front();
    std::vector<int> start(size());
    for (auto const [p, c] : packed) {
        if (!c)
            start[p] = int(plan.mask.size());
        plan.mask.push_back(rings.mask[p][c]);
    }
    auto const index = [&](Cell c) { return start[c.patch] + c.index; };
    std::vector<int> donor(ct_ ? packed.size() : 0);
    static_assert(Basis::K * Basis::block <= 64 * Basis::depth);
    for (int l = first_; l < last_; ++l) {
        auto const &band = rings.bands[l];
        auto const append = [&](auto const &copies) {
            int const begin = int(plan.rim.size());
            auto const offset = [&](Cell c) {
                return index(c) * astro_cuda::mhd::Device<D, N>::ctSize + (8 - D) * M;
            };
            for (auto const &link : copies)
                plan.rim.push_back({offset(link.from) + link.source, offset(link.to) + link.target});
            return begin;
        };
        int const coarseBegin = append(band.coarseCopies);
        int const fineBegin = append(band.fineCopies);
        plan.bands.push_back({int(plan.coarse.size()), int(band.coarse.size()),
            int(plan.fine.size()), int(band.fine.size()), coarseBegin, fineBegin,
            int(plan.rim.size()), band.overlapsParent});
        for (auto const c : band.coarse) {
            if (ct_)
                donor[index(c)] = int(plan.coarse.size());
            plan.coarse.push_back({index(c), {}});
        }
        for (auto const c : band.fine)
            plan.fine.push_back(index(c));
        for (auto const &edge : band.shared) {
            int const line = edge.index / Basis::depth;
            plan.coarse[donor[index(edge.cell)]].shared[line / 32] |= 1u << (line % 32);
        }
    }
    work.device->prepareLocal(plan);
    work.subcyclingReady = true;
}

template <int D, int N>
bool MHD<D, N>::residentStep(Workspace &work, double dt) {
    if (!work.device->retained(0) || (limited_ && !work.canLimit) ||
        astro_cuda::deviceIndex() != work.index)
        return false;
    astro_cuda::mhd::Parameters params{State::adiabaticIndex(), ch_, State::kDamping, {}, ct_,
        getOptions().hydro.mhdSolver == RiemannSolver::hlld};
    std::copy(background_.begin(), background_.end(), params.background);
    bool const local = lastFineSteps_ > 1;
    bool const ader = getOptions().hydro.integrator == "ader";
    if (local && !ader && !work.subcyclingReady)
        prepareLocalStages(work);
    if (!work.device->advance(params, dt, limited_, work.packed.data(), local, ader))
        return false;
    // Commit only after all stages, including hanging traces, passed.
    // The host curl is derived once for public access and diagnostics.
    auto const *value = work.packed.data();
    for (auto const [p, c] : work.batches.front()) {
        for (int f = 0; f < F; ++f)
            if (!staggered(f))
                for (int m = 0; m < M; ++m)
                    u_[p][f][m][c] = *value++;
        if (ct_) {
            std::copy_n(value, Basis::K * Basis::block, a_[p][c].begin());
            value += Basis::K * Basis::block;
        }
    }
    projectMagnetic();
    return true;
}

template <int D, int N>
bool MHD<D, N>::deviceTerms(Workspace &work, int first, int last, Position *speed, double fineDt) {
    if (!owners_.empty()) {
        return false;
    }
    using namespace astro_cuda::mhd;
    using Gpu = Device<D, N>;
    if (work.index < 0)
        return false;
    int const current = astro_cuda::deviceIndex();
    if (current != work.index || (work.device && work.wantStages && !work.assessed)) {
        bool const want = work.wantStages;
        work = {};
        work.wantStages = want;
        work.index = current;
    }
    int const width = ct_ ? Gpu::ctSize : Gpu::glmSize;
    bool const predicting = fineDt >= 0.;
    static_assert(Gpu::predictorSize == F * (linear + (N == 3)));
    static_assert(Gpu::predictorSize <= Gpu::ctSize && Gpu::predictorSize <= Gpu::glmSize);
    auto output = PackedOutput::modal;
    if (predicting)
        output = lastFineSteps_ > 1 ? PackedOutput::localPredictor : PackedOutput::predictor;
    else if (!speed && weno_)
        output = PackedOutput::means;
    if (!work.device) {
        static auto const basis = makeBasis<D, N>(evaluate<D, Q>);
        size_t const count = cells();
        bool const whole = work.wantStages &&
            Gpu::fits(count, plan_.interfaces.size(), ct_, last_ > first_);
        int const capacity = int(whole ? count : std::min<size_t>(batchLimit, count));
        auto device = Gpu::create(basis, capacity);
        // The synchronous upload finishes before the compact result
        // replaces it. The last double carries the validation status.
        work.packed.resize(capacity * width + 1);
        work.batches.clear();
        std::vector<Geometry<D>> geometry;
        geometry.reserve(capacity);
        // Keep the rounding of 1/h(p). Even integer root widths need
        // not survive a round trip through their binary64 reciprocal.
        double const inverseRoot = 1. / (1. / width_);
        auto flush = [&] {
            device->addBatch(geometry.data(), int(geometry.size()), ct_, inverseRoot);
            geometry.clear();
        };
        // Pack in level order once. A subcycle then selects a contiguous
        // slice of complete patch segments, including on mixed-level batches.
        for (int level = 0; level <= levels_; ++level) {
            for (int p = 0; p < int(size()); ++p) {
                if (region(p).level != level)
                    continue;
                auto const &box = region(p).box;
                auto const strides = box.strides();
                for (int base = 0; base < box.volume();) {
                    int const length = std::min(capacity, int(box.volume()) - base);
                    if (int(geometry.size()) + length > capacity)
                        flush();
                    if (geometry.empty())
                        work.batches.emplace_back();
                    auto &batch = work.batches.back();
                    for (int k = 0; k < length; ++k) {
                        int const c = base + k;
                        batch.push_back({p, c});
                        auto &x = geometry.emplace_back();
                        x.scale = std::uint16_t(1u << level);
                        x.period = std::uint16_t(1u << (last_ - level));
                        for (int i = 0; i < D; ++i) {
                            int const s = strides[i];
                            auto const digit = (c / s) % box.span(i);
                            x.next[i] = s < length - k && digit + 1 < box.span(i) ? s : 0;
                            x.previous[i] = k >= s && digit > 0 ? s : 0;
                        }
                    }
                    base += length;
                }
            }
        }
        if (!geometry.empty())
            flush();
        work.device = std::move(device);
        if (whole)
            prepareStages(work);
        work.assessed = work.wantStages;
    }
    auto &device = *work.device;
    auto *packed = work.packed.data();
    if (speed)
        device.invalidate();
    Parameters params{State::adiabaticIndex(), ch_, State::kDamping, {}, ct_,
        getOptions().hydro.mhdSolver == RiemannSolver::hlld};
    std::copy(background_.begin(), background_.end(), params.background);
    for (size_t b = 0; b < work.batches.size(); ++b) {
        auto const &batch = work.batches[b];
        auto const offset = [&](int level) {
            auto const pos = std::lower_bound(batch.begin(), batch.end(), level,
                [&](Cell entry, int l) { return region(entry.patch).level < l; });
            return int(pos - batch.begin());
        };
        int const start = first < 0 ? 0 : offset(first);
        int const n = (first < 0 ? int(batch.size()) : offset(last + 1)) - start;
        if (!n)
            continue;
        auto const *map = batch.data() + start;
        bool const reuse = !speed && n == int(batch.size()) && device.retained(b);
        if (!reuse) {
            auto *value = packed;
            for (int t = 0; t < n; ++t) {
                auto const [p, c] = map[t];
                for (int f = 0; f < F; ++f)
                    if (!staggered(f))
                        for (int m = 0; m < M; ++m)
                            *value++ = u_[p][f][m][c];
                if (ct_)
                    value = std::copy(a_[p][c].begin(), a_[p][c].end(), value);
            }
            assert(value == packed + n * width);
        }
        Position bounds{};
        bool const accepted = device.applyPacked(b, start, n, reuse ? nullptr : packed,
            params, speed ? nullptr : packed, speed ? bounds.data() : nullptr, output, fineDt);
        if (predicting) {
            // Recompute every new predictor on the host if any batch fails.
            // No waiting parent or accumulated corrector is changed here.
            if (!accepted) {
                device.invalidate();
                return false;
            }
            auto const *value = packed;
            for (int t = 0; t < n; ++t) {
                auto const [p, c] = map[t];
                if (!c)
                    prediction_[p].resize(region(p).box.volume());
                for (auto &field : prediction_[p][c]) {
                    std::copy_n(value, field.size(), field.begin());
                    value += field.size();
                }
            }
        } else if (speed) {
            if (!accepted) {
                device.invalidate();
                return false;
            }
            for (int i = 0; i < D; ++i)
                (*speed)[i] = std::max((*speed)[i], bounds[i]);
        } else {
            for (int t = 0; t < n; ++t) {
                auto const [p, c] = map[t];
                if (!accepted) {
                    // A successful batch overwrites every active residual.
                    // Only a rejected batch needs zeroing before the host adds terms.
                    for (int f = 0; f < F; ++f) {
                        if (!staggered(f)) {
                            for (int m = 0; m < evolvedModes(); ++m)
                                rhs_[p][f][m][c] = 0.;
                        }
                    }
                    if (ct_) {
                        emf_[p][c] = {};
                    }
                    volume(map[t]);
                    continue;
                }
                auto const *value = packed + t * Gpu::rateSize(ct_, weno_);
                for (int f = 0; f < F; ++f)
                    if (!staggered(f))
                        for (int m = 0; m < evolvedModes(); ++m)
                            rhs_[p][f][m][c] = *value++;
                if (ct_)
                    std::copy_n(value, Basis::K * Basis::block, emf_[p][c].begin());
            }
            // Accepted batches already include all interior lifts. Rebuild
            // just a rejected batch on the CPU in the same interface order.
            if (accepted)
                continue;
            for (int i = 0; i < D; ++i)
                for (int t = 0; t < n; ++t) {
                    auto const [p, c] = map[t];
                    auto const &box = region(p).box;
                    int const s = box.strides()[i];
                    if (s < n - t && map[t + s].patch == p && (c / s) % box.span(i) + 1 < box.span(i))
                        interface({map[t], map[t + s], i, -1});
                }
        }
    }
    // Subsequent stage updates, prolongation, limiting and reflux run on
    // the host. Nothing from an earlier CFL pass may survive those writes.
    if (!speed)
        device.invalidate();
    return true;
}
#endif
