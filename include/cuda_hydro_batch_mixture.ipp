// Partial-density packing and mixture operations inside hydro::Batch.

    template <int M>
    void uploadPartial(Partial field, bool remote, auto &grids, auto const &get) {
        int const first = remote ? step_.owned : 0;
        int const cells = remote ? step_.imports : step_.active;
        if (!cells || !mixtureCount_) return;
        auto const stride = std::size_t(mixtureCount_) * M;
        partials_.resize(cells * stride);
        for (std::size_t p = 0; p < grids.size(); ++p) {
            if (offset_[p] < first || offset_[p] >= first + cells) continue;
            auto const &b = get(grids[p]);
            auto *out = partials_.data() + (offset_[p] - first) * stride;
            for (std::size_t i = 0; i < b.cells; ++i)
                for (int s = 0; s < mixtureCount_; ++s) {
                    if (remote && b.higher.empty()) {
                        *out = b.density[s * b.cells + i];
                        std::fill_n(out + 1, M - 1, 0.);
                        out += M;
                        continue;
                    }
                    auto const v = b.template load<double, M>(s, i);
                    out = std::copy(v.begin(), v.end(), out);
                }
        }
        device_->uploadPartial(field, first * stride, partials_.data(), cells * stride);
    }

    template <int M>
    void downloadPartial(Partial field, int cells, auto &grids, auto const &get) {
        if (!cells || !mixtureCount_) return;
        auto const stride = std::size_t(mixtureCount_) * M;
        partials_.resize(cells * stride);
        device_->downloadPartial(field, partials_.data(), cells * stride);
        for (std::size_t p = 0; p < grids.size(); ++p) {
            if (offset_[p] < 0 || offset_[p] >= cells) continue;
            auto &b = get(grids[p]);
            auto const *in = partials_.data() + offset_[p] * stride;
            for (std::size_t i = 0; i < b.cells; ++i)
                for (int s = 0; s < mixtureCount_; ++s, in += M) {
                    std::array<double, M> v;
                    std::copy_n(in, M, v.begin());
                    b.store(s, i, v);
                }
        }
    }

public:
    void setMixture(int count, bool ader, bool local) {
        if (count < 2 && !mixtureCount_) return;
        mixtureCount_ = count < 2 ? 0 : count;
        if (!mixtureCount_)
            std::vector<double>().swap(partials_);
        device_->setMixture(mixtureCount_, int(count_ + importedCells()), prefix_[0].faces, ader, local);
    }

    void startMixture(auto &grids, auto const &block, bool ader) {
        if (!mixtureCount_) return;
        for (std::size_t p = 0; p < grids.size(); ++p) {
            if (offset_[p] < 0 || offset_[p] >= step_.active) continue;
            auto &b = block(grids[p]);
            b.deviceStages = true;
            // Only HPX exports need host scratch. Synchronized RK sends
            // the trial field directly, so reserve just its limiter budgets.
            bool const history = !ader && step_.start >= 0;
            int const stages = !partitioned_ ? 0 : history ? 2 : 1;
            int const terms = ader ? SpaceTime<D>::modes : history ? Basis<D>::modes : 1;
            b.start(Basis<D>::modes, stages, terms);
        }
        uploadPartial<Basis<D>::modes>(Partial::initial, false, grids,
            [&](auto &g) -> auto const & { return block(g).initial(); });
    }

    void prepareMixture(auto &grids, auto const &block, int stage) {
        if (!mixtureCount_) return;
        device_->prepareMixture(stage);
        if (partitioned_)
            downloadPartial<Basis<D>::modes>(Partial::state, step_.active, grids,
                [&](auto &g) -> auto & { return block(g).trial; });
    }

    void exportPrediction(auto &grids, auto const &block) {
        if (partitioned_ && mixtureCount_)
            downloadPartial<SpaceTime<D>::modes>(Partial::state, step_.active, grids,
                [&](auto &g) -> auto & { return block(g).increments[0]; });
    }

    void importMixture(auto &grids, auto const &block, int stage) {
        if (!mixtureCount_ || !step_.imports) return;
        if (stage <= 0)
            uploadPartial<Basis<D>::modes>(Partial::initial, true, grids,
                [&](auto &g) -> auto const & { return block(g).initial(); });
        if (stage < 0) {
            uploadPartial<SpaceTime<D>::modes>(Partial::state, true, grids,
                [&](auto &g) -> auto const & { return block(g).increments[0]; });
        } else {
            uploadPartial<Basis<D>::modes>(Partial::state, true, grids,
                [&](auto &g) -> auto const & { return block(g).trial; });
            if (stage && step_.start >= 0)
                uploadPartial<Basis<D>::modes>(stage == 1 ? Partial::first : Partial::second,
                    true, grids, [&](auto &g) -> auto const & { return block(g).increments[stage - 1]; });
        }
    }

    void finishMixture(auto &grids, auto const &block, int stage) {
        if (!mixtureCount_) return;
        if (stage == 2 || stage < 0) {
            downloadPartial<Basis<D>::modes>(Partial::result, step_.finishing, grids,
                [&](auto &g) -> auto & { return block(g).trial; });
        } else if (partitioned_ && step_.start >= 0) {
            downloadPartial<Basis<D>::modes>(stage == 0 ? Partial::first : Partial::second,
                step_.active, grids, [&](auto &g) -> auto & { return block(g).increments[stage]; });
        }
    }

    void exportUniformTransfers(auto &b) {
        if (!mixtureCount_) return;
        device_->exportMassFluxes(b.storage.data());
        auto const n = std::size_t(mixtureCount_);
        partials_.resize(D * count_ * n);
        device_->downloadPartial(Partial::transfers, partials_.data(), partials_.size());
        for (std::size_t i = 0; i < D * count_; ++i)
            for (std::size_t s = 0; s < n; ++s)
                b.transfers[s * D * count_ + i] = partials_[i * n + s];
    }

    void exportMixtureTransfers(auto &grids, auto const &layout, auto const &interfaces,
        std::span<double> results, auto const &block, bool subcycle) {
        if (!mixtureCount_) return;
        auto const n = std::size_t(mixtureCount_);
        auto const stride = count_ + importedCells();
        auto const size = (D * stride + prefix_[0].faces) * n;
        partials_.resize(size);
        device_->downloadPartial(Partial::transfers, partials_.data(), size);
        for (std::size_t p = 0; p < grids.size(); ++p) {
            if (offset_[p] < 0 || std::size_t(offset_[p]) >= count_) continue;
            auto &b = block(grids[p]);
            for (int d = 0; d < D; ++d) {
                auto const *in = partials_.data() + (d * stride + offset_[p]) * n;
                for (std::size_t i = 0; i < b.cells; ++i, in += n) {
                    auto row = b.transfer(d, i);
                    for (int s = 0; s < mixtureCount_; ++s)
                        row[s] = in[s];
                }
            }
        }
        auto index = mortarIndex(subcycle);
        for (std::size_t k = 0; k < interfaces.size(); ++k) {
            auto const &[left, right, axis, half] = interfaces[k];
            if (offset_[left.patch] < 0 || offset_[right.patch] < 0) continue;
            std::size_t const j = half < 0 ? axis * stride + offset_[left.patch] + left.index :
                D * stride + index(layout[left.patch].level, layout[right.patch].level);
            std::copy_n(partials_.data() + j * n, n, results.data() + k * n);
        }
    }
