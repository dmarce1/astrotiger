// Shared periodic Euler schedule, with or without gravity. Included in Batch.
private:
    bool hasStencil_ = false;

    static double const *entropyProjection() {
        static auto const projection = [] {
            using B = Basis<D>;
            std::array<double, B::nodes * B::modes> matrix{};
            for (int q = 0; q < B::nodes; ++q) {
                std::array<double, B::nodes> column{};
                column[q] = 1;
                auto const values = dgAnalyze<double, D, 3, kSolverQuadrature>(column);
                for (int m = 0; m < B::modes; ++m)
                    matrix[m * B::nodes + q] = values[m];
            }
            return matrix;
        }();
        return projection.data();
    }

    // The device can walk the ordinary Cartesian neighbors directly. Store
    // a row only where a dual-energy stencil straddles a level jump. A
    // coarse cell's maximum considers all siblings of a fine donor.
    void entropyStencil(auto const &layout, auto const &halos, bool mixedLevels) {
        std::vector<int> offsets, donors;
        if (mixedLevels) {
            offsets.resize(std::size_t(count_) + 1);
            auto const &starts = offset_;
            std::vector<int> order(layout.size());
            std::iota(order.begin(), order.end(), 0);
            std::sort(order.begin(), order.end(), [&](int a, int b) { return starts[a] < starts[b]; });
            std::vector<amr::GhostD<D> const *> border;
            for (int p : order) {
                auto const &box = layout[p].box;
                auto const padded = box.pad(1);
                auto const &halo = halos[p];
                border.assign(padded.volume(), nullptr);
                auto const mark = [&](auto const &face) {
                    for (auto const &g : face)
                        border[padded.flatten(g.point)] = &g;
                };
                for (auto const &face : halo.faces)
                    mark(face);
                mark(halo.corners);
                forEach(box, [&](auto const &x) {
                    int const cell = starts[p] + box.flatten(x);
                    auto &end = offsets[cell + 1];
                    end = int(donors.size());
                    bool exterior = false;
                    for (int d = 0; d < D; ++d)
                        exterior |= x[d] == box.lowerBound(d) || x[d] + 1 == box.upperBound(d);
                    if (!exterior)
                        return;
                    std::array<int, (D == 3 ? 27 : 9) * (1 << D)> row;
                    int used = 0;
                    bool mixed = false;
                    for (int t = 0; t < (D == 3 ? 27 : 9); ++t) {
                        auto y = x;
                        int index = t;
                        for (int d = 0; d < D; ++d, index /= 3)
                            y[d] += index % 3 - 1;
                        if (auto const *g = border[padded.flatten(y)]) {
                            mixed |= g->child >= 0 || g->count > 1;
                            for (int j = 0; j < g->count; ++j) {
                                auto const [q, i] = g->donors[j];
                                row[used++] = starts[q] + i;
                            }
                        } else {
                            row[used++] = starts[p] + box.flatten(y);
                        }
                    }
                    if (mixed) {
                        std::sort(row.begin(), row.begin() + used);
                        auto const last = std::unique(row.begin(), row.begin() + used);
                        if (donors.size() + (last - row.begin()) > std::numeric_limits<int>::max())
                            throw std::length_error("CUDA entropy stencil exceeds index range");
                        donors.insert(donors.end(), row.begin(), last);
                        end = int(donors.size());
                    }
                });
            }
        }
        device_->eulerStencil(offsets.data(), int(count_), donors.data(), int(donors.size()),
            entropyProjection());
        hasStencil_ = true;
    }

    template <bool ader>
    bool transport(int coarsest, int finest) {
        double const threshold = getOptions().hydro.dualEnergy.updateSwitch;
        auto const *basis = ader ? &spaceTime<D>() : nullptr;
        if (coarsest < 0) {
            int const ghosts = prefix_[0].ghosts;
            return device_->eulerTick({ghosts, ghosts, boundaryCount_, boundaryCount_,
                ader, true}, basis, threshold);
        }
        // A level starts on ticks divisible by 2^(finest - level).
        auto const first = [&](unsigned tick) {
            return tick ? finest - std::countr_zero(tick) : coarsest;
        };
        for (unsigned i = 0; i < (1u << (finest - coarsest)); ++i) {
            int const start = first(i), finish = first(i + 1);
            select(start, finish);
            Tick const tick{prefix_[start].ghosts, prefix_[finish].ghosts,
                boundaryCount_, std::min(boundaryCount_, prefix_[finish].boundary),
                true, !i};
            if (!device_->eulerTick(tick, basis, threshold))
                return false;
        }
        return true;
    }

public:
    double cycleRate(auto const &layout, auto const &halos) {
        if (!hasStencil_) entropyStencil(layout, halos, true);
        return device_->eulerRate(int(count_), coarsest_);
    }

    // input_ may contain the only accepted copy. A rejected fine tick
    // invalidates the entire interval, including waiting parent correctors.
    bool advanceCycle(double dt, int finest) {
        refresh(dt);
        mirror_ = false;
        device_->eulerSave(int(count_));
        bool accepted;
        try {
            accepted = transport<true>(coarsest_, finest);
        } catch (...) {
            select(coarsest_, coarsest_);
            device_->eulerRestore(int(count_));
            throw;
        }
        select(coarsest_, coarsest_);
        if (!accepted) device_->eulerRestore(int(count_));
        return accepted;
    }
