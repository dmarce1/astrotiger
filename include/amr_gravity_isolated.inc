// Inside PeriodicGravity. James screening couples all six exterior faces.
// Keep a single field hierarchy on the console and the DG modes on their
// owners. The shared layout supplies all intersection weights and offsets.
    struct IsolatedInput {
        PeriodicGravity const &owners;
        Buffers const &rows;
    };
    struct NoSharing {};
    [[no_unique_address]] std::conditional_t<Mesh::isHelmholtz,
        std::optional<PeriodicGravity *>, NoSharing> shared_{};
    [[no_unique_address]] std::conditional_t<Mesh::isHelmholtz,
        IsolatedInput const *, NoSharing> incoming_{};

    // Supply the mean and the three Cartesian slopes used by visitForces.
    // Do not reconstruct the mass centroid after the thermal limiter, which
    // can flatten a cell between the second solve and the owner reply.
    std::array<double const *, 4> densityModes(size_t p) const {
        using Table = DgModeTable<double, 3, Mesh::order, Degree::total>;
        if constexpr (Mesh::isHelmholtz) {
            if (incoming_) {
                auto const &owners = incoming_->owners;
                size_t const peer = owners.mesh_.owner(p);
                if (!peer) return owners.densityModes(p);
                auto const *first = incoming_->rows[peer].data() + 4 * owners.offsets_[p];
                size_t const n = mesh_.region(p).box.volume();
                return {first, first + n, first + 2 * n, first + 3 * n};
            }
        }
        auto const &rho = mesh_.state(p).getDensity();
        return {std::begin(rho[0]), std::begin(rho[Table::pairs[0][0].high]),
            std::begin(rho[Table::pairs[1][0].high]), std::begin(rho[Table::pairs[2][0].high])};
    }

    // The acceleration acts on every density mode. For P1 basis functions
    // <xi P1(xi)> = 1/3, so the lever arm includes h rho_1 / (6 rho_0).
    // Recompute it on the second pass instead of caching three more fields.
    void visitForces(size_t p, auto const &visit) {
        auto const &[level, box] = mesh_.region(p);
        double const h = length_ / (mesh_.baseWidth() * amr::refinementPower(level));
        double const volume = h * h * h;
        auto const rho = densityModes(p);
        forEach(box, [&](auto const &x) {
            size_t const i = box.flatten(x);
            double const mean = rho[0][i];
            if (mean == 0) {
                return;
            }
            Vector center;
            for (int d = 0; d < 3; ++d) {
                double const slope = rho[d + 1][i];
                center[d] = h * (x[d] + 0.5 + (slope / mean) / 6.);
            }
            double *const g = acceleration_.data() + 3 * (offsets_[p] + i);
            visit(center, volume * mean, Vector{g[0], g[1], g[2]}, g);
        });
    }

    struct ScalarWork {
        int cycles = 0;
        bool gpu = false;
    };
    [[no_unique_address]] std::conditional_t<Mesh::isHelmholtz, ScalarWork, NoSharing> scalarWork_{};

    void accountScalar(distributed::Result &result) const requires(Mesh::isHelmholtz) {
        auto const cells = size_t(width_) * width_ * width_;
        result.poissonCells += cells;
        result.poissonCycles += scalarWork_.cycles;
        if (scalarWork_.gpu) result.gpuPoissonCells += cells;
    }

    double solveScalarGravity() {
        auto const result = solver_->solve(solver_->scalarSource());
        if constexpr (Mesh::isHelmholtz) {
            scalarWork_ = {result.screening.cycles + result.final.cycles, result.gpuScalar};
            if (incoming_) accountScalar(*incoming_->owners.traffic_);
        }
        return result.final.relativeResidual;
    }

    void accountIsolated(size_t words) {
        if (words) {
            traffic_->gravityBytes += words * sizeof(double);
            ++traffic_->gravityPackets;
        }
    }

    // A synchronized driver can lend its complete, already solved field.
    // Scatter it unchanged for the first kick. After transport gather the
    // four density modes only, leaving gas and species on their owners.
    // The console computes both the affine correction and the orbit field
    // in the original order, with a single James solve per accepted cycle.
    void distributeIsolated(bool update) requires(Mesh::isHelmholtz) {
        size_t const me = distributed::rank();
        size_t const cells = counts_[me];
        auto *console = *shared_;
        OCTOII_APEX_PHASE(fieldTime, "gravity.isolated");
        std::exception_ptr failure;
        Buffers rows;
        if (update) {
            std::vector<double> density;
            if (me) {
                try {
                    density.swap(acceleration_);
                    density.resize(4 * cells);
                    for (size_t j = 0; j < owned_.size(); ++j) {
                        size_t const p = owned_[j];
                        auto out = density.begin() + 4 * offsets_[p];
                        for (auto const *mode : densityModes(p))
                            out = std::copy_n(mode, mesh_.region(p).box.volume(), out);
                    }
                    accountIsolated(density.size());
                } catch (...) {
                    failure = std::current_exception();
                    density.clear();
                }
            }
            rows = distributed::gatherRows(std::move(density));
        } else if (!me) {
            rows.resize(counts_.size());
        }
        if (!me) {
            try {
                if (!console || !console->isolated_ || !console->solver_ || console->traffic_ ||
                    console->length_ != length_ || console->constant_ != constant_ ||
                    console->mesh_.size() != mesh_.size() ||
                    console->mesh_.baseWidth() != mesh_.baseWidth())
                    throw std::invalid_argument("Mismatched console James field");
                if (!update) {
                    for (size_t p = 0; p < mesh_.size(); ++p) {
                        auto const &a = mesh_.region(p);
                        auto const &b = console->mesh_.region(p);
                        if (a.level != b.level || a.box != b.box)
                            throw std::invalid_argument("Mismatched console James layout");
                    }
                } else {
                    for (size_t peer = 1; peer < counts_.size(); ++peer)
                        if (rows.at(peer).size() != 4 * counts_[peer])
                            throw std::runtime_error("Missing James density modes");
                    IsolatedInput const input{*this, rows};
                    console->incoming_ = &input;
                    console->solve({});
                    console->incoming_ = nullptr;
                }
                // The incoming modes occupy exactly the force reply storage.
                maximum_ = console->maximum_;
                binding_ = console->binding_;
                residual_ = console->residual_;
                for (size_t peer = 0; peer < counts_.size(); ++peer)
                    rows[peer].resize(4 * counts_[peer]);
                for (size_t p = 0; p < mesh_.size(); ++p) {
                    size_t const peer = mesh_.owner(p);
                    auto const begin = rows[peer].begin();
                    auto const &phi = console->phi_[p];
                    std::copy_n(console->acceleration_.begin() + 3 * console->offsets_[p],
                        3 * phi.size(), begin + 3 * offsets_[p]);
                    std::copy(phi.begin(), phi.end(), begin + 3 * counts_[peer] + offsets_[p]);
                }
                for (size_t peer = 1; peer < counts_.size(); ++peer)
                    accountIsolated(rows[peer].size());
            } catch (...) {
                if (console) console->incoming_ = nullptr;
                failure = std::current_exception();
                for (auto &row : rows) row.clear();
            }
        }
        auto reply = distributed::scatterRows(std::move(rows));
        try {
            if (reply.size() != 4 * cells)
                throw std::runtime_error("Missing console James field");
            if (!width_) width_ = fieldWidth(mesh_.cells());
            phi_.resize(mesh_.size());
            for (size_t j = 0; j < owned_.size(); ++j) {
                size_t const p = owned_[j];
                auto first = reply.begin() + 3 * cells + offsets_[p];
                phi_[p].assign(first, first + mesh_.region(p).box.volume());
            }
            reply.resize(3 * cells);
            acceleration_ = std::move(reply);
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
        // Piggyback the CFL bound, binding and residual on the acceptance
        // vote, including owners with no leaves. Binding can be negative.
        auto const status = distributed::maximum({double(bool(failure)), me ? 0. : maximum_,
            me ? std::numeric_limits<double>::lowest() : binding_, me ? 0. : residual_});
        if (status[0]) {
            if (failure) std::rethrow_exception(failure);
            throw std::runtime_error("A peer failed to receive the console James field");
        }
        maximum_ = status[1];
        binding_ = status[2];
        residual_ = status[3];
    }

    void configureIsolated(std::optional<PeriodicGravity *> console) {
        if constexpr (Mesh::isHelmholtz) {
            // Periodic owners solve on slabs. Only isolated owners borrow
            // the console's James field, with a null pointer on peers.
            bool const owners = mesh_.partitioned();
            if (owners != bool(traffic_) || (owners && distributed::sites() < 2) ||
                console.has_value() != (owners && isolated_))
                throw std::invalid_argument("Inconsistent Helmholtz gravity ownership or boundary");
            shared_ = console;
        } else if (console) {
            throw std::invalid_argument("A shared James field requires Helmholtz gas");
        }
    }

    // Both owners use the same mass flux and potential difference. Weight
    // the shares by the endpoint densities, including the compact halo.
    void diodeWork(Cell l, Cell r, double dl, double dr, double difference) requires(Mesh::isHelmholtz) {
        double const a = mesh_.state(l.patch)[3][0][l.index];
        double const b = mesh_.state(r.patch)[3][0][r.index];
        double const scale = difference / (a + b);
        if (mesh_.owns(l.patch)) work_[l.patch][l.index] += dl * (scale * a);
        if (mesh_.owns(r.patch)) work_[r.patch][r.index] += dr * (scale * b);
    }

public:
    void refitIsolated(bool remote = false) requires(Mesh::isHelmholtz) {
        // Flattening changes the mass centroid, but not the scalar source.
        // Reuse the solved James grid and reproduce the restart correction.
        if (isolated_ && !shared_ && (mesh_.takeLimitedGravity() || remote)) {
            OCTOII_APEX_PHASE(fieldTime, "gravity.field");
            interpolate(false, {});
            finishField({});
        }
    }

    void restoreIsolated() requires(Mesh::isHelmholtz) {
        if (shared_ || !isolated_)
            throw std::logic_error("Expected a console James field");
        solve({});
    }

private:
