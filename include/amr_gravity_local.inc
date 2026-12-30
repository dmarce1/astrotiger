// Single-locality scalar projection and interpolation for PeriodicGravity.
    // Intersect a leaf cell at resolution n with the Poisson grid at
    // resolution width_. The common lattice has spacing 1/(n*width_).
    // Intersections are exact even on a non-power-of-two hydro mesh.
    void overlaps(PointD<3> x, int n, auto const &visit) const {
        auto const line = [&](int d, auto const &next) {
            int const lo = x[d] * width_;
            int const hi = lo + width_;
            for (int j = lo / n; j * n < hi; ++j) {
                next(j, std::min(hi, (j + 1) * n) - std::max(lo, j * n));
            }
        };
        line(0, [&](int i, int dx) {
            line(1, [&](int j, int dy) {
                line(2, [&](int k, int dz) { visit(i, j, k, double(dx) * dy * dz); });
            });
        });
    }

    void project(double dt, std::span<dark_matter::Particle> initial) {
        if (!initial.empty() && !mixed_) {
            throw std::invalid_argument("Particle gravity must be enabled on all localities");
        }
        if (mixed_) {
            if (!initial.empty()) {
                particles_.emplace(initial, length_);
            } else if (!particles_) {
                throw std::invalid_argument("Missing particles on the Poisson locality");
            }
            if (mixedP3m()) {
                if (dt > 0)
                    for (size_t i = 0; i < bodies_.size(); ++i)
                        dark_matter::detail::kickDrift(bodies_[i], mixedForce(i), 0.5 * dt, dt, length_);
                mixedCorrection(dt > 0);
            } else if (dt > 0) {
                particles_->kickDrift(*solver_, 0.5 * dt, dt);
            }
        }
        int const width = width_;
        auto rho = solver_->scalarSource();
        std::fill(rho.begin(), rho.end(), 0.);
        // Several leaves may deposit into the same cell. Sum in layout
        // order, using the Poisson cell volume as the denominator.
        for (size_t p = 0; p < mesh_.size(); ++p) {
            auto const &[level, box] = mesh_.region(p);
            int const n = mesh_.baseWidth() * amr::refinementPower(level);
            double const invVolume = 1. / (double(n) * n * n);
            auto const *means = std::begin(mesh_.state(p).getDensity()[0]);
            forEach(box, [&](auto x) {
                double const coefficient = means[box.flatten(x)] * invVolume;
                overlaps(x, n, [&](int i, int j, int k, double volume) {
                    rho[(size_t(i) * width + j) * width + k] += coefficient * volume;
                });
            });
        }
        if (mixedP3m())
            peak_ = dark_matter::detail::deposit(bodies_, rho, width, length_);
        else if (particles_)
            particles_->deposit(rho, width);
        // FMM is a symmetric map K on the deposited masses. Its binding
        // energy change is exactly (rho1-rho0) dot (phi0+phi1)/2. The
        // seven-point residual correction belongs only to multigrid.
        if (method_ == gravity::Method::multigrid)
            fieldWork_.deposit(rho);
    }

    void interpolate(bool step, std::span<double const> previous) {
        auto const &field = *solver_;
        if (method_ == gravity::Method::multigrid)
            fieldWork_.finish(field, width_, length_, constant_, step);
        int const width = width_;
        if (!mixedP3m()) acceleration_.resize((step ? 5 : 4) * counts_[0]);

        if (field.wideGather()) [[unlikely]]
            averageGasForce<true>(step);
        else
            averageGasForce<false>(step);
        if (step && mixed_) {
            fieldWork_.drift(field, width, length_, bodies_, [&](Vector const &x, double amount) {
                auto const [p, i] = host(x);
                acceleration_[4 * counts_[0] + offsets_[p] + i] += amount / cellVolume(p);
            }, previous, pairPhi_);
        }
    }

    template <bool wide>
    void averageGasForce(bool step) {
        auto const &field = *solver_;
        int const width = width_;

        // Gather with the volume adjoint of deposition. The periodic
        // centered difference then imparts zero net force up to solve error.
        double const invVolume = 1. / (double(width) * width * width);
        forPatches(mesh_.size(), [&](size_t p) {
            auto const &[level, box] = mesh_.region(p);
            int const n = mesh_.baseWidth() * amr::refinementPower(level);
            forEach(box, [&](auto x) {
                size_t const cell = box.flatten(x);
                distributed::GasForce<wide> force;
                double phi = 0, residualWork = 0;
                overlaps(x, n, [&](int i, int j, int k, double volume) {
                    double const weight = volume * invVolume;
                    phi += weight * field.potential(i, j, k);
                    if (step && method_ == gravity::Method::multigrid) {
                        residualWork += weight * fieldWork_[(size_t(i) * width + j) * width + k];
                    }
                    force.add(field, i, j, k, weight);
                });
                auto const g = force.value();
                auto const offset = offsets_[p] + cell;
                acceleration_[3 * counts_[0] + offset] = phi;
                if (step) {
                    acceleration_[4 * counts_[0] + offset] = residualWork;
                }
                for (int d = 0; d < 3; ++d) {
                    acceleration_[3 * offset + d] = g[d];
                }
            });
        });
    }
