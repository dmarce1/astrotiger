// Synchronized gas and particle step inside PeriodicGravity.
    double advanceOne(double time, double finalTime, TimeStepping stepping) {
#ifdef OCTOII_CUDA
        if constexpr (Mesh::hasTracer) {
            if (device_) {
                double const dt = device_->advance(mesh_, time, finalTime, stepping);
                pendingGas_ = true;
                pendingParticles_ = mixed_;
                binding_ = device_->binding();
                residual_ = device_->residual();
                return dt;
            }
        }
#endif
        // Bound motion in comoving coordinates. Only the transport clock is
        // divided by the box length, since hydro uses a unit cube.
        bool const scaled = mesh_.scale().enabled();
        auto const start = scaled ? mesh_.scale().at(time) : cosmology::State{1., 0.};
        double bound = std::numeric_limits<double>::infinity();
        if (mixed_) {
            bound = batch_ || mixedP3m() ? dark_matter::detail::stepLimit(constant_, start.a,
                mixedP3m() ? gravity::p3m::refinement * width_ : width_,
                length_, peak_, particleSpeed_, particleForce_) : particles_->stepLimit(constant_, start.a);
        }
        double const remaining = finalTime - time;
        double const allowed = std::min(remaining, bound);
        double const limit = allowed / length_;
        typename Mesh::Kick::Clocks clocks{start, bound, mixed_, {}, 0.};
        work_.resize(mesh_.size());
        typename Mesh::Kick const source{
            [&](size_t p, Fields &u, double half) {
                // Replace a rejected trial's work when hydro retries.
                kick(p, u, scaled ? half : length_ * half, true);
            },
            length_ * maximum_, true, length_, scaled ? &clocks : nullptr};
        double const dt = scaled ? mesh_.advance(time, finalTime, stepping, source) :
                                   mesh_.advance(0., limit, stepping, source);
        double const physical = scaled ? dt : (dt == limit ? allowed : length_ * dt);
        if (!(time + physical > time)) {
            throw std::runtime_error("Euler-Poisson time step stalled");
        }
        // Only move particles once hydro has accepted the step, keeping
        // retries and all fine substeps on the old gravitational field.
        if (mixed_ || periodicResidual()) {
            if (poisson_)
                fieldWork_.save(*poisson_, width_, std::span<dark_matter::Particle const>{}, mixed_);
            else
                fieldWork_.save(*solver_, width_, bodies_);
        }
#ifdef OCTOII_CUDA
        if (ownerGpu_) {
            gravity_work::ownerPhase([&] {
                particleKick(0.5 * physical);
                return 0;
            });
            auto mid = std::move(phi_);
            solve({physical, 0.5 * physical, 0.5 * physical});
            gravity_work::ownerPhase([&] {
                particleKick(-0.5 * physical);
                heat_.resize(mesh_.size());
                forPatches(mesh_.size(), [&](size_t p) {
                    if (mesh_.owns(p))
                        kick(p, mesh_.state(p), 0.5 * physical, false, mid[p].data());
                });
                return 0;
            });
            mesh_.exchangeGravityPotential(mid);
            gravity_work::ownerSettle(mesh_, mid, heat_, work_);
            return physical;
        }
#endif
        // Poisson uses a^3 rho and returns phi_0 = a phi_phys. Over a
        // supercomoving drift the integrated force weight is integral dt/a.
        // Center the face and residual work with the same mean scale.
        auto const &interval = clocks.interval;
        double const impulse = scaled ? interval.conformal : physical;
        double const weight = scaled ? impulse / interval.supercomoving : 1.;
        double const old = binding_;
        double const before = scaled ? clocks.firstKick : 0.5 * physical;
        double const after = scaled && mixed_ ? impulse - before : 0.5 * impulse;
        particleKick(before);
        auto mid = std::move(phi_);
        solve({scaled ? interval.supercomoving : physical, before, after, weight});
        if (scaled) {
            // Delta(E_s + a W) = heat_s + integral W da, W = <rho_s phi_0>/2.
            frameScale_ = interval.end.a;
            expansionWork_ += (weight - start.a) * old + (frameScale_ - weight) * binding_;
        }
        particleKick(-after);
        forPatches(mesh_.size(), [&](size_t p) {
            if (mesh_.owns(p)) {
                kick(p, mesh_.state(p), after, false);
                for (size_t i = 0; i < mid[p].size(); ++i) {
                    mid[p][i] = (0.5 * weight) * (mid[p][i] + phi_[p][i]);
                }
            }
        });
        mesh_.exchangeGravityPotential(mid);
        if constexpr (Mesh::isHelmholtz)
            mesh_.outflowPotential(mid);
        mesh_.visitMassFluxes([&](Cell l, Cell r, double dl, double dr) {
            // Both sides see the same mass transfer, scaled by their
            // own volumes. A fine mortar replaces the coarse flux.
            double const difference = mid[l.patch][l.index] - mid[r.patch][r.index];
            if constexpr (Mesh::isHelmholtz) {
                if (mesh_.spatialIndex().topology().physical[0]) {
                    // At a stellar surface a half share can charge the
                    // atmosphere more than its entire internal energy.
                    // Split the same integrated work by adjacent density,
                    // equivalent to moving Phi_face toward the tenuous side.
                    double const a = mesh_.state(l.patch)[3][0][l.index];
                    double const b = mesh_.state(r.patch)[3][0][r.index];
                    double const scale = difference / (a + b);
                    work_[l.patch][l.index] += dl * (scale * a);
                    work_[r.patch][r.index] += dr * (scale * b);
                    return;
                }
            }
            double const drop = 0.5 * difference;
            if (mesh_.owns(l.patch)) {
                work_[l.patch][l.index] += dl * drop;
            }
            if (mesh_.owns(r.patch)) {
                work_[r.patch][r.index] += dr * drop;
            }
        });
        mesh_.clearMassFluxes();
        gravity_work::apply(mesh_, work_);
        return physical;
    }
