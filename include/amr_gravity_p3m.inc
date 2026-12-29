// Particle operations on a single-locality Euler-Poisson mesh.
// Gas sees K_grid (gas + CIC particles). Only particles receive
// (K_cloud - K_grid) CIC particles plus their direct pair field.
// The gas and particle projections of the cross term remain adjoints.
    Vector mixedForce(size_t i) const {
        auto const *g = acceleration_.data() + 3 * (counts_[0] + i);
        return {g[0], g[1], g[2]};
    }

    void mixedCorrection(bool step) {
        auto rho = solver_->scalarSource();
        std::fill(rho.begin(), rho.end(), 0.);
        dark_matter::detail::deposit(bodies_, rho, width_, length_);
        solver_->solveP3mCorrection();

        // Match the slab layout. The gas potential and work slots are
        // erased before the momentum fold, leaving contiguous kick data.
        size_t const offset = (step ? 5 : 4) * counts_[0];
        acceleration_.resize(offset + 3 * bodies_.size());
        auto *const forces = acceleration_.data() + offset;
        pairPhi_.assign(bodies_.size(), 0.);
        dark_matter::detail::Cloud const cloud(width_, length_);
        for (size_t i = 0; i < bodies_.size(); ++i) {
            auto const &x = bodies_[i].position;
            auto const g = cloud.acceleration(*solver_, x);
            std::copy_n(g.begin(), 3, forces + 3 * i);
            cloud.visit(x, [&](int a, int b, int c, double w) {
                pairPhi_[i] += w * solver_->potential(a, b, c);
            });
        }
        dark_matter::detail::addPairs(bodies_.size(), width_, length_, constant_, [&](size_t i) {
            auto const &body = bodies_[i];
            return dark_matter::detail::PairPoint{body.position, body.mass, forces + 3 * i};
        }, [&](dark_matter::detail::PairPoint const &target, double phi) {
            pairPhi_[(target.force - forces) / 3] += phi;
        }, method_);
    }

    gravity::KickCorrection finishMixed(gravity::KickMoments const &gas, double &energy, double dt) {
        dark_matter::detail::Cloud const cloud(width_, length_);
        dark_matter::detail::PairMoments sums{gas.mass, gas.force};
        auto *const forces = acceleration_.data() + 3 * counts_[0];
        for (size_t i = 0; i < bodies_.size(); ++i) {
            auto const &body = bodies_[i];
            auto const g = cloud.acceleration(*solver_, body.position);
            for (int d = 0; d < 3; ++d) forces[3 * i + d] += g[d];
            sums.add(body.mass, mixedForce(i));
            double phi = 0;
            cloud.visit(body.position, [&](int a, int b, int c, double w) {
                phi += w * solver_->potential(a, b, c);
            });
            energy += dark_matter::detail::bindingEnergy(body.mass, phi + pairPhi_[i]);
        }
        auto const translation = sums.correction();
        double speed = 0, force = 0;
        for (size_t i = 0; i < bodies_.size(); ++i) {
            auto const g = dark_matter::detail::pairKick(translation, mixedForce(i));
            std::copy_n(g.begin(), 3, forces + 3 * i);
            dark_matter::detail::finishKick(bodies_[i], g, 0.5 * dt, speed, force);
        }
        particleLimit_ = dark_matter::detail::stepLimit(constant_, 1.,
            gravity::p3m::refinement * width_, length_, peak_, speed, force);
        return {.translation = translation};
    }
