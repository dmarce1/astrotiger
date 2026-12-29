// Nested iteration for adaptive host solves. Restrict h^2 times the
// physical source, never a residual containing eliminated face values.
// The finest V-cycle and all convergence tests stay in solve().
    template <bool isolated>
    void initialize(size_t depth) {
        auto &level = levels[depth];
        auto &coarse = levels[depth + 1];
        bool const local = aligned(level, coarse);
        // 4 (cell width squared) / 8 (children), in the usual block order.
        level.residual<isolated, true>(local ? Write(coarse.rhs) : Write(scratch));
        if (!local)
            redistribute(coarse, false);
        std::fill(coarse.phi.begin(), coarse.phi.end(), 0.);
        double const reflection = coarse.reflection;
#ifdef OCTOII_DISTRIBUTED_GRAVITY
        if constexpr (isolated) {
            // The multipoles use box coordinates and a 1/width factor.
            // Compensate for each halving, leaving the support radius alone.
            // Physical ghosts stay fixed during this grid's own V-cycle.
            for (size_t q = 1; q < seedMoments.size(); ++q)
                seedMoments[q] *= .5;
            int const m = coarse.slabs.n;
            coarse.reflection = 0.;
            coarse.sides.resize(size_t(4) * m * coarse.x.size());
            gravity::detail::Multipoles::fillSlab(m, coarse.x.first, coarse.x.size(),
                degree, seedMoments, coarse.phi, coarse.sides);
        }
#endif
        if (coarse.slabs.n > 2)
            initialize<isolated>(depth + 1);
        cycle<isolated>(depth + 1);
        if (!local)
            redistribute(coarse, true);
        level.prolong<isolated, true>(local ? Read(coarse.phi) : Read(scratch), 0.);
        if constexpr (isolated) {
            // The next visit solves a homogeneous correction equation.
            coarse.reflection = reflection;
            coarse.sides.clear();
        }
    }
