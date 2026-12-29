// Included in PeriodicPoisson::Impl when distributed gravity is enabled.
    int degree = -1;
    bool outside = false, wide = false;

    void openBoundary(int order) {
        if (order < 0 || order > 16)
            throw std::invalid_argument("Gravity multipole degree must be in [0,16]");
        degree = order;
        auto &fine = levels.front();
        fine.sides.resize(size_t(4) * fine.x.size() * n);
        wide = gravity::detail::needsWideGradient(h);
    }

    void boundaries(double norm, double *seconds) {
        using Expansion = gravity::detail::Multipoles;
        using Clock = std::chrono::steady_clock;
        auto &fine = levels.front();
        outside = false;
        if (seconds)
            *seconds = 0.;
        wide = gravity::detail::needsWideGradient(h);
        if (!norm) {
            std::fill(fine.sides.begin(), fine.sides.end(), 0.);
            return;
        }
        auto const begin = seconds ? Clock::now() : Clock::time_point{};
        // Continue the serial fold across slab cuts. The final owner
        // distributes only the compact coefficients, never a volume.
        std::vector<double> wire(1 + (degree + 1) * (degree + 1));
        int const last = fine.slabs.active - 1;
        chain(wire, [&] { Expansion::appendSlab(n, fine.x.first, fine.rhs, degree, wire); });
        if (count > 1) {
            c::tag_arg const tag(++sequence);
            if (me == last) {
                for (int peer = 0; peer < count; ++peer)
                    if (peer != me)
                        outgoing.push_back(send(peer, wire, tag));
                for (auto &sent : outgoing)
                    sent.get();
                outgoing.clear();
            } else {
                auto data = receive(last, tag).get();
                if (data.size() != wire.size())
                    throw std::runtime_error("Incorrect Poisson multipole size");
                wire = std::move(data);
            }
        }
        outside = Expansion::fillSlab(n, fine.x.first, fine.x.size(), degree, wire,
            fine.phi, fine.sides);
        if (seconds)
            *seconds = std::chrono::duration<double>(Clock::now() - begin).count();
    }
