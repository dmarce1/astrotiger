// Included in PeriodicPoisson::Impl when distributed gravity is enabled.
    int degree = -1;
    bool outside = false;
    std::vector<double> seedMoments;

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
        // Only the compact moments cross slab boundaries. The leading
        // squared support radius is a maximum, not a moment.
        std::vector<double> wire(1 + (degree + 1) * (degree + 1));
        int const last = fine.slabs.active - 1;
        auto const append = [&] { Expansion::appendSlab(n, fine.x.first, fine.rhs, degree, wire); };
        if (treeReduction) {
            if (me <= last)
                append();
            tree(wire, [&](Read data) {
                wire.front() = std::max(wire.front(), data.front());
                for (size_t p = 1; p < wire.size(); ++p)
                    wire[p] += data[p];
            }, [] {});
        } else {
            chain(wire, append);
        }
        if (count > 1) {
            // All participants receive before the subsequent residual vote.
            c::tag_arg const tag(boundaryTag);
            if (me == last) {
                Packet const moments(wire.data(), wire.size());
                for (int peer = 0; peer < count; ++peer)
                    if (peer != me)
                        outgoing.push_back(send(peer, moments, tag));
                for (auto &sent : outgoing)
                    sent.get();
                outgoing.clear();
            } else {
                auto data = receive(last, tag).get();
                if (data.size() != wire.size())
                    throw std::runtime_error("Incorrect Poisson multipole size");
                std::copy_n(data.data(), data.size(), wire.data());
            }
        }
        outside = Expansion::fillSlab(n, fine.x.first, fine.x.size(), degree, wire,
            fine.phi, fine.sides);
        if (nested)
            seedMoments = std::move(wire);
        if (seconds)
            *seconds = std::chrono::duration<double>(Clock::now() - begin).count();
    }
