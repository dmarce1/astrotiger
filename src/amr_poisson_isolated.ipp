// Included in PeriodicPoisson::Impl when distributed gravity is enabled.
    int degree = -1;
    bool outside = false, wide = false;
    c::channel_communicator channels;
    size_t sequence = 0;

    void openBoundary(int order) {
        if (order < 0 || order > 16)
            throw std::invalid_argument("Gravity multipole degree must be in [0,16]");
        degree = order;
        auto &fine = levels.front();
        fine.sides.resize(size_t(4) * fine.x.size() * n);
        wide = gravity::detail::needsWideGradient(h);
        if (count > 1) {
            static size_t id = 0;
            auto const name = "/octoII/gravity/isolated/" + std::to_string(++id) + "/";
            channels = c::create_channel_communicator(hpx::launch::sync, name.c_str(),
                c::num_sites_arg{size_t(count)}, c::this_site_arg{size_t(me)});
        }
    }

    // Both endpoints know the same intersections. Send only the nonempty
    // slices directly, including ordered scalar folds and coarse transfers.
    void openTransfer() {
        using Packet = std::vector<double>;
        c::tag_arg const tag(++sequence);
        std::vector<hpx::future<Packet>> incoming(count);
        std::vector<hpx::future<void>> outgoing;
        for (int peer = 0; peer < count; ++peer) {
            if (peer == me) {
                if (sends[me].size() != receives[me].size())
                    throw std::runtime_error("Incorrect local Poisson slice size");
                if (!sends[me].empty())
                    std::copy(sends[me].begin(), sends[me].end(), receives[me].begin());
                continue;
            }
            if (!receives[peer].empty())
                incoming[peer] = c::get<Packet>(channels, c::that_site_arg(peer), tag);
            auto const src = sends[peer];
            if (!src.empty()) {
                outgoing.push_back(c::set(channels, c::that_site_arg(peer),
                    Packet(src.begin(), src.end()), tag));
                bytes += src.size_bytes();
                ++packets;
            }
        }
        for (int peer = 0; peer < count; ++peer) {
            if (incoming[peer].valid()) {
                auto const data = incoming[peer].get();
                if (data.size() != receives[peer].size())
                    throw std::runtime_error("Incorrect isolated Poisson slice size");
                std::copy(data.begin(), data.end(), receives[peer].begin());
            }
            sends[peer] = {};
            receives[peer] = {};
        }
        for (auto &sent : outgoing)
            sent.get();
    }

    // Exchange just the updated color of each interior slab interface.
    // Every owner advances the sequence even when it has no coarse planes.
    void openHalos(Level &level, int color, auto const &interior) {
        using Packet = std::vector<double>;
        c::tag_arg const tag(++sequence);
        auto const x = level.x;
        if (level.slabs.active == 1 || !x.size())
            return;
        std::array<hpx::future<Packet>, 2> incoming;
        std::array<hpx::future<void>, 2> outgoing;
        auto const visit = [&](int i, auto const &apply) {
            int const m = level.slabs.n;
            for (int j = 0; j < m; ++j)
                for (int k = (x.first + i + j + color) & 1; k < m; k += 2)
                    apply(level.phi[level.at(i, j, k)]);
        };
        auto const half = level.plane / 2;
        for (int d = 0; d < 2; ++d) {
            int const peer = me + (d ? 1 : -1);
            if (peer < 0 || peer >= level.slabs.active)
                continue;
            incoming[d] = c::get<Packet>(channels, c::that_site_arg(peer), tag);
            Packet buffer;
            buffer.reserve(half);
            visit(d ? x.size() - 1 : 0, [&](double v) { buffer.push_back(v); });
            outgoing[d] = c::set(channels, c::that_site_arg(peer), std::move(buffer), tag);
            bytes += sizeof(double) * half;
            ++packets;
        }
        interior();
        for (int d = 0; d < 2; ++d) {
            if (!incoming[d].valid())
                continue;
            auto const data = incoming[d].get();
            if (data.size() != half)
                throw std::runtime_error("Incorrect isolated Poisson face size");
            size_t p = 0;
            visit(d ? x.size() : -1, [&](double &v) { v = data[p++]; });
            outgoing[d].get();
        }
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
        for (int site = 0; site <= last; ++site) {
            if (me == site)
                Expansion::appendSlab(n, fine.x.first, fine.rhs, degree, wire);
            if (site == last)
                break;
            if (me == site)
                sends[site + 1] = wire;
            if (me == site + 1)
                receives[site] = wire;
            transfer();
        }
        if (count > 1) {
            if (me == last) {
                for (int peer = 0; peer < count; ++peer)
                    if (peer != me)
                        sends[peer] = wire;
            } else {
                receives[last] = wire;
            }
            transfer();
        }
        outside = Expansion::fillSlab(n, fine.x.first, fine.x.size(), degree, wire,
            fine.phi, fine.sides);
        if (seconds)
            *seconds = std::chrono::duration<double>(Clock::now() - begin).count();
    }
