// Included in PeriodicPoisson::Impl. A single driver on each locality calls
// solve in the same order. No collective during periodic construction.
    // HPX returns each received value by copying a const reference.
    // Share the buffer across that copy and serialize only its elements.
    using Packet = hpx::serialization::serialize_buffer<double>;
    using Faces = std::array<Packet, 2>;
    c::channel_communicator channels;
    // HPX keeps a one-element channel per (source, tag) until teardown.
    // Folds, boundary broadcasts and symmetric faces have distinct slots.
    static constexpr size_t foldTag = 0, boundaryTag = 1, faceTag = 2;
    std::vector<hpx::future<void>> outgoing;
    std::vector<hpx::future<Packet>> incoming;

    void connect() {
        if (count <= 1 || channels)
            return;
        static size_t id = 0;
        auto const name = "/octoII/gravity/multigrid/" + std::to_string(++id) + "/";
        channels = c::create_channel_communicator(hpx::launch::sync, name.c_str(),
            c::num_sites_arg{size_t(count)}, c::this_site_arg{size_t(me)});
    }

    hpx::future<void> send(int peer, Packet data, c::tag_arg tag) {
        bytes += data.size() * sizeof(double);
        ++packets;
        return c::set(channels, c::that_site_arg(peer), std::move(data), tag);
    }

    hpx::future<Packet> receive(int peer, c::tag_arg tag) {
        return c::get<Packet>(channels, c::that_site_arg(peer), tag);
    }

    // Each directed edge occurs once. The maximum following each scalar
    // fold drains all links before reuse. An isolated moment fold finishes
    // at the broadcast root before the next residual vote.
    void chain(Write wire, auto const &fold) {
        c::tag_arg const tag(foldTag);
        int const active = levels.front().slabs.active;
        if (me >= active)
            return;
        if (me) {
            auto const data = receive(me - 1, tag).get();
            if (wire.size() != data.size())
                throw std::runtime_error("Incorrect Poisson fold size");
            std::copy_n(data.data(), data.size(), wire.data());
        }
        fold();
        if (me + 1 < active)
            send(me + 1, Packet(wire.data(), wire.size(), Packet::reference), tag).get();
    }

    // Reverse the ranks so the last active slab remains the root. Each
    // non-root sends once. Missing siblings need no padding or messages.
    // Source, destination and tag identify a link uniquely at every depth.
    void tree(Write wire, auto const &combine, auto const &pack) {
        c::tag_arg const tag(foldTag);
        int const active = levels.front().slabs.active;
        int const rank = active - 1 - me;
        if (rank < 0)
            return;
        for (int d = 1; d < active; d *= 2) {
            if (rank & d) {
                pack();
                send(me + d, Packet(wire.data(), wire.size(), Packet::reference), tag).get();
                return;
            }
            if (d <= me) {
                auto const data = receive(me - d, tag).get();
                if (wire.size() != data.size())
                    throw std::runtime_error("Incorrect Poisson tree packet");
                combine(Read(data.data(), data.size()));
            }
        }
    }

    // Store only actual intersections. Targets never overlap. Reuse the
    // future arrays, whose peak size is the fan-out of one transition.
    void plan(Level const &fine, Level &coarse) {
        for (int up = 0; up < 2; ++up) {
            size_t sends = 0, receives = 0;
            slices(fine, coarse, up, [&](int src, int dst, size_t from, size_t to, size_t size) {
                coarse.routes[up].push_back({src, dst, from, to, size});
                sends += dst != me;
                receives += src != me;
            });
            // Never allocate a future slot after launching a borrowed send.
            outgoing.reserve(sends);
            incoming.reserve(receives);
        }
    }

    void redistribute(Level &coarse, bool returning) {
        // Each nonempty intersection has exactly one reverse route. Its
        // down packet is consumed before the reply, and the reply before
        // the next descent, even for nested iteration and idle owners.
        // Distinct levels can be in flight together. Width is at least 2.
        c::tag_arg const tag(2 * size_t(coarse.slabs.n) + returning);
        auto const &routes = coarse.routes[returning];
        Read const source = returning ? Read(coarse.phi) : Read(scratch);
        Write const target = returning ? Write(scratch) : Write(coarse.rhs);
        // The source and target are distinct arrays. Keep the source
        // immutable through completion, including exceptional returns.
        std::exception_ptr failure;
        try {
            for (auto const &r : routes) {
                if (r.src != me)
                    incoming.push_back(receive(r.src, tag));
                else if (r.dst == me)
                    std::copy_n(source.data() + r.from, r.size, target.data() + r.to);
                else
                    outgoing.push_back(send(r.dst,
                        Packet(source.data() + r.from, r.size, Packet::reference), tag));
            }
            size_t next = 0;
            for (auto const &r : routes) {
                if (r.src == me)
                    continue;
                auto const data = incoming[next++].get();
                if (data.size() != r.size)
                    throw std::runtime_error("Incorrect distributed Poisson slice size");
                std::copy_n(data.data(), r.size, target.data() + r.to);
            }
            for (auto &sent : outgoing)
                sent.get();
        } catch (...) {
            failure = std::current_exception();
        }
        if (failure) {
            for (auto &sent : outgoing)
                if (sent.valid()) sent.wait();
            for (auto &pending : incoming)
                if (pending.valid()) pending.wait();
        }
        incoming.clear();
        outgoing.clear();
        if (failure) std::rethrow_exception(failure);
    }

    // Post the local get before sending to that peer. On each symmetric
    // link the reverse packet proves the remote get has been posted. With
    // our set complete too, the slot is empty before our next send. A
    // skipped level has no operations on that link at either endpoint.
    // Direction 0 is left. On a two-owner periodic ring send one packet,
    // left face first. For width two a single plane serves both ghosts.
    template <bool isolated>
    Faces exchangeFaces(Level const &level, size_t face, auto const &pack, auto const &interior) {
        c::tag_arg const tag(faceTag);
        int const active = level.slabs.active, planes = level.x.size();
        if (!planes)
            return Faces();
        bool const pair = !isolated && active == 2;
        size_t const size = pair && planes > 1 ? 2 * face : face;
        std::array<hpx::future<Packet>, 2> gets;
        std::array<hpx::future<void>, 2> sets;
        for (int d = 0; d < (pair ? 1 : 2); ++d) {
            // A clipped fine block may terminate on an interior owner.
            if constexpr (isolated) {
                if (d ? level.x.end == level.slabs.n : level.x.first == 0)
                    continue;
            }
            int peer = level.slabs.logical(me) + (d ? 1 : -1);
            if (peer < 0 || peer >= active) {
                if constexpr (isolated)
                    continue;
                peer = d ? 0 : active - 1;
            }
            peer = level.slabs.physical(peer);
            gets[d] = receive(peer, tag);
            Packet packet(size);
            pack(d ? planes - 1 : 0, Write(packet.data(), face));
            if (pair && planes > 1)
                pack(planes - 1, Write(packet.data() + face, face));
            sets[d] = send(peer, std::move(packet), tag);
        }
        interior();
        Faces result;
        bool valid = true;
        for (int d = 0; d < 2; ++d) {
            if (gets[d].valid()) {
                result[d] = gets[d].get();
                sets[d].get();
                valid &= result[d].size() == size;
            }
        }
        if (!valid)
            throw std::runtime_error("Incorrect distributed Poisson face size");
        return result;
    }

    template <bool isolated>
    void halos(Level &level, int color, auto const &interior) {
        int const m = level.slabs.n, active = level.slabs.active;
        auto const x = level.x;
        auto const plane = level.plane;
        if (active == 1) {
            if (!isolated && !me) {
                auto * const v = level.phi.data();
                std::copy_n(v + x.size() * plane, plane, v);
                std::copy_n(v + plane, plane, v + (x.size() + 1) * plane);
            }
            return;
        }
        auto const visit = [&](int i, auto const &apply) {
            for (int j = 0; j < m; ++j)
                for (int k = (x.first + i + j + color) & 1; k < m; k += 2)
                    apply(level.phi[level.at(i, j, k)]);
        };
        auto const pack = [&](int i, Write packet) {
            size_t p = 0;
            visit(i, [&](double v) { packet[p++] = v; });
        };
        auto const faces = exchangeFaces<isolated>(level, plane / 2, pack, interior);
        if (!x.size())
            return;
        bool const pair = !isolated && active == 2;
        for (int d = 0; d < 2; ++d) {
            auto const &data = faces[pair ? 0 : d];
            if (!data.size())
                continue;
            size_t p = pair && !d && x.size() > 1 ? plane / 2 : 0;
            visit(d ? x.size() : -1, [&](double &v) { v = data[p++]; });
        }
    }
