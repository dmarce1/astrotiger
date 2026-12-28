// Benchmark-only control. Keep the periodic half-plane packing, including
// two faces per packet for two owners. Every site advances the same tag.
    Buffers periodicDirect(Buffers &&out, auto const &interior) {
        using Packet = std::vector<double>;
        c::tag_arg const tag(++sequence);
        std::array<hpx::future<Packet>, 2> incoming;
        std::array<hpx::future<void>, 2> outgoing;
        std::array<int, 2> ranks;
        int used = 0;
        for (int peer = 0; peer < count; ++peer) {
            if (out[peer].empty())
                continue;
            int const slot = used++;
            ranks.at(slot) = peer;
            incoming[slot] = c::get<Packet>(channels, c::that_site_arg(peer), tag);
            outgoing[slot] = c::set(channels, c::that_site_arg(peer), std::move(out[peer]), tag);
        }
        interior();
        for (int i = 0; i < used; ++i) {
            out[ranks[i]] = incoming[i].get();
            outgoing[i].get();
        }
        return std::move(out);
    }
