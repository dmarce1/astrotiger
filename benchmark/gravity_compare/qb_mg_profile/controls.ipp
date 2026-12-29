// Benchmark-only, restricted to power-of-two active counts. The rightmost
// owner still provides the result to the existing maximum or broadcast.
// Every participating sender emits one packet, just as in the chain.
    void tree(Write wire, auto const &combine) {
        int const active = levels.front().slabs.active;
        bool participating = me < active;
        for (int d = 1; d < active; d *= 2) {
            c::tag_arg const tag(++sequence);
            if (!participating)
                continue;
            if ((me + 1) & d) {
                send(me + d, Packet(wire.begin(), wire.end()), tag).get();
                participating = false;
            } else {
                auto const data = receive(me - d, tag).get();
                if (wire.size() != data.size())
                    throw std::runtime_error("Incorrect tree packet");
                combine(data);
            }
        }
    }

    template <typename T>
    void pairwise(T &sum, Write wire) {
        // Match the production packet size. In particular, keep the
        // exponent separate so a long double partial sum is not narrowed.
        auto const pack = [&] {
            if constexpr (std::is_same_v<T, double>) {
                wire.front() = sum;
            } else {
                int exponent;
                T f = std::frexp(sum, &exponent);
                for (auto &part : wire.first(wire.size() - 1)) {
                    part = double(f);
                    f -= part;
                }
                wire.back() = exponent;
            }
        };
        pack();
        mg::Timer timer(mg::scalarLink);
        tree(wire, [&](Read data) {
            if constexpr (std::is_same_v<T, double>) {
                sum += data.front();
            } else {
                T other = 0;
                for (auto x : data.first(data.size() - 1))
                    other += x;
                sum += std::ldexp(other, int(data.back()));
            }
            pack();
        });
    }

    std::array<double, 4> maximum(std::array<double, 4> values) {
        mg::Timer timer(mg::vote);
        if (mg::enabled)
            ++mg::sample.maxima;
        return amr::distributed::maximum(values);
    }
