// Included in PeriodicPoisson::Impl. One exchange updates both colors.
// All participating slabs begin on an even plane and own at least two.
    template <bool isolated>
    void pairedSweep(Level &level) {
        int const m = level.slabs.n, half = m / 2, size = level.x.size();
        auto const plane = level.plane;
        auto &v = level.phi;
        if (size)
            level.relax<isolated>(size > 2 ? -2 : 0, 2, 0);
        bool const refresh = level.refresh;
        bool const sideSamples = isolated && !level.sides.empty();
        auto const extra = refresh ? plane / 2 + (sideSamples ? 4 * m : 0) : 0;
        auto const pack = [&](int i, Packet &out) {
            // The second plane has opposite parity. Keep both half-planes
            // contiguous and preserve the color order on the wire.
            out.resize(plane + extra);
            auto const fill = [&](int, int begin, int end) {
                auto const *face = v.data() + level.at(i, begin, 0);
                auto const *next = i ? face - plane : face + plane;
                auto const *rhs = level.rhs.data() + size_t(i) * plane + size_t(begin) * m;
                for (int j = begin; j < end; ++j) {
                    int const red = (i + j) & 1;
                    auto *row = out.data() + size_t(j) * half;
                    for (int r = 0; r < half; ++r) {
                        row[r] = face[2 * r + red];
                        row[plane / 2 + r] = next[2 * r + (1 - red)];
                    }
                    if (refresh)
                        for (int r = 0; r < half; ++r)
                            row[plane + r] = rhs[2 * r + (1 - red)];
                    face += m;
                    next += m;
                    rhs += m;
                }
            };
            if (parallelFaces && m >= 256)
                level.rows(1, fill);
            else
                fill(0, 0, m);
            if (refresh && sideSamples)
                for (int f = 0; f < 4; ++f)
                    std::copy_n(level.sides.data() + (size_t(f) * size + i) * m, m,
                        out.data() + plane + plane / 2 + f * m);
        };
        auto const overlap = [&] {
            level.relax<isolated>(2, size - 2, 0);
            level.relax<isolated>(1, size - 1, 1);
        };
        auto const packets = exchangeFaces<isolated>(level, plane + extra, pack, overlap);
        level.refresh = false;
        if (!size)
            return;
        if (refresh)
            for (int d = 0; d < 2; ++d)
                if (!packets[d].empty())
                    level.black[d].assign(packets[d].begin() + plane, packets[d].end());

        // Reconstruct black directly from packed red neighbors while
        // restoring each red value once. No row reads another row's
        // ghost writes. An isolated reflection uses the old black center.
        auto const reconstruct = [&](int d, int begin, int end) {
            if (packets[d].empty())
                return;
            int const i = d ? size : -1;
            auto const *in = packets[d].data();
            auto const *cache = level.black[d].data();
            auto *ghost = v.data() + level.at(i, 0, 0);
            auto const *inner = d ? ghost - plane : ghost + plane;
            for (int j = begin; j < end; ++j) {
                auto const q = size_t(j) * half;
                auto const *row = in + q;
                auto const *lower = in + size_t((j - 1) & (m - 1)) * half;
                auto const *upper = in + size_t((j + 1) & (m - 1)) * half;
                int const black = (i + j + 1) & 1;
                for (int r = 0; r < half; ++r) {
                    int const k = 2 * r + black;
                    size_t const p = size_t(j) * m + k;
                    double const across = row[plane / 2 + r];
                    double const dx = d ? inner[p] + across : across + inner[p];
                    int const left = (r + black - 1) & (half - 1);
                    int const right = (r + black) & (half - 1);
                    double dy, dz;
                    if constexpr (isolated) {
                        auto const side = [&](int f, int u) {
                            return sideSamples ? cache[plane / 2 + f * m + u] :
                                level.reflection * ghost[p];
                        };
                        dy = (j ? lower[r] : side(0, k)) + (j + 1 < m ? upper[r] : side(1, k));
                        dz = (k ? row[left] : side(2, j)) + (k + 1 < m ? row[right] : side(3, j));
                    } else {
                        dy = lower[r] + upper[r];
                        dz = row[left] + row[right];
                    }
                    ghost[p ^ 1] = row[r];
                    ghost[p] = level.update(ghost[p], cache[q + r] + ((dx + dy) + dz));
                }
            }
        };
        // Only red values enter a black update. Each face chunk reads
        // exactly the ghost rows it has just produced, even on two planes.
        level.rows(2, [&](int d, int begin, int end) {
            reconstruct(d, begin, end);
            if (parallelFaces)
                level.relaxRows<isolated>(d ? size - 1 : 0, begin, end, 1);
        });
        if (!parallelFaces)
            level.relax<isolated>(-1, 1, 1);
        if constexpr (isolated)
            level.reflect();
    }
