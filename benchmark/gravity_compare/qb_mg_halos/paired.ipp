// Adaptive CPU control only. A two-color sweep needs one exchange.
// A neighbor sends red values at depths zero and one. Its adjacent
// black values can then be reproduced without waiting for a second send.
    template <bool isolated>
    void paired(Level &level) {
        int const m = level.slabs.n, size = level.x.size();
        auto const plane = level.plane;
        auto &v = level.phi;
        auto const visit = [&](int i, int color, auto const &apply) {
            for (int j = 0; j < m; ++j)
                for (int k = (i + j + color) & 1; k < m; k += 2)
                    apply(j, k, level.at(i, j, k));
        };
        auto const update = [&](int i, int color) {
            visit(i, color, [&](int j, int k, size_t p) {
                v[p] = level.stencil<isolated>(i, j, k, p) * (1. / 6.);
            });
        };
        // Slabs and their first-plane indices are even. This control
        // only runs with >= 2 planes per active owner and > 2 owners.
        if (size) {
            update(0, 0);
            update(1, 0);
            if (size > 2) {
                update(size - 2, 0);
                update(size - 1, 0);
            }
        }
        bool const refresh = level.refresh;
        bool const sideSamples = isolated && !level.sides.empty();
        auto const pack = [&](int i, Packet &out) {
            auto const red = [&](int, int, size_t p) { out.push_back(v[p]); };
            visit(i, 0, red);
            visit(i ? i - 1 : 1, 0, red);
            if (refresh) {
                visit(i, 1, [&](int, int, size_t p) { out.push_back(level.rhs[p - plane]); });
                if (sideSamples)
                    for (int face = 0; face < 4; ++face)
                        for (int q = 0; q < m; ++q)
                            out.push_back(level.side(face, i, q, 0));
            }
        };
        auto const overlap = [&] {
            halo::Timer local(halo::other);
            for (int i = 2; i < size - 2; ++i)
                update(i, 0);
            for (int i = 1; i < size - 1; ++i)
                update(i, 1);
        };
        {
            halo::Timer messages(halo::faces, m);
            auto const extra = refresh ? plane / 2 + (sideSamples ? 4 * m : 0) : 0;
            auto const packets = exchangeFaces<isolated>(level, plane + extra, pack, overlap);
            level.refresh = false;
            for (int d = 0; d < 2; ++d) {
                auto const &in = packets[d];
                if (in.empty())
                    continue;
                auto &cache = level.black[d];
                if (refresh)
                    cache.assign(in.begin() + plane, in.end());
                int const i = d ? size : -1;
                size_t q = 0;
                visit(i, 0, [&](int, int, size_t p) { v[p] = in[q++]; });
                // Match Level::stencil including transverse sides and
                // the center value before black is overwritten.
                halo::Timer replay(halo::redundant, m);
                q = 0;
                visit(i, 1, [&](int j, int k, size_t p) {
                    auto const side = [&](int face, int u) {
                        return sideSamples ? cache[plane / 2 + face * m + u] : level.reflection * v[p];
                    };
                    double const across = in[plane / 2 + q];
                    double const dx = d ? v[p - plane] + across : across + v[p + plane];
                    double dy, dz;
                    if constexpr (isolated) {
                        dy = (j ? v[p - m] : side(0, k)) + (j + 1 < m ? v[p + m] : side(1, k));
                        dz = (k ? v[p - 1] : side(2, j)) + (k + 1 < m ? v[p + 1] : side(3, j));
                    } else {
                        dy = v[level.at(i, j - 1, k)] + v[level.at(i, j + 1, k)];
                        dz = v[level.at(i, j, k - 1)] + v[level.at(i, j, k + 1)];
                    }
                    v[p] = (cache[q++] + ((dx + dy) + dz)) * (1. / 6.);
                });
            }
        }
        if (size) {
            update(0, 1);
            update(size - 1, 1);
            if constexpr (isolated)
                level.reflect();
        }
    }
