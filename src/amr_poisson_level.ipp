// Included in amr_poisson.cpp. Plane numbering is local to a level.
struct Level {
    struct Route {
        int src, dst;
        size_t from, to, size;
    };
    // Routes to this coarse owner and back to the next finer grid.
    std::array<std::vector<Route>, 2> routes;
    Slabs slabs;
    Range x;
    size_t plane;
    std::vector<double> phi, rhs;
    // Only the isolated finest mesh stores transverse face samples.
    std::vector<double> sides;
    double reflection = 0.;

    Level(Slabs layout, int me, bool host = true)
      : slabs(layout)
      , x(slabs.range(me))
      , plane(size_t(slabs.n) * slabs.n)
      , phi(host && x.size() ? (x.size() + 2) * plane : 0)
      , rhs(host ? x.size() * plane : 0) {}

    int localPlane(int i, bool ghosts) const {
        int const mask = slabs.n - 1;
        int const offset = ((i & mask) - x.first) & mask;
        if (offset < x.size()) {
            return offset;
        }
        if (ghosts && x.size()) {
            if (offset == mask) {
                return -1;
            }
            if (offset == x.size()) {
                return offset;
            }
        }
        throw std::out_of_range("Poisson plane outside the local slab");
    }

    // i is local, with ghost planes at -1 and x.size(). The two remaining
    // axes are contiguous periodic rows, including on the coarsest grid.
    size_t at(int i, int j, int k) const {
        int const mask = slabs.n - 1;
        return size_t(i + 1) * plane + size_t(j & mask) * slabs.n + (k & mask);
    }

    double side(int face, int i, int offset, size_t p) const {
        if (sides.empty())
            return reflection * phi[p];
        return sides[(size_t(face) * x.size() + i) * slabs.n + offset];
    }

    // Coarse correction vanishes at the original finest ghost centers.
    // Set x before interpolating the y and z edge and corner corrections.
    void reflect() {
        if (!reflection || !x.size())
            return;
        auto const fill = [&](int i, int adjacent) {
            auto *dst = phi.data() + at(i, 0, 0);
            auto const *src = phi.data() + at(adjacent, 0, 0);
            for (size_t p = 0; p < plane; ++p)
                dst[p] = reflection * src[p];
        };
        if (!x.first)
            fill(-1, 0);
        if (x.end == slabs.n)
            fill(x.size(), x.size() - 1);
    }

    template <bool isolated>
    double stencil(int i, int j, int k, size_t p) const {
        auto const dx = phi[p - plane] + phi[p + plane];
        if constexpr (isolated) {
            int const n = slabs.n;
            double const dy = (j ? phi[p - n] : side(0, i, k, p)) +
                (j + 1 < n ? phi[p + n] : side(1, i, k, p));
            double const dz = (k ? phi[p - 1] : side(2, i, j, p)) +
                (k + 1 < n ? phi[p + 1] : side(3, i, j, p));
            return rhs[p - plane] + ((dx + dy) + dz);
        }
        auto const dy = phi[at(i, j - 1, k)] + phi[at(i, j + 1, k)];
        auto const dz = phi[at(i, j, k - 1)] + phi[at(i, j, k + 1)];
        return rhs[p - plane] + ((dx + dy) + dz);
    }

    // One pass serves both restriction and the final residual check.
    // The sum may continue a preceding slab's serial floating-point fold.
    template <bool isolated>
    double residual(Write coarse = {}, double sum = 0.) const {
        int const n = slabs.n;
        size_t out = 0;
        for (int i = 0; i < x.size(); i += 2) {
            for (int j = 0; j < n; j += 2) {
                for (int k = 0; k < n; k += 2) {
                    double block = 0;
                    for (int a = i; a < std::min(i + 2, x.size()); ++a) {
                        for (int b = j; b < j + 2; ++b) {
                            for (int c = k; c < k + 2; ++c) {
                                auto const p = at(a, b, c);
                                double const defect = stencil<isolated>(a, b, c, p) - 6 * phi[p];
                                if (coarse.empty()) {
                                    sum += defect * defect;
                                } else {
                                    block += defect;
                                }
                            }
                        }
                    }
                    if (!coarse.empty()) {
                        coarse[out++] = 0.5 * block;
                    }
                }
            }
        }
        return sum;
    }

    template <bool isolated>
    void prolong(Read v, double factor) {
        int const n = slabs.n, m = n / 2;
        // The coarse slice includes one ghost on either side. Correct
        // the fine ghosts too, avoiding another boundary exchange before
        // the first post-sweep. Idle owners have no ghost storage.
        if (!x.size()) {
            return;
        }
        int const begin = isolated && !x.first ? 0 : -1;
        int const end = x.size() + int(!isolated || x.end < n);
        for (int i = begin; i < end; ++i) {
            int const a = (i + 2) / 2;
            int const b = (i & 1) ? a + 1 : a - 1;
            for (int j = 0; j < n; ++j) {
                int const c = j / 2;
                int const d = c + ((j & 1) ? 1 : -1);
                auto const xy = [&](int k) {
                    auto const get = [&](int u, int w) {
                        if constexpr (isolated) {
                            auto value = v[(size_t(u) * m + std::clamp(w, 0, m - 1)) * m +
                                std::clamp(k, 0, m - 1)];
                            if (w < 0 || w >= m)
                                value *= factor;
                            if (k < 0 || k >= m)
                                value *= factor;
                            return value;
                        }
                        return v[(size_t(u) * m + (w & (m - 1))) * m + (k & (m - 1))];
                    };
                    return (9 * get(a, c) + 3 * (get(b, c) + get(a, d)) + get(b, d)) * (1. / 64);
                };
                double left = xy(-1), middle = xy(0);
                auto p = at(i, j, 0);
                for (int k = 0; k < m; ++k) {
                    double const right = xy(k + 1);
                    phi[p++] += 3 * middle + left;
                    phi[p++] += 3 * middle + right;
                    left = middle;
                    middle = right;
                }
            }
        }
        if constexpr (isolated)
            reflect();
    }
};
