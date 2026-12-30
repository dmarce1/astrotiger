// Admissibility at flux nodes, the CFL step and the slope limiter.
// Included inside namespace amr by amr_mhd.cpp.

template <int D, int N>
template <typename Visit>
void MHD<D, N>::visitFluxNodes(int active, Visit const &visit, bool tracesOnly) const {
    if (!tracesOnly) {
        forPatches(size(), [&](int p) {
            if (active < 0 || region(p).level == active) {
                for (int c = 0; c < region(p).box.volume(); ++c) {
                    visit(Cell{p, c}, nodes({p, c}));
                }
            }
        });
    }

    // The fine traces already use native Lobatto nodes. On the coarse
    // side the Riemann solver also samples between the native nodes.
    for (auto const &f : plan_.interfaces) {
        if (f.half < 0)
            continue;
        bool const left = region(f.left.patch).level < region(f.right.patch).level;
        Cell const coarse = left ? f.left : f.right;
        if (active < 0 || region(coarse.patch).level == active)
            visit(coarse, trace(coarse, f.axis, left ? 1 : -1, f.half));
    }
}

template <int D, int N>
void MHD<D, N>::checkNodes(int active, int tick, int donorBit) {
    if (weno_) {
        // Finish the positivity check before any finer reconstruction
        // samples a child average from that coarse polynomial.
        if (active < 0) {
            for (int level = 0; level <= levels_; ++level)
                checkNodes(level, tick);
            return;
        }
        reconstruct(active, tick);
    }
    // Temporary CT traces also touch neighbors whose interiors are on a
    // different clock. Keep limiting their WENO polynomials, but only a
    // cell supplying this stage's flux may veto the step.
    auto const required = [&](Cell c) {
        return !donorBit || (local_.mask[c.patch][c.index] & donorBit);
    };
    auto const checkPhysical = [&]<size_t count>(Cell c, Values<count> const &values) {
        if (!required(c))
            return;
        cell_simd::forEachPack<double, count>([&]<typename V>(size_t q) {
            if (!simd_detail::loadNode<Node<V>>(values, q).sanityCheck())
                throw BadState{};
        });
    };
    std::atomic<bool> limited{false};
    visitFluxNodes(active, [&]<size_t count>(Cell cell, Values<count> const &values) {
        auto &fields = u_[cell.patch];
        State mean;
        for (int f = 0; f < F; ++f)
            mean[f] = fields[f][0][cell.index];
        if (!mean.sanityCheck()) {
            if (required(cell))
                throw BadState{};
            return;
        }
        double theta = 1;
        bool safe = true;
        auto const check = [&]<typename V>(size_t q) {
            if (!safe)
                return;
            auto const trial = simd_detail::loadNode<Node<V>>(values, q);
            Node<V> anchor;
            for (int f = 0; f < F; ++f)
                anchor[f] = mean[f];
            auto const good = trial.interior(anchor);
            if (std::experimental::all_of(good))
                return;
            // A cold CT cell can support its mean field but not the local
            // magnetic energy. Only troubled nodes need a modified anchor.
            if (ct_)
                for (int d = 0; d < D; ++d)
                    std::experimental::where(!good, anchor[5 + d]) = trial[5 + d];
            // The limited bilinear potential gives an affine curl. Keep
            // the linear part of its magnetic energy in the anchor, so
            // only |B - mean(B)|^2 / 2 is taken from the gas. In a cold
            // cell a constant total energy can fail even at zero slope.
            if (ct_ && limited_)
                for (int d = 0; d < D; ++d)
                    anchor[4] += mean[5 + d] * (anchor[5 + d] - mean[5 + d]);
            if (!anchor.sanityCheck()) {
                safe = false;
                return;
            }
            auto const scale = findPositivityPreservingTheta(anchor, trial);
            if constexpr (std::experimental::is_simd_v<V>)
                theta = std::min(theta, hmin(scale));
            else
                theta = std::min(theta, scale);
        };
        // One troubled node otherwise forces every lane through 24 bisections.
        if (D == 2 && N == 2 && limited_) {
            for (size_t q = 0; q < count && safe; ++q)
                check.template operator()<double>(q);
        } else {
            cell_simd::forEachPack<double, count>(check);
        }
        if (!safe) {
            // Rescaling toward an unsafe anchor is invalid even at another node.
            checkPhysical(cell, values);
            return;
        }
        if (theta < 1) {
            limited.store(true, std::memory_order_relaxed);
            for (int f = 0; f < F; ++f)
                if (!staggered(f))
                    for (int m = 1; m < M; ++m)
                        fields[f][m][cell.index] *= theta;
            if (ct_ && limited_)
                for (int m = 1; m < M; ++m)
                    for (int d = 0; d < D; ++d)
                        fields[4][m][cell.index] +=
                            (1 - theta) * mean[5 + d] * fields[5 + d][m][cell.index];
        }
    });
    // With a fixed curl, a later reduction toward the mean need not
    // preserve positivity at a previously checked node.
    if (limited.load(std::memory_order_relaxed) && ct_)
        visitFluxNodes(active, checkPhysical);
}

template <int D, int N>
double MHD<D, N>::timeStep(Workspace &work) {
    Position speed{};
    double dx = 1;
    for (int p = 0; p < int(size()); ++p)
        dx = std::min(dx, h(p));
    bool tracesOnly = false;
    bool complete = false;
#ifdef OCTOII_CUDA
    tracesOnly = deviceTerms(work, -1, -1, &speed);
    complete = tracesOnly && work.staged;
    if (!tracesOnly)
        speed = {};
#endif
    // Only the streaming path leaves hanging traces for the host.
    std::vector<Position> speeds(tracesOnly ? 0 : size());
    auto const visit = [&]<size_t count>(Cell c, Values<count> const &values) {
        auto &local = tracesOnly ? speed : speeds[c.patch];
        cell_simd::forEachPack<double, count>([&]<typename V>(size_t q) {
            using std::max;
            auto const u = simd_detail::loadNode<Node<V>>(values, q);
            auto const pressure = u.getPressure();
            for (int d = 0; d < D; ++d) {
                auto const waves = u.eigenvalues(d, pressure);
                auto const bound = max(waves.upper(), -waves.lower());
                if constexpr (std::experimental::is_simd_v<V>)
                    local[d] = max(local[d], hmax(bound));
                else
                    local[d] = max(local[d], bound);
            }
        });
    };
    if (!complete)
        visitFluxNodes(-1, visit, tracesOnly);
    for (auto const &patch : speeds) {
        for (int d = 0; d < D; ++d) {
            speed[d] = std::max(speed[d], patch[d]);
        }
    }
    ch_ = ct_ ? 0 : std::ranges::max(speed);
    double rate = State::kDamping * ch_;
    for (double s : speed)
        rate += (2 * N - 1) * std::max(s, ch_);
    // A parabolic rate on the finest mesh. Each DG derivative costs
    // O(N^2/h), including the penalty times the endpoint lift.
    if (diffusivity_) {
        constexpr int scale = 4 * D * N * N * N * N;
        if (diffusivity_ > std::numeric_limits<double>::max() * (dx / scale))
            throw std::invalid_argument("Magnetic diffusivity exceeds the time step range");
        rate += scale * diffusivity_ / dx;
    }
    return dx / rate;
}

// Restrict only the zeroth mode. Same-level reads of neighbor slopes
// would race a concurrent limiter or reconstruction on that neighbor.
template <int D, int N>
auto MHD<D, N>::neighborMean(int level, Point x, int tick) const -> State {
    Cell const t = plan_.locate(layout_, level, x);
    State avg{};
    if (region(t.patch).level > level) {
        int const children = refinementPower(D);
        for (int child = 0; child < children; ++child) {
            auto const fine = neighborMean(level + 1, childPoint(x, child), tick);
            for (int f = 0; f < F; ++f) {
                avg[f] += fine[f] / children;
            }
        }
        return avg;
    }
    double const s = tick ? double(tick % ticks(t.patch)) / ticks(t.patch) : 0;
    if (weno_ && region(t.patch).level < level) {
        // The coarse donor is already reconstructed. A waiting ADER
        // predictor supplies its polynomial at the start of the fine step.
        for (int f = 0; f < F; ++f) {
            if (staggered(f))
                continue;
            auto a = fieldModes(t, f, s);
            for (int l = region(t.patch).level + 1; l <= level; ++l) {
                auto y = x;
                int const scale = refinementPower(level - l);
                for (auto &i : y)
                    i /= scale;
                a = prolong<D, N>(a, childIndex(y));
            }
            avg[f] = a[0];
        }
        return avg;
    }
    for (int f = 0; f < F; ++f) {
        avg[f] = u_[t.patch][f][0][t.index];
        if (s != 0 && !staggered(f)) {
            avg[f] += increment(t, f, 0, s);
        }
    }
    return avg;
}

template <int D, int N>
void MHD<D, N>::bilinearPotential(Potential &a) {
    for (int i : {0, N}) {
        a[Basis::index(0, 1, i, 1)] =
            0.5 * (a[Basis::index(0, 1, i, 0)] + a[Basis::index(0, 1, i, N)]);
        a[Basis::index(0, 1, 1, i)] =
            0.5 * (a[Basis::index(0, 1, 0, i)] + a[Basis::index(0, 1, N, i)]);
    }
    a[Basis::index(0, 1, 1, 1)] =
        0.5 * (a[Basis::index(0, 1, 0, 1)] + a[Basis::index(0, 1, N, 1)]);
}

template <int D, int N>
void MHD<D, N>::limit(int active, int tick) {
    // P1 vortex runs. Bound the fluid slopes by neighboring averages.
    // CWENO replaces the fluid limiter but keeps the limited CT potential.
    using Table = DgModeTable<double, D, N, Degree::total>;
    if (!weno_) forPatches(size(), [&](int p) {
        if (active >= 0 && region(p).level != active)
            return;
        auto const &[level, box] = region(p);
        int const n = width_ * refinementPower(level);
        forEach(box, [&](Point const &x) {
            int const c = box.flatten(x);
            for (int d = 0; d < D; ++d) {
                auto neighbor = [&](int sign) {
                    Point y = x;
                    y[d] = (y[d] + n + sign) % n;
                    return neighborMean(level, y, tick);
                };
                auto const left = neighbor(-1), right = neighbor(1);
                for (int f = 0; f < F; ++f)
                    if (!staggered(f)) {
                        auto &field = u_[p][f];
                        double const center = field[0][c];
                        auto &s = field[Table::pairs[d][0].high][c];
                        double const sign = std::copysign(1., s);
                        s = sign *
                            std::max(0.,
                                std::min({std::abs(s), 0.5 * sign * (center - left[f]),
                                    0.5 * sign * (right[f] - center)}));
                    }
            }
        });
    });
    if constexpr (D == 2 && N == 2) {
        if (!ct_)
            return;
        // Bilinear potential keeps all four edge flux integrals while
        // removing oscillatory magnetic slopes on the shock-limited path.
        forPatches(size(), [&](int p) {
            if (active < 0 || region(p).level == active) {
                for (auto &a : a_[p]) {
                    bilinearPotential(a);
                }
            }
        });
        synchronize(a_, TraceAction::potential, active);
        projectMagnetic(active);
    }
}
