// Included after PoissonHierarchy. The fine block occupies the
// central half of each base axis. FAC residual restriction and correction
// follow Martin & Cartwright (1996), sections 3-4, with a conservative
// cell-average flux at the 2:1 interfaces (benchmark/amr_composite_gravity).
struct CompositePoisson::Impl : PoissonHierarchy {
    Level base, inner;
    bool const refined;

    Impl(int width, double length, double g, int order, bool mixed)
      : PoissonHierarchy(width, length, g, 0, false, gravity::Method::multigrid)
      , base(levels.front().slabs, me, mixed)
      , inner(levels.front().slabs, me, false)
      , refined(mixed) {
        if (width < 8)
            throw std::invalid_argument("Composite gravity requires width >= 8");
        openBoundary(order);
        auto const cut = [&](int i) { return std::clamp(2 * i - n / 2, 0, n); };
        inner.x = mixed ? Range{cut(base.x.first), cut(base.x.end)} : Range{0, 0};
        auto const planes = inner.x.size();
        if (planes) {
            inner.phi.resize((planes + 2) * inner.plane);
            inner.rhs.resize(planes * inner.plane);
            inner.sides.resize(size_t(4) * planes * n);
        }
        if (mixed)
            base.sides.swap(levels.front().sides);
    }

    Level &physical() { return refined ? base : levels.front(); }

    // Reconstruct the mean on the coarse half-face footprint. Central
    // slopes and the cross term cancel exactly in the mean of four.
    // F0,F1 are the first and second fine cells along the inward normal.
    // Setting the ghost to (3 F0 - F1 + 2 C)/4 gives the flux
    // (F0 + F1 - 2 C)/(4 h). Its area average is (avg8 F - C_parent)/H,
    // precisely the base stencil with the covered slot filled by avg8 F.
    // The same ghosts enter the smoother, defect and force.
    void interface() {
        int const planes = inner.x.size();
        if (!planes) return;
        for (int d = 0; d < 3; ++d) {
            int const u = d ? 0 : 1, v = d == 2 ? 1 : 2;
            for (int side = 0; side < 2; ++side) {
                if (!d && (side ? inner.x.end != n : inner.x.first != 0))
                    continue;
                int const first = d ? inner.x.first : 0, last = d ? inner.x.end : n;
                for (int a = first; a < last; a += 2) {
                    for (int b = 0; b < n; b += 2) {
                        std::array<int, 3> c;
                        c[d] = side ? 3 * n / 4 : n / 4 - 1;
                        c[u] = n / 4 + a / 2;
                        c[v] = n / 4 + b / 2;
                        auto const at = [&](int i, int j) {
                            auto x = c;
                            x[u] += i;
                            x[v] += j;
                            return base.phi[base.at(x[0] - base.x.first, x[1], x[2])];
                        };
                        double const center = at(0, 0);
                        double const du = (at(1, 0) - at(-1, 0)) * .125;
                        double const dv = (at(0, 1) - at(0, -1)) * .125;
                        double const cross = ((at(1, 1) - at(1, -1)) -
                            (at(-1, 1) - at(-1, -1))) / 64;
                        for (int i = 0; i < 2; ++i) {
                            for (int j = 0; j < 2; ++j) {
                                double const trace = center + (i ? du : -du) +
                                    (j ? dv : -dv) + (i == j ? cross : -cross);
                                std::array<int, 3> x;
                                x[d] = side ? n - 1 : 0;
                                x[u] = a + i;
                                x[v] = b + j;
                                x[0] -= inner.x.first;
                                auto const read = [&] { return inner.phi[inner.at(x[0], x[1], x[2])]; };
                                double const adjacent = read();
                                x[d] += side ? -1 : 1;
                                double const ghost = .25 * (3 * adjacent - read() + 2 * trace);
                                if (d == 0)
                                    inner.phi[inner.at(side ? planes : -1, a + i, b + j)] = ghost;
                                else
                                    inner.sides[(size_t(2 * (d - 1) + side) * planes +
                                        a + i - first) * n + b + j] = ghost;
                            }
                        }
                    }
                }
            }
        }
    }

    void relaxInner() {
        if (!inner.x.size()) return;
        interface();
        for (int color = 0; color < 2; ++color) {
            inner.relax<true>(0, inner.x.size(), color);
            halos<true>(inner, color, [] {});
        }
    }

    // Keep the physical halo current while forming the restricted fine
    // defects. Two neighboring base slabs always exchange symmetrically.
    double restrictDefect() {
        auto &correction = levels.front();
        int const start = n / 4, end = n - start;
        for (int i = 0; i < inner.x.size(); i += 2) {
            for (int j = 0; j < n; j += 2) {
                for (int k = 0; k < n; k += 2) {
                    auto const p = inner.at(i, j, k);
                    auto const pair = [&](size_t s) {
                        return inner.phi[s] + inner.phi[s + 1] + inner.phi[s + n] + inner.phi[s + n + 1];
                    };
                    base.phi[base.at(start + (inner.x.first+i)/2 - base.x.first,
                        start+j/2, start+k/2)] = .125 * (pair(p) + pair(p + inner.plane));
                }
            }
        }
        double sum = 0;
        auto const restrictFine = [&] {
            interface();
            for (int i = 0; i < inner.x.size(); i += 2) {
                for (int j = 0; j < n; j += 2) {
                    for (int k = 0; k < n; k += 2) {
                        double block = 0;
                        for (int x = i; x < i + 2; ++x)
                            for (int y = j; y < j + 2; ++y)
                                for (int z = k; z < k + 2; ++z) {
                                    auto const p = inner.at(x, y, z);
                                    double const r = inner.stencil<true>(x, y, z, p) - 6 * inner.phi[p];
                                    block += r;
                                    sum += r * r;
                                }
                        auto const p = base.at(start + (inner.x.first+i)/2 - base.x.first,
                            start+j/2, start+k/2);
                        correction.rhs[p - base.plane] = .5 * block;
                    }
                }
            }
            // h^3/H^3 * (H^2/h^2)^2 for the physical squared norm.
            sum *= 2;
        };
        auto const pack = [&](int i, Write packet) {
            std::copy_n(base.phi.data() + base.at(i, 0, 0), base.plane, packet.data());
        };
        if (base.slabs.active > 1) {
            auto const faces = exchangeFaces<true>(base, base.plane, pack, restrictFine);
            for (int d = 0; d < 2; ++d) {
                if (faces[d].size())
                    std::copy_n(faces[d].data(), base.plane,
                        base.phi.data() + base.at(d ? base.x.size() : -1, 0, 0));
            }
        } else {
            restrictFine();
        }
        for (int i = 0; i < base.x.size(); ++i) {
            bool const intersects = base.x.first + i >= start && base.x.first + i < end;
            for (int j = 0; j < n; ++j) {
                auto const row = [&](int lo, int hi) {
                    for (int k = lo; k < hi; ++k) {
                        auto const p = base.at(i, j, k);
                        double const r = base.stencil<true>(i, j, k, p) - 6 * base.phi[p];
                        correction.rhs[p - base.plane] = r;
                        sum += r * r;
                    }
                };
                if (intersects && j >= start && j < end) {
                    row(0, start);
                    row(end, n);
                } else {
                    row(0, n);
                }
            }
        }
        return sum;
    }

    // Include internal fine halo planes in the trilinear correction. One
    // base ghost on each side covers all the required stencils.
    void correct() {
        auto const &c = levels.front();
        for (size_t p = 0; p < base.phi.size(); ++p)
            base.phi[p] += c.phi[p];
        if (!inner.x.size()) return;
        auto const neighbor = [](int p, int t) { return p + ((t & 1) ? 1 : -1); };
        for (int i = -1; i <= inner.x.size(); ++i) {
            int const a = n/4 + (inner.x.first + i + 2)/2 - 1 - base.x.first;
            int const b = neighbor(a, i);
            for (int j = 0; j < n; ++j) {
                int const u = n/4 + j/2, v = neighbor(u, j);
                auto const row = [&](int z) {
                    return 3 * (3 * c.phi[c.at(a, u, z)] + c.phi[c.at(b, u, z)]) +
                        (3 * c.phi[c.at(a, v, z)] + c.phi[c.at(b, v, z)]);
                };
                for (int k = 0; k < n; k += 2) {
                    int const z = n/4 + k/2;
                    auto const mid = 3 * row(z);
                    auto const p = inner.at(i, j, k);
                    inner.phi[p] += (mid + row(z - 1)) / 64;
                    inner.phi[p + 1] += (mid + row(z + 1)) / 64;
                }
            }
        }
    }

    double composite(Result &report) {
        if (!refined)
            return solve<true>(report);
        OCTOII_APEX_PHASE(profile, "gravity.composite_multigrid");
        if (!coarseLimit) configure<true>();
        connect();
        packets = bytes = 0;
        double peak = 0;
        for (auto *level : {&base, &inner}) {
            std::fill(level->phi.begin(), level->phi.end(), 0.);
            for (double x : level->rhs)
                peak = std::isfinite(x) ? std::max(peak, std::abs(x)) :
                    std::numeric_limits<double>::infinity();
        }
        peak = maximum({peak, 0, 0, 0})[0];
        if (!std::isfinite(peak))
            throw std::invalid_argument("Nonfinite composite Poisson source");
        int exponent;
        std::frexp(peak, &exponent);
        double const scale = std::ldexp(-1., std::clamp(-exponent, -1022, 1023));
        double const norm = std::sqrt(reduceScalar<double>([&](double sum) {
            for (double &x : base.rhs) {
                x *= scale;
                sum += x * x;
            }
            for (double &x : inner.rhs) {
                x *= .25 * scale;
                sum += 2 * x * x;
            }
            return sum;
        }));
        auto &c = levels.front();
        std::swap(c, base);
        boundaries(norm, nullptr, &inner);
        std::swap(c, base);
        auto const account = [&](int steps) {
            report.poissonBytes += bytes;
            report.gravityBytes += bytes;
            report.poissonPackets += packets;
            report.gravityPackets += packets;
            report.poissonCells += base.rhs.size() + inner.rhs.size() - inner.rhs.size()/8;
            report.poissonCycles += steps;
        };
        if (!norm) {
            std::fill(inner.sides.begin(), inner.sides.end(), 0.);
            account(0);
            return 0;
        }
        if (levels.size() == 1) {
            prepareCoarse();
            for (auto &level : levels) {
                level.reflection = double(level.slabs.n - n) / (level.slabs.n + n);
                level.workers = patchWorkers();
                level.weighted = weighted && level.slabs.n >= 16;
            }
            inner.workers = c.workers;
        }

        // Test the true physical defect, reusing its restriction for the
        // next base V-cycle. No additional fine halo or residual pass.
        relaxInner();
        restrictDefect();
        for (int step = 1; step <= 50; ++step) {
            std::fill(c.phi.begin(), c.phi.end(), 0.);
            c.refresh = true;
            cycle<true>(0);
            correct();
            relaxInner();
            relaxInner();
            double const local = restrictDefect();
            double const error = std::sqrt(reduceScalar<double>(
                [&](double sum) { return sum + local; }));
            if (error <= 1.e-11 * norm) {
                // Both fields share potential units. The fine equation
                // included its 1/4 factor during normalization.
                std::swap(c, base);
                restore<true>(scale);
                std::swap(c, base);
                bool const coarseWide = wide;
                std::swap(c, inner);
                restore<true>(scale);
                std::swap(c, inner);
                wide = wide || coarseWide || gravity::detail::needsWideGradient(.5 * h);
                account(step);
                return error / norm;
            }
        }
        throw std::runtime_error("Composite Poisson solve did not converge");
    }
};

CompositePoisson::CompositePoisson(int n, double length, double g, int degree, bool refined)
  : impl_(std::make_unique<Impl>(n, length, g, degree, refined)) {}
CompositePoisson::~CompositePoisson() = default;
int CompositePoisson::firstPlane() const { return impl_->physical().x.first; }
int CompositePoisson::planeCount() const { return impl_->physical().x.size(); }
double CompositePoisson::spacing() const { return impl_->h; }
std::span<double> CompositePoisson::scalarSource() { return impl_->physical().rhs; }
std::span<double> CompositePoisson::fineSource() { return impl_->inner.rhs; }
double CompositePoisson::solve(Result &traffic) { return impl_->composite(traffic); }
bool CompositePoisson::outsideExpansion() const { return impl_->outside; }

size_t CompositePoisson::owner(int i) const {
    if (i < 0 || i >= impl_->n)
        throw std::out_of_range("Invalid composite plane");
    return impl_->physical().slabs.owner(i);
}

size_t CompositePoisson::index(int level, int i, int j, int k) const {
    auto const &field = level ? impl_->inner : impl_->physical();
    int const n = impl_->n, offset = level ? n/2 : 0;
    i -= offset;
    j -= offset;
    k -= offset;
    if (i < field.x.first || i >= field.x.end || j < 0 || j >= n || k < 0 || k >= n)
        throw std::out_of_range("Cell outside composite Poisson slab");
    return field.at(i - field.x.first, j, k) - field.plane;
}

double CompositePoisson::potential(int level, int i, int j, int k) const {
    auto const &field = level ? impl_->inner : impl_->physical();
    return field.phi[field.plane + index(level, i, j, k)];
}

std::array<double, 3> CompositePoisson::acceleration(int level, int i, int j, int k) const {
    auto const &fine = level ? impl_->inner : impl_->physical();
    int const n = impl_->n, offset = level ? n/2 : 0;
    size_t const p = fine.plane + index(level, i, j, k);
    int const x = i - offset - fine.x.first;
    j -= offset;
    k -= offset;
    auto const sample = [&](int axis, int delta) {
        if (axis == 0)
            return fine.phi[delta < 0 ? p - fine.plane : p + fine.plane];
        int const t = (axis == 1 ? j : k) + delta;
        if (t < 0 || t >= n)
            return fine.side(2 * (axis - 1) + int(t >= n), x, axis == 1 ? k : j, p);
        return fine.phi[p + (axis == 1 ? delta * n : delta)];
    };
    if (impl_->wide) [[unlikely]]
        return gravity::detail::wideAcceleration(3, 1, level ? impl_->h / 2 : impl_->h, sample);
    std::array<double, 3> result;
    double const factor = level ? 1 / impl_->h : impl_->gradientScale;
    for (int d = 0; d < 3; ++d)
        result[d] = (sample(d, -1) - sample(d, 1)) * factor;
    return result;
}
