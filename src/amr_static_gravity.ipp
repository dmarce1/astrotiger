// Included inside problems::static_gravity. Both solvers consume identical
// leaves. Only the uniform auxiliary path injects and restricts the field.
// See Stone et al. (2020), section 2.1.5 for volume restriction.
namespace owners {

namespace dist = amr::distributed;
using self_gravity::Field;
using self_gravity::Vec;
using Buffers = std::vector<std::vector<double>>;
using Patch = amr::PatchBox<3>;

// Fixed central source window, aligned to both levels. Patch mode uses
// rectangular tiles without an octree's mandatory eight-way subdivision.
// Only these boxes and their partition are replicated, never physical data.
std::vector<Patch> layout(Example const &p) {
    std::vector<Patch> patches;
    int const quarter = p.n / 4;
    int const b = p.tree ? p.block : quarter;
    auto const central = [&](int i) { return i >= quarter && i < 3 * quarter; };
    auto const tile = [&](int level, int x, int y, int z, int width) {
        patches.push_back({level, {{x, y, z}, {x + width, y + width, z + width}}});
    };
    for (int i = 0; i < p.n; i += b)
        for (int j = 0; j < p.n; j += b)
            for (int k = 0; k < p.n; k += b) {
                if (!p.refined || !central(i) || !central(j) || !central(k)) {
                    tile(0, i, j, k, b);
                } else if (!p.tree) {
                    tile(1, 2 * i, 2 * j, 2 * k, 2 * b);
                } else {
                    for (int x = 0; x < 2; ++x)
                        for (int y = 0; y < 2; ++y)
                            for (int z = 0; z < 2; ++z)
                                tile(1, 2 * i + b * x, 2 * j + b * y, 2 * k + b * z, b);
                }
            }
#ifndef NDEBUG
    amr::validateLayout<3>(patches, p.n, 1, {{true, true, true}});
#endif
    return patches;
}

struct ComponentVolume {
    static constexpr char const *name = "/octoII/amr/static_gravity/component_volume/";
    using Pair = std::array<long double, 2>;

    Pair operator()(Pair a, Pair const &b) const {
        return {a[0] + b[0], a[1] + b[1]};
    }
};

// Reconstruct the same row order at each end, as in SlabGas. The finest
// IsolatedPoisson cuts are on pairs of planes. An entire 2x2x2 restriction
// stencil is consequently local to one slab, also on odd locality counts.
template <typename Solver>
class Transfer {
    static constexpr bool composite = std::is_same_v<Solver, dist::CompositePoisson>;
    Example const &p_;
    Solver &field_;
    std::size_t const me_ = dist::rank(), sites_ = dist::sites();
    std::vector<Patch> const patches_ = layout(p_);
    std::vector<std::size_t> const owners_ =
        dist::partition(patches_, 1, sites_, false, AmrPartition::level);
    std::vector<std::size_t> send_, receive_;
    std::optional<LiteratureSource> source_;
    std::vector<double> density_, secondary_;

    struct Plane {
        Patch const &patch;
        int i;
        std::size_t leaf, slab, offset;
        std::size_t cells() const { return patch.box.span(1) * patch.box.span(2); }

        void each(auto const &visit) const {
            std::size_t u = 0;
            for (int j = patch.box.lowerBound(1); j < patch.box.upperBound(1); ++j)
                for (int k = patch.box.lowerBound(2); k < patch.box.upperBound(2); ++k)
                    visit(u++, j, k);
        }
    };

    enum class View { leaf, slab, both };

    void planes(View view, auto const &visit) const {
        std::size_t offset = 0;
        // Intersect both slab layouts in global level-one coordinates.
        constexpr int scale = composite ? 2 : 1;
        int const first = scale * field_.firstPlane(), end = first + scale * field_.planeCount();
        for (std::size_t a = 0; a < patches_.size(); ++a) {
            auto const &[level, box] = patches_[a];
            bool const local = owners_[a] == me_;
            if (!local && view == View::leaf) continue;
            int const r = 2 >> level;
            int lo = box.lowerBound(0), hi = box.upperBound(0);
            if (!local || view == View::slab) {
                lo = std::max(lo, first / r);
                hi = std::min(hi, end / r);
            }
            std::size_t const area = box.span(1) * box.span(2);
            for (int i = lo; i < hi; ++i) {
                std::size_t const slab = field_.owner(r * i / scale);
                visit(Plane{patches_[a], i, owners_[a], slab,
                    offset + (i - box.lowerBound(0)) * area});
            }
            if (local) offset += box.volume();
        }
    }

    void centers(Plane const &q, auto const &visit) const {
        int const n = p_.n << q.patch.level;
        double const h = p_.length / n;
        auto const coord = [=](int i) { return (i + 0.5 - n / 2) * h; };
        q.each([&](std::size_t u, int j, int k) {
            visit(u, j, k, Vec{coord(q.i), coord(j), coord(k)}, h);
        });
    }

    GravitySample sphere(Vec const &x) const {
        return gravitySphere(x, 0.375 * p_.length, p_.mass, p_.G);
    }

    void initialize(bool binary) {
        ComponentVolume::Pair volumes{};
        planes(View::leaf, [&](Plane const &q) {
            centers(q, [&](std::size_t u, int, int, Vec const &x, double h) {
                auto const a = q.offset + u;
                if (!source_) {
                    density_[a] = sphere(x).density;
                    return;
                }
                auto const f = source_->density(x, h);
                density_[a] = f[0];
                if (binary) {
                    double const volume = h * h * h;
                    if (!secondary_.empty()) secondary_[a] = f[1];
                    for (int s = 0; s < 2; ++s) volumes[s] += volume * f[s];
                }
            });
        });
        if (!binary) return;
        if (sites_ > 1)
            volumes = dist::reduceOwners<ComponentVolume>(std::move(volumes));
        if (!(volumes[0] > 0) || (!source_->single() && !(volumes[1] > 0)))
            throw std::runtime_error("Unresolved binary component on the leaf mesh");
        double const first = 2 / volumes[0];
        double const second = source_->single() ? 0 : 1 / volumes[1];
        for (std::size_t i = 0; i < density_.size(); ++i) {
            density_[i] *= first;
            if (!secondary_.empty()) {
                secondary_[i] *= second;
                density_[i] += secondary_[i];
            }
        }
    }

    static Buffers buffers(std::vector<std::size_t> const &counts, int components) {
        Buffers result(counts.size());
        for (std::size_t i = 0; i < counts.size(); ++i)
            result[i].reserve(components * counts[i]);
        return result;
    }

    static void check(Buffers const &data, std::vector<std::size_t> const &counts, int stride) {
        if (data.size() != counts.size())
            throw std::runtime_error("Unexpected number of gravity peers");
        for (std::size_t i = 0; i < counts.size(); ++i)
            if (data[i].size() != stride * counts[i])
                throw std::runtime_error("Incorrect isolated gravity plane payload");
    }

    // Constant injection preserves the mass represented by the leaf.
    void deposit(std::span<double> grid, Plane const &q, double const *rho) const {
        if constexpr (composite) {
            auto cells = q.patch.level ? field_.fineSource() : grid;
            q.each([&](std::size_t u, int j, int k) {
                cells[field_.index(q.patch.level, q.i, j, k)] = rho[u];
            });
            return;
        }
        int const r = 2 >> q.patch.level, n = 2 * p_.n;
        int const i = q.i * r - field_.firstPlane();
        q.each([&](std::size_t u, int j, int k) {
            for (int x = i; x < i + r; ++x)
                for (int y = r * j; y < r * (j + 1); ++y) {
                    auto const a = (std::size_t(x) * n + y) * n + r * k;
                    std::fill_n(grid.data() + a, r, rho[u]);
                }
        });
    }

    Field restrictField(Plane const &q, int j, int k) const {
        if constexpr (composite) {
            return {field_.potential(q.patch.level, q.i, j, k),
                field_.acceleration(q.patch.level, q.i, j, k)};
        } else {
            if (q.patch.level)
                return {field_.potential(q.i, j, k), field_.acceleration(q.i, j, k)};
            Field mean{};
            for (int x = 2 * q.i; x < 2 * q.i + 2; ++x)
                for (int y = 2 * j; y < 2 * j + 2; ++y)
                    for (int z = 2 * k; z < 2 * k + 2; ++z) {
                        mean.phi += 0.125 * field_.potential(x, y, z);
                        auto const g = field_.acceleration(x, y, z);
                        for (int d = 0; d < 3; ++d) mean.g[d] += 0.125 * g[d];
                    }
            return mean;
        }
    }

public:
    Transfer(Example const &p, Solver &field, LeafReport &report)
      : p_(p), field_(field), send_(sites_), receive_(sites_) {
        for (std::size_t a = 0; a < patches_.size(); ++a) {
            if (owners_[a] != me_) continue;
            ++report.patches;
            auto const &[level, box] = patches_[a];
            (level ? report.fine : report.coarse) += box.volume();
        }
        planes(View::both, [&](Plane const &q) {
            if (q.leaf == q.slab) return;
            if (q.leaf == me_) {
                send_[q.slab] += q.cells();
                report.remote += q.cells();
                if (!q.patch.level) report.remoteCoarse += q.cells();
            } else {
                receive_[q.leaf] += q.cells();
            }
        });
        for (std::size_t i = 0; i < sites_; ++i)
            report.packets += (send_[i] != 0) + (receive_[i] != 0);

        if (p.label != "gravity") source_.emplace(p.label, p.length);
        if (p.label == "maclaurin_spheroid") report.regions.resize(5);
        bool const binary = p.label.starts_with("binary_potential");
        density_.resize(report.coarse + report.fine);
        if (binary) {
            report.forces.resize(3);
            if (!source_->single()) secondary_.resize(density_.size());
        }
        initialize(binary);
    }

    void fill(LeafReport &report) const {
        auto grid = field_.scalarSource();
        auto out = buffers(send_, 1);
        planes(View::leaf, [&](Plane const &q) {
            auto const *rho = density_.data() + q.offset;
            if (q.slab == me_) {
                deposit(grid, q, rho);
            } else {
                auto &dest = out[q.slab];
                dest.insert(dest.end(), rho, rho + q.cells());
            }
        });
        if (sites_ > 1) {
            auto const in = dist::exchange(std::move(out));
            check(in, receive_, 1);
            std::vector<std::size_t> offset(sites_);
            planes(View::slab, [&](Plane const &q) {
                if (q.leaf == me_) return;
                deposit(grid, q, in[q.leaf].data() + offset[q.leaf]);
                offset[q.leaf] += q.cells();
            });
        }
        // Measure the actual grid before solve() consumes the source.
        long double const h = field_.spacing();
        report.gridMass = std::accumulate(grid.begin(), grid.end(), 0.L) * h * h * h;
        if constexpr (composite) {
            auto const fine = field_.fineSource();
            report.gridMass += std::accumulate(fine.begin(), fine.end(), 0.L) * (h * h * h / 8);
        }
    }

    void evaluate(LeafReport &report) const {
        auto replies = buffers(receive_, 4);
        if (sites_ > 1) {
            planes(View::slab, [&](Plane const &q) {
                if (q.leaf == me_) return;
                auto &dest = replies[q.leaf];
                q.each([&](std::size_t, int j, int k) {
                    auto const v = restrictField(q, j, k);
                    dest.insert(dest.end(), {v.phi, v.g[0], v.g[1], v.g[2]});
                });
            });
            replies = dist::exchange(std::move(replies));
            check(replies, send_, 4);
        }

        // Do not retain another leaf-sized field. Consume every returned
        // plane once; I/O begins only after the final collective.
        std::ofstream csv;
        if (p_.output) {
            csv.exceptions(std::ios::badbit | std::ios::failbit);
            csv.open(p_.label + "_amr_rank" + std::to_string(me_) + ".csv");
            csv << std::setprecision(17)
                << "level,i,j,k,x,y,z,h,rho,phi,gx,gy,gz,phi_exact,gx_exact,gy_exact,gz_exact\n";
        }
        std::vector<std::size_t> offset(sites_);
        planes(View::leaf, [&](Plane const &q) {
            centers(q, [&](std::size_t u, int j, int k, Vec const &x, double h) {
                Field value;
                if (q.slab == me_) {
                    value = restrictField(q, j, k);
                } else {
                    auto const *v = replies[q.slab].data() + offset[q.slab];
                    value = {v[0], {v[1], v[2], v[3]}};
                    offset[q.slab] += 4;
                }
                Field exact;
                if (source_) {
                    exact = source_->exact(x);
                } else {
                    auto const ref = sphere(x);
                    exact = {ref.potential, ref.acceleration};
                }
                auto const a = q.offset + u;
                report.sample(q.patch.level, x, h, density_[a],
                    secondary_.empty() ? 0 : secondary_[a], value, exact);
                if (p_.output) {
                    csv << q.patch.level << ',' << q.i << ',' << j << ',' << k;
                    for (double t : x) csv << ',' << t;
                    csv << ',' << h << ',' << density_[a];
                    for (auto const &v : {value, exact})
                        csv << ',' << v.phi << ',' << v.g[0] << ',' << v.g[1] << ',' << v.g[2];
                    csv << '\n';
                }
            });
        });
        if (csv.is_open()) csv.close();
    }
};

}    // namespace owners

static Errors solveField(Example const &p, auto &field) {
    Errors answer;
    auto &report = answer.adaptive.emplace_back();
    owners::Transfer transfer(p, field, report);
    transfer.fill(report);
    amr::distributed::Result work{};
    using Clock = std::chrono::steady_clock;
    auto const started = p.time ? Clock::now() : Clock::time_point{};
    answer.residual = field.solve(work);
    if (p.time)
        answer.seconds = std::chrono::duration<double>(Clock::now() - started).count();
    answer.cycles = int(work.poissonCycles);
    report.poissonBytes = work.poissonBytes;
    report.poissonPackets = work.poissonPackets;
    report.outside = field.outsideExpansion();
    transfer.evaluate(report);
    return answer;
}

Errors solveAdaptive(Example const &p) {
    OCTOII_APEX_PHASE(profile, "static_gravity.solve");
    if (p.composite) {
        amr::distributed::CompositePoisson field(p.n, p.length, p.G, p.degree, p.refined);
        return solveField(p, field);
    }
    amr::distributed::IsolatedPoisson field(2 * p.n, p.length, p.G, p.degree);
    return solveField(p, field);
}
