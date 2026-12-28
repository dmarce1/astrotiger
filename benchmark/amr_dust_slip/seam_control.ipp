// Single-owner oracle following the displaced-mesh drag regression.
// One uniform FV update on the finest grid, averaged onto each coarse
// cell, has the same exterior fluxes as one adaptive unsplit update.
// At ratio three an entire base cell sees just one dust resolution.
// Apply the original serial drag separately at each resolution and
// select only the corresponding groups, including all gas modes.
struct Oracle {
    Gas gas{n, 1, amr::LayoutMode::octree, 2};
    dust::Mesh fine{n * ratio};
    double time, dt;

    Oracle(Run const &run, double next) {
        gas.reset(run.gas().layout());
        for (std::size_t p = 0; p < gas.size(); ++p)
            gas.state(p) = run.gas().state(p);
        auto const &mesh = run.leaves();
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const &[level, box] = mesh.region(p);
            forEach(box, [&](Point const &x) {
                auto const &u = mesh.state(p)[box.flatten(x)];
                if (level) fine[fine.index(x)] = u;
                else for (int j = 0; j < ratio * ratio * ratio; ++j)
                    fine[fine.index(amr::childPoint(x, j))] = u;
            });
        }
        dt = gas.advance(run.time(), next, amr::TimeStepping::synchronized);
        time = run.time() + dt;
        fine.transport(dt);
    }

    double check(Run const &run) {
        same(time, run.time());
        double error = 0;
        auto const match = [&](double x, double y) {
            double const delta = std::abs(x - y);
            require(delta < 2.e-14, "Serial slip control mismatch");
            error = std::max(error, delta);
        };
        auto const &leaves = run.leaves();
        for (int level : {0, 1}) {
            dust::Mesh coarse(level ? 1 : n);
            if (!level) {
                constexpr int count = ratio * ratio * ratio;
                forEach(amr::Region<3>(n), [&](Point const &x) {
                    auto &u = coarse[coarse.index(x)];
                    for (int i = 0; i < count; ++i) {
                        auto const &v = fine[fine.index(amr::childPoint(x, i))];
                        u.rho += v.rho;
                        for (int j = 0; j < 3; ++j) u.momentum[j] += v.momentum[j];
                    }
                    u.rho /= count;
                    for (double &m : u.momentum) m /= count;
                });
            }
            auto &mesh = level ? fine : coarse;
            Gas ref(n, 1, amr::LayoutMode::octree, 2);
            ref.reset(gas.layout());
            for (std::size_t p = 0; p < gas.size(); ++p) ref.state(p) = gas.state(p);
            dust::Hydro(ref, mesh, settings.grain).exchange(dt);
            for (std::size_t p = 0; p < gas.size(); ++p) {
                auto const &[l, box] = gas.region(p);
                forEach(box, [&](Point const &x) {
                    auto const q = leaves.spatialIndex().locate(leaves.layout(), l, x);
                    if (leaves.region(q).level != level) return;
                    auto const i = box.flatten(x);
                    auto const &a = run.gas().state(p);
                    auto const &b = ref.state(p);
                    for (int f = 0; f < 6; ++f)
                        for (std::size_t m = 0; m < a[f].size(); ++m)
                            match(a[f][m][i], b[f][m][i]);
                });
            }
            for (std::size_t p = 0; p < leaves.size(); ++p) {
                auto const &[l, box] = leaves.region(p);
                if (l != level) continue;
                forEach(box, [&](Point const &x) {
                    auto const &a = leaves.state(p)[box.flatten(x)];
                    auto const &b = mesh[mesh.index(x)];
                    match(a.rho, b.rho);
                    for (int j = 0; j < 3; ++j) match(a.momentum[j], b.momentum[j]);
                });
            }
        }
        return error;
    }
};

// A collapsing parent loses precisely the kinetic energy of its
// children relative to the parent's velocity. Enumerate the old leaves
// on one site independently of the remap plan and its partial sums.
long double variance(dust::LeafMesh const &old, dust::LeafMesh const &next) {
    long double loss = 0;
    for (std::size_t p = 0; p < old.size(); ++p) {
        auto const &[level, box] = old.region(p);
        if (!level) continue;
        forEach(box, [&](Point const &x) {
            auto const q = next.spatialIndex().locate(next.layout(), level, x);
            if (next.region(q).level) return;
            Point parent{};
            for (int j = 0; j < 3; ++j) parent[j] = x[j] / ratio;
            auto const &u = old.state(p)[box.flatten(x)];
            auto const &v = next.state(q)[next.region(q).box.flatten(parent)];
            for (int j = 0; j < 3; ++j) {
                long double const dv = static_cast<long double>(u.momentum[j]) / u.rho -
                    static_cast<long double>(v.momentum[j]) / v.rho;
                loss += u.rho * dv * dv;
            }
        });
    }
    constexpr int width = n * ratio;
    return .5L * loss / (width * width * width);
}

// Compare actual cell-average density maxima on either side of the seam.
std::array<double, 2> gasPeak(Gas const &gas) {
    std::array<double, 2> peak{};
    for (std::size_t p = 0; p < gas.size(); ++p) {
        if (!gas.owns(p)) continue;
        auto const &[level, box] = gas.region(p);
        int const half = n * amr::refinementPower(level) / 2;
        forEach(box, [&](Point const &x) {
            auto &value = peak[x[2] >= half];
            value = std::max(value, gas.state(p)[3][0][box.flatten(x)]);
        });
    }
    return peak;
}

// Independent control volume [0,1/2). All z velocities are positive,
// hence both boundary fluxes use the donor's normal momentum. Summing
// the donor faces works on either side of a resolution or owner cut.
struct Slice {
    long double mass = 0, rate = 0;
    std::array<double, 2> peak{};
    bool forward = true;

    explicit Slice(dust::LeafMesh const &mesh) {
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p)) continue;
            auto const &[level, box] = mesh.region(p);
            int const width = n * amr::refinementPower(level);
            long double const area = 1.L / (width * width);
            forEach(box, [&](Point const &x) {
                auto const &u = mesh.state(p)[box.flatten(x)];
                forward &= u.momentum[2] > 0;
                bool const upper = x[2] >= width / 2;
                peak[upper] = std::max(peak[upper], u.rho);
                if (!upper) mass += area * u.rho / width;
                if (x[2] + 1 == width) rate += area * u.momentum[2];
                if (x[2] + 1 == width / 2) rate -= area * u.momentum[2];
            });
        }
    }
};
