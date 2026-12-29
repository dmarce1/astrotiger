// Included inside gravity_benchmark in the generated comparison driver.
void checkSolvers() {
    auto const check = [](bool ok) {
        if (dist::maximum({double(!ok), 0, 0, 0})[0])
            throw std::runtime_error("Distributed MG consistency check failed");
    };
    auto const run = [&]<typename Solver>(int n, auto... args) {
        bool constexpr isolated = std::is_same_v<Solver, dist::IsolatedPoisson>;
        std::vector<double> expected;
        double reference = 0;
        dist::Result original{};
        for (int mode = 0; mode < 5; ++mode) {
            if (!dist::rank()) {
                setenv("OCTOII_POISSON_HALO", mode ? "paired" : "color", 1);
                setenv("OCTOII_POISSON_NORM", mode >= 2 ? "prefix" : "full", 1);
                setenv("OCTOII_POISSON_START", mode >= 3 ? "fmg" : "zero", 1);
                setenv("OCTOII_POISSON_REDUCTION", mode == 4 ? "tree" : "ordered", 1);
                setenv("OCTOII_POISSON_PLACEMENT", mode == 4 ? "compact" : "spaced", 1);
                setenv("OCTOII_POISSON_COARSE", "2", 1);
            }
            Solver solver(n, 1., 1., args...);
            int const begin = solver.firstPlane();
            auto cells = solver.scalarSource();
            // Exercise empty slabs, changed data, a zero solve between
            // repeated sources, and collective rejection of a bad tail.
            std::vector<double> repeat;
            for (int variant : {1, 2, 0, 1, -1}) {
                for (size_t q = 0; q < cells.size(); ++q) {
                    size_t const k = q + size_t(begin) * n * n;
                    double const x = double((37 * k + 11 * k * k) % 103) / 103.;
                    cells[q] = variant == 0 ? 0. : variant == 2 ? 2. - x : x;
                }
                if (variant < 0 && solver.planeCount() && begin + solver.planeCount() == n)
                    cells.back() = std::nan("");
                dist::Result report{};
                double residual = 0;
                bool rejected = false;
                try {
                    residual = solver.solve(report);
                } catch (std::invalid_argument const &) {
                    rejected = true;
                }
                check(rejected == (variant < 0));
                if (rejected)
                    continue;
                bool ok = residual >= 0 && residual <= 1.e-11;
                std::vector<double> field;
                for (int i = begin; i < begin + solver.planeCount(); ++i)
                    for (int j = 0; j < n; ++j)
                        for (int k = 0; k < n; ++k) {
                            field.push_back(solver.potential(i, j, k));
                            for (double x : solver.acceleration(i, j, k))
                                field.push_back(x);
                        }
                for (double x : field)
                    ok &= std::isfinite(x) && (variant != 0 || x == 0.);
                if (variant == 1) {
                    if (repeat.empty()) repeat = field;
                    ok &= field == repeat;
                    if (!mode) {
                        expected = field;
                        reference = residual;
                    } else if (mode <= 2) {
                        ok &= field == expected && residual == reference;
                    } else {
                        for (size_t k = 0; k < field.size(); ++k)
                            ok &= std::abs(field[k] - expected[k]) < 5.e-9;
                    }
                    if (mode == 1) original = report;
                    if (mode == 2)
                        ok &= report.poissonCycles == original.poissonCycles &&
                            report.poissonBytes == original.poissonBytes &&
                            report.poissonPackets == original.poissonPackets;
                }
                check(ok);
            }
        }
        if (!dist::rank())
            std::printf("CHECK %s %d passed\n", isolated ? "isolated" : "periodic", n);
    };
    for (int n : {2, 4, 8, 16, 32}) {
        run.template operator()<dist::PeriodicPoisson>(n);
        run.template operator()<dist::IsolatedPoisson>(n, 4);
    }
}
