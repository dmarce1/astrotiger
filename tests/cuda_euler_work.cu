// Exercise the device-only cold path with a prescribed field residual.
// A coarse leaf has no usable heat. Its one nontrivial face is shared by
// four fine leaves. The remaining, periodic self faces transfer nothing.
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <stdexcept>

#include "cuda_common.hpp"
#include "cuda_euler_work.hpp"

int main() {
    using namespace astro_cuda;
    using namespace astro_cuda::hydro;
    if (!available()) return 77;
    try {
        constexpr int count = 5;
        std::array<Cell<3>, count> cells{};
        CellMetric const spacing[] = {{.5, 0., 0, false}, {.25, 0., 0, false}};
        Buffer<CellMetric> metrics;
        metrics.upload(spacing, 2);
        std::array<Modes<3, false>, count> states{};
        std::array<Mortar, 4> edges{};
        std::array<MortarRow, count> rows{};
        for (int i = 0; i < count; ++i) {
            auto &cell = cells[i];
            for (int d = 0; d < 3; ++d)
                cell.low[d] = cell.high[d] = i;
            cell.metric = metrics.data() + (i != 0);
            auto &u = states[i].value;
            u[3][0] = u[5][0] = 1.;
            if (i) {
                cell.low[0] = -1;
                u[4][0] = 1.5;
                rows[i] = {i, i - 1};
                edges[i - 1] = {i, 0, -1, i == 4 ? -1 : i, 0,
                    static_cast<unsigned char>(i - 1), 1};
            } else {
                cell.high[0] = -1;
                u[0][0] = 10.;
                u[4][0] = 50.;
                rows[i] = {i, 0};
            }
        }
        Buffer<Cell<3>> topology;
        Buffer<Modes<3, false>> state;
        Buffer<Mortar> mortars;
        Buffer<MortarRow> incident;
        Buffer<double> mass, zero, work;
        std::array<double, 3 * count + 4> zeros{};
        topology.upload(cells.data(), count);
        mortars.upload(edges.data(), edges.size());
        incident.upload(rows.data(), count);
        zero.upload(zeros.data(), zeros.size());
        EulerWork correction;
        for (double debit : {.25, 3.}) {
            mass.upload(zeros.data(), zeros.size());
            state.upload(states.data(), count);
            std::array<double, count> residual{-debit};
            work.upload(residual.data(), count);
            EulerView const view{count, 4, count, topology.data(), state.data(), mass.data(),
                mortars.data(), incident.data()};
            auto const before = eulerHeatSweeps();
            correction.first(view, zero.data(), .125);
            bool failed = false;
            try {
                correction.finish(view, zero.data(), .125, zero.data(), zero.data(), work.data());
            } catch (std::domain_error const &) {
                failed = true;
            }
            if (failed != (debit > 1) || before == eulerHeatSweeps())
                throw std::runtime_error("Incorrect thermal reserve decision");
            auto actual = states;
            state.download(actual.data(), count);
            for (int i = 0; i < count; ++i)
                for (int f = 0; f < 6; ++f)
                    for (int m = 0; m < 10; ++m) {
                        double expected = states[i].value[f][m];
                        if (!failed && i && f == 4 && m == 0) expected -= .5;
                        if (actual[i].value[f][m] != expected)
                            throw std::runtime_error("Incorrect or partially applied mortar work");
                    }
        }
    } catch (std::exception const &e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    }
    return 0;
}
