// Included only in the isolated stage-observation build. See
// benchmark/amr_mhd_stages.py. No persistent copy of the hierarchy.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <iterator>
#include <limits>
#include <stdexcept>

#include "amr_mhd.hpp"

namespace sheet_stage {

using Grid = amr::MHD<3, 3>;

struct Samples {
    size_t count = 0, invalid = 0;
    double rho = std::numeric_limits<double>::max(), gas = rho;
    int patch = -1, cell = -1, node = -1;

    void add(int p, int c, auto const &values) {
        for (size_t q = 0; q < values[0].size(); ++q) {
            Grid::State trial;
            for (int f = 0; f < 9; ++f)
                trial[f] = values[f][q];
            ++count;
            rho = std::min(rho, trial[3]);
            if (!(trial[3] > 0 && std::isfinite(trial[3]))) {
                ++invalid;
                continue;
            }
            double const pressure = trial.getPressure();
            if (pressure < gas) {
                gas = pressure;
                patch = p;
                cell = c;
                node = int(q);
            }
            if (!(pressure > 0 && std::isfinite(pressure)) || !trial.sanityCheck())
                ++invalid;
        }
    }
};

// The solver saves the evolved fluid polynomials and the potential.
// The magnetic cache is reconstructed on rollback. Sample the full curl.
inline void restored(Grid const &grid, auto const &fluid, auto const &potentials) {
    for (size_t p = 0; p < grid.size(); ++p) {
        for (int f = 0; f < 5; ++f)
            for (size_t m = 0; m < grid.state(p)[f].size(); ++m) {
                auto const &a = grid.state(p)[f][m], &b = fluid[p][f][m];
                if (a.size() != b.size() ||
                    std::memcmp(std::begin(a), std::begin(b), a.size() * sizeof(double)))
                    throw std::runtime_error("stage rollback changed evolved modes");
            }
        auto const &a = grid.potential(p), &b = potentials[p];
        if (a.size() != b.size() ||
            std::memcmp(a.data(), b.data(), a.size() * sizeof(Grid::Potential)))
            throw std::runtime_error("stage rollback changed CT potential");
    }
}

struct Observation {
    Samples volume, trace;

    void record(Grid const &grid, char event, int attempt, double time, double dt,
        std::array<double, 8> const &start) const {
        if (volume.count != 2304 * 64 || trace.count != 1024 * 16)
            throw std::runtime_error("incomplete stage quadrature");
        double drift = 0;
        auto const totals = grid.totals();
        for (size_t f = 0; f < totals.size(); ++f) {
            double const change = std::abs(totals[f] - start[f]);
            if (!std::isfinite(change))
                throw std::runtime_error("nonfinite stage total");
            drift = std::max(drift, change);
        }
        double const div = grid.maxMagneticDivergence(), jump = grid.maxNormalJump();
        std::fprintf(stderr, "RK %c %d %.17g %.17g %zu %zu %.17g %.17g %.17g %.17g %.17g %.17g "
            "%.17g %d/%d/%d %d/%d/%d\n", event, attempt, time, dt, volume.invalid, trace.invalid,
            volume.rho, trace.rho, volume.gas, trace.gas, drift, div, jump,
            volume.patch, volume.cell, volume.node, trace.patch, trace.cell, trace.node);
        // V is the failed trial inspected before rollback, outside catch.
        if (event != 'V' && (volume.invalid || trace.invalid ||
                !(drift < 2.e-12 && div < 2.e-12 && jump < 2.e-12)))
            throw std::runtime_error("inadmissible completed sheet stage");
    }
};

}    // namespace sheet_stage
