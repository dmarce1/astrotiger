// Independent M1-M4 shells. +x is +B, numbers are per background ion.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <span>
#include <stdexcept>

#include "kinetic_magnetic_pairs.hpp"
#include "multigroup.hpp"

namespace radiation::magnetic {

class Slab {
public:
    Slab(PairModel const &model, std::span<double> electrons, std::span<double> positrons, double ions)
      : model_(model), electrons_(electrons), positrons_(positrons), ions_(ions) {
        auto const &grid = model.gammas;
        if (!model.leptonTransport || model.positronium || grid.empty() || grid.front() != 1 ||
            model.leptonOrder < 1 || model.leptonOrder > 4 || electrons.size() != model.bins() ||
            positrons.size() != model.bins() || !(ions > 0 && std::isfinite(ions))) {
            throw std::invalid_argument("Expected independent electron and positron shells");
        }
        std::less<double *> before;
        if (before(electrons.data(), positrons.data() + positrons.size()) &&
            before(positrons.data(), electrons.data() + electrons.size())) {
            throw std::invalid_argument("Overlapping electron and positron storage");
        }
        for (std::size_t k = 1; k < grid.size(); ++k) {
            if (!(grid[k] > grid[k - 1] && std::isfinite(grid[k]))) {
                throw std::invalid_argument("Expected increasing Lorentz factors");
            }
        }
    }

    void operator()(Pair const &pair) const {
        double const count = pair.weight / ions_;
        if (!(count > 0 && std::isfinite(count))) {
            throw std::invalid_argument("Invalid number per ion");
        }
        // Validate both stencils before touching either population.
        auto const minus = stencil(pair.electron), plus = stencil(pair.positron);
        deposit(electrons_, minus, count);
        deposit(positrons_, plus, count);
    }

private:
    struct Stencil {
        std::size_t upper;
        double fraction, cosine;
    };

    Stencil stencil(Lepton const &l) const {
        auto const &grid = model_.gammas;
        double const g = l.gamma();
        if (!(l.perpendicular >= 0 && g <= grid.back())) {
            throw std::domain_error("Daughter outside lepton energy grid");
        }
        auto const at = std::lower_bound(grid.begin(), grid.end(), g);
        std::size_t const k = at - grid.begin();
        auto const p = [](double x) { return std::sqrt((x - 1) * (x + 1)); };
        double const fraction = g == *at ? 1 : (g - grid[k - 1]) / (*at - grid[k - 1]);
        double const available = fraction == 1 ? p(g) : std::lerp(p(grid[k - 1]), p(*at), fraction);
        // Concavity of p(gamma) can put a collimated off-grid daughter
        // beyond the longitudinal momentum of any positive stencil.
        // At an exact node, rounding gamma close to rest costs O(eps/p)
        // in reconstructed momentum. Test the squared mass shell there.
        double const tol = 16 * std::numeric_limits<double>::epsilon() * g;
        if (std::abs(l.parallel) > available + tol &&
            (k == 0 || fraction != 1 || l.parallel * l.parallel > available * available + tol * g)) {
            throw std::domain_error("Refine lepton shells or retain a particle");
        }
        return {k, fraction, available > 0 ? std::clamp(l.parallel / available, -1., 1.) : 0.};
    }

    void deposit(std::span<double> bins, Stencil s, double count) const {
        // Exact gyrophase averages of the independent Cartesian monomials.
        double const x = s.cosine, xx = x * x, yy = .5 * (1 - xx);
        auto const add = [&](std::size_t k, double n) {
            bins[k] += n;
            if (k == 0) {
                return;
            }
            bins[model_.index(k, 1)] += n * x;
            if (model_.leptonOrder >= 2) {
                bins[model_.index(k, 4)] += n * xx;
                bins[model_.index(k, 7)] += n * yy;
            }
            if (model_.leptonOrder >= 3) {
                bins[model_.index(k, 9)] += n * x * xx;
                bins[model_.index(k, 12)] += n * x * yy;
            }
            if (model_.leptonOrder == 4) {
                bins[model_.index(k, 16)] += n * xx * xx;
                bins[model_.index(k, 19)] += n * xx * yy;
                bins[model_.index(k, 23)] += 1.5 * n * yy * yy;
            }
        };
        add(s.upper, count * s.fraction);
        if (s.fraction < 1) {
            add(s.upper - 1, count * (1 - s.fraction));
        }
    }

    PairModel const &model_;
    std::span<double> electrons_, positrons_;
    double ions_;
};

}    // namespace radiation::magnetic
