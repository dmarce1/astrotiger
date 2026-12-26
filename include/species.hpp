// Passive partial densities on the leaf cells of a hydro mesh.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include "box.hpp"
#include "simd.hpp"

namespace species {

// Resolve even stripes narrower than a cell. Use integer coordinates in
// units of 1/(width*count) so a face on a stripe boundary stays unmixed.
inline void bands(int x, int width, std::span<double> fractions) {
    auto const count = static_cast<long long>(fractions.size());
    auto const lo = x * count;
    auto const hi = lo + count;
    for (auto s = lo / width; s * width < hi; ++s) {
        auto const overlap = std::min(hi, (s + 1) * width) - std::max(lo, s * width);
        fractions[s] = double(overlap) / count;
    }
}

// One contiguous plane per species. Only the integrated gas mass flux
// (in density units) is accumulated during RK stages and fine substeps.
// A rejected step never touches the partial densities.
struct Block {
    int count = 0;
    size_t cells = 0;
    std::vector<double> density;
    std::vector<double> storage;
    double weight = 0;

    void resize(int n, size_t volume) {
        if (n < 0 || (n && volume > density.max_size() / n)) {
            throw std::length_error("Invalid hydro.species storage size");
        }
        density.resize(n * volume);
        count = n;
        cells = volume;
        if (!count) {
            *this = {};
        }
    }

    void initialize(auto const& rho, auto const& initial) {
        if (!count)
            return;
        std::vector<double> fractions(count);
        for (size_t i = 0; i < cells; ++i) {
            std::ranges::fill(fractions, 0.);
            initial(i, std::span(fractions));
            double sum = 0;
            for (double x : fractions) {
                if (!(x >= 0 && x <= 1))
                    throw std::invalid_argument("Species mass fraction outside [0, 1]");
                sum += x;
            }
            if (!(std::abs(sum - 1) <= 8. * count * std::numeric_limits<double>::epsilon())) {
                throw std::invalid_argument("Species mass fractions must sum to one");
            }
            for (int s = 0; s < count; ++s) {
                density[s * cells + i] = rho[i] * (fractions[s] / sum);
            }
        }
    }

    // The flux planes also serve gravitational work. Only a mixture
    // needs the two trailing planes for its donor fractions.
    double* inverse() {
        return storage.data() + (storage.size() - 2 * cells);
    }
    double* fraction() {
        return inverse() + cells;
    }
    double* flux(int dim) {
        return storage.data() + dim * cells;
    }

    // Physical lower faces need only one extra strip per direction.
    void begin(int dimensions, size_t surface = 0, size_t massCells = 0) {
        if (count > 1 || massCells) {
            if (massCells)
                cells = massCells;
            if (cells > storage.max_size() / (2 * dimensions + 2)) {
                throw std::length_error("Invalid hydro mass flux size");
            }
            storage.assign((dimensions + (count > 1 ? 2 : 0)) * cells + dimensions * surface, 0.);
        }
    }

    template <typename V>
    void record(int dim, size_t i, V const& mass) {
        if (!storage.empty()) {
            auto* row = flux(dim) + i;
            cell_simd::store(row, cell_simd::load<V>(row) + weight * mass);
        }
    }

    // Internal faces use the left cell's slot. Exterior patch slots stay
    // empty. Uniform blocks own their periodic seam or physical fluxes.
    template <int D>
    void faces(Box<D, int> const& box, bool uniform, auto const& physical, auto const& visit) {
        auto const strides = box.strides();
        for (int d = 0; d < D; ++d) {
            size_t const stride = strides[d];
            size_t const span = box.span(d) * stride;
            auto const* f = flux(d);
            for (size_t j = 0; j < cells; j += span) {
                for (size_t i = j; i < j + span - stride; ++i) {
                    visit(*this, i, f[i], *this, i + stride, f[i]);
                }
                if (!uniform)
                    continue;
                for (size_t i = j; i < j + stride; ++i) {
                    size_t const last = i + span - stride;
                    if (physical(d)) {
                        // Extrapolate composition into the prescribed inflow.
                        size_t const low = d * (cells / box.span(d)) + j / box.span(d) + (i - j);
                        visit(*this, i, 0., *this, i, flux(D)[low]);
                        visit(*this, last, f[last], *this, last, 0.);
                    } else {
                        visit(*this, last, f[last], *this, i, f[last]);
                    }
                }
            }
        }
    }
};

// Consistent multifluid advection (Plewa & Mueller 1999, section 2.3).
// Split each integrated face mass according to the upwind mixture. Both
// cells receive exactly the same species mass, with different volumes
// on coarse/fine interfaces. No independent clipping or cell renormalization.
inline void advect(int count, auto const& blocks, auto const& faces, bool retainFluxes = false) {
    if (count == 0)
        return;
    if (count == 1) {
        blocks([](Block& b, auto const& rho) {
            std::copy_n(std::begin(rho), b.cells, b.density.begin());
        });
        return;
    }
    double remaining = 1;
    while (remaining > 0) {
        blocks([](Block& b, auto const&) {
            std::fill_n(b.fraction(), b.cells, 0.);
            std::copy_n(b.density.data(), b.cells, b.inverse());
            for (int s = 1; s < b.count; ++s) {
                for (size_t i = 0; i < b.cells; ++i) {
                    b.inverse()[i] += b.density[s * b.cells + i];
                }
            }
        });
        // A synchronized interval may contain many hydro steps on fine
        // patches. Subdivide the transfer if any donor would be exhausted.
        faces([](Block& l, size_t i, double fl, Block& r, size_t j, double fr) {
            if (fl > 0)
                l.fraction()[i] += fl;
            if (fr < 0)
                r.fraction()[j] -= fr;
        });
        double step = remaining;
        blocks([&](Block& b, auto const&) {
            for (size_t i = 0; i < b.cells; ++i) {
                double const rho = b.inverse()[i];
                if (!(rho > 0)) {
                    throw std::domain_error("Species donor has no mass");
                }
                double const out = b.fraction()[i];
                if (out * step > 0.99 * rho)
                    step = 0.99 * rho / out;
                b.inverse()[i] = 1. / rho;
            }
        });
        if (!(remaining - step < remaining)) {
            throw std::runtime_error("Species transport stalled");
        }
        for (int s = 0; s < count; ++s) {
            blocks([&](Block& b, auto const&) {
                for (size_t i = 0; i < b.cells; ++i) {
                    b.fraction()[i] = step * (b.density[s * b.cells + i] * b.inverse()[i]);
                }
            });
            faces([&](Block& l, size_t i, double fl, Block& r, size_t j, double fr) {
                double const x = fl > 0 ? l.fraction()[i] : r.fraction()[j];
                l.density[s * l.cells + i] -= fl * x;
                r.density[s * r.cells + j] += fr * x;
            });
        }
        remaining -= step;
    }
    blocks([retainFluxes](Block& b, auto const& rho) {
        if (!retainFluxes)
            b.storage.clear();
        // The gas and species sums have different accumulation orders.
        // Assign only their rounding residual to the most abundant species
        // to keep trace abundances intact even after many timesteps.
        for (size_t i = 0; i < b.cells; ++i) {
            double total = b.density[i];
            size_t largest = i;
            for (size_t k = i + b.cells; k < b.density.size(); k += b.cells) {
                total += b.density[k];
                if (b.density[k] > b.density[largest])
                    largest = k;
            }
            double const residual = rho[i] - total;
            if (!(std::abs(residual) <= (256. + 8. * b.count) *
                        std::numeric_limits<double>::epsilon() * std::max(rho[i], total)) ||
                b.density[largest] + residual < 0) {
                throw std::runtime_error("Species transfer differs from the gas mass balance");
            }
            b.density[largest] += residual;
        }
    });
}

}    // namespace species
