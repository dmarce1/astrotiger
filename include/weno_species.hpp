// Uniform finite-volume transport of partial densities. Keep the face split,
// conservative donor correction and Bernstein bounds of the gas mixture.
#pragma once

#include <algorithm>
#include <cstddef>

#include "box.hpp"
#ifdef OCTOII_CUDA
#include "cuda_weno.hpp"
#endif
#include "species.hpp"
#include "weno.hpp"

namespace weno {

// Every stencil reads only means. At an inflow extrapolate composition
// from the adjacent cell, as in species::Block::faces. At a reflecting
// wall partial densities have the same even parity as gas density.
template <int D, int N, Degree G, int Width>
void speciesModes(species::Field& field, int count, Box<D, int> const& interior, auto const& domain) {
    static_assert(Width > 0);
    if (count < 2 || N == 1)
        return;
    using Point = typename Box<D, int>::Point;
    constexpr int modes = kModeSize<D, N, G>;
#ifdef OCTOII_CUDA
    if constexpr (D <= 3 && (N == 2 || N == 3) && G == Degree::total) {
        bool periodic = true;
        for (int d = 0; d < D; ++d)
            periodic &= !domain.physical(d);
        if (periodic && astro_cuda::enabled(field.density.size())) {
            auto const a = astro_cuda::weno::layout<D, N>(interior, false, count, 1. / Width);
            astro_cuda::weno::execute<D, N>(a, field.density.data(), field.higher.data());
            return;
        }
    }
#endif
    for (int s = 0; s < count; ++s) {
        double const* means = field.density.data() + s * field.cells;
        forEach(interior, [&](Point const& center) {
            auto const polynomial = reconstruct<double, D, N, G>([&](Point const& offset) {
                Point point;
                for (int d = 0; d < D; ++d) {
                    int x = center[d] + offset[d];
                    if (x < 0 || x >= Width) {
                        if (!domain.physical(d))
                            x = (x % Width + Width) % Width;
                        else if constexpr (radius<N> > 1 && requires { domain.ghostIndex(x, Width); })
                            x = domain.ghostIndex(x, Width);
                        else
                            x = std::clamp(x, 0, Width - 1);
                    }
                    point[d] = x;
                }
                return means[interior.flatten(point)];
            }, 1. / Width);
            size_t const i = interior.flatten(center);
            for (int m = 1; m < modes; ++m)
                field.higher[(s * (modes - 1) + m - 1) * field.cells + i] = polynomial[m];
        });
    }
}

// No high-mode slopes are evolved by RK. Only trial (for quadrature)
// and the accepted state (for output and source terms) hold polynomials.
inline void combineSpecies(species::Block& b, int stages, auto const& weight) {
    b.trial.density = b.initial().density;
    for (int j = 0; j < stages; ++j) {
        double const a = weight(j);
        if (a != 0.) {
            auto const& increment = b.increments[j].density;
            for (size_t i = 0; i < increment.size(); ++i)
                b.trial.density[i] += a * increment[i];
        }
    }
}

inline void boundSpeciesMeans(species::Block& b, auto const& rho) {
    // Apply Field::limit's anchor blend before sampling. A negative temporary
    // mean must not participate in a neighboring reconstruction. The accepted
    // means are unchanged until the conservative face correction succeeds.
    auto const& anchor = b.initial().density;
    auto& means = b.trial.density;
    for (size_t i = 0; i < b.cells; ++i) {
        species::Blend blend;
        for (size_t j = i; j < means.size(); j += b.cells)
            blend.include(means[j], anchor[j]);
        for (size_t j = i; j < means.size(); j += b.cells)
            means[j] = rho[0][i] * blend.fraction(means[j], anchor[j]);
    }
}

template <int D, int N, Degree G, int Width, class RK>
void prepareSpecies(species::Block& b, int stage, Box<D, int> const& interior, auto const& domain,
    auto const& rho) {
    if (stage == 0)
        b.start(kModeSize<D, N, G>, RK::stageCount(), 1);
    b.stage = stage;
    combineSpecies(b, stage, [stage](int j) { return RK::a(stage, j); });
    boundSpeciesMeans(b, rho);
    speciesModes<D, N, G, Width>(b.trial, b.count, interior, domain);
    b.trial.limit<D, N, G>(b.count, rho);
    std::ranges::fill(b.increments[stage].density, 0.);
}

}    // namespace weno
