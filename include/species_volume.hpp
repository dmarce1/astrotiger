// Build the device operators from the same DG transforms used on the host.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <experimental/simd>
#include <memory>

#include "cuda_species_volume.hpp"
#include "species.hpp"

namespace astro_cuda::species_device {

template <int D, int P, bool ST>
class Volume {
    static constexpr auto G = Degree::total;
    static constexpr int M = kModeSize<D, P, G>;
    static constexpr int K = kModeSize<D + ST, P, G>;
    static constexpr int Q = kNodeSize<D + ST, P, kSolverQuadrature>;
    static constexpr int planes = D * Q + (ST ? 2 * M + K : 0);
    template <typename T>
    using State = EulerStateHLLC<T, D>;
    using Gas = ader::Predictor<double, D, P, G, State>;

    static VolumeBasis const& basis() {
        static VolumeBasis const table = [] {
            VolumeBasis t{D, P, Q, ST, {}, {}};
            static_assert(M <= std::size(t.average));
            for (int m = 0; m < M; ++m)
                t.average[m] = ST ? Gas::Volume::average[m] : m;
            t.coefficients.resize(Q * (K + D * (M + ST * K)));
            auto* eval = t.coefficients.data();
            auto* weak = eval + Q * K;
            auto* predict = weak + Q * D * M;
            for (int m = 0; m < K; ++m) {
                std::array<double, K> unit{};
                unit[m] = 1.;
                auto const nodes = dgSynthesize<double, D + ST, P, kSolverQuadrature, G>(unit);
                for (int q = 0; q < Q; ++q)
                    eval[q * K + m] = nodes[q];
            }
            for (int d = 0; d < D; ++d) {
                for (int q = 0; q < Q; ++q) {
                    int const column = d * Q + q;
                    std::array<double, Q> node{};
                    node[q] = 1.;
                    if constexpr (ST) {
                        auto flux = node;
                        dgAnalyzeInPlace<double, D + 1, P, kSolverQuadrature, G>(flux);
                        std::array<double, K> div{}, change{};
                        Gas::addDerivative(div, flux, d);
                        Gas::integrate(change, div, -1.);
                        std::copy(change.begin(), change.end(), predict + column * K);
                    }
                    dgAnalyzeDerivativeInPlace<double, D + ST, P, kSolverQuadrature, G>(
                        d + ST, node);
                    for (int j = 0; j < kDerivativeSize<D, P, G>; ++j)
                        weak[column * M + Gas::Spatial::pairs[d][j].high] = node[t.average[j]];
                }
            }
            return t;
        }();
        return table;
    }

    std::unique_ptr<double[]> gas_;
    std::size_t pitch_ = 0, first_ = 0;

    void flush(::species::Block& b, double scale, std::size_t end) {
        auto const& in = ST ? b.initial() : b.trial;
        auto& out = ST ? b.trial : b.increments[b.stage];
        auto& st = b.increments[0];
        volume(basis(), scale, gas_.get(), pitch_, first_, end - first_, b.cells, b.count,
            in.density.data(), in.higher.data(), {out.density.data(), out.higher.data()},
            {st.density.data(), st.higher.data()});
        first_ = end;
    }

public:
    Volume() = default;
    Volume(Volume const&) noexcept {}
    Volume& operator=(Volume const&) noexcept {
        gas_.reset();
        return *this;
    }
    Volume(Volume&&) noexcept = default;
    Volume& operator=(Volume&&) noexcept = default;

    // A SIMD pack never straddles a transfer. Keep at most about 2 MiB
    // of gas velocities and ADER coefficients even on a large uniform grid.
    template <typename V>
    void capture(::species::Block& b, double scale, std::size_t i, int dim, auto const& velocity,
        auto const&... density) {
        constexpr auto lanes = [] {
            if constexpr (std::experimental::is_simd_v<V>)
                return V::size();
            else
                return std::size_t(1);
        }();
        if (!dim) {
            if (!i) {
                first_ = 0;
                pitch_ = std::min(b.cells, std::size_t(1 << 18) / planes);
                gas_ = std::make_unique_for_overwrite<double[]>(pitch_ * planes);
            }
            if (i + lanes - first_ > pitch_)
                flush(b, scale, i);
        }
        auto offset = (i - first_) + dim * Q * pitch_;
        auto const put = [&](V x) {
            cell_simd::store(gas_.get() + offset, x);
            offset += pitch_;
        };
        for (int q = 0; q < Q; ++q)
            put(velocity(q));
        if (dim + 1 == D) {
            [[maybe_unused]] auto const copy = [&](auto const& field) {
                for (auto const& v : field)
                    put(v);
            };
            (copy(density), ...);
            if (i + lanes == b.cells) {
                flush(b, scale, b.cells);
                gas_.reset();
            }
        }
    }
};

}    // namespace astro_cuda::species_device
