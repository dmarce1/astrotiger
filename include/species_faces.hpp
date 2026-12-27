// Host DG operators for CUDA species face transport.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <vector>

#include "cuda_species.hpp"
#include "species.hpp"

namespace astro_cuda::species_device {

class Faces {
    struct Work {
        std::vector<Face> faces;
        std::vector<double> mass;
    };
    std::unique_ptr<Work> work_;

    // Synchronous staging stays on the calling HPX worker. Reuse its
    // high-water allocation across dimensions, orders and integrators.
    static FaceDevice& scratch() {
        static thread_local FaceDevice device;
        return device;
    }

    template <int D, int P, Degree G, bool ST>
    static FaceBasis const& basis() {
        // Form columns with the same transforms as species::splitFlux.
        // For ADER include time on both traces but return only its average.
        constexpr int F = D - 1 + ST;
        constexpr int M = kModeSize<F + 1, P, G>;
        constexpr int H = kModeSize<F, P, G>;
        constexpr int Q = kNodeSize<F, P, kSolverQuadrature>;
        constexpr int K = kModeSize<D - 1, P, G>;
        constexpr int L = kModeSize<D, P, G>;
        static FaceBasis const table = [] {
            FaceBasis t{M, H, Q, K, L, {}, {}};
            t.coefficients.resize((H + 2 * D * M + K) * Q);
            auto* a = t.coefficients.data();
            auto const append = [&](auto const& mode) {
                auto const row = dgSynthesize<double, F, P, kSolverQuadrature, G>(mode);
                a = std::copy(row.begin(), row.end(), a);
            };
            for (int m = 0; m < H; ++m) {
                std::array<double, H> mode{};
                mode[m] = 1;
                append(mode);
            }
            for (int d = 0; d < D; ++d) {
                for (int side : {-1, 1}) {
                    for (int m = 0; m < M; ++m) {
                        std::array<double, M> mode{};
                        mode[m] = 1;
                        append(dgTrace<double, F + 1, P, G>(dg::toFace(d + ST, side), mode));
                    }
                }
            }
            for (int q = 0; q < Q; ++q) {
                std::array<double, Q> node{};
                node[q] = 1;
                auto const projected = dgAnalyze<double, F, P, kSolverQuadrature, G>(node);
                for (int k = 0; k < K; ++k) {
                    int const m = ST ? ader::Basis<D - 1, P, G>::average[k] : k;
                    a[k * Q + q] = projected[m];
                }
            }
            // Keep only the one nonzero per row of the spatial lift.
            // Its orientation is separate from the time axis of ADER.
            t.lift.resize(2 * D * L);
            for (int d = 0; d < D; ++d) {
                for (int side : {-1, 1}) {
                    auto const face = dg::toFace(d, side);
                    for (int k = 0; k < K; ++k) {
                        std::array<double, K> unit{};
                        unit[k] = 1;
                        auto const row = dgLift<double, D, P, G>(face, unit);
                        for (int m = 0; m < L; ++m) {
                            if (row[m] != 0)
                                t.lift[face * L + m] = {k, row[m]};
                        }
                    }
                }
            }
            return t;
        }();
        return table;
    }

public:
    Faces() = default;
    Faces(Faces const&) noexcept {}
    Faces& operator=(Faces const&) noexcept {
        work_.reset();
        return *this;
    }
    Faces(Faces&&) noexcept = default;
    Faces& operator=(Faces&&) noexcept = default;

    template <int D, int P, Degree G, bool ST>
    void begin(std::size_t cells, int /*count*/) {
        if (!work_)
            work_ = std::make_unique<Work>();
        auto& w = *work_;
        w.faces.clear();
        w.mass.clear();
        w.faces.reserve(D * cells);
        w.mass.reserve(D * cells * kModeSize<D - 1 + ST, P, G>);
    }

    template <std::size_t H>
    void record(int dim, std::size_t slot, std::size_t l, std::size_t r, int boundary,
        std::array<double, H> const& mass) {
        auto& w = *work_;
        w.faces.push_back({l, r, slot, dim, boundary, {}});
        w.mass.insert(w.mass.end(), mass.begin(), mass.end());
    }

    template <int D, int P, Degree G, bool ST>
    void finish(::species::Block& b, double scale) {
        auto& w = *work_;
        if (w.faces.empty())
            return;
        auto const& input = ST ? b.increments[0] : b.trial;
        auto& out = ST ? b.trial : b.increments[b.stage];
        auto const& op = basis<D, P, G, ST>();
        scratch().apply(op, b.cells, b.count, input.density.data(), input.higher.data(),
            b.initial().density.data(), w.faces.size(), w.faces.data(), w.mass.data(),
            {out.density.data(), out.higher.data(), b.transfers.data(),
                b.transfers.size() / b.count, scale, b.weight});
    }
};

}    // namespace astro_cuda::species_device
