// Host DG operators and ordered lifts for CUDA species face transport.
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
        std::vector<std::size_t> slots;
        std::vector<double> mass;
    };
    std::unique_ptr<Work> work_;

    // Only finish() uses staging buffers. It is synchronous and cannot
    // suspend the calling HPX task between prepare() and the final lift.
    struct Scratch {
        FaceDevice device;
        std::vector<double> result;
    };
    static Scratch& scratch() {
        static thread_local Scratch buffers;
        return buffers;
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
        static FaceBasis const table = [] {
            FaceBasis t{M, H, Q, K, {}};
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
        w.slots.clear();
        w.mass.clear();
        w.faces.reserve(D * cells);
        w.slots.reserve(D * cells);
        w.mass.reserve(D * cells * kModeSize<D - 1 + ST, P, G>);
    }

    template <std::size_t H>
    void record(int dim, std::size_t slot, std::size_t l, std::size_t r, int boundary,
        std::array<double, H> const& mass) {
        auto& w = *work_;
        w.faces.push_back({l, r, dim, boundary});
        w.slots.push_back(slot);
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
        auto& [device, result] = scratch();
        device.prepare(op, b.cells, b.count, input.density.data(), input.higher.data(),
            b.initial().density.data());
        // Bound the staging area to 8 MiB or one whole face. Restore the
        // CPU addition order, including self-neighbors on periodic seams.
        constexpr int K = kModeSize<D - 1, P, G>;
        std::size_t const stride = b.transfers.size() / b.count;
        std::size_t const size = std::size_t(b.count) * K;
        auto const batch = std::min(w.faces.size(), std::max<std::size_t>(1, (1u << 20) / size));
        result.resize(batch * size);
        for (std::size_t first = 0; first < w.faces.size(); first += batch) {
            auto const n = std::min(batch, w.faces.size() - first);
            device.project(n, &w.faces[first], &w.mass[first * op.faceModes], result.data());
            auto const* row = result.data();
            for (std::size_t i = first; i < first + n; ++i) {
                auto const& face = w.faces[i];
                for (int s = 0; s < b.count; ++s, row += K) {
                    std::array<double, K> integral;
                    std::copy_n(row, K, integral.begin());
                    b.transfers[s * stride + w.slots[i]] += b.weight * integral[0];
                    if (face.boundary >= 0)
                        out.add(s, face.left,
                            dgLift<double, D, P, G>(dg::toFace(face.dim, 1), integral), -scale);
                    if (face.boundary <= 0)
                        out.add(s, face.right,
                            dgLift<double, D, P, G>(dg::toFace(face.dim, -1), integral), scale);
                }
            }
        }
    }
};

}    // namespace astro_cuda::species_device
