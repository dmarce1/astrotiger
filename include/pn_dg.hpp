// Periodic slab DG with a runtime angular degree and independent spatial order.
// The public state is nodal in space and modal (Legendre integrals) in angle.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "constants.hpp"
#include "dg/dg_nodal.hpp"
#include "imex_runge_kutta.hpp"
#include "pn_exchange.hpp"
#include "pn_slab.hpp"

namespace radiation {

template <int order>
class PnDG {
    using RK = ImexRungeKutta<order>;
    static constexpr int last = RK::stageCount() - 1;
    using Buffer = std::vector<double>;

public:
    using DG = DgNodal<double, 1, order>;
    using Gas = std::array<double, 4>;

    PnDG(int degree, int cells, double dx)
      : angular_(degree)
      , n_(angular_.fields())
      , dx_(dx) {
        if (cells < 1 || !(dx > 0 && std::isfinite(dx)) ||
            std::size_t(cells) > u_.max_size() / order / n_) {
            throw std::invalid_argument("Invalid P_N mesh");
        }
        u_.resize(std::size_t(cells) * order * n_);
        if (n_ == 1) {
            return;    // No transport or scattering workspaces for P0.
        }
        stage_.resize(u_.size());
        for (auto& t : transport_) {
            t.resize(u_.size());
        }
        // ARS(1,1,1) does not use the first (explicit) source.
        for (auto& r : source_) {
            r.resize(u_.size());
        }
        scratch_.resize((order + 3) * n_);
    }

    PnSlab const& angular() const {
        return angular_;
    }

    // Reacquire spans after an advance.
    // x_i = (cell + (DG::nodes[node]+1)/2) dx, with zero-based indices.
    std::span<double> point(int cell, int node) {
        if (std::size_t(cell) >= u_.size() / (n_ * order) || node < 0 || node >= order) {
            throw std::out_of_range("Invalid P_N node");
        }
        return slice(u_, (std::size_t(cell) * order + node) * n_);
    }

    void mean(int cell, std::span<double> result) const {
        if (result.size() != n_ || std::size_t(cell) >= u_.size() / (n_ * order)) {
            throw std::invalid_argument("Wrong P_N mean size");
        }
        // The caller may use a point of this cell for the result.
        auto const first = std::size_t(cell) * order * n_;
        for (std::size_t l = 0; l < n_; ++l) {
            double sum = 0;
            for (int i = 0; i < order; ++i) {
                sum += (.5 * DG::weights[i]) * u_[first + i * n_ + l];
            }
            result[l] = sum;
        }
    }

    // Stationary isotropic scatterers. Time is measured in light crossing units.
    void scatter(double dt, double chi, double ratio = 1) {
        if (
#ifndef NDEBUG
            !std::isfinite(chi) ||
#endif
            !(chi >= 0)) {
            throw std::invalid_argument("Invalid P_N scattering opacity");
        }
        advance<false>(dt, ratio, {}, 0, 0, {0, chi, chi}, 0);
    }

    // One radiation subcycle. Gas (mx,my,mz,Eg) uses the same spatial nodes.
    // P0 requires stationary gas.
    void exchange(double dt, std::span<Gas> gas, double rho, double mu, Opacities opacity,
        double gamma, double ratio = 1) {
        if (gas.size() != u_.size() / n_) {
            throw std::invalid_argument("P_N gas and radiation meshes differ");
        }
        advance<true>(dt, ratio, gas, rho, mu, opacity, gamma);
    }

private:
    PnSlab angular_;
    std::size_t n_;
    double dx_;
    Buffer u_, stage_, scratch_;
    std::array<Buffer, last> transport_;
    std::array<Buffer, order == 1 ? 0 : last> source_;

    std::span<double> slice(Buffer& data, std::size_t pos) const {
        return {data.data() + pos, n_};
    }

    // Add the weak DG derivative. Each periodic face is solved exactly once.
    void transport(Buffer& delta, double scale) {
        auto left = slice(scratch_, order * n_);
        auto right = slice(scratch_, (order + 1) * n_);
        auto face = slice(scratch_, (order + 2) * n_);
        auto const stride = order * n_;
        for (std::size_t j = 0; j < u_.size(); j += stride) {
            auto const k = j + stride == u_.size() ? 0 : j + stride;
            if constexpr (order > 1) {
                for (int i = 0; i < order; ++i) {
                    angular_.flux(slice(stage_, j + i * n_), slice(scratch_, i * n_));
                }
            }
            for (std::size_t l = 0; l < n_; ++l) {
                typename DG::Volume a, b, f;
                for (int i = 0; i < order; ++i) {
                    auto const offset = i * n_ + l;
                    a[i] = stage_[j + offset];
                    b[i] = stage_[k + offset];
                    f[i] = scratch_[offset];
                }
                left[l] = DG::trace(1, a)[0];
                right[l] = DG::trace(0, b)[0];
                if constexpr (order > 1) {
                    auto const weak = DG::weakDerivative(0, f);
                    for (int i = 0; i < order; ++i) {
                        delta[j + i * n_ + l] += scale * weak[i];
                    }
                }
            }
            angular_.upwind(left, right, face);
            for (std::size_t l = 0; l < n_; ++l) {
                auto const a = DG::lift(1, {scale * face[l]});
                auto const b = DG::lift(0, {scale * face[l]});
                for (int i = 0; i < order; ++i) {
                    delta[j + i * n_ + l] -= a[i];
                    delta[k + i * n_ + l] += b[i];
                }
            }
        }
    }

    // Once a node has consumed all previous stages, this storage is dead.
    // Reuse two of its entries until all gas solves have succeeded.
    Buffer& finalGas() {
        if constexpr (order == 1) {
            return transport_[0];
        } else {
            return source_[0];
        }
    }

    // With zero flux the implicit stages are independent across nodes.
    // Keep rates local and defer both energy updates until every solve succeeds.
    void isotropicExchange(double dt, double ratio, std::span<Gas> gas, double rho, double mu,
        Opacities opacity, double gamma) {
        auto& heat = finalGas();
        stage_.resize(u_.size());
        heat.resize(u_.size());
        for (std::size_t j = 0; j < u_.size(); ++j) {
            std::array<double, last> source{};
            for (int s = order == 1 ? 1 : 0; s <= last; ++s) {
                double delta = 0;
                for (int a = 0; a < s; ++a) {
                    delta = std::fma(RK::implicitA(s, a), source[a], delta);
                }
                Gas material = gas[j];
                material[3] -= ratio * delta;
                std::array energy{u_[j] + delta};
                std::array<double, 1> rate;
                pnStage(energy, rate, material, rho, mu, opacity, gamma, RK::implicitA(s, s) * dt,
                    ratio);
                if (s < last) {
                    source[s] = dt * rate[0];
                } else {
                    stage_[j] = energy[0];
                    heat[j] = material[3];
                }
            }
        }
        u_.swap(stage_);
        for (std::size_t j = 0; j < gas.size(); ++j) {
            gas[j][3] = heat[j];
        }
    }

    template <bool coupled>
    void advance(double dt, double ratio, std::span<Gas> gas, double rho, double mu,
        Opacities opacity, double gamma) {
        if (!(dt > 0 && std::isfinite(dt) && ratio >= 1 && std::isfinite(ratio))) {
            throw std::invalid_argument("Invalid P_N timestep or reduced light speed");
        }
        if (n_ == 1) {
            if constexpr (coupled) {
                isotropicExchange(dt, ratio, gas, rho, mu, opacity, gamma);
            }
            return;
        }
        double const c = coupled ? getCodeConstants().c : 1.;
        double const h = dt * c / ratio;
        double const scale = 2 * h / dx_;
        double const z = coupled ? 0. : h * opacity.chi;
        if constexpr (order == 1) {
            stage_ = u_;
            std::fill(transport_[0].begin(), transport_[0].end(), 0.);
            transport(transport_[0], scale);
        }
        for (int s = order == 1 ? 1 : 0; s <= last; ++s) {
            double const diagonal = RK::implicitA(s, s);
            double const damping = coupled ? 1. : 1 / (1 + diagonal * z);
            for (std::size_t j = 0; j < u_.size(); j += n_) {
                auto state = slice(stage_, j);
                auto rate = slice(scratch_, 0);
                Gas material{};
                if constexpr (coupled) {
                    material = gas[j / n_];
                }
                for (std::size_t l = 0; l < n_; ++l) {
                    double t = 0, r = 0;
                    for (int a = 0; a < s; ++a) {
                        t = std::fma(RK::a(s, a), transport_[a][j + l], t);
                        if constexpr (order > 1) {
                            r = std::fma(RK::implicitA(s, a), source_[a][j + l], r);
                        }
                    }
                    state[l] = u_[j + l] + t + r;
                    if constexpr (coupled) {
                        if (l == 0) {
                            material[3] -= ratio * r;
                        } else if (l == 1) {
                            material[0] -= ratio / c * r;
                        }
                    }
                }
                if constexpr (coupled) {
                    pnStage(state, rate, material, rho, mu, opacity, gamma, diagonal * dt, ratio);
                } else {
                    rate[0] = 0.;
                    for (std::size_t l = 1; l < n_; ++l) {
                        state[l] *= damping;
                        rate[l] = -z * state[l];
                    }
                }
                if constexpr (order > 1) {
                    if (s < last) {
                        auto* dest = source_[s].data() + j;
                        if constexpr (coupled) {
                            std::transform(rate.begin(), rate.end(), dest,
                                [dt](double x) { return dt * x; });
                        } else {
                            std::copy(rate.begin(), rate.end(), dest);
                        }
                    }
                }
                if constexpr (coupled) {
                    if (s == last) {
                        finalGas()[j] = material[3];
                        finalGas()[j + 1] = material[0];
                    }
                }
            }
            if (s < last) {
                auto& delta = transport_[s];
                std::fill(delta.begin(), delta.end(), 0.);
                transport(delta, scale);
            }
        }
        if constexpr (coupled) {
            for (std::size_t j = 0; j < gas.size(); ++j) {
                gas[j][3] = finalGas()[j * n_];
                gas[j][0] = finalGas()[j * n_ + 1];
            }
        }
        if constexpr (order == 1) {
            u_.swap(stage_);
        } else {
            // Stiffly accurate source. Only the explicit transport weights
            // differ from the last stage row.
            for (std::size_t j = 0; j < u_.size(); ++j) {
                double value = stage_[j];
                for (int a = 0; a < last; ++a) {
                    value = std::fma(RK::b(a) - RK::a(last, a), transport_[a][j], value);
                }
                u_[j] = value;
            }
            transport(u_, RK::b(last) * scale);
        }
    }
};

}    // namespace radiation
