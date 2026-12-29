// Synchronized DGSEM. The predictor and target share each exterior flux.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "nodal_ader.hpp"
#include "nodal_amr.hpp"
#include "nodal_amr_transfer.hpp"

namespace nodal::adaptive {

inline void faces(Mesh const &mesh, auto visit) {
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        auto const &box = mesh.layout[p].box;
        for (int d = 0; d < 2; ++d) {
            int const stride = box.strides()[d];
            forEach(box.shrink(d, {0, 1}), [&](amr::Point x) {
                int const i = box.flatten(x);
                visit(amr::Interface{{p, i}, {p, i + stride}, d, -1});
            });
        }
    }
    for (auto const &face : mesh.plan.interfaces) visit(face);
}

inline int endpoint(int axis, int side, int k) {
    int const normal = side * (order - 1);
    return axis == 0 ? normal * order + k : k * order + normal;
}

class Stepper {
    using Fct = detail::FluxCorrection<2, order, DensityBounds::cubic>;
    using Hllc = detail::FluxCorrection<2, order, DensityBounds::cubic, RiemannSolver::hllc>;
    using Ader = detail::AderPredictor<2, order>;
    using Scale = std::array<double, order>;
    struct Bounds {
        double lo, hi;
        void add(double x) {
            lo = std::min(lo, x);
            hi = std::max(hi, x);
        }
    };

    std::vector<Cell> stage_, anchor_, low_;
    // The first ADER sample is dead after its cell correction. Reuse
    // the stage buffer for it until that correction writes the result.
    std::vector<std::array<Cell, order - 1>> time_;
    std::vector<std::array<Bounds, order * order>> bounds_;
    std::vector<Scale> scales_;
    Statistics stats_;

    Cell const &sample(std::size_t i, int t) const {
        return t ? time_[i][t - 1] : stage_[i];
    }

    static Face trace(Cell const &u, int axis, int side, int half,
        Transfer const &transfer, Statistics &trial) {
        Face face;
        for (int k = 0; k < order; ++k) face[k] = u[endpoint(axis, side, k)];
        if (half < 0) return face;
        face = transfer.prolong(face, half);
        if (!std::all_of(face.begin(), face.end(), admissible)) {
            // A positive nodal polynomial may undershoot between points.
            // Repair only the Riemann data on this mortar.
            Gas const center = mean(u);
            double theta = 1;
            for (auto const &v : face)
                theta = detail::positivityFactor(center, Gas(v - center), theta);
            for (auto &v : face) v = center + theta * (v - center);
            ++trial.rescales;
        }
        return face;
    }

    template <bool ader>
    void surfaces(Mesh const &mesh, Transfer const &transfer,
        std::vector<Cell> const &input, Statistics &trial) {
        faces(mesh, [&](amr::Interface f) {
            auto const l = mesh.index(f.left), r = mesh.index(f.right);
            int const dl = mesh.layout[f.left.patch].level, dr = mesh.layout[f.right.patch].level;
            auto const flux = [&](int t) {
                auto const &ul = ader ? sample(l, t) : input[l];
                auto const &ur = ader ? sample(r, t) : input[r];
                auto const left = trace(ul, f.axis, 1, dl < dr ? f.half : -1, transfer, trial);
                auto const right = trace(ur, f.axis, 0, dr < dl ? f.half : -1, transfer, trial);
                Face result;
                for (int k = 0; k < order; ++k)
                    result[k] = Hllc::lowFlux(left[k], right[k], f.axis);
                return result;
            };
            auto common = flux(0);
            if constexpr (ader) {
                auto const first = common;
                for (int t = 1; t < order; ++t) {
                    auto const next = flux(t);
                    for (int k = 0; k < order; ++k)
                        common[k] += Ader::weights[t] * (next[k] - first[k]);
                }
            }
            // restrictChild already includes the subface area fraction.
            auto const apply = [&](std::size_t i, int level, int side, Face const &value) {
                double const scale = side ? -scales_[level][0] : scales_[level][0];
                for (int k = 0; k < order; ++k)
                    low_[i][endpoint(f.axis, side, k)] += scale * value[k];
            };
            apply(l, dl, 1, dl < dr ? transfer.restrictChild(common, f.half) : common);
            apply(r, dr, 0, dr < dl ? transfer.restrictChild(common, f.half) : common);
        });
    }

    void predictorBounds(Mesh const &mesh, int stage, Statistics &trial) {
        // Freeze the full FV stencil before applying any cell corrections.
        for (std::size_t i = 0; i < low_.size(); ++i) {
            for (int j = 0; j < Fct::kNodes; ++j) {
                auto const &v = low_[i][j];
                trial.minPredictorPressure =
                    std::min(trial.minPredictorPressure, detail::checkPredictor(v, stage));
                bounds_[i][j] = {v.getDensity(), v.getDensity()};
            }
        }
        faces(mesh, [&](amr::Interface f) {
            auto const l = mesh.index(f.left), r = mesh.index(f.right);
            // Matching faces have a unique neighbor per point. On a split
            // face use the range of incident traces, never extrapolated extrema.
            for (int k = 0; k < order; ++k) {
                int const a = endpoint(f.axis, 1, k);
                for (int j = f.half < 0 ? k : 0; j < (f.half < 0 ? k + 1 : order); ++j) {
                    int const b = endpoint(f.axis, 0, j);
                    bounds_[l][a].add(low_[r][b].getDensity());
                    bounds_[r][b].add(low_[l][a].getDensity());
                }
            }
        });
    }

    template <bool ader>
    void update(Mesh const &mesh, Transfer const &transfer, double dtOverBaseH, int stage, Statistics &trial) {
        auto const &input = stage == 1 ? mesh.state : stage_;
        for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
            int const level = mesh.layout[p].level;
            auto const &scale = scales_[level];
            for (auto i = mesh.offset[p]; i < mesh.offset[p + 1]; ++i) {
                auto const &u = input[i];
                if constexpr (ader) {
                    auto const q = Ader::predict<double>(u, dtOverBaseH * amr::refinementPower(level),
                        trial.predictorFallbacks);
                    stage_[i] = q[0];
                    std::copy(q.begin() + 1, q.end(), time_[i].begin());
                }
                auto &low = low_[i];
                low = u;
                Fct::forEachLine([&](int axis, int start, int stride) {
                    for (int k = 0, j = start; k + 1 < order; ++k, j += stride) {
                        auto const flux = Fct::lowFlux(u[j], u[j + stride], axis);
                        low[j] -= scale[k] * flux;
                        low[j + stride] += scale[k + 1] * flux;
                    }
                });
            }
        }
        surfaces<ader>(mesh, transfer, input, trial);
        predictorBounds(mesh, stage, trial);
        for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
            auto const &scale = scales_[mesh.layout[p].level];
            for (auto i = mesh.offset[p]; i < mesh.offset[p + 1]; ++i) {
                auto const &low = low_[i];
                auto const bounds = [&](int j, double) {
                    auto range = bounds_[i][j];
                    for (int s : {1, order}) {
                        if (j / s % order > 0) range.add(low[j - s].getDensity());
                        if (j / s % order < order - 1) range.add(low[j + s].getDensity());
                    }
                    return std::pair{range.lo, range.hi};
                };
                auto const timeFlux = [&] {
                    if constexpr (ader) {
                        return [&](int j, int axis) {
                            Gas const first = sample(i, 0)[j].flux(axis);
                            Gas average = first;
                            for (int t = 1; t < order; ++t)
                                average += Ader::weights[t] * (sample(i, t)[j].flux(axis) - first);
                            return average;
                        };
                    } else {
                        return nullptr;
                    }
                }();
                Cell delta{};
                double const factor = Fct::apply(
                    [&](int j) -> Gas const & { return input[i][j]; },
                    [&](int j) -> Gas const & { return low[j]; }, bounds, scale, delta, trial, 0., timeFlux);
                for (int j = 0; j < Fct::kNodes; ++j) {
                    Gas v = low[j] + factor * delta[j];
                    if (!admissible(v)) throw std::domain_error("Invalid nodal AMR update");
                    if (stage == 5) {
                        auto const &initial = mesh.state[i][j];
                        auto const increment = v - initial;
                        anchor_[i][j] = initial + 0.9 * increment;
                        v = initial + 0.4 * increment;
                    } else if (stage == 10) {
                        auto const &anchor = anchor_[i][j];
                        v = anchor + 0.6 * (v - anchor);
                    }
                    trial.minDensity = std::min(trial.minDensity, v.getDensity());
                    trial.minTau = std::min(trial.minTau, v.getTau());
                    trial.minPressure = std::min(trial.minPressure,
                        Gas::kGammaMinusOne * v.energyResidual(1 / v.getDensity()));
                    stage_[i][j] = v;
                }
            }
        }
    }

public:
    Statistics const &statistics() const { return stats_; }

    double step(Mesh &mesh, Transfer const &transfer, int width, bool ader,
        double remaining, double cfl) {
        std::array<double, 2> rate{};
        int levels = 0;
        for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
            int const level = mesh.layout[p].level;
            levels = std::max(levels, level + 1);
            double const invH = width * amr::refinementPower(level);
            for (auto i = mesh.offset[p]; i < mesh.offset[p + 1]; ++i)
                for (auto const &v : mesh.state[i]) {
                    double const irho = 1 / v.getDensity();
                    double const sound = std::sqrt(Gas::kGamma * v.getPressure(irho) * irho);
                    for (int d = 0; d < 2; ++d)
                        rate[d] = std::max(rate[d], invH * (sound + std::abs(v[d] * irho)));
                }
        }
        double const ssp = ader ? 1 : 6;
        double const dt = std::min(remaining, ssp * cfl / (rate[0] + rate[1]));
        scales_.resize(levels);
        for (int l = 0; l < levels; ++l)
            for (int k = 0; k < order; ++k)
                scales_[l][k] = 2 * (dt / ssp) * width * amr::refinementPower(l) /
                    detail::Line<order>::weights[k];
        auto const n = mesh.state.size();
        stage_.resize(n);
        low_.resize(n);
        bounds_.resize(n);
        Statistics trial;
        if (ader) {
            time_.resize(n);
            update<true>(mesh, transfer, dt * width, 1, trial);
        } else {
            anchor_.resize(n);
            for (int stage = 1; stage <= 10; ++stage)
                update<false>(mesh, transfer, 0, stage, trial);
        }
        mesh.state.swap(stage_);
        stats_.accept(trial);
        return dt;
    }
};

}    // namespace nodal::adaptive
