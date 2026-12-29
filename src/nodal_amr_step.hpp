// Owner-local DGSEM. The predictor and target share each exterior flux.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "nodal_ader.hpp"
#include "nodal_amr.hpp"
#include "nodal_amr_comm.hpp"
#include "nodal_amr_policy.hpp"
#include "nodal_amr_transfer.hpp"
#include "runge_kutta.hpp"

namespace nodal::adaptive {

inline bool active(Mesh const &mesh, amr::Interface f, int level) {
    return level < 0 || (f.half < 0 && mesh.layout[f.left.patch].level == level);
}

inline void faces(Mesh const &mesh, auto visit, int level = -1) {
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        if (!mesh.owns(p) || (level >= 0 && mesh.layout[p].level != level)) continue;
        auto const &box = mesh.layout[p].box;
        for (int d = 0; d < 2; ++d) {
            int const stride = box.strides()[d];
            forEach(box.shrink(d, {0, 1}), [&](amr::Point x) {
                int const i = box.flatten(x);
                visit(amr::Interface{{p, i}, {p, i + stride}, d, -1});
            });
        }
    }
    for (auto const &f : mesh.plan.interfaces)
        if (active(mesh, f, level)) visit(f);
}

inline int endpoint(int axis, int side, int k) {
    int const normal = side * (order - 1);
    return axis == 0 ? normal * order + k : k * order + normal;
}

class Stepper {
    Subcells policy_ = Subcells::llf;
    using Llf = detail::FluxCorrection<2, order, DensityBounds::cubic>;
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
    FaceExchange incoming_;
    std::vector<Cell> working_;

    // Each incident subface has one time history and a fine flux register.
    // During the provisional RK solve history[0] holds the initial fine trace.
    struct Mortar {
        amr::Interface f;
        bool coarseLeft;
        Face fineFlux{};
        std::array<Face, order> history{};
        Bounds fineDensity{};

        // Only ADER needs four samples. Use the spare RK slot for the
        // integral of the provisional flux until reflux is complete.
        Face &provisional() { return history[2]; }
        Face const &provisional() const { return history[2]; }

        amr::Cell cell(bool coarse) const { return coarse == coarseLeft ? f.left : f.right; }
    };
    std::vector<std::vector<Mortar>> split_;

    static void cells(Mesh const &mesh, int level, auto visit) {
        for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
            int const l = mesh.layout[p].level;
            if (level >= 0 && l != level) continue;
            for (auto i = mesh.offset[p]; i < mesh.offset[p + 1]; ++i) visit(i, l);
        }
    }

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

    static void apply(Cell &cell, int axis, bool left, double scale, Face const &flux) {
        if (left) scale = -scale;
        for (int k = 0; k < order; ++k)
            cell[endpoint(axis, left, k)] += scale * flux[k];
    }

    template <bool ader>
    static Face averageFlux(int axis, auto states) {
        auto const flux = [&](int t) {
            auto const [left, right] = states(t);
            Face result;
            for (int k = 0; k < order; ++k)
                result[k] = Hllc::lowFlux(left[k], right[k], axis);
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
        return common;
    }

    // Both owners solve the same Riemann problem with identical operand order.
    // Process local and remote neighbors in mesh order, including corners.
    void exchange(Mesh const &mesh, int level, auto &comm, auto pack, auto consume) {
        bool const remote = level < 0 ? (mesh.matching | mesh.mixed) : (mesh.matching & (1u << level));
        if (!remote) return consume(incoming_);
        incoming_.transfer(comm, [&](Buffers &rows) {
            for (auto const &f : mesh.plan.interfaces) {
                if (!active(mesh, f, level)) continue;
                auto const l = mesh.owner(f.left.patch), r = mesh.owner(f.right.patch);
                if (l == r) continue;
                if (l == mesh.rank) pack(rows[r], f, true);
                if (r == mesh.rank) pack(rows[l], f, false);
            }
        }, consume);
    }

    template <bool ader>
    void surfaces(Mesh const &mesh, Transfer const &transfer, int level,
        std::vector<Cell> const &input, Statistics &trial, auto &comm) {
        auto const local = [&](amr::Interface f, bool left, int t, Statistics &s) {
            auto const i = mesh.index(left ? f.left : f.right);
            bool const coarse = mesh.layout[f.left.patch].level < mesh.layout[f.right.patch].level;
            return trace(ader ? sample(i, t) : input[i], f.axis, left,
                left == coarse ? f.half : -1, transfer, s);
        };
        exchange(mesh, level, comm, [&](auto &row, amr::Interface f, bool left) {
            Statistics ignored;
            for (int t = 0; t < (ader ? order : 1); ++t)
                appendFace(row, local(f, left, t, ignored));
        }, [&](FaceExchange &in) {
            faces(mesh, [&](amr::Interface f) {
                auto const common = averageFlux<ader>(f.axis, [&](int t) {
                    auto const get = [&](bool left) {
                        auto const peer = mesh.owner((left ? f.left : f.right).patch);
                        return peer == mesh.rank ? local(f, left, t, trial) : in.face(peer);
                    };
                    return std::pair{get(true), get(false)};
                });
                int const dl = mesh.layout[f.left.patch].level, dr = mesh.layout[f.right.patch].level;
                if (mesh.owns(f.left.patch))
                    apply(low_[mesh.index(f.left)], f.axis, true, scales_[dl][0],
                        dl < dr ? transfer.restrictChild(common, f.half) : common);
                if (mesh.owns(f.right.patch))
                    apply(low_[mesh.index(f.right)], f.axis, false, scales_[dr][0],
                        dr < dl ? transfer.restrictChild(common, f.half) : common);
            }, level);
        });
    }

    // Only density crosses a matching face for the frozen FV bounds.
    void predictorBounds(Mesh const &mesh, int level, auto &comm) {
        auto const density = [&](amr::Interface f, bool left, int k) {
            return low_[mesh.index(left ? f.left : f.right)][endpoint(f.axis, left, k)].getDensity();
        };
        exchange(mesh, level, comm, [&](auto &row, amr::Interface f, bool left) {
            for (int k = 0; k < order; ++k) row.push_back(density(f, left, k));
        }, [&](FaceExchange &in) {
            faces(mesh, [&](amr::Interface f) {
                for (bool left : {true, false}) {
                    auto const c = left ? f.left : f.right;
                    if (!mesh.owns(c.patch)) continue;
                    auto const peer = mesh.owner((left ? f.right : f.left).patch);
                    auto &b = bounds_[mesh.index(c)];
                    auto const remote = peer != mesh.rank ? in.read(peer, order) : std::span<double const>{};
                    for (int k = 0; k < order; ++k) {
                        auto &range = b[endpoint(f.axis, left, k)];
                        for (int j = f.half < 0 ? k : 0; j < (f.half < 0 ? k + 1 : order); ++j)
                            range.add(remote.empty() ? density(f, !left, j) : remote[j]);
                    }
                }
            }, level);
        });
    }

    // One directional transfer per parent interval, irrespective of the
    // number of child steps. Both endpoints can also belong to this owner.
    void ship(Mesh const &mesh, int level, bool fromCoarse, auto &comm,
        auto prepare, auto pack, auto receive) {
        bool const remote = mesh.mixed & (1u << level);
        if (!remote) {
            for (auto &m : split_[level])
                if (mesh.owns(m.cell(fromCoarse).patch)) prepare(m);
            return;
        }
        incoming_.transfer(comm, [&](Buffers &rows) {
            for (auto &m : split_[level]) {
                if (!mesh.owns(m.cell(fromCoarse).patch)) continue;
                prepare(m);
                auto const peer = mesh.owner(m.cell(!fromCoarse).patch);
                if (peer != mesh.rank) pack(rows[peer], m);
            }
        }, [&](FaceExchange &in) {
            for (auto &m : split_[level]) {
                auto const peer = mesh.owner(m.cell(fromCoarse).patch);
                if (peer != mesh.rank) receive(in, peer, m);
            }
        });
        // These data are inputs to the next Riemann solve or reflux.
        checked(comm, [&] { incoming_.check(); });
    }

    void freezeFine(Mesh const &mesh, Transfer const &transfer, int l, Statistics &trial, auto &comm) {
        ship(mesh, l, false, comm, [&](Mortar &m) {
            m.history[0] = trace(working_[mesh.index(m.cell(false))], m.f.axis,
                !m.coarseLeft, -1, transfer, trial);
        }, [](auto &row, Mortar const &m) { appendFace(row, m.history[0]); },
            [](FaceExchange &in, auto peer, Mortar &m) { m.history[0] = in.face(peer); });
    }

    template <bool ader>
    void coarseTraces(Mesh const &mesh, Transfer const &transfer, int l, Statistics &trial, auto &comm) {
        constexpr int count = ader ? order : 2;
        ship(mesh, l, true, comm, [&](Mortar &m) {
            auto const i = mesh.index(m.cell(true));
            for (int t = 0; t < count; ++t) {
                auto const &cell = ader ? sample(i, t) : (t ? stage_[i] : working_[i]);
                m.history[t] = trace(cell, m.f.axis, m.coarseLeft, m.f.half, transfer, trial);
            }
        }, [](auto &row, Mortar const &m) {
            for (int t = 0; t < count; ++t) appendFace(row, m.history[t]);
        }, [](FaceExchange &in, auto peer, Mortar &m) {
            for (int t = 0; t < count; ++t) m.history[t] = in.face(peer);
        });
    }

    template <bool ader>
    void returnFlux(Mesh const &mesh, int l, auto &comm) {
        ship(mesh, l, false, comm, [&](Mortar &m) {
            if constexpr (ader) {
                auto const &u = working_[mesh.index(m.cell(false))];
                auto const rho = [&](int k) { return u[endpoint(m.f.axis, !m.coarseLeft, k)].getDensity(); };
                m.fineDensity = {rho(0), rho(0)};
                for (int k = 1; k < order; ++k) m.fineDensity.add(rho(k));
            }
        }, [](auto &row, Mortar const &m) {
            appendFace(row, m.fineFlux);
            if constexpr (ader) row.insert(row.end(), {m.fineDensity.lo, m.fineDensity.hi});
        }, [](FaceExchange &in, auto peer, Mortar &m) {
            m.fineFlux = in.face(peer);
            if constexpr (ader) {
                auto const r = in.read(peer, 2);
                m.fineDensity = {r[0], r[1]};
            }
        });
    }

    using RK = Rk10Stage4<double>;

    void addRange(std::size_t i, int axis, bool left, Bounds range) {
        for (int k = 0; k < order; ++k) {
            auto &b = bounds_[i][endpoint(axis, left, k)];
            b.add(range.lo);
            b.add(range.hi);
        }
    }

    template <bool ader>
    void fineSurfaces(Mesh const &mesh, Transfer const &transfer, int l, int sub, int stage,
        std::vector<Cell> const &input, Statistics &trial) {
        int const ratio = amr::refinementRatio();
        std::array<Scale, order> weights{};
        if constexpr (ader) {
            auto const &nodes = Ader::Time::nodes;
            for (int t = 0; t < order; ++t) {
                double const x = (2.0 * sub + 1 + nodes[t]) / ratio - 1;
                for (int i = 1; i < order; ++i) {
                    double w = 1;
                    for (int j = 0; j < order; ++j)
                        if (i != j) w *= (x - nodes[j]) / (nodes[i] - nodes[j]);
                    weights[t][i] = w;
                }
            }
        } else {
            weights[0][1] = (sub + RK::c(stage - 1)) / ratio;
        }
        for (auto &m : split_[l - 1]) {
            if (!mesh.owns(m.cell(false).patch)) continue;
            auto const i = mesh.index(m.cell(false));
            Bounds range{m.history[0][0].getDensity(), m.history[0][0].getDensity()};
            auto const flux = averageFlux<ader>(m.f.axis, [&](int t) {
                auto const fine = trace(ader ? sample(i, t) : input[i], m.f.axis,
                    !m.coarseLeft, -1, transfer, trial);
                Face coarse = m.history[0];
                for (int k = 0; k < order; ++k) {
                    auto const &base = m.history[0][k];
                    for (int j = 1; j < (ader ? order : 2); ++j)
                        coarse[k] += weights[t][j] * (m.history[j][k] - base);
                    if (!admissible(coarse[k])) {
                        coarse[k] = base;
                        ++trial.predictorFallbacks;
                    }
                    range.add(coarse[k].getDensity());
                }
                return m.coarseLeft ? std::pair{coarse, fine} : std::pair{fine, coarse};
            });
            addRange(i, m.f.axis, !m.coarseLeft, range);
            apply(low_[i], m.f.axis, !m.coarseLeft, scales_[l][0], flux);
            double const weight = (ader ? 1.0 : RK::b(stage - 1)) / ratio;
            for (int k = 0; k < order; ++k) m.fineFlux[k] += weight * flux[k];
        }
    }

    template <bool ader>
    void coarseSurfaces(Mesh const &mesh, Transfer const &transfer, int l, int stage,
        std::vector<Cell> const &input, Statistics &trial) {
        for (auto &m : split_[l]) {
            if (!mesh.owns(m.cell(true).patch)) continue;
            auto const i = mesh.index(m.cell(true));
            auto const restricted = [&] {
                if constexpr (ader) {
                    addRange(i, m.f.axis, m.coarseLeft, m.fineDensity);
                    return transfer.restrictChild(m.fineFlux, m.f.half);
                } else {
                    auto const &fine = m.history[0];
                    Bounds range{fine[0].getDensity(), fine[0].getDensity()};
                    for (auto const &v : fine) range.add(v.getDensity());
                    addRange(i, m.f.axis, m.coarseLeft, range);
                    auto const coarse = trace(input[i], m.f.axis, m.coarseLeft, m.f.half, transfer, trial);
                    auto const flux = averageFlux<false>(m.f.axis, [&](int) {
                        return m.coarseLeft ? std::pair{coarse, fine} : std::pair{fine, coarse};
                    });
                    for (int k = 0; k < order; ++k) m.provisional()[k] += RK::b(stage - 1) * flux[k];
                    return transfer.restrictChild(flux, m.f.half);
                }
            }();
            apply(low_[i], m.f.axis, m.coarseLeft, scales_[l][0], restricted);
        }
    }

    static void record(Gas const &v, Statistics &trial) {
        trial.minDensity = std::min(trial.minDensity, v.getDensity());
        trial.minTau = std::min(trial.minTau, v.getTau());
        trial.minPressure = std::min(trial.minPressure,
            Gas::kGammaMinusOne * v.energyResidual(1 / v.getDensity()));
    }

    // Replace the RK provisional flux integral by the sum of the child
    // integrals. restrictChild includes the tangential area fraction.
    void reflux(Mesh const &mesh, Transfer const &transfer, int l, Statistics &trial) {
        for (auto const &m : split_[l]) {
            if (!mesh.owns(m.cell(true).patch)) continue;
            auto &u = stage_[mesh.index(m.cell(true))];
            Face change;
            for (int k = 0; k < order; ++k) change[k] = m.fineFlux[k] - m.provisional()[k];
            apply(u, m.f.axis, m.coarseLeft, RK::cfl() * scales_[l][0],
                transfer.restrictChild(change, m.f.half));
        }
        for (auto const &m : split_[l]) {
            if (!mesh.owns(m.cell(true).patch)) continue;
            auto &u = stage_[mesh.index(m.cell(true))];
            if (bounded(policy_) && !std::all_of(u.begin(), u.end(), meetsSodBounds)) {
                if (!std::all_of(u.begin(), u.end(), admissible))
                    throw std::domain_error("Invalid refluxed nodal update");
                // All child integrals are now in place. Keep the refluxed
                // mean and pay any shortfall from this element alone.
                Cell paid = u;
                if (!detail::redistribute<order>(paid, sodBounds().lower, true))
                    throw std::domain_error("Insufficient nodal reflux budget");
                u = paid;
                ++trial.boundRepairs;
                for (auto const &node : u) record(node, trial);
            }
            for (int k = 0; k < order; ++k) {
                auto const &v = u[endpoint(m.f.axis, m.coarseLeft, k)];
                if (!admissible(v)) throw std::domain_error("Invalid refluxed nodal update");
                record(v, trial);
            }
        }
    }

    template <bool ader>
    void update(Mesh const &mesh, Transfer const &transfer, int level, int sub, int stage,
        Statistics &trial, auto &comm) {
        if (usesHllc(policy_))
            updateWith<ader, Hllc>(mesh, transfer, level, sub, stage, trial, comm);
        else
            updateWith<ader, Llf>(mesh, transfer, level, sub, stage, trial, comm);
    }

    template <bool ader, class Fct>
    void updateWith(Mesh const &mesh, Transfer const &transfer, int level, int sub, int stage,
        Statistics &trial, auto &comm) {
        auto const &initialState = level < 0 ? mesh.state : working_;
        auto const &input = stage == 1 ? initialState : stage_;
        cells(mesh, level, [&](auto i, int l) {
            auto const &scale = scales_[l];
            auto const &u = input[i];
            auto &low = low_[i];
            low = u;
            Fct::forEachLine([&](int axis, int start, int stride) {
                for (int k = 0, j = start; k + 1 < order; ++k, j += stride) {
                    auto const flux = Fct::lowFlux(u[j], u[j + stride], axis);
                    low[j] -= scale[k] * flux;
                    low[j + stride] += scale[k + 1] * flux;
                }
            });
        });
        surfaces<ader>(mesh, transfer, level, input, trial, comm);
        cells(mesh, level, [&](auto i, int) {
            for (int j = 0; j < Fct::kNodes; ++j) {
                constexpr double d = std::numeric_limits<double>::max();
                bounds_[i][j] = {d, -d};
            }
        });
        if (level > mesh.first) fineSurfaces<ader>(mesh, transfer, level, sub, stage, input, trial);
        if (level >= 0 && level < mesh.last) coarseSurfaces<ader>(mesh, transfer, level, stage, input, trial);
        predictorBounds(mesh, level, comm);
        checked(comm, [&] {
            incoming_.check();
            cells(mesh, level, [&](auto i, int l) {
                auto const &scale = scales_[l];
                auto const &low = low_[i];
                for (auto const &v : low)
                    trial.minPredictorPressure =
                        std::min(trial.minPredictorPressure, detail::checkPredictor(v, stage));
                auto const bounds = [&](int j, double) {
                    auto range = bounds_[i][j];
                    range.add(low[j].getDensity());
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
                if (bounded(policy_))
                    detail::boundedUpdate<order>(sodBounds(), low, delta, factor, trial);
                for (int j = 0; j < Fct::kNodes; ++j) {
                    Gas v = bounded(policy_) ? delta[j] : low[j] + factor * delta[j];
                    if (!admissible(v)) throw std::domain_error("Invalid nodal AMR update");
                    if (stage == 5) {
                        auto const &initial = initialState[i][j];
                        auto const increment = v - initial;
                        anchor_[i][j] = initial + 0.9 * increment;
                        v = initial + 0.4 * increment;
                    } else if (stage == 10) {
                        auto const &anchor = anchor_[i][j];
                        v = anchor + 0.6 * (v - anchor);
                    }
                    record(v, trial);
                    stage_[i][j] = v;
                }
            });
        });
    }

    template <bool ader>
    void advance(Mesh const &mesh, Transfer const &transfer, int l, int sub, double dtOverBaseH,
        Statistics &trial, auto &comm) {
        bool const children = l >= 0 && l < mesh.last;
        if (children) {
            for (auto &m : split_[l]) {
                m.fineFlux = {};
                if constexpr (!ader) m.provisional() = {};
            }
        }
        if constexpr (ader) {
            // The local space-time predictor needs no child data. Delay the
            // coarse correction until the final fine fluxes are available.
            cells(mesh, l, [&](auto i, int level) {
                auto const &u = l < 0 ? mesh.state[i] : working_[i];
                auto const q = Ader::predict<double>(u, dtOverBaseH * amr::refinementPower(level),
                    trial.predictorFallbacks);
                stage_[i] = q[0];
                std::copy(q.begin() + 1, q.end(), time_[i].begin());
            });
        } else {
            if (children) freezeFine(mesh, transfer, l, trial, comm);
            for (int stage = 1; stage <= RK::stageCount(); ++stage)
                update<false>(mesh, transfer, l, sub, stage, trial, comm);
        }
        if (children) {
            coarseTraces<ader>(mesh, transfer, l, trial, comm);
            int const ratio = amr::refinementRatio();
            for (int s = 0; s < ratio; ++s)
                advance<ader>(mesh, transfer, l + 1, s, dtOverBaseH / ratio, trial, comm);
            returnFlux<ader>(mesh, l, comm);
            if constexpr (!ader) checked(comm, [&] { reflux(mesh, transfer, l, trial); });
        }
        if constexpr (ader) update<true>(mesh, transfer, l, sub, 1, trial, comm);
        if (l >= 0) cells(mesh, l, [&](auto i, int) { working_[i] = stage_[i]; });
    }

public:
    void setSubcells(Subcells policy) { policy_ = policy; }

    Statistics const &statistics() const { return stats_; }

    double step(Mesh &mesh, Transfer const &transfer, int width, bool ader,
        double remaining, double cfl, bool subcycle, auto &comm) {
        bool const localSteps = subcycle && mesh.first < mesh.last;
        Vote rate{};
        for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
            int const level = localSteps ? mesh.first : mesh.layout[p].level;
            double const invH = width * amr::refinementPower(level);
            for (auto i = mesh.offset[p]; i < mesh.offset[p + 1]; ++i)
                for (auto const &v : mesh.state[i]) {
                    double const irho = 1 / v.getDensity();
                    double const sound = std::sqrt(Gas::kGamma * v.getPressure(irho) * irho);
                    for (int d = 0; d < 2; ++d)
                        rate[d] = std::max(rate[d], invH * (sound + std::abs(v[d] * irho)));
                }
        }
        rate = checked(comm, [&] {
            auto const n = mesh.state.size();
            if (mesh.matching || mesh.mixed) incoming_.resize(comm.size);
            scales_.resize(mesh.last + 1);
            if (ader) time_.resize(n);
            else anchor_.resize(n);
            stage_.resize(n);
            low_.resize(n);
            bounds_.resize(n);
            if (localSteps) {
                // A rejected child step must roll back every level, including
                // previously completed siblings and all provisional statistics.
                working_ = mesh.state;
                split_.resize(mesh.last);
                for (auto &list : split_) list.clear();
                for (auto const &f : mesh.plan.interfaces) {
                    if (f.half < 0) continue;
                    int const dl = mesh.layout[f.left.patch].level, dr = mesh.layout[f.right.patch].level;
                    split_[std::min(dl, dr)].push_back({f, dl < dr});
                }
            }
        }, rate);
        double const ssp = ader ? 1 : RK::cfl();
        double const dt = std::min(remaining, ssp * cfl / (rate[0] + rate[1]));
        for (int l = mesh.first; l <= mesh.last; ++l)
            for (int k = 0; k < order; ++k)
                scales_[l][k] = 2 * (dt / ssp) * width * amr::refinementPower(localSteps ? mesh.first : l) /
                    detail::Line<order>::weights[k];
        Statistics trial;
        int const level = localSteps ? mesh.first : -1;
        if (ader) {
            advance<true>(mesh, transfer, level, 0, dt * width, trial, comm);
        } else {
            advance<false>(mesh, transfer, level, 0, dt * width, trial, comm);
        }
        mesh.state.swap(localSteps ? working_ : stage_);
        stats_.accept(trial);
        return dt;
    }

    double step(Mesh &mesh, Transfer const &transfer, int width, bool ader,
        double remaining, double cfl, bool subcycle = false) {
        Serial comm;
        return step(mesh, transfer, width, ader, remaining, cfl, subcycle, comm);
    }
};

}    // namespace nodal::adaptive
