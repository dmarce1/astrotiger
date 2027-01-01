// Synchronized integration, with all rejected data confined to scratch.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

#include "coord/nodal_hydro.hpp"
#include "nodal_ader.hpp"

namespace coord::nodal {

enum class Method { rk, ader };

template <int D, int N, class Law = modal::Euler<D>>
class Stepper {
    using Op = Operator<D, N, Law>;
    using Field = typename Op::Field;
    using Modes = typename Op::Modes;
    using State = typename Op::State;
    using Flags = typename Op::Flags;
    using RK = typename RungeKutta<double, N>::type;
    using Time = ::nodal::detail::AderPredictor<D, N>;

public:
    struct Step {
        State boundary{}, source{};
        double dt, minTheta = 1;
        int retries = 0;
    };

    template <class Boundary, class Source = modal::NoSource>
    Step advance(Op const &op, Field &u, double t, double maxDt, double cfl, Method method,
        Boundary const &boundary, Source const &source = {}, Flags flags = {}) {
        if (!(cfl > 0 && cfl <= 1 && maxDt > 0 && std::isfinite(maxDt)) ||
            u.size() != op.size() || (!flags.empty() && flags.size() != op.size()))
            throw std::invalid_argument("Invalid mapped nodal step");
        double rate = 0;
        for (forest::Index i = 0; i < op.size(); ++i)
            for (int k = 0; k < Op::Cell::count; ++k)
                rate = std::max(rate, op.rate(i, k, u[i][k], !flags.empty() && flags[i]));
        double dt = rate > 0 ? std::min(maxDt, 0.95 * cfl / rate) : maxDt;
        trial_.resize(op.size());
        for (int retry = 0; retry <= 12 && t + dt > t; ++retry, dt *= 0.5) {
            Step step;
            step.dt = dt;
            step.retries = retry;
            bool const ok = method == Method::ader ?
                ader(op, u, t, cfl, step, boundary, source, flags) :
                rk(op, u, t, cfl, step, boundary, source, flags);
            if (ok) {
                u.swap(trial_);
                return step;
            }
        }
        throw std::domain_error("Mapped nodal step exhausted retries");
    }

private:
    Field trial_, rhs_;
    std::array<Field, N> slices_;    // Only allocated as needed. RK4 borrows slice zero.

    bool correct(Op const &op, Field const &stage, double time, double weight, double cfl,
        Step &step, auto const &boundary, auto const &source, Flags flags) {
        auto const balance = op.residual(stage, rhs_, time, boundary, source, {}, flags);
        if (!(step.dt * balance.rate <= cfl)) return false;
        modal::detail::add(step.boundary, step.dt * weight, balance.boundary);
        modal::detail::add(step.source, step.dt * weight, balance.source);
        op.solve(rhs_);
        return true;
    }

    bool rk(Op const &op, Field const &u, double t, double cfl, Step &step,
        auto const &boundary, auto const &source, Flags flags) {
        if constexpr (N == 4) slices_[0].resize(op.size());
        for (int s = 0; s < RK::stageCount(); ++s) {
            auto const &stage = s == 0 ? u : trial_;
            if (!correct(op, stage, t + RK::c(s) * step.dt, RK::b(s), cfl,
                    step, boundary, source, flags)) return false;
            for (forest::Index i = 0; i < op.size(); ++i) {
                for (int k = 0; k < Op::Cell::count; ++k) {
                    for (int f = 0; f < Op::fields; ++f) {
                        double const base = u[i][k][f];
                        double const delta = step.dt * rhs_[i][k][f];
                        double const v = stage[i][k][f];
                        double &out = trial_[i][k][f];
                        if constexpr (N == 4) {
                            // SSPRK(10,4), Ketcheson (2008), algorithm 3.
                            out = v + delta / 6;
                            if (s == 4) {
                                slices_[0][i][k][f] = 0.36 * (out - base);
                                out = base + 0.4 * (out - base);
                            } else if (s == 9) {
                                out = base + slices_[0][i][k][f] + 0.6 * (out - base);
                            }
                        } else {
                            double const b = s == 0 ? 1. : N == 2 ? 0.5 : s == 1 ? 0.25 : RK::b(2);
                            out = base + b * (v - base + delta);
                        }
                    }
                }
                step.minTheta = std::min(step.minTheta, op.limit(i, trial_[i]));
                if (step.minTheta < 0) return false;
            }
        }
        return true;
    }

    // Same weak time solve as nodal_ader.hpp, with dt/2 since the physical
    // gradients have already absorbed the complete spatial transformation.
    static constexpr auto integral = [] {
        using A = dg_detail::NodalMatrices<N, Quadrature::gaussLegendre>;
        auto matrix = dg_detail::multiply(A::liftRight, A::right);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) matrix[i][j] -= A::weak[i][j];
        return dg_detail::inverse(matrix);
    }();

    static double timeNode(int s) { return 0.5 * (1 + Time::Time::nodes[s]); }

    bool ader(Op const &op, Field const &u, double t, double cfl, Step &step,
        auto const &boundary, auto const &source, Flags flags) {
        for (auto &v : slices_) v.resize(op.size());
        for (forest::Index i = 0; i < op.size(); ++i) {
            // Frozen FV states still participate in every common time mortar.
            for (auto &v : slices_) v[i] = u[i];
            if (!flags.empty() && flags[i]) continue;
            for (int sweep = 1; sweep < N; ++sweep) {
                for (int s = 0; s < N; ++s) {
                    op.localRate(i, slices_[s][i], trial_[i], t + step.dt * timeNode(s), source);
                    slices_[s][i] = trial_[i];
                }
                for (int k = 0; k < Op::Cell::count; ++k) {
                    for (int f = 0; f < Op::fields; ++f) {
                        std::array<double, N> column;
                        for (int s = 0; s < N; ++s) column[s] = slices_[s][i][k][f];
                        for (int s = 0; s < N; ++s) {
                            auto const &row = dg_detail::coefficients<double, integral>[s];
                            slices_[s][i][k][f] = u[i][k][f] +
                                0.5 * step.dt * dg_detail::dot(row, column.data());
                        }
                    }
                }
                for (auto &v : slices_) {
                    step.minTheta = std::min(step.minTheta, op.limit(i, v[i]));
                    if (step.minTheta < 0) return false;
                }
            }
        }
        trial_ = u;
        for (int s = 0; s < N; ++s) {
            if (!correct(op, slices_[s], t + step.dt * timeNode(s), Time::weights[s], cfl,
                    step, boundary, source, flags)) return false;
            for (forest::Index i = 0; i < op.size(); ++i)
                for (int k = 0; k < Op::Cell::count; ++k)
                    modal::detail::add(trial_[i][k], step.dt * Time::weights[s], rhs_[i][k]);
        }
        for (forest::Index i = 0; i < op.size(); ++i) {
            step.minTheta = std::min(step.minTheta, op.limit(i, trial_[i]));
            if (step.minTheta < 0) return false;
        }
        return true;
    }
};

}    // namespace coord::nodal
