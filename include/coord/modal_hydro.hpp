// Single-locality mapped Euler and advection. Static mesh, synchronized SSP RK.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <ratio>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "coord/modal.hpp"
#include "euler_state.hpp"
#include "runge_kutta.hpp"

namespace coord::modal {

template <int D>
struct Advection {
    using State = std::array<double, 1>;
    static constexpr int fields = 1;
    Point<D> velocity;

    double rate(State const &, Metric<D> const &g) const {
        double sum = 0;
        for (auto const &row : g.G) {
            double speed = 0;
            for (int a = 0; a < D; ++a) speed += row[a] * velocity[a];
            sum += std::abs(speed);
        }
        return sum / (2 * g.J);
    }

    State flux(State const &u, int a) const { return {velocity[a] * u[0]}; }

    State riemann(State const &l, State const &r, Point<D> const &normal) const {
        double s = 0;
        for (int a = 0; a < D; ++a) s += normal[a] * velocity[a];
        return {s * (s >= 0 ? l[0] : r[0])};
    }

    double limit(auto const &, auto &) const { return 1; }
};

template <int D, class Gamma = std::ratio<5, 3>>
struct Euler {
    using State = EulerState<double, D, RiemannSolver::llf, Gamma>;
    static constexpr int fields = State::kFields;

    double rate(State const &u, Metric<D> const &g) const {
        auto const gas = u.acoustics();
        double sum = 0;
        for (auto const &row : g.G) {
            double s = 0, length2 = 0;
            for (int a = 0; a < D; ++a) {
                s += row[a] * u[a];
                length2 += row[a] * row[a];
            }
            sum += std::abs(s) * gas.inverseDensity + gas.sound * std::sqrt(length2);
        }
        return sum / (2 * g.J);
    }

    State flux(State const &u, int a) const { return u.flux(a); }

    State riemann(State l, State r, Point<D> const &normal) const {
        // A Householder reflection maps n to sign*e0. Choose the sign to
        // keep the denominator >= 1. Undo the frame on momentum flux only.
        double const sign = normal[0] < 0 ? 1. : -1.;
        auto v = normal;
        v[0] -= sign;
        double const inv = 1 / (1 - sign * normal[0]);
        auto const reflect = [&](State &u) {
            double dot = 0;
            for (int a = 0; a < D; ++a) dot += v[a] * u[a];
            for (int a = 0; a < D; ++a) u[a] -= v[a] * (dot * inv);
        };
        reflect(l);
        reflect(r);
        l[0] *= sign;
        r[0] *= sign;
        auto f = solveRiemannProblem(l, r, 0);
        f[0] *= sign;
        reflect(f);
        return f;
    }

    // |P_k| <= 1 on the entire box, including all hanging-face traces.
    // Fit a conservative enclosure about the physical mean inside the
    // positive density, tracer and internal-energy region. Never clip a mean.
    double limit(auto const &element, auto &u) const {
        auto const m = element.mean(u);
        State width{};
        for (int f = 0; f < State::kFields; ++f) {
            width[f] = std::abs(u[0][f] - m[f]);
            for (std::size_t i = 1; i < u.size(); ++i) width[f] += std::abs(u[i][f]);
        }
        auto const positive = [&](double theta) {
            double const rho = m.getDensity() - theta * width.getDensity();
            if (rho <= 0 || m.getTau() <= theta * width.getTau()) return false;
            double energy = m.getEnergy() - theta * width.getEnergy();
            for (int a = 0; a < D; ++a) {
                double const p = std::abs(m[a]) + theta * width[a];
                energy -= 0.5 * p * p / rho;
            }
            return energy > 0;
        };
        if (positive(1)) return 1;
        if (!positive(0)) return -1;
        double lo = 0, hi = 1;
        for (int i = 0; i < 32; ++i) {
            double const mid = 0.5 * (lo + hi);
            (positive(mid) ? lo : hi) = mid;
        }
        double const theta = lo * (1 - 0x1p-24);
        element.scale(u, m, theta);
        return theta;
    }
};

struct NoSource {};
struct NoAudit {
    void operator()(auto const &...) const {}
};

template <int D, int N, class Law = Euler<D>>
class Operator {
public:
    using State = typename Law::State;
    static constexpr int fields = Law::fields;
    using Cell = Element<D, N>;
    using Modes = typename Cell::template Modes<State>;
    using Field = std::vector<Modes>;
    using Index = forest::Index;
    using Leaf = forest::Leaf<D>;
    using Mortar = forest::Mortar<D>;

    struct Balance {
        State boundary{}, source{};
        double rate = 0;    // Includes degree factor, inverse physical time.
    };

    struct Step {
        double dt = 0;
        double minTheta = 1;
        State boundary{}, source{};
        int retries = 0;
    };

    struct Scratch {
        Field stage, rhs;
    };

    Operator(forest::Connectivity<D> const &mesh, std::vector<Root<D>> roots,
        std::vector<Leaf> leaves, Law law = {})
      : roots_(std::move(roots))
      , leaves_(std::move(leaves))
      , law_(law) {
        if (roots_.size() != mesh.roots()) throw std::invalid_argument("Missing modal roots");
        for (Index i = 0; i < roots_.size(); ++i)
            if (roots_[i].id() != i) throw std::invalid_argument("Misordered modal roots");
        forest::plan(mesh, leaves_, [&](Mortar const &m) {
            if (m.rootSeam) validate(mesh, m);
            faces_.push_back(m);
        }, [&](Index i, forest::RootFace f) { exterior_.push_back({i, f.face}); });
        cells_.reserve(leaves_.size());
        for (auto const &leaf : leaves_) cells_.emplace_back(roots_[leaf.root], leaf);
    }

    std::size_t size() const { return cells_.size(); }
    auto const &faces() const { return faces_; }
    auto const &cell(Index i) const { return cells_[i]; }
    auto const &leaf(Index i) const { return leaves_[i]; }
    auto const &root(Index i) const { return roots_[leaves_[i].root]; }

    Field project(auto const &sample) const {
        Field u(size());
        for (Index i = 0; i < size(); ++i) {
            u[i] = cell(i).project(root(i), leaf(i), sample);
            if (law_.limit(cell(i), u[i]) < 0)
                throw std::domain_error("Inadmissible initial modal mean");
        }
        return u;
    }

    // One canonical solve and two signed weak contributions. Exposed for
    // per-tile checks and time-integrated flux accounting.
    void mortar(Mortar const &m, Field const &u, Field &weak, auto const &audit) const {
        Index const i = m.owner, j = m.peer;
        auto q = rule(i);
        auto const other = rule(j);
        if (other.nodes.size() > q.nodes.size()) q = other;
        detail::integrate<D - 1>(q, [&](Point<D - 1> const &s, double w) {
            auto const p = forest::ownerPoint(m, leaf(i), root(i), s);
            auto const l = Cell::basis(trace(m.ownerFace, m.ownerCoordinates(s)));
            auto const r = Cell::basis(trace(m.peerFace, m.orientation.apply(s)));
            auto const f = numerical(Cell::expand(u[i], l), Cell::expand(u[j], r), p, w);
            lift(weak[i], l, f, -1.);
            lift(weak[j], r, f, 1.);
            audit(m, p, f);
        });
    }

    // Return the pre-mass weak moments. A source supplies physical dU/dt.
    template <class BoundaryData, class Source = NoSource, class Audit = NoAudit>
    Balance residual(Field const &u, Field &weak, double t, BoundaryData const &boundary,
        Source const &source = {}, Audit const &audit = {}) const {
        if (&weak == &u || u.size() != size()) throw std::invalid_argument("Invalid modal field");
        weak.assign(size(), {});
        Balance balance;
        for (Index i = 0; i < size(); ++i) {
            auto const box = forest::bounds(leaf(i));
            detail::integrate<D>(rule(i), [&](Point<D> const &s, double w) {
                auto const g = evaluate(root(i), box, s);
                auto const b = Cell::basis(s);
                auto const v = Cell::expand(u[i], b);
                balance.rate = std::max(balance.rate, law_.rate(v, g));
                if constexpr (Cell::count > 1) {
                    auto const db = Cell::derivatives(s);
                    for (int a = 0; a < D; ++a) {
                        auto const flux = law_.flux(v, a);
                        for (int k = 1; k < Cell::count; ++k) {
                            double grad = 0;
                            for (int d = 0; d < D; ++d) grad += db[k][d] * g.G[d][a];
                            detail::add(weak[i][k], w * grad, flux);
                        }
                    }
                }
                if constexpr (!std::is_same_v<Source, NoSource>) {
                    auto const f = source(g.x, t, v);
                    detail::add(balance.source, w * g.J, f);
                    lift(weak[i], b, f, w * g.J);
                }
            });
        }
        balance.rate *= 2 * N - 1;
        for (auto const &m : faces_) mortar(m, u, weak, audit);
        for (auto const &[i, face] : exterior_) {
            auto const box = forest::bounds(leaf(i));
            detail::integrate<D - 1>(rule(i), [&](Point<D - 1> const &s, double w) {
                auto const p = facePoint(root(i), box, face, s);
                auto const b = Cell::basis(trace(face, s));
                auto const inner = Cell::expand(u[i], b);
                auto const outer = boundary(forest::RootFace{leaf(i).root, face}, p, t, inner);
                auto const f = numerical(inner, outer, p, w);
                detail::add(balance.boundary, 1., f);
                lift(weak[i], b, f, -1.);
                if constexpr (requires { audit.boundary(i, p, f); }) audit.boundary(i, p, f);
            });
        }
        return balance;
    }

    void solve(Field &weak) const {
        if (weak.size() != size()) throw std::invalid_argument("Invalid modal moments");
        for (Index i = 0; i < size(); ++i) cell(i).solve(weak[i]);
    }

    // Low-storage Shu-Osher form. Reject the entire step if a later stage
    // exceeds the sampled CFL or loses an admissible mean.
    template <class BoundaryData, class Source = NoSource, class Audit = NoAudit>
    Step advance(Field &u, Scratch &work, double t, double maxDt, double cfl,
        BoundaryData const &boundary, Source const &source = {}, Audit const &audit = {}) const {
        if (!(cfl > 0 && cfl <= 1 && maxDt > 0 && std::isfinite(maxDt)) ||
            &u == &work.stage || &u == &work.rhs)
            throw std::invalid_argument("Invalid modal step");
        using RK = Rk3Stage3<double>;
        work.stage.resize(size());
        for (int retry = 0; retry <= 12; ++retry) {
            Step step;
            step.retries = retry;
            step.dt = maxDt;
            for (int s = 0; s < RK::stageCount(); ++s) {
                Field const &v = s == 0 ? u : work.stage;
                // A flux-dependent source can wrap the same residual assembly
                // to use the mass fluxes before applying the inverse mass.
                double const ts = t + RK::c(s) * step.dt;
                auto const rates = [&] {
                    if constexpr (requires { source.residual(*this, v, work.rhs, ts, boundary); })
                        return source.residual(*this, v, work.rhs, ts, boundary);
                    else
                        return residual(v, work.rhs, ts, boundary, source);
                }();
                if (s == 0 && rates.rate > 0) step.dt = std::min(maxDt, 0.95 * cfl / rates.rate);
                if (step.dt * rates.rate > cfl || !(t + step.dt > t)) break;
                solve(work.rhs);
                detail::add(step.boundary, step.dt * RK::b(s), rates.boundary);
                detail::add(step.source, step.dt * RK::b(s), rates.source);
                double const b = s == 0 ? 1. : s == 1 ? 0.25 : RK::b(2);
                for (Index i = 0; i < size(); ++i) {
                    for (int k = 0; k < Cell::count; ++k) {
                        for (std::size_t f = 0; f < u[i][k].size(); ++f) {
                            double const base = u[i][k][f];
                            work.stage[i][k][f] = base + b * ((v[i][k][f] - base) +
                                step.dt * work.rhs[i][k][f]);
                        }
                    }
                    step.minTheta = std::min(step.minTheta, law_.limit(cell(i), work.stage[i]));
                    if (step.minTheta < 0) break;
                }
                if (step.minTheta < 0) break;
                audit(s, step, rates, work.stage, work.rhs);
                if (s + 1 == RK::stageCount()) {
                    u.swap(work.stage);
                    return step;
                }
            }
            maxDt = 0.5 * step.dt;
        }
        throw std::domain_error("Mapped RK step exhausted retries");
    }

private:
    std::vector<Root<D>> roots_;
    std::vector<Leaf> leaves_;
    Law law_;
    std::vector<Cell> cells_;
    std::vector<Mortar> faces_;
    std::vector<std::pair<Index, int>> exterior_;

    detail::Rule rule(Index i) const { return detail::rule<N>(root(i).kind(), leaf(i).level); }

    static Point<D> trace(int face, Point<D - 1> const &s) {
        Point<D> t;
        for (int d = 0, j = 0; d < D; ++d)
            t[d] = d == face / 2 ? (face % 2 ? 1. : -1.) : s[j++];
        return t;
    }

    static void lift(Modes &v, typename Cell::Basis const &b, State const &f, double sign) {
        for (int k = 0; k < Cell::count; ++k) detail::add(v[k], sign * b[k], f);
    }

    State numerical(State const &l, State const &r, FacePoint<D> const &p, double w) const {
        double const measure = p.measure();
        auto n = p.area;
        for (double &a : n) a /= measure;
        auto f = law_.riemann(l, r, n);
        for (double &v : f) v *= w * measure;
        return f;
    }

    void validate(forest::Connectivity<D> const &mesh, Mortar const &m) const {
        auto const &link = mesh.link({leaf(m.owner).root, m.ownerFace});
        detail::integrate<D - 1>(detail::gauss<3>(), [&](Point<D - 1> const &s, double) {
            auto const a = forest::ownerPoint(m, leaf(m.owner), root(m.owner), s);
            auto const b = forest::peerPoint(m, leaf(m.peer), root(m.peer), s);
            double const area = a.measure();
            constexpr double tol = 256 * std::numeric_limits<double>::epsilon();
            for (int d = 0; d < D; ++d) {
                double const x = a.x[d] + link.shift[d];
                if (std::abs(x - b.x[d]) > tol * std::max({1., std::abs(a.x[d]), std::abs(x)}) ||
                    std::abs(a.area[d] + b.area[d]) > tol * area)
                    throw std::invalid_argument("Incompatible mapped modal seam");
            }
        });
    }
};

}    // namespace coord::modal
