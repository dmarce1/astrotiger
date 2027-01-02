#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>

#include "constants.hpp"
#include "fld_euler_detail.hpp"
#ifdef OCTOII_FLD_CUDA
#include "fld_gpu.hpp"
#endif
#include "planck.hpp"
#include "thermal_root.hpp"

namespace fld {
namespace ed = euler_detail;

Euler::Euler(Layout const &layout, int width, EulerMedium m, Gas::Initial const &initial,
    Initial const &radiation, Options opts)
  : Euler(layout, width, std::move(m), initial,
        [&](int level, auto const &x, std::span<double> values) {
            if (values.size() != 1) throw std::invalid_argument("Expected a multigroup initializer");
            values[0] = radiation(level, x);
        }, opts) {}

Euler::Euler(Layout const &layout, int width, EulerMedium m, Gas::Initial const &initial,
    GroupInitial const &radiation, Options opts)
  : Euler(Impl::create(layout, width, std::move(m), opts)) {
    impl_->gas.initialize(initial);
    ed::checked([&] {
        for (std::size_t p = 0; p < layout.size(); ++p) {
            if (!gas().owns(p)) continue;
            auto const &[level, box] = layout[p];
            forEach(box, [&](auto const &x) {
                auto const i = impl_->offsets[p] + box.flatten(x);
                auto row = std::span(impl_->light).subspan(i * groups(), groups());
                radiation(level, x, row);
                for (double e : row)
                    if (!(e >= 0 && std::isfinite(e)))
                        throw std::invalid_argument("Invalid initial FLD energy");
            });
        }
    });
}

Euler::Euler(std::unique_ptr<Impl> state) : impl_(std::move(state)) {}
Euler::~Euler() = default;
Euler::Gas const &Euler::gas() const { return impl_->gas; }
Euler::Gas &Euler::candidateGas() { return impl_->gas; }
EulerMedium Euler::medium() const { return impl_->medium; }
std::size_t Euler::groups() const { return impl_->groups; }
std::size_t Euler::ownedCells() const { return impl_->offsets.back(); }
double Euler::time() const { return impl_->time; }
std::size_t Euler::steps() const { return impl_->steps; }

double Euler::radiationStepLimit() const {
    return impl_->medium.fixedMaterial ? std::numeric_limits<double>::infinity() : impl_->stepLimit();
}

std::span<double const> Euler::radiation(std::size_t p) const {
    auto const &a = impl_->offsets;
    if (p >= gas().size()) throw std::out_of_range("FLD patch index");
    return std::span<double const>(impl_->light).subspan(groups() * a[p], groups() * (a[p + 1] - a[p]));
}

namespace {
double heat(Euler::Gas::Fields const &u, std::size_t j) {
    double const px = u[0][0][j], py = u[1][0][j], pz = u[2][0][j];
    double const p2 = std::fma(px, px, std::fma(py, py, pz * pz));
    return std::fma(-.5 / u[3][0][j], p2, u[4][0][j]);
}

double fourth(double x) {
    double const y = x * x;
    return y * y;
}
}    // namespace

EulerStep Euler::advance(double stop, amr::TimeStepping stepping, bool accept) {
    auto &s = *impl_;
    double const end = stop > time() && std::isfinite(stop) ? stop : 0.;
    auto const mode = stepping == amr::TimeStepping::patch ? 0. :
        stepping == amr::TimeStepping::synchronized ? 1. : 2.;
    auto const vote = ed::dist::maximum({end, -end, mode, -mode});
    if (!vote[0] || vote[0] != -vote[1] || !vote[2] || vote[2] != -vote[3])
        throw std::invalid_argument("Incompatible FLD gas endpoints");
    if (s.medium.fixedMaterial) return couple(time(), end - time(), accept);

    // Retain just the owned gas coefficients. No shadow hierarchy, remote
    // halo or additional RK stage survives a retry.
    double const target = std::min(end, time() + s.stepLimit());
    if (!(target > time())) throw std::runtime_error("FLD gas clock stalled");
    s.backup.resize(gas().size());
    for (std::size_t p = 0; p < gas().size(); ++p)
        if (gas().owns(p)) s.backup[p] = gas().state(p);
    try {
        double const dt = s.gas.advance(time(), target, stepping);
        return couple(time(), dt, accept);
    } catch (...) {
        for (std::size_t p = 0; p < gas().size(); ++p)
            if (gas().owns(p))
                for (int f = 0; f < 6; ++f)
                    s.gas.state(p)[f].swap(s.backup[p][f]);
        throw;
    }
}

EulerStep Euler::couple(double start, double dt, bool accept) {
    auto &s = *impl_;
    auto const &m = s.medium;
    double const end = start + dt;
    bool const valid = time() == start && dt > 0 && end > start && std::isfinite(end) &&
        steps() < std::numeric_limits<std::size_t>::max();
    double const tick = valid ? dt : 0.;
    auto const vote = ed::dist::maximum({tick, -tick, start, -start});
    if (!vote[0] || vote[0] != -vote[1] || vote[2] != -vote[3])
        throw std::invalid_argument("Inconsistent accepted FLD gas interval");

#ifdef OCTOII_FLD_CUDA
    if (s.options.cuda) {
        // Pack two local fields (specific volume and internal energy)
        // and the G+3 fields needed by the common face exchange.
        auto const n = ownedCells();
        s.cells([&](auto p, auto j, auto i) {
            auto const &u = gas().state(p);
            double const inv = 1. / u[3][0][j];
            s.trial[i] = inv;
            s.trial[n + i] = heat(u, j);
            auto *row = s.trial.data() + 2 * n + i * (s.groups + 3);
            for (int d = 0; d < 3; ++d) row[d] = u[d][0][j] * inv;
            std::copy_n(s.light.data() + i * s.groups, s.groups, row + 3);
        });
        auto const c = getCodeConstants();
        double const temp = (Gas::State::kGamma - 1.) * m.molecularWeight * c.amu / c.kB;
        auto &engine = gpu::Access::get(s.diffusion);
        auto const before = engine.bytes();
        auto const r = engine.moving(s.trial.data(), s.deviceBands, s.extinction.data(),
            {1., 1., temp, c.aR}, dt, c.c * dt, m.fixedMaterial, s.absorbs);
        ed::checked([&] {
            if (!accept) throw std::runtime_error("FLD gas interval rejected");
        });
        s.publish();
        ++s.steps;
        s.time = end;
        return {dt, {r.cycles, r.relativeResidual}, s.faceBytes, engine.bytes() - before - s.faceBytes};
    }
#endif
    if (!m.fixedMaterial) {
        if (s.groups == 1) s.mechanics(dt);
        else s.groupedMechanics(dt);
    }
    // Work = (v + dv/2).dp is the exact kinetic increment at fixed rho.
    // Use the same increment with opposite sign in the radiation budget.
    s.cells([&](auto p, auto j, auto i) {
        auto const &u = gas().state(p);
        if (s.groups > 1) {
            double *const row = s.trial.data() + i * (s.groups + 1);
            if (m.fixedMaterial) std::copy_n(s.light.data() + i * s.groups, s.groups, row);
            row[s.groups] = heat(u, j);
            return;
        }
        double e = s.light[i];
        if (!m.fixedMaterial) {
            auto &delta = s.change[i];
            e += delta[3];
            double const inv = 1. / u[3][0][j];
            double work = 0.;
            for (int d = 0; d < 3; ++d) {
                double const dv = delta[d] * inv;
                work = std::fma(s.trace[i][d] + .5 * dv, delta[d], work);
                delta[d] = dv;
            }
            delta[3] = work;
            e -= work;
        }
        s.trial[2 * i] = e;
        s.trial[2 * i + 1] = heat(u, j);
    });
    auto const c = getCodeConstants();
    auto const before = s.diffusion.bytes();
    auto const solve = s.diffusion.advance(s.trial, s.extinction, c.c * dt);

    // Eliminate the backward Euler radiation unknown. With q = c dt kappa,
    // h + q/(1+q) a T(h)^4 = h_old + q/(1+q) E*. Reconstruct radiation
    // from its own equation to avoid losing the smaller reservoir.
    ed::checked([&] {
        if (!accept) throw std::runtime_error("FLD gas interval rejected");
        if (!s.absorbs) return;
        if (s.groups > 1) return s.thermalGroups(c.c * dt);
        double const q = c.c * dt * m.absorption;
        double const retain = 1. / (1. + q);
        double const emit = q * retain;
        double const temp = (Gas::State::kGamma - 1.) * m.molecularWeight * c.amu / c.kB;
        s.cells([&](auto p, auto j, auto i) {
            auto &e = s.trial[2 * i];
            auto &h = s.trial[2 * i + 1];
            double const factor = temp / gas().state(p)[3][0][j];
            double const coefficient = emit * c.aR * fourth(factor);
            double const next = ::radiation::thermalRoot(std::fma(emit, e, h), coefficient);
            e = std::fma(emit * c.aR, fourth(factor * next), retain * e);
            if (!(next > 0 && e >= 0 && h > 0 && next / h > 0 &&
                    std::isfinite(next / h) && std::isfinite(e)))
                throw std::runtime_error("Inadmissible gray thermal exchange");
            h = next;
        });
    });
    s.publish();
    ++s.steps;
    s.time = end;
    return {dt, solve, s.faceBytes, s.diffusion.bytes() - before};
}

// Same fixed-edge LTE equation as the stationary multigroup source,
// specialized to energies. No angular moments or velocity solve here:
// the gas already received its pressure kick. With w = q/(1+q),
// solve h + sum w_g B_g(T(h)) = h0 + sum w_g E*_g. Its derivative
// is at least one. Store only a single sweep's worth of band data.
void Euler::Impl::thermalGroups(double travel) {
    auto const c = getCodeConstants();
    double const temp = (Gas::State::kGamma - 1.) * medium.molecularWeight * c.amu / c.kB;
    for (std::size_t g = 0; g < groups; ++g) {
        double const a = medium.bands[g].absorption;
        auto &t = thermal[g];
        double const q = travel * a;
        t.retain = 1. / (1. + q);
        t.emit = q > 1. ? 1. - t.retain : q * t.retain;
    }
    cells([&](auto p, auto j, auto i) {
        double *const row = trial.data() + (groups + 1) * i;
        double const factor = temp / gas.state(p)[3][0][j];
        double h = row[groups], budget = h;
        for (std::size_t g = 0; g < groups; ++g)
            budget = std::fma(thermal[g].emit, row[g], budget);
        if (!(h > 0 && std::isfinite(budget)))
            throw std::runtime_error("Invalid multigroup thermal budget");
        double lo = 0., hi = budget;
        for (int it = 0; it < 80; ++it) {
            double const temperature = factor * h;
            double const total = c.aR * fourth(temperature);
            double residual = h - budget, slope = 1., lower = 0.;
            ::radiation::PlanckBandSweep sweep;
            for (std::size_t g = 0; g < groups; ++g) {
                auto &t = thermal[g];
                double const upper = medium.bands[g].upper / temperature;
                if (t.emit) {
                    double const width = medium.bands[g].upper - (g ? medium.bands[g - 1].upper : 0.);
                    auto const band = sweep.integrate(lower, upper, width, temperature);
                    t.blackbody = total * band.fraction;
                    residual = std::fma(t.emit, t.blackbody, residual);
                    slope = std::fma(t.emit * total / h, band.derivative, slope);
                }
                lower = upper;
            }
            double const step = residual / slope;
            if (std::abs(step) <= 8. * std::numeric_limits<double>::epsilon() * h) {
                if (!(h > 0 && h / row[groups] > 0 && std::isfinite(h / row[groups])))
                    throw std::runtime_error("Invalid multigroup gas update");
                for (std::size_t g = 0; g < groups; ++g) {
                    auto const &t = thermal[g];
                    if (t.emit) row[g] = std::fma(t.emit, t.blackbody, t.retain * row[g]);
                }
                row[groups] = h;
                return;
            }
            (step > 0. ? hi : lo) = h;
            double const next = h - step;
            h = next > lo && next <= hi ? next : lo + .5 * (hi - lo);
        }
        throw std::runtime_error("Multigroup thermal exchange failed to converge");
    });
}

void Euler::Impl::publish() {
    // Lift the constant acceleration to a Galilean boost of every mode.
    // Cooling blends toward a cold flow of the same density polynomial
    // and final mean velocity. This preserves admissibility and the mean
    // momentum. Heating needs just the constant energy mode.
    cells([&](auto p, auto j, auto i) {
        auto const *row = trial.data() + i * (groups + 1);
        if (groups == 1) light[i] = row[0];
        else std::copy_n(row, groups, light.data() + i * groups);
        if (medium.fixedMaterial && !absorbs) return;
        auto &u = gas.state(p);
        double const next = row[groups];
        double const old = absorbs ? heat(u, j) : next;
        double const ratio = absorbs ? next / old : 1.;
        double const cool = std::min(1., ratio);
        ed::Trace const zero{};
        double const *dv = medium.fixedMaterial ? zero.data() :
            options.cuda ? trial.data() + (groups + 1) * offsets.back() + 4 * i : change[i].data();
        std::array<double, 3> v{};
        double kinetic = 0.;
        if (cool < 1.) for (int d = 0; d < 3; ++d) {
            v[d] = u[d][0][j] / u[3][0][j] + dv[d];
            kinetic = std::fma(.5 * v[d], v[d], kinetic);
        }
        double const tau = absorbs ? std::pow(ratio, 1. / Gas::State::kGamma) : 1.;
        for (std::size_t k = 0; k < u[3].size(); ++k) {
            double const rho = u[3][k][j];
            double work = 0.;
            for (int d = 0; d < 3; ++d) {
                auto &pMode = u[d][k][j];
                double const dp = rho * dv[d];
                if (k) work = std::fma(dv[d], pMode + .5 * dp, work);
                pMode += dp;
                if (k && cool < 1.) pMode = std::lerp(rho * v[d], pMode, cool);
            }
            auto &energy = u[4][k][j];
            if (!k) energy += dv[3] + (next - old);
            else {
                energy += work;
                if (cool < 1.) energy = std::lerp(rho * kinetic, energy, cool);
            }
            if (absorbs) u[5][k][j] *= tau;
        }
    });
}

}    // namespace fld
