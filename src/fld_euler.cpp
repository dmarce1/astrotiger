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
#include "thermal_root.hpp"

namespace fld {
namespace ed = euler_detail;

Euler::Euler(Layout const &layout, int width, EulerMedium m, Gas::Initial const &initial,
    Initial const &radiation, Options opts)
  : Euler(std::make_unique<Impl>(layout, width, m, opts)) {
    impl_->gas.initialize(initial);
    ed::checked([&] {
        for (std::size_t p = 0; p < layout.size(); ++p) {
            if (!gas().owns(p)) continue;
            auto const &[level, box] = layout[p];
            forEach(box, [&](auto const &x) {
                double const e = radiation(level, x);
                if (!(e >= 0 && std::isfinite(e)))
                    throw std::invalid_argument("Invalid initial gray energy");
                impl_->light[impl_->offsets[p] + box.flatten(x)] = e;
            });
        }
    });
}

Euler::Euler(std::unique_ptr<Impl> state) : impl_(std::move(state)) {}
Euler::~Euler() = default;
Euler::Gas const &Euler::gas() const { return impl_->gas; }
Euler::Gas &Euler::candidateGas() { return impl_->gas; }
EulerMedium Euler::medium() const { return impl_->medium; }
std::size_t Euler::ownedCells() const { return impl_->light.size(); }
double Euler::time() const { return impl_->time; }
std::size_t Euler::steps() const { return impl_->steps; }

std::span<double const> Euler::radiation(std::size_t p) const {
    auto const &a = impl_->offsets;
    if (p >= gas().size()) throw std::out_of_range("FLD patch index");
    return std::span<double const>(impl_->light).subspan(a[p], a[p + 1] - a[p]);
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
    auto const m = s.medium;
    double const end = start + dt;
    bool const valid = time() == start && dt > 0 && end > start && std::isfinite(end) &&
        steps() < std::numeric_limits<std::size_t>::max();
    double const tick = valid ? dt : 0.;
    auto const vote = ed::dist::maximum({tick, -tick, start, -start});
    if (!vote[0] || vote[0] != -vote[1] || vote[2] != -vote[3])
        throw std::invalid_argument("Inconsistent accepted FLD gas interval");

    if (!m.fixedMaterial) s.mechanics(dt);
    // Work = (v + dv/2).dp is the exact kinetic increment at fixed rho.
    // Use the same increment with opposite sign in the radiation budget.
    s.cells([&](auto p, auto j, auto i) {
        auto const &u = gas().state(p);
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
    auto const solve = s.diffusion.advance(s.trial, std::array{m.absorption + m.scattering}, c.c * dt);

    // Eliminate the backward Euler radiation unknown. With q = c dt kappa,
    // h + q/(1+q) a T(h)^4 = h_old + q/(1+q) E*. Reconstruct radiation
    // from its own equation to avoid losing the smaller reservoir.
    ed::checked([&] {
        if (!accept) throw std::runtime_error("FLD gas interval rejected");
        if (!m.absorption) return;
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

void Euler::Impl::publish() {
    // Lift the constant acceleration to a Galilean boost of every mode.
    // Cooling blends toward a cold flow of the same density polynomial
    // and final mean velocity. This preserves admissibility and the mean
    // momentum. Heating needs just the constant energy mode.
    cells([&](auto p, auto j, auto i) {
        light[i] = trial[2 * i];
        if (medium.fixedMaterial && !medium.absorption) return;
        auto &u = gas.state(p);
        double const next = trial[2 * i + 1];
        double const old = medium.absorption ? heat(u, j) : next;
        double const ratio = medium.absorption ? next / old : 1.;
        double const cool = std::min(1., ratio);
        ed::Trace const zero{};
        auto const &dv = medium.fixedMaterial ? zero : change[i];
        std::array<double, 3> v{};
        double kinetic = 0.;
        if (cool < 1.) for (int d = 0; d < 3; ++d) {
            v[d] = u[d][0][j] / u[3][0][j] + dv[d];
            kinetic = std::fma(.5 * v[d], v[d], kinetic);
        }
        double const tau = medium.absorption ? std::pow(ratio, 1. / Gas::State::kGamma) : 1.;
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
            if (medium.absorption) u[5][k][j] *= tau;
        }
    });
}

}    // namespace fld
