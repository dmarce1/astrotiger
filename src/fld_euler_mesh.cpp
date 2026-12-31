#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "amr_exchange.hpp"
#include "amr_partition.hpp"
#include "fld_euler_detail.hpp"
#include "options.hpp"

namespace fld {
namespace ed = euler_detail;

Euler::Impl::Impl(Layout const &layout, int width, EulerMedium m, Options opts)
  : gas(width, getOptions().amr.levels, layout,
        ed::dist::partition<3>(layout, getOptions().amr.levels, ed::dist::sites(), false),
        {}, {}, true),
    medium(m), options(opts), diffusion(layout, width, 1., true, opts) {
    if (opts.boundary != Boundary::periodic || opts.cuda || !(m.absorption >= 0) ||
        !(m.scattering >= 0) || !(m.absorption + m.scattering > 0) ||
        !std::isfinite(m.absorption + m.scattering) ||
        !(m.molecularWeight > 0 && std::isfinite(m.molecularWeight)) ||
        gas.reacting() || getOptions().hydro.weno())
        throw std::invalid_argument("Expected a periodic gray DG gas with positive extinction");
    offsets.reserve(gas.size() + 1);
    offsets.push_back(0);
    for (std::size_t p = 0; p < gas.size(); ++p) {
        auto const n = gas.owns(p) ? gas.region(p).box.volume() : 0;
        offsets.push_back(offsets.back() + n);
    }
    light.resize(offsets.back());
    trial.resize(2 * light.size());
    if (!medium.fixedMaterial) plan();
}

// Build only patch interfaces. Interior strides cost no per-face storage.
// Use the geometric plan before Hydro replaces remote indices by halo slots.
void Euler::Impl::plan() {
    auto const &layout = gas.layout();
    amr::ExchangePlanD<3> const plan(layout, gas.baseWidth(),
        amr::validateLayout(layout, gas.baseWidth(), gas.maxLevel()), false);
    peers.resize(ed::dist::sites());
    std::unordered_map<std::uint64_t, ed::Index> ghosts;
    std::vector<std::unordered_set<ed::Index>> sent(peers.size());
    for (auto const &[left, right, axis, half] : plan.interfaces) {
        bool const l = gas.owns(left.patch), r = gas.owns(right.patch);
        if (!l && !r) continue;
        auto slot = [&](amr::Cell c, amr::Cell other) {
            if (gas.owns(c.patch)) {
                auto const i = ed::Index(offsets[c.patch] + c.index);
                if (!gas.owns(other.patch)) {
                    auto const to = gas.owner(other.patch);
                    if (sent[to].insert(i).second) peers[to].send.push_back(i);
                }
                return i;
            }
            auto const key = (std::uint64_t(c.patch) << 32) | unsigned(c.index);
            auto const i = light.size() + ghosts.size();
            if (i >= std::numeric_limits<ed::Index>::max())
                throw std::length_error("Too many FLD face slots");
            auto const [it, fresh] = ghosts.try_emplace(key, ed::Index(i));
            if (fresh) peers[gas.owner(c.patch)].receive.push_back(it->second);
            return it->second;
        };
        int const a = layout[left.patch].level, b = layout[right.patch].level;
        auto scale = [&](int level) {
            double const fraction = 1. / amr::refinementPower(std::max(a, b) - level);
            return gas.baseWidth() * amr::refinementPower(level) * fraction * fraction;
        };
        faces.push_back({slot(left, right), slot(right, left), axis,
            l ? scale(a) : 0., r ? scale(b) : 0.});
    }
    trace.resize(light.size() + ghosts.size());
    change.resize(light.size());
    for (auto const &peer : peers) faceBytes += peer.send.size() * sizeof(ed::Trace);
}

double Euler::Impl::stepLimit() const {
    // Bound the radiation-modified acoustic speed on every active level.
    // The gas integrator applies its own (possibly more restrictive) CFL.
    double rate = 0;
    cells([&](auto p, auto j, auto i) {
        auto const &u = gas.state(p);
        double const inv = 1. / u[3][0][j];
        double const v = inv * (std::abs(u[0][0][j]) + std::abs(u[1][0][j]) +
            std::abs(u[2][0][j]));
        double const cr = std::sqrt((4. / 9.) * light[i] * inv);
        rate = std::max(rate, (v + 3 * cr) * amr::refinementPower(gas.region(p).level));
    });
    rate = ed::dist::maximum({rate, 0., 0., 0.})[0];
    return rate ? .4 / (gas.baseWidth() * rate) : std::numeric_limits<double>::infinity();
}

void Euler::Impl::mechanics(double dt) {
    cells([&](auto p, auto j, auto i) {
        auto const &u = gas.state(p);
        double const inv = 1. / u[3][0][j];
        trace[i] = {u[0][0][j] * inv, u[1][0][j] * inv, u[2][0][j] * inv, light[i]};
        change[i] = {};
    });
    // Thick-limit P = E/3. Advect upwind E and add the same centered
    // pressure flux to radiation enthalpy that supplies gas recoil.
    auto flux = [&](std::size_t a, std::size_t b, int d, double la, double lb) {
        auto const &l = trace[a];
        auto const &r = trace[b];
        double const v = .5 * (l[d] + r[d]);
        double const pressure = (l[3] + r[3]) / 6.;
        double const energy = v * ((v >= 0 ? l[3] : r[3]) + pressure);
        // Subtract the cell's constant pressure before accumulating its
        // divergence. This preserves exact uniform pressure across AMR.
        double const jump = (r[3] - l[3]) / 6.;
        if (la) {
            change[a][d] = std::fma(-la, jump, change[a][d]);
            change[a][3] = std::fma(-la, energy, change[a][3]);
        }
        if (lb) {
            change[b][d] = std::fma(-lb, jump, change[b][d]);
            change[b][3] = std::fma(lb, energy, change[b][3]);
        }
    };
    auto interior = [&] {
        for (std::size_t p = 0; p < gas.size(); ++p) {
            if (!gas.owns(p)) continue;
            auto const &[level, box] = gas.region(p);
            double const scale = dt * gas.baseWidth() * amr::refinementPower(level);
            for (int d = 0; d < 3; ++d) {
                auto const stride = box.strides()[d];
                forEach(box.shrink(d, {0, 1}), [&](auto const &x) {
                    auto const i = offsets[p] + box.flatten(x);
                    flux(i, i + stride, d, scale, scale);
                });
            }
        }
    };
    if (peers.size() == 1) interior();
    else {
        std::vector<std::vector<double>> send(peers.size());
        for (std::size_t p = 0; p < peers.size(); ++p) {
            auto &out = send[p];
            out.reserve(4 * peers[p].send.size());
            for (auto i : peers[p].send)
                out.insert(out.end(), trace[i].begin(), trace[i].end());
        }
        auto const in = ed::dist::exchangeDuring(std::move(send), ed::dist::InteriorWork(interior));
        for (std::size_t p = 0; p < peers.size(); ++p) {
            auto const &slots = peers[p].receive;
            if (in[p].size() != 4 * slots.size()) throw std::logic_error("FLD halo mismatch");
            for (std::size_t j = 0; j < slots.size(); ++j)
                std::copy_n(in[p].data() + 4 * j, 4, trace[slots[j]].begin());
        }
    }
    for (auto const &f : faces)
        flux(f.left, f.right, f.axis, dt * f.leftScale, dt * f.rightScale);
}

}    // namespace fld
