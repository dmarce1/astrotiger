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

std::unique_ptr<Euler::Impl> Euler::Impl::create(Layout const &layout, int width,
    EulerMedium medium, Options opts) {
    if (!opts.cuda) return std::make_unique<Impl>(layout, width, std::move(medium), opts);
    // Do not enter the next halo or checkpoint operation if a peer could
    // not allocate its device hierarchy. Includes owners without leaves.
    std::unique_ptr<Impl> state;
    ed::checked([&] { state = std::make_unique<Impl>(layout, width, std::move(medium), opts); });
    return state;
}

Euler::Impl::Impl(Layout const &layout, int width, EulerMedium m, Options opts)
  : gas(width, getOptions().amr.levels, layout,
        ed::dist::partition<3>(layout, getOptions().amr.levels, ed::dist::sites(), false),
        {}, {}, true),
    medium(std::move(m)), options(opts), diffusion(layout, width, 1., true, opts) {
    auto const &bands = medium.bands;
    auto addOpacity = [&](double absorption, double scattering) {
        double const chi = absorption + scattering;
        if (!(absorption >= 0 && scattering >= 0 && chi > 0 && std::isfinite(chi)))
            throw std::invalid_argument("fld_euler requires positive finite extinction");
        absorbs |= absorption > 0;
        extinction.push_back(chi);
    };
    if (opts.boundary != Boundary::periodic ||
        !(medium.molecularWeight > 0 && std::isfinite(medium.molecularWeight)) ||
        gas.reacting() || getOptions().hydro.weno())
        throw std::invalid_argument("Expected a periodic FLD DG gas");
    if (bands.empty()) addOpacity(medium.absorption, medium.scattering);
    else {
        if (bands.size() < 2 || medium.absorption || medium.scattering ||
            bands.back().upper != std::numeric_limits<double>::infinity())
            throw std::invalid_argument("Invalid FLD group coverage");
        groups = bands.size();
        shift.reserve(groups);
        extinction.reserve(groups);
        double lower = 0;
        for (auto const &band : bands) {
            addOpacity(band.absorption, band.scattering);
            double const upper = band.upper;
            if (!(upper > lower)) throw std::invalid_argument("Unordered FLD group edges");
            // Upwind nu E_nu / E_g at the two faces. Constant spectral
            // density on finite bands, integrable nu^-2 in the last band.
            double const bandwidth = upper - lower;
            if (std::isinf(upper)) shift.push_back({1., 0.});
            else shift.push_back({lower / bandwidth, upper / bandwidth});
            lower = upper;
        }
    }
    if (opts.cuda) {
        deviceBands.reserve(groups);
        if (groups == 1)
            deviceBands.push_back({std::numeric_limits<double>::infinity(), medium.absorption});
        for (auto const &band : bands) deviceBands.push_back({band.upper, band.absorption});
    } else if (groups > 1 && absorbs) thermal.resize(groups);
    offsets.reserve(gas.size() + 1);
    offsets.push_back(0);
    for (std::size_t p = 0; p < gas.size(); ++p) {
        auto const n = gas.owns(p) ? gas.region(p).box.volume() : 0;
        offsets.push_back(offsets.back() + n);
    }
    // CUDA reuses the input for both the returned radiation/heat rows
    // and the four velocity/work increments. No second host change array.
    auto const fields = groups + (opts.cuda ? 5 : 1);
    if (offsets.back() > trial.max_size() / fields)
        throw std::length_error("Too many FLD group values");
    trial.resize(fields * offsets.back());
    if (medium.fixedMaterial) light.resize(groups * offsets.back());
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
            auto const i = offsets.back() + ghosts.size();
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
    trace.resize(offsets.back() + ghosts.size());
    if (!options.cuda) change.resize(offsets.back());
    if (trace.size() > light.max_size() / groups)
        throw std::length_error("Too many FLD halo values");
    light.resize((groups == 1 ? offsets.back() : trace.size()) * groups);
    for (auto const &peer : peers) faceBytes += peer.send.size() * (3 + groups) * sizeof(double);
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
        double const cr = std::sqrt((4. / 9.) * total(i) * inv);
        rate = std::max(rate, (v + 3 * cr) * amr::refinementPower(gas.region(p).level));
    });
    rate = ed::dist::maximum({rate, 0., 0., 0.})[0];
    return rate ? .4 / (gas.baseWidth() * rate) : std::numeric_limits<double>::infinity();
}

void Euler::Impl::interiorFaces(double dt, auto const &flux) const {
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
}

void Euler::Impl::boundaryFaces(double dt, auto const &flux) const {
    for (auto const &f : faces)
        flux(f.left, f.right, f.axis, dt * f.leftScale, dt * f.rightScale);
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
    auto interior = [&] { interiorFaces(dt, flux); };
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
    boundaryFaces(dt, flux);
}

// The same pressure stencil supplies the kick and each band's share
// of the work. Two local face walks avoid three more arrays per band.
void Euler::Impl::groupedMechanics(double dt) {
    cells([&](auto p, auto j, auto i) {
        auto const &u = gas.state(p);
        double const inv = 1. / u[3][0][j];
        trace[i] = {u[0][0][j] * inv, u[1][0][j] * inv, u[2][0][j] * inv, total(i)};
        change[i] = {};
    });
    auto kick = [&](auto a, auto b, int d, double la, double lb) {
        double const jump = (trace[b][3] - trace[a][3]) / 6.;
        double const dv = .5 * (trace[b][d] - trace[a][d]);
        if (la) {
            change[a][d] = std::fma(-la, jump, change[a][d]);
            change[a][3] = std::fma(la, dv, change[a][3]);
        }
        if (lb) {
            change[b][d] = std::fma(-lb, jump, change[b][d]);
            change[b][3] = std::fma(lb, dv, change[b][3]);
        }
    };
    auto interior = [&] { interiorFaces(dt, kick); };
    if (peers.size() == 1) interior();
    else {
        std::vector<std::vector<double>> send(peers.size());
        for (std::size_t p = 0; p < peers.size(); ++p) {
            auto &out = send[p];
            out.reserve((groups + 3) * peers[p].send.size());
            for (auto i : peers[p].send) {
                out.insert(out.end(), trace[i].begin(), trace[i].begin() + 3);
                auto const *e = light.data() + groups * i;
                out.insert(out.end(), e, e + groups);
            }
        }
        auto const in = ed::dist::exchangeDuring(std::move(send), ed::dist::InteriorWork(interior));
        for (std::size_t p = 0; p < peers.size(); ++p) {
            auto const &slots = peers[p].receive;
            if (in[p].size() != (groups + 3) * slots.size())
                throw std::logic_error("Multigroup FLD halo mismatch");
            auto src = in[p].begin();
            for (auto i : slots) {
                std::copy_n(src, 3, trace[i].begin());
                std::copy_n(src + 3, groups, light.data() + i * groups);
                trace[i][3] = total(i);
                src += 3 + groups;
            }
        }
    }
    boundaryFaces(dt, kick);
    auto const stride = groups + 1;
    cells([&](auto p, auto j, auto i) {
        auto &delta = change[i];
        double const inv = 1. / gas.state(p)[3][0][j];
        double work = 0.;
        for (int d = 0; d < 3; ++d) {
            double const dv = delta[d] * inv;
            work = std::fma(trace[i][d] + .5 * dv, delta[d], work);
            delta[d] = dv;
        }
        trace[i][3] = -delta[3] / 3.; // -dt div(v)/3
        delta[3] = work;
        std::fill_n(trial.data() + i * stride, groups, 0.);
    });
    auto flux = [&](std::size_t a, std::size_t b, int d, double la, double lb) {
        double const v = .5 * (trace[a][d] + trace[b][d]);
        double const va = la ? trace[a][d] + .5 * change[a][d] : 0.;
        double const vb = lb ? trace[b][d] + .5 * change[b][d] : 0.;
        for (std::size_t g = 0; g < groups; ++g) {
            double const l = light[a * groups + g], r = light[b * groups + g];
            double const energy = v * ((v >= 0 ? l : r) + (l + r) / 6.);
            double const jump = (r - l) / 6.;
            if (la) {
                auto &e = trial[a * stride + g];
                e = std::fma(la, std::fma(va, jump, -energy), e);
            }
            if (lb) {
                auto &e = trial[b * stride + g];
                e = std::fma(lb, std::fma(vb, jump, energy), e);
            }
        }
    };
    interiorFaces(dt, flux);
    boundaryFaces(dt, flux);

    // Zhang et al. 2013, doi:10.1088/0067-0049/204/1/7, Eq. (43),
    // isotropic pressure. Backward upwind is triangular in the direction
    // of the frequency drift. Only internal edges carry a flux.
    for (std::size_t i = 0; i < offsets.back(); ++i) {
        double const drift = trace[i][3];
        double incoming = 0.;
        for (std::size_t k = 0; k < groups; ++k) {
            auto const g = drift >= 0 ? k : groups - 1 - k;
            double const q = std::abs(drift) * (drift >= 0 ? shift[g].up : shift[g].down);
            auto &e = trial[i * stride + g];
            e = (light[i * groups + g] + e + incoming) / (1. + q);
            incoming = q * e;
        }
    }
}

}    // namespace fld
