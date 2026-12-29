// Synchronized SSP RK2 for the periodic, streaming-only MCFLD octree.
// The native face solver and advanceStep splitting order are unchanged.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#include "hydro_faces.hpp"
#include "packet_owners_checkpoint.hpp"
#include "packet_owners_routes.hpp"
#include "packet_owners_thermal.hpp"

namespace mcfld::packet_gas {

struct Source {
    std::unordered_map<std::uint32_t, std::uint32_t> const &local;
    std::span<HydroPrimitive const> states;
};

// As in marker exchange, one collective driver per site. An opening
// vote publishes the immutable prefix, a closing vote drains all readers.
std::atomic<Source const *> active{nullptr};
constexpr std::size_t stride = 5;

std::vector<double> primitives(std::vector<std::uint32_t> const &ids) {
    auto const *source = active.load(std::memory_order_acquire);
    if (!source || ids.empty() || ids.size() > PacketPatch::batchLimit)
        throw std::invalid_argument("Invalid MCFLD gas request");
    std::vector<double> result;
    result.reserve(ids.size() * stride);
    for (auto id : ids) {
        auto const &p = source->states[source->local.at(id)];
        result.push_back(p.density.value());
        for (auto const v : p.velocity) result.push_back(v.value());
        result.push_back(p.pressure.value());
    }
    return result;
}

} // namespace mcfld::packet_gas

HPX_PLAIN_ACTION(mcfld::packet_gas::primitives, mcfldPacketGasAction);

namespace mcfld {
namespace {

namespace d = amr::distributed;

struct Rate {
    decltype(Conserved{} / Time{}) gas{};
    decltype(EnergyDensity{} / Time{}) entropy{};
    bool shock = false;
};

EnergyDensity root(Pressure p, double gamma) {
    auto const reference = make<Pressure>(1.);
    return reference * std::pow(static_cast<double>(p / reference), 1. / gamma);
}

// Same dual-energy selection as hydro.cpp:synchronizeEntropy. Carry
// the advected pressure root through the second stage for cold flows.
bool recover(Conserved &g, EnergyDensity &q, double gamma, bool shock) {
    if (!(g.density > Density{} && isfinite(g.density) &&
            g.energy > EnergyDensity{} && isfinite(g.energy) &&
            q > EnergyDensity{} && isfinite(q))) return false;
    for (auto const x : g.momentum) if (!isfinite(x)) return false;
    auto const reference = make<Pressure>(1.);
    g.thermalEnergy = reference * std::pow(static_cast<double>(q / reference), gamma) /
        (gamma - 1.);
    if (!(g.thermalEnergy > EnergyDensity{} && isfinite(g.thermalEnergy))) return false;
    auto const &m = g.momentum;
    auto const e = g.energy - .5 * (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]) / g.density;
    if (isfinite(e) && e > EnergyDensity{} && (e >= 1.e-3 * g.energy ||
            (shock && e > 64. * std::numeric_limits<double>::epsilon() * g.energy))) {
        g.thermalEnergy = e;
        q = root((gamma - 1.) * e, gamma);
    }
    return q > EnergyDensity{} && isfinite(q);
}

void checkFailure(double failed, std::exception_ptr const &failure) {
    if (!failed) return;
    if (failure) std::rethrow_exception(failure);
    throw std::runtime_error("MCFLD peer rejected gas sweep");
}

} // namespace

void PacketRestart::hydroHalf(std::vector<Conserved> &gas,
    std::vector<PacketPatch::Medium> &material, PacketWork &work, bool first) const {
    auto const &patch = *data.patch;
    auto const &grid = patch.grid_;
    auto const &c = patch.config_;
    auto const n = patch.leaves().size();
    auto const rank = d::rank();
    std::vector<std::uint32_t> order;
    std::vector<HydroPrimitive> states;
    std::vector<Rate> rates;
    std::vector<EnergyDensity> initial, entropy;
    std::vector<Conserved> stage;
    std::vector<hpx::id_type> sites;
    std::exception_ptr failure;
    try {
        if (!patch.remote_.empty()) sites = hpx::find_all_localities();
        order.resize(patch.remote_.size());
        std::iota(order.begin(), order.end(), 0u);
        std::ranges::sort(order, {}, [&](auto g) { return patch.remote_[g].cell; });
        states.resize(grid.size());
        rates.resize(n);
        initial.resize(n);
        entropy.resize(n);
    } catch (...) {
        failure = std::current_exception();
    }
    packet_gas::Source const source{patch.local_, states};

    // A remote subface is evaluated on its two owners from identical
    // left/right states. Exchange no slopes, fluxes or cell interiors.
    auto exchange = [&] {
        mail::pullFaces(patch.remote_, PacketPatch::batchLimit,
            [&](unsigned peer, auto ids) {
                return hpx::async<mcfldPacketGasAction>(sites.at(peer), std::move(ids));
            },
            [&](auto indices, auto const &values) {
                if (values.size() != packet_gas::stride * indices.size())
                    throw std::logic_error("Truncated MCFLD gas reply");
                ++work.gasBuffers;
                work.gasPeak = std::max(work.gasPeak, indices.size());
                work.gasSamples += indices.size();
                work.gasBytes += indices.size_bytes() + values.size() * sizeof(double);
                auto it = values.begin();
                for (auto g : indices) {
                    auto &p = states[n + g];
                    p.density = make<Density>(*it++);
                    for (auto &v : p.velocity) v = make<Velocity>(*it++);
                    p.pressure = make<Pressure>(*it++);
                    p.pressureRoot = root(p.pressure, c.gamma);
                }
            });
    };

    auto deposit = [&](std::size_t i, std::size_t j, int axis, Area area) {
        if (i == j) return;
        auto const face = hydro_detail::Face{std::uint32_t(i), std::uint32_t(j), unsigned(axis) | 4u};
        auto const [flux, shock] = hydro_detail::solveLeafFace(face, states[i], states[j], c.gamma, true);
        auto apply = [&](std::size_t k, Area outward) {
            auto const weight = outward / grid.cellVolume(k);
            auto &r = rates[k];
            r.gas = r.gas - flux.gas * weight;
            r.entropy -= flux.entropy * weight;
            r.shock |= shock;
        };
        if (i < n) apply(i, area);
        if (j < n) apply(j, -area);
        if (i >= n || j >= n) {
            ++work.gasInterfaces;
            work.gasMixed += grid.level(i) != grid.level(j);
        }
    };

    // Merge owned and ghost positive faces by the original global leaf
    // index. This reproduces adaptiveDerivative's summation order even
    // at periodic seams and split faces, without a global face list.
    auto derivative = [&] {
        std::size_t owned = 0, next = 0;
        while (owned < n || next < order.size()) {
            bool const local = next == order.size() ||
                (owned < n && patch.global_[owned] < patch.remote_[order[next]].cell);
            std::size_t const i = local ? owned++ : n + order[next++];
            auto const h = grid.spacing(i)[0];
            for (int axis = 0; axis < 3; ++axis) {
                auto const adjacent = local ? grid.adjacent(i, axis, 1) :
                    mesh->adjacent(patch.remote_[i - n].cell, axis, 1);
                auto const area = (h * h) / double(adjacent.size());
                for (int j : adjacent) {
                    if (local) deposit(i, j, axis, area);
                    else if (owners[j] == rank) deposit(i, patch.local_.at(j), axis, area);
                }
            }
        }
    };

    // CFL, failures and accepted stages are common to all localities,
    // including owners with no cells. Match core.cpp:advanceStep.
    Time remaining = .5 * clock.next;
    std::size_t steps = 0;
    while (remaining > Time{}) {
        auto const start = first && !steps ? patch.gas() : std::span<Conserved const>(gas);
        Time dt = remaining;
        for (int retry = 0;; ++retry) {
            bool valid = true;
            for (int pass = 0; pass < 2; ++pass) {
                Frequency rate{};
                if (!failure) {
                    try {
                        if (stage.empty()) stage.resize(n);
                        for (std::size_t i = 0; i < n; ++i) {
                            auto &p = states[i];
                            p = makeHydroPrimitive(pass ? stage[i] : start[i], c.gamma);
                            if (!pass) {
                                initial[i] = p.pressureRoot;
                                rates[i] = {};
                                auto const sound = sqrt(c.gamma * p.pressure / p.density);
                                Frequency local{};
                                auto const h = grid.spacing(i)[0];
                                for (auto const v : p.velocity) local += (abs(v) + sound) / h;
                                rate = std::max(rate, local);
                            } else {
                                rates[i].gas = {};
                                rates[i].entropy = {};
                            }
                        }
                    } catch (...) {
                        failure = std::current_exception();
                    }
                }
                packet_gas::active.store(&source, std::memory_order_release);
                auto const ready = d::maximum({double(bool(failure)), rate.value(), 0., 0.});
                if (ready[0]) {
                    packet_gas::active.store(nullptr, std::memory_order_release);
                    checkFailure(ready[0], failure);
                }
                if (!pass && !retry) {
                    if (ready[1] > 0.) dt = std::min(dt, c.cfl / make<Frequency>(ready[1]));
                    if (!(dt > Time{}) || remaining - dt == remaining || steps >= 100000) {
                        packet_gas::active.store(nullptr, std::memory_order_release);
                        throw std::runtime_error("MCFLD gas half step stalled");
                    }
                }
                ++work.gasStages;
                try {
                    exchange();
                    derivative();
                    for (std::size_t i = 0; i < n; ++i) {
                        auto const &r = rates[i];
                        if (!pass) {
                            stage[i] = start[i] + dt * r.gas;
                            entropy[i] = initial[i] + dt * r.entropy;
                        } else {
                            stage[i] = .5 * (start[i] + stage[i] + dt * r.gas);
                            entropy[i] = .5 * (initial[i] + entropy[i] + dt * r.entropy);
                        }
                        if (!recover(stage[i], entropy[i], c.gamma, r.shock)) {
                            valid = false;
                            break;
                        }
                    }
                } catch (...) {
                    failure = std::current_exception();
                }
                auto const vote = d::maximum({double(bool(failure)), double(!valid), 0., 0.});
                packet_gas::active.store(nullptr, std::memory_order_release);
                checkFailure(vote[0], failure);
                valid = !vote[1];
                if (!valid) break;
            }
            if (valid) break;
            ++work.gasRetries;
            if (retry >= 12 || remaining - .5 * dt == remaining)
                throw std::runtime_error("MCFLD gas positivity retries exhausted");
            dt *= .5;
        }
        gas.swap(stage);
        ++steps;
        ++work.gasSteps;
        remaining = std::max(Time{}, remaining - dt);
    }
    try {
        material.resize(n);
        for (std::size_t i = 0; i < n; ++i)
            material[i] = packet_thermal::medium(gas[i], c);
    } catch (...) {
        failure = std::current_exception();
    }
    checkFailure(d::maximum({double(bool(failure)), 0., 0., 0.})[0], failure);
}

} // namespace mcfld
