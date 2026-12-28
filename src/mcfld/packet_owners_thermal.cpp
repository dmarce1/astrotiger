#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "packet_owners_checkpoint.hpp"
#include "packet_owners_thermal.hpp"
#include "radiation_detail.hpp"

namespace mcfld {

PacketPatch::Medium packet_thermal::medium(Conserved const &gas, Config const &c) {
    if (!(gas.energy > EnergyDensity{} && isfinite(gas.energy) &&
            gas.thermalEnergy >= EnergyDensity{} && isfinite(gas.thermalEnergy) &&
            gas.density > Density{} && isfinite(gas.density)))
        throw std::invalid_argument("Invalid MCFLD owner energy or density");
    auto const p = pressure(gas, c.gamma);
    auto const opacity = evaluateOpacity(c.materialOpacity, gas.density, temperature(gas, c.cv));
    auto const velocity = radiation_frame::velocity(gas);
    radiation_frame::lorentzFactor(velocity, c.lightSpeed);
    auto const a = gas.density * opacity.absorption, s = gas.density * opacity.scattering;
    if (!(p > Pressure{} && isfinite(p) && isfinite(a) && isfinite(s)))
        throw std::invalid_argument("Invalid MCFLD owner pressure or extinction");
    return {gas.density, a, s, 1., velocity};
}

namespace {

namespace d = amr::distributed;
using Medium = PacketPatch::Medium;
using Rays = std::vector<flight::Ray>;

// Return true only when every owner reached the midpoint tolerance.
bool agree(std::exception_ptr const &failure, bool settled = true, double cursor = 0.) {
    auto const result = d::maximum({double(bool(failure)), double(!settled), cursor, -cursor});
    if (result[2] != -result[3]) throw std::runtime_error("Inconsistent MCFLD birth cursor");
    if (result[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("MCFLD peer rejected thermal radiation step");
    }
    return !result[1];
}

struct Source {
    EnergyDensity emission{};
    Velocity tolerance{};
    VelocityVector previous{};
    Energy lab{};
    MomentumVector recoil{};
};

// Same draw order, last-packet remainder and salt as Radiation::populateCell.
// Global leaf indices select the native stream independently of placement.
// Only real volume emissions are generated here, never census replacements.
void emit(Rays &rays, Config const &c, Grid const &grid, std::size_t local,
    std::uint32_t cell, std::uint64_t first, std::uint64_t salt, Time dt,
    VelocityVector const &frame, Source &s, Conserved &trial) {
    using namespace radiation_detail;
    auto const volume = grid.cellVolume(local);
    Energy const total = s.emission * volume;
    if (s.emission > EnergyDensity{} || trial.thermalEnergy != EnergyDensity{})
        trial.thermalEnergy = internalEnergy(trial) - s.emission;
    trial.energy -= s.emission;
    if (total == Energy{}) return;
    auto const index = grid.coordinates(local);
    auto const width = grid.spacing(local);
    auto const per = total / double(c.packetsPerCell);
    auto const stream = c.seed ^ mix(cell + 0x123456789ULL) ^ mix(salt + 0xabcdefULL);
    Energy left = total;
    s.lab = {};
    s.recoil = {};
    for (std::size_t n = 0; n < c.packetsPerCell; ++n) {
        Packet packet{};
        packet.randomState = mix(stream ^ mix(n + 0x987654321ULL));
        auto const energy = n + 1 == c.packetsPerCell ? left : per;
        left -= energy;
        for (int a = 0; a < 3; ++a)
            packet.position[a] = grid.lower[a] +
                (index[a] + uniform(packet.randomState)) * width[a];
        auto const photon = radiation_frame::toLab(
            energy, isotropic(packet.randomState), frame, c.lightSpeed);
        packet.energy = photon.energy;
        packet.direction = photon.direction;
        packet.remaining = dt * uniform(packet.randomState);
        rays.push_back(flight::pack(packet, {std::uint32_t(first + n), 0}, cell));
        s.lab += packet.energy;
        for (int a = 0; a < 3; ++a)
            s.recoil[a] -= packet.energy * packet.direction[a] / c.lightSpeed;
    }
    applyExchange(trial, c, frame, total - s.lab, s.recoil, volume);
}

// Follow the native damped midpoint iteration, with the same thermal
// speed floor and component order. No owner advances alone.
bool correct(Conserved const &initial, Conserved const &trial, Config const &c,
    Medium &m, Source &s, int pass) {
    auto const before = radiation_frame::velocity(initial);
    auto const after = radiation_frame::velocity(trial);
    radiation_frame::lorentzFactor(after, c.lightSpeed);
    VelocityVector correction{};
    for (int a = 0; a < 3; ++a)
        correction[a] = .5 * (before[a] + after[a]) - m.frame[a];
    auto const norm = radiation_frame::dot(correction, correction);
    bool const oscillating = pass && norm > .25 * radiation_frame::dot(s.previous, s.previous) &&
        radiation_frame::dot(correction, s.previous) < decltype(norm){};
    double const damping = oscillating ? .5 : 1.;
    for (int a = 0; a < 3; ++a) m.frame[a] += damping * correction[a];
    s.previous = correction;
    return norm <= s.tolerance * s.tolerance;
}

} // namespace

PacketPatch::Result PacketRestart::thermalStep(std::vector<Conserved> &trial,
    std::vector<Medium> &medium, PacketWork &work) const {
    auto &patch = *data.patch;
    auto const &grid = patch.grid_;
    auto const &c = patch.config_;
    auto const initial = patch.gas();
    auto const dt = clock.next;
    auto const &old = data.state;
    std::vector<Source> sources;
    std::exception_ptr failure;
    std::size_t count = old.census.size();
    try {
        constexpr std::uint64_t limit = 1ULL << 32;
        if (data.nextID > limit || mesh->leaves.size() > (limit - data.nextID) / c.packetsPerCell ||
            (!old.census.empty() && old.census.back().index >= data.nextID))
            throw std::overflow_error("MCFLD packet ID space exhausted");
        if (initial.size() != data.material.size() || old.tally.materialEnergy.size() != initial.size() ||
            old.tally.materialMomentum.size() != initial.size() || data.nextID % c.packetsPerCell)
            throw std::invalid_argument("Invalid MCFLD thermal state");
        medium = data.material;
        trial.resize(initial.size());
        sources.resize(initial.size());
        for (std::size_t i = 0; i < initial.size(); ++i) {
            auto &m = medium[i];
            auto &s = sources[i];
            auto const t = temperature(initial[i], c.cv);
            double const beta = 4. * c.radiationConstant * t * t * t / (m.density * c.cv);
            // Centered Fleck & Cummings IMC, JCP 8 (1971), 313-342.
            m.fleck = 1. / (1. + .5 * beta * c.lightSpeed * m.absorption * dt);
            s.emission = dt * c.lightSpeed * m.absorption * m.fleck *
                c.radiationConstant * boost::units::pow<4>(t);
            s.tolerance = std::max(c.couplingTolerance * sqrt(c.cv * t),
                64. * std::numeric_limits<double>::epsilon() * c.lightSpeed);
            Energy const emitted = s.emission * grid.cellVolume(i);
            if (!isfinite(emitted) || (s.emission > EnergyDensity{} && emitted == Energy{}))
                throw std::runtime_error("Unrepresentable MCFLD volume emission");
            if (emitted > Energy{}) count += c.packetsPerCell;
        }
    } catch (...) {
        failure = std::current_exception();
    }
    // One count and one local ceiling per remote owner, once per interval.
    // Check global live storage before building any source histories.
    if (d::sites() > 1) {
        std::vector<std::vector<double>> ledger(d::sites());
        ledger[0] = {double(count), double(std::min<std::uint64_t>(c.maxPackets, 1ULL << 32))};
        auto const parts = d::exchange(std::move(ledger));
        if (!d::rank()) {
            std::uint64_t total = 0, budget = 1ULL << 32;
            for (auto const &part : parts) {
                total += std::uint64_t(part[0]);
                budget = std::min(budget, std::uint64_t(part[1]));
            }
            if (total > budget)
                failure = std::make_exception_ptr(std::length_error("MCFLD global packet limit"));
        }
    } else if (count > c.maxPackets) {
        failure = std::make_exception_ptr(std::length_error("MCFLD packet limit"));
    }
    agree(failure, true, double(data.nextID));
    for (int pass = 0; pass < c.couplingIterations; ++pass) {
        Rays input;
        try {
            input.reserve(count);
            input.assign(old.census.begin(), old.census.end());
            for (auto &ray : input) {
                if (ray.remaining != 0.) throw std::invalid_argument("Unfinished MCFLD census");
                ray.remaining = dt.value();
                ray.events = 0;
            }
            for (std::size_t i = 0; i < initial.size(); ++i) {
                trial[i] = initial[i];
                auto const cell = patch.global_[i];
                emit(input, c, grid, i, cell, data.nextID + cell * c.packetsPerCell,
                    7 * (clock.steps + 1) + 2, dt, medium[i].frame, sources[i], trial[i]);
            }
        } catch (...) {
            failure = std::current_exception();
        }
        agree(failure);
        auto flight = patch.trace(medium, {}, dt, nullptr, std::move(input));
        work.account(flight);
        auto &t = flight.tally;
        bool settled = true;
        try {
            for (std::size_t i = 0; i < initial.size(); ++i) {
                radiation_detail::applyExchange(trial[i], c, medium[i].frame,
                    t.materialEnergy[i], t.materialMomentum[i], grid.cellVolume(i));
                if (!correct(initial[i], trial[i], c, medium[i], sources[i], pass))
                    settled = false;
            }
        } catch (...) {
            failure = std::current_exception();
        }
        if (!agree(failure, settled)) continue;
        try {
            if (old.tally.crossings > UINT64_MAX - t.crossings)
                throw std::overflow_error("MCFLD crossing counter overflow");
            t.crossings += old.tally.crossings;
            t.escaped += old.tally.escaped;
            for (std::size_t i = 0; i < initial.size(); ++i) {
                if (initial[i].thermalEnergy != EnergyDensity{} &&
                    !(trial[i].thermalEnergy > EnergyDensity{}))
                    throw std::runtime_error("Invalid MCFLD auxiliary thermal endpoint");
                medium[i] = packet_thermal::medium(trial[i], c);
                // Cumulative net lab transfer includes the emission debit.
                t.materialEnergy[i] = old.tally.materialEnergy[i] +
                    (t.materialEnergy[i] - sources[i].lab);
                for (int a = 0; a < 3; ++a)
                    t.materialMomentum[i][a] = old.tally.materialMomentum[i][a] +
                        (t.materialMomentum[i][a] + sources[i].recoil[a]);
            }
            patch.checkAccepted(*mesh, owners, medium, flight);
        } catch (...) {
            failure = std::current_exception();
        }
        agree(failure);
        return flight;
    }
    throw std::runtime_error("MCFLD thermal recoil failed to converge");
}

} // namespace mcfld
