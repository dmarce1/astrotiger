#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "packet_owners_checkpoint.hpp"
#include "packet_owners_thermal.hpp"
#include "radiation_detail.hpp"

namespace mcfld {

namespace {

// Radiation::updateSource in census.cpp uses a piecewise constant
// volume source. Match Grid::center and Grid::cellVolume on the shared
// leaf keys without constructing a second grid or gathering any fields.
constexpr double supportSquared = .25 * .25;

double radiusSquared(Leaf const &leaf, Grid const &grid, Length length) {
    auto const width = grid.h[0] / double(1u << leaf.level);
    double squared = 0.;
    for (int a = 0; a < 3; ++a) {
        double const x = (grid.lower[a] + (leaf.index[a] + .5) * width) / length;
        squared += x * x;
    }
    return squared;
}

} // namespace

double PacketPatch::sourceWeight(Leaf const &leaf) const {
    double const squared = radiusSquared(leaf, grid_, config_.length);
    if (squared > supportSquared) return 0.;
    auto const volume = grid_.volume / double(1u << (3 * leaf.level));
    return std::exp(-(squared - nearestSquared_) / (.05 * .05)) * (volume / grid_.volume);
}

void PacketPatch::normalizeSource(LeafMesh const &mesh) {
    // Native leaf order makes the normalization independent of ownership.
    // Shift by the nearest center before exponentiation, as in census.cpp.
    nearestSquared_ = std::numeric_limits<double>::infinity();
    for (auto const &leaf : mesh.leaves)
        nearestSquared_ = std::min(nearestSquared_, radiusSquared(leaf, grid_, config_.length));
    if (nearestSquared_ > supportSquared)
        throw std::invalid_argument("MCFLD sphere has no leaf center inside source support");
    for (auto const &leaf : mesh.leaves) weightSum_ += sourceWeight(leaf);
    if (!(weightSum_ > 0. && std::isfinite(weightSum_)))
        throw std::runtime_error("Invalid MCFLD sphere normalization");
}

void packet_thermal::checkInjection(Config const &c, PacketPatch::Injection const &injected) {
    if (injected == PacketPatch::Injection{}) return;
    auto const &p = injected.momentum;
    auto const norm = std::hypot(p[0].value(), p[1].value(), p[2].value());
    double const energy = injected.energy.value();
    double const pc = norm * c.lightSpeed.value();
    if (!illuminated(c) || !(energy > 0.) || !std::isfinite(energy) ||
        !std::isfinite(pc) || pc > energy * (1. + 1.e-12))
        throw std::invalid_argument("Invalid MCFLD source four-momentum");
}

double packet_thermal::severity(std::exception_ptr const &error) {
    if (!error) return 0.;
    try {
        std::rethrow_exception(error);
    } catch (radiation_detail::RetryRadiationStep const &) {
        return 1.;
    } catch (...) {
        return 2.;
    }
}

void packet_thermal::reject(double code, std::exception_ptr const &error, char const *message) {
    if (!code) return;
    // A hard failure anywhere must prevent even owners with a local
    // retryable error from entering the next collective.
    if (severity(error) == code) std::rethrow_exception(error);
    if (code == 1.) throw radiation_detail::RetryRadiationStep(message);
    throw std::runtime_error(message);
}

PacketPatch::Medium packet_thermal::medium(Conserved const &gas, Config const &c) {
    if (!(gas.energy > EnergyDensity{} && isfinite(gas.energy) &&
            gas.thermalEnergy >= EnergyDensity{} && isfinite(gas.thermalEnergy) &&
            gas.density > Density{} && isfinite(gas.density)))
        throw std::runtime_error("Invalid MCFLD owner energy or density");
    auto const p = pressure(gas, c.gamma);
    auto const temp = temperature(gas, c.cv);
    if (!(temp > Temperature{}) || !isfinite(temp))
        throw std::runtime_error("Invalid MCFLD owner temperature");
    auto const opacity = evaluateOpacity(c.materialOpacity, gas.density, temp);
    auto const velocity = radiation_frame::velocity(gas);
    radiation_frame::lorentzFactor(velocity, c.lightSpeed);
    auto const a = gas.density * opacity.absorption, s = gas.density * opacity.scattering;
    if (!(p > Pressure{} && isfinite(p) && isfinite(a) && isfinite(s)))
        throw std::runtime_error("Invalid MCFLD owner pressure or extinction");
    return {gas.density, a, s, 1., velocity};
}

namespace {

namespace d = amr::distributed;
using Medium = PacketPatch::Medium;
using Rays = std::vector<flight::Ray>;

// Return true only when every owner reached the midpoint tolerance.
bool agree(std::exception_ptr const &failure, bool settled = true, double cursor = 0.) {
    auto const result = d::maximum({
        packet_thermal::severity(failure), double(!settled), cursor, -cursor});
    if (result[2] != -result[3]) throw std::runtime_error("Inconsistent MCFLD birth cursor");
    packet_thermal::reject(result[0], failure, "MCFLD peer rejected thermal radiation step");
    return !result[1];
}

struct Source {
    EnergyDensity emission{}; // Thermal debit only.
    Energy total{};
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
    VelocityVector const &frame, Source &s, Conserved &trial, PacketPatch::Injection &injected) {
    using namespace radiation_detail;
    auto const volume = grid.cellVolume(local);
    Energy const total = s.total;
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
    // As in Radiation::attemptStep, a single ensemble and birth range
    // samples both components. Only thermal photons recoil against gas.
    auto const thermal = s.emission * volume;
    if (thermal != total) {
        double const fraction = thermal / total;
        double const supplied = 1. - fraction;
        injected.energy += supplied * s.lab;
        s.lab *= fraction;
        for (int a = 0; a < 3; ++a) {
            injected.momentum[a] -= supplied * s.recoil[a];
            s.recoil[a] *= fraction;
        }
    }
    applyExchange(trial, c, frame, thermal - s.lab, s.recoil, volume);
}

// Follow the native damped midpoint iteration, with the same thermal
// speed floor and component order. No owner advances alone.
bool correct(Conserved const &initial, Conserved const &trial, Config const &c,
    Medium &m, Source &s, int pass) {
    auto const before = radiation_frame::velocity(initial);
    auto const after = radiation_frame::velocity(trial);
    auto const speedSquared = radiation_frame::dot(after, after);
    if (!isfinite(speedSquared) || speedSquared >= c.lightSpeed * c.lightSpeed)
        throw radiation_detail::RetryRadiationStep("Invalid MCFLD recoil velocity");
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

PacketPatch::Result PacketRestart::thermalAttempt(Time dt, std::uint64_t cursor,
    std::uint64_t epoch, std::span<Conserved const> initial, std::vector<Medium> const &material,
    PacketPatch::Result const &old, std::vector<Conserved> &trial,
    std::vector<Medium> &medium, PacketWork &work) const {
    auto &patch = *data.patch;
    auto const &grid = patch.grid_;
    auto const &c = patch.config_;
    std::vector<Source> sources;
    std::exception_ptr failure;
    std::size_t count = old.census.size();
    try {
        constexpr std::uint64_t limit = 1ULL << 32;
        if (cursor > limit || mesh->leaves.size() > (limit - cursor) / c.packetsPerCell ||
            (!old.census.empty() && old.census.back().index >= cursor))
            throw std::overflow_error("MCFLD packet ID space exhausted");
        if (initial.size() != material.size() || old.tally.materialEnergy.size() != initial.size() ||
            old.tally.materialMomentum.size() != initial.size() || cursor % c.packetsPerCell)
            throw std::invalid_argument("Invalid MCFLD thermal state");
        medium = material;
        trial.resize(initial.size());
        sources.resize(initial.size());
        auto const external = patch.weightSum_ ? c.sphereLuminosity * dt : Energy{};
        if (patch.weightSum_ && (!(external > Energy{}) || !isfinite(external)))
            throw std::runtime_error("Unrepresentable MCFLD sphere luminosity");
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
            auto const volume = grid.cellVolume(i);
            s.total = s.emission * volume;
            if (patch.weightSum_) {
                double const weight = patch.sourceWeight(grid.mesh->leaves[i]) / patch.weightSum_;
                if (weight > 0.) {
                    // Preserve the native arithmetic for resolved mixtures.
                    // Losing a weak source here would also round its lab
                    // fraction to zero on every recoil replay.
                    auto const mixed = (s.emission + external * weight / volume) * volume;
                    if (!(mixed > s.total))
                        throw std::runtime_error("Unresolved MCFLD external emission");
                    s.total = mixed;
                }
            }
            if (!isfinite(s.total) || (s.emission > EnergyDensity{} && s.total == Energy{}))
                throw std::runtime_error("Unrepresentable MCFLD volume emission");
            if (s.total > Energy{}) count += c.packetsPerCell;
        }
    } catch (...) {
        failure = std::current_exception();
    }
    // One count and one local ceiling per remote owner, once per attempt.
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
    agree(failure, true, double(cursor));
    for (int pass = 0; pass < c.couplingIterations; ++pass) {
        Rays input;
        PacketPatch::Injection injected;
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
                emit(input, c, grid, i, cell, cursor + cell * c.packetsPerCell,
                    7 * (epoch + 1) + 2, dt, medium[i].frame, sources[i], trial[i], injected);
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
            flight.injected.energy = old.injected.energy + injected.energy;
            for (int a = 0; a < 3; ++a)
                flight.injected.momentum[a] = old.injected.momentum[a] + injected.momentum[a];
            for (std::size_t i = 0; i < initial.size(); ++i) {
                auto const u = trial[i].thermalEnergy;
                if (initial[i].thermalEnergy != EnergyDensity{} &&
                    (!(u > EnergyDensity{}) || !isfinite(u)))
                    throw radiation_detail::RetryRadiationStep("Invalid MCFLD thermal endpoint");
                try {
                    medium[i] = packet_thermal::medium(trial[i], c);
                } catch (std::runtime_error const &error) {
                    throw radiation_detail::RetryRadiationStep(error.what());
                }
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
        ++work.substeps;
        work.acceptedPasses += pass + 1;
        return flight;
    }
    throw radiation_detail::RetryRadiationStep("MCFLD thermal recoil failed to converge");
}

PacketPatch::Result PacketRestart::thermalStep(std::vector<Conserved> &trial,
    std::vector<Medium> &medium, PacketWork &work, std::uint64_t &cursor,
    std::uint64_t &epoch, bool hydro) const {
    // Keep both gas stages private until the final resident vote.
    if (hydro) hydroHalf(trial, medium, work, true);
    // As in Radiation::step, advance the first half before the second.
    // The published state is immutable. Roll a single successful candidate
    // forward, so no recursion level retains a failed census or gas copy.
    std::optional<PacketPatch::Result> accepted;
    std::vector<Conserved> candidate;
    std::vector<Medium> updated;
    auto advance = [&](auto &&self, Time dt, unsigned depth) -> void {
        work.maxDepth = std::max(work.maxDepth, depth);
        try {
            auto flight = thermalAttempt(dt, cursor, epoch,
                (hydro || accepted) ? std::span<Conserved const>(trial) : data.patch->gas(),
                (hydro || accepted) ? medium : data.material, accepted ? *accepted : data.state,
                candidate, updated, work);
            accepted.emplace(std::move(flight));
            trial.swap(candidate);
            medium.swap(updated);
            cursor += mesh->leaves.size() * data.patch->config_.packetsPerCell;
            ++epoch;
            return;
        } catch (radiation_detail::RetryRadiationStep const &error) {
            ++work.retries;
            if (depth >= packet_thermal::subdivisionLimit || .5 * dt == Time{})
                throw std::runtime_error(std::string("MCFLD radiation subdivision limit reached: ") +
                    error.what());
        }
        self(self, .5 * dt, depth + 1);
        self(self, .5 * dt, depth + 1);
    };
    advance(advance, clock.next, 0);
    if (hydro) {
        // The last radiation candidate has been swapped into trial.
        // Drop its old buffers before allocating RK scratch.
        std::vector<Conserved>().swap(candidate);
        std::vector<Medium>().swap(updated);
        hydroHalf(trial, medium, work, false);
    }
    return std::move(*accepted);
}

} // namespace mcfld
