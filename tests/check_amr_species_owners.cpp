// Isolated parcel and remap checks plus one evolving reactive gas interval.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include <helmholtz/eos.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_species_owners.hpp"

namespace pilot {
namespace d = amr::distributed;
using Mesh = amr::burn::Gas;
using Resident = problems::ResidentMesh<Mesh>;
constexpr int width = 8, tile = 2;
constexpr double dt = 1. / 8192, seconds = 1.e-8;
constexpr auto mode = amr::LayoutMode::octree;
constexpr auto count = nuclear::count;

void check(bool ok, char const *what) {
    if (!ok) throw std::runtime_error(what);
}

void near(long double x, long double y, long double limit, char const *what) {
    if (!(std::abs(x - y) <= limit)) {
        std::fprintf(stderr, "%s %.18Lg vs %.18Lg (limit %.3Lg)\n", what, x, y, limit);
        throw std::runtime_error(what);
    }
}

double heatCap();

void configure(int ratio, bool limit) {
    globalOptions = {};
    globalOptions.amr.ratio = ratio;
    auto &o = globalOptions;
    o.amr.distributed = true;
    o.amr.blockSize = tile;
    o.amr.layout = "octree";
    o.amr.levels = 1;
    o.hydro.eos = "helmholtz";
    o.hydro.densityUnit = 1.e7;
    o.hydro.velocityUnit = 2.e8;
    o.burn.hydro = true;
    o.burn.timeUnit = seconds / dt;
    nuclear::prepareHydro(o);
    // Use a different transport order from the network.
    std::string reversed;
    for (int i = o.hydro.species; i-- > 0;) {
        if (!reversed.empty()) reversed += ',';
        reversed += o.hydro.composition[i][0].particle.symbol();
    }
    o.hydro.composition = chemistry::Composition::parse(reversed);
    nuclear::prepareHydro(o);
    check(o.burn.slot.front() == count - 1, "transport permutation");
    // Only the final locality can veto on the tightened heat limit.
    if (limit && d::rank() + 1 == d::sites())
        o.burn.maxEnergyFraction = heatCap();
}

struct Parcel {
    nuclear::Fractions x;
    double rho, u, energy;
};

constexpr double temperature = 1.e9;

Parcel parcel(double rho, double u, char const *fuel) {
    auto const &h = getOptions().hydro;
    auto const x = nuclear::fuel(chemistry::Composition::parse(fuel));
    nuclear::Fractions fields{};
    for (std::size_t s = 0; s < count; ++s) fields[getOptions().burn.slot[s]] = x[s];
    auto const mix = h.composition.plasma(fields, 0);
    auto const eos = helmholtz::Eos{}.evaluate({temperature, rho * h.densityUnit, mix.abar, mix.zbar});
    double const e = eos.total.energy.value / (h.velocityUnit * h.velocityUnit);
    return {x, rho, u, rho * (e + .5 * u * u)};
}

auto const &parcels() {
    static std::array const inputs{parcel(1., 0., "He-4"),
        parcel(1.5, .125, "{{0.98,He-4},{0.02,C-12}}"),
        parcel(1., -.125, "{{0.75,He-4},{0.25,O-16}}"),
        parcel(1., .125, "{{0.875,He-4},{0.125,C-12}}")};
    return inputs;
}

int material(bool mixed, amr::PatchBox<2> const &patch, amr::PointD<2> const &point) {
    if (!mixed) return 0;
    int const scale = amr::refinementPower(patch.level);
    int const x = point[0] / scale, y = point[1] / scale;
    if (x == 1 && y == 1) return 1;
    return x < width / 2 ? 2 : 3;
}

bool active(bool mixed, amr::PatchBox<2> const &patch) {
    // Keep one coarse quadrant inert in the nonuniform case.
    return !mixed || patch.level || patch.box.lowerBound(0) < width / 2 ||
        patch.box.lowerBound(1) < width / 2;
}

auto const &streams() {
    static std::array const initial{
        parcel(1., .5, "{{0.975,He-4},{0.025,C-12}}"),
        parcel(1., -.5, "{{0.98,He-4},{0.02,C-12}}")};
    return initial;
}

void seed(Mesh &mesh, bool mixed, bool collide = false) {
    auto const &slots = getOptions().burn.slot;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        auto &gas = mesh.state(p);
        auto &fields = mesh.speciesField(p);
        auto const &patch = mesh.region(p);
        for (auto &field : gas)
            for (auto &m : field) m = 0.;
        forEach(patch.box, [&](auto const &point) {
            auto const i = patch.box.flatten(point);
            auto const &a = collide ?
                streams()[point[0] >= width / 2 * amr::refinementPower(patch.level)] :
                parcels()[material(mixed, patch, point)];
            gas[0][0][i] = a.rho * a.u;
            gas[2][0][i] = a.rho;
            gas[3][0][i] = a.energy;
            for (std::size_t s = 0; s < count; ++s)
                fields.density[slots[s] * fields.cells + i] = a.rho * a.x[s];
        });
    }
    mesh.checkOwnedRestart(true);
}

enum class Phase { seed, invalid, stale, mismatch, rejectHeat, source, streams, observe };

// Place a heat limit just above the largest uncompressed first half-burn.
double heatCap() {
    double cap = 0;
    for (auto const &a : streams()) {
        double const e = a.energy - .5 * a.rho * a.u * a.u;
        auto partial = a.x;
        for (auto &x : partial) x *= a.rho;
        double const heat = nuclear::burnNode(a.rho, e, dt / 2, partial);
        cap = std::max(cap, 2 * std::abs(heat) / e);
    }
    return cap * 1.00001;
}

struct Job {
    d::MeshToken key;
    Phase phase;
    bool mixed;
    void serialize(auto &ar, unsigned) { ar & key & phase & mixed; }
};

d::WorkerReply work(Job job) {
    bool const last = d::rank() + 1 == d::sites();
    if (job.phase == Phase::seed || job.phase == Phase::streams) {
        seed(problems::gasMesh<Mesh>(job.key), job.mixed, job.phase == Phase::streams);
        return {};
    }
    if (job.phase == Phase::observe) {
        auto const &mesh = problems::gasMesh<Mesh>(job.key);
        d::Result r;
        r.updates = mesh.lastCellUpdates() ? problems::gasOwnedUpdates(mesh) : 0;
        r.fineSteps = mesh.lastFineSteps();
        r.sourceHeat = mesh.lastSourceHeat();
        r.bytes = mesh.payloadBytes();
        r.packets = mesh.packets();
        return {r, {}};
    }
    double const interval = job.phase == Phase::invalid ? std::numeric_limits<double>::quiet_NaN() :
        job.phase == Phase::mismatch && last ? .5 * dt : dt;
    auto &fraction = globalOptions.burn.maxEnergyFraction;
    double const saved = fraction;
    if (job.phase == Phase::rejectHeat && last) fraction = 1.e-24;
    d::WorkerReply report;
    try {
        report = amr::burn::apply(job.key, interval,
            [&](auto const &patch) { return active(job.mixed, patch); });
    } catch (std::exception const &e) {
        fraction = saved;
        if (job.phase == Phase::source) throw;
        std::string_view const message(e.what());
        if (job.phase == Phase::rejectHeat && last)
            check(message.contains("burn.maxEnergyFraction"), "wrong heat rejection");
        else if (job.phase == Phase::invalid)
            check(message.contains("Invalid AMR burn configuration"), "wrong interval rejection");
        else if (job.phase == Phase::stale)
            check(message.contains("Stale or missing AMR mesh"), "wrong stale key rejection");
        else
            check(message.contains("Rejected AMR burn"), "missing shared veto");
        return {};
    }
    fraction = saved;
    check(job.phase == Phase::source, "accepted invalid source");
    return report;
}
}    // namespace pilot

HPX_PLAIN_ACTION(pilot::configure, configureSpeciesPilotAction);
HPX_PLAIN_ACTION(pilot::work, speciesPilotAction);

namespace pilot {

auto call(Phase phase, d::MeshToken key, bool mixed) {
    return d::execute<speciesPilotAction>(std::vector<Job>(d::sites(), {key, phase, mixed}), work);
}

struct Budget {
    long double mass = 0, energy = 0;
    std::array<long double, 2> momentum{};
    std::array<long double, count> isotope{};
};

long double volume(int level) {
    long double const n = width * amr::refinementPower(level);
    return 1 / (n * n);
}

// The console fetches patches solely for validation. Owner actions never
// send a patch through the console to perform the remap or source step.
Budget measure(auto const &gas, Mesh const *serial = nullptr) {
    check(gas.speciesCount() == count, "isotope count");
    auto const equal = [](auto const &a, auto const &b) {
        check(a.size() == b.size(), "field size");
        for (std::size_t i = 0; i < a.size(); ++i)
            check(std::bit_cast<std::uint64_t>(a[i]) == std::bit_cast<std::uint64_t>(b[i]),
                "serial vs resident coefficient");
    };
    Budget sum;
    for (std::size_t p = 0; p < gas.size(); ++p) {
        auto const &[level, box] = gas.region(p);
        auto const &a = gas.state(p);
        if (serial) {
            check(serial->region(p).level == level && serial->region(p).box == box, "different leaves");
            auto const &b = serial->state(p);
            for (std::size_t f = 0; f < b.size(); ++f)
                for (std::size_t m = 0; m < b[f].size(); ++m)
                    equal(a[f][m], b[f][m]);
            equal(gas.species(p), serial->species(p));
            equal(gas.speciesModes(p), serial->speciesModes(p));
        }
        auto const parts = gas.species(p);
        auto const cells = std::size_t(box.volume());
        long double const dv = volume(level);
        for (std::size_t i = 0; i < cells; ++i) {
            long double rho = 0;
            for (std::size_t s = 0; s < count; ++s) {
                double const partial = parts[s * cells + i];
                check(partial >= 0., "negative partial density");
                rho += partial;
                sum.isotope[s] += dv * partial;
            }
            near(rho, a[2][0][i], 2.e-13L, "partial density closure");
            sum.mass += dv * a[2][0][i];
            sum.energy += dv * a[3][0][i];
            for (int d = 0; d < 2; ++d) sum.momentum[d] += dv * a[d][0][i];
        }
    }
    return sum;
}

Budget compare(Resident const &gas, Mesh const &serial) {
    check(gas.size() == serial.size() && gas.cells() == serial.cells(), "layout counts");
    check(serial.speciesCount() == count, "serial isotope count");
    return measure(gas, &serial);
}

void balance(Budget const &before, Budget const &after, Budget const &source = {}) {
    near(after.mass, before.mass, 5.e-14L, "mass budget");
    near(after.energy - before.energy, source.energy, 3.e-13L, "heat budget");
    for (int d = 0; d < 2; ++d)
        near(after.momentum[d], before.momentum[d], 5.e-14L, "momentum budget");
    for (std::size_t s = 0; s < count; ++s)
        near(after.isotope[s] - before.isotope[s], source.isotope[s], 5.e-14L, "isotope budget");
}

// Evaluate the original one-zone reference at each distinct initial state.
// No velocity or numerical transport enters the constant-density burn.
Budget reference(Mesh &serial, bool mixed, std::size_t &updates) {
    auto expected = parcels();
    auto const &h = getOptions().hydro;
    double const v2 = h.velocityUnit * h.velocityUnit;
    nuclear::Network const net;
    for (auto &a : expected) {
        auto const r = net.burn(a.rho * h.densityUnit, temperature, seconds, a.x);
        a.energy += a.rho * (r.specificHeatRelease / v2);
        near(r.electronFraction, .5, 1.e-13L, "electron fraction");
        check(r.temperature > 0 && std::isfinite(r.temperature), "burn temperature");
    }

    Budget source;
    for (std::size_t p = 0; p < serial.size(); ++p) {
        auto const &patch = serial.region(p);
        if (!active(mixed, patch)) continue;
        auto &gas = serial.state(p);
        auto &parts = serial.speciesField(p);
        species::Block local;
        local.count = count;
        static_cast<species::Field &>(local) = parts;
        nuclear::react<2, Mesh::order, Degree::total, Mesh::Grid::InvalidMean>(gas, local, dt, true);
        parts = std::move(static_cast<species::Field &>(local));
        long double const dv = volume(patch.level);
        forEach(patch.box, [&](auto const &point) {
            auto const i = patch.box.flatten(point);
            auto const id = material(mixed, patch, point);
            auto const &initial = parcels()[id];
            auto const &after = expected[id];
            near(gas[0][0][i], initial.rho * initial.u, 2.e-14L, "parcel momentum");
            near(gas[1][0][i], 0., 2.e-14L, "transverse momentum");
            near(gas[2][0][i], initial.rho, 2.e-14L, "parcel density");
            near(gas[3][0][i], after.energy, 3.e-12L, "per-parcel energy");
            source.energy += dv * (after.energy - initial.energy);
            for (std::size_t s = 0; s < count; ++s) {
                auto const j = getOptions().burn.slot[s];
                near(parts.density[j * parts.cells + i], after.rho * after.x[s],
                    3.e-13L, "per-parcel isotope");
                source.isotope[j] += dv * after.rho * (after.x[s] - initial.x[s]);
            }
            ++updates;
        });
    }
    serial.checkOwnedRestart(true);
    return source;
}

// Independently integrate the current leaves inside each base cell.
// Comparing both sides catches transfers that preserve only global totals.
auto parents(Resident const &gas) {
    std::array<Budget, width * width> totals{};
    for (std::size_t p = 0; p < gas.size(); ++p) {
        auto const &[level, box] = gas.region(p);
        auto const &a = gas.state(p);
        auto const parts = gas.species(p);
        int const scale = amr::refinementPower(level);
        long double const fraction = 1.L / (scale * scale);
        forEach(box, [&](auto const &point) {
            auto const i = box.flatten(point);
            auto &b = totals[width * (point[0] / scale) + point[1] / scale];
            b.mass += fraction * a[2][0][i];
            b.energy += fraction * a[3][0][i];
            for (int d = 0; d < 2; ++d) b.momentum[d] += fraction * a[d][0][i];
            for (std::size_t s = 0; s < count; ++s)
                b.isotope[s] += fraction * parts[s * box.volume() + i];
        });
    }
    return totals;
}

struct Traffic {
    std::size_t rows = 0, packets = 0;
    // Count the same unique (source cell, destination) pairs as the
    // production projection. The two test levels fit in this small map.
    using Cell = std::tuple<std::size_t, std::size_t, int>;
    using Map = std::vector<Cell>;

    static Map map(Resident const &gas) {
        auto const &mesh = problems::gasMesh<Mesh>(gas.key());
        int const n = width * amr::refinementRatio();
        Map ids;
        ids.reserve(n * n);
        for (int x = 0; x < n; ++x)
            for (int y = 0; y < n; ++y) {
                auto const c = mesh.locateCell(1, {x, y});
                ids.emplace_back(mesh.owner(c.patch), c.patch, c.index);
            }
        return ids;
    }

    void add(Map const &old, Map const &next) {
        std::set<std::pair<Cell, std::size_t>> donors;
        std::set<std::pair<std::size_t, std::size_t>> peers;
        for (std::size_t i = 0; i < old.size(); ++i) {
            auto const from = std::get<0>(old[i]);
            auto const to = std::get<0>(next[i]);
            if (from == to) continue;
            donors.emplace(old[i], to);
            peers.emplace(from, to);
        }
        rows += donors.size();
        packets += peers.size();
    }
};

// The control advances each operator separately. The owner run uses the
// unmodified resident RK step, including its own Strang split and retry.
template <class T>
struct Override {
    T &field;
    T saved;

    Override(T &value, T replacement) : field(value), saved(std::exchange(value, replacement)) {}
    ~Override() { field = saved; }
};

Budget staged(Mesh &serial, Resident const &gas, double start, double step) {
    auto const &layout = problems::gasMesh<Mesh>(gas.key());
    bool late = false;
    auto const cap = heatCap();
    Budget change;
    auto const half = [&](bool before) {
        auto const initial = measure(serial);
        long double heat = 0;
        for (std::size_t p = 0; p < serial.size(); ++p) {
            auto &fields = serial.state(p);
            auto &parts = serial.speciesField(p);
            species::Block block;
            block.count = count;
            static_cast<species::Field &>(block) = std::move(parts);
            auto const burn = [&](auto &a, auto &x) {
                return nuclear::react<2, Mesh::order, Degree::total, Mesh::Grid::InvalidMean>(
                    a, x, .5 * step, before);
            };
            // On a full step, prove the same limit passed everywhere before
            // transport and fails specifically on the last owner's second burn.
            bool const last = layout.owner(p) + 1 == d::sites();
            if (step == dt && !before && last && !late) {
                auto test = fields;
                auto mixture = block;
                Override limit(globalOptions.burn.maxEnergyFraction, cap);
                try {
                    burn(test, mixture);
                } catch (Mesh::Grid::InvalidMean const &e) {
                    check(std::string_view(e.what()).contains("burn.maxEnergyFraction"), "late failure cause");
                    late = true;
                }
            }
            Override limit(globalOptions.burn.maxEnergyFraction,
                before || step < dt ? cap : getOptions().burn.maxEnergyFraction);
            heat += volume(serial.region(p).level) * burn(fields, block);
            parts = std::move(static_cast<species::Field &>(block));
        }
        auto const final = measure(serial);
        check(heat > 0, "missing staged heat");
        near(final.energy - initial.energy, heat, 3.e-13L, "staged heat");
        change.energy += heat;
        for (std::size_t s = 0; s < count; ++s)
            change.isotope[s] += final.isotope[s] - initial.isotope[s];
        return final;
    };

    auto const first = half(true);
    {
        // Only the serial control runs here, with no owner action in flight.
        Override passive(globalOptions.burn.hydro, false);
        check(serial.advance(start, start + step) == step, "serial transport clipped");
    }
    balance(first, measure(serial));
    half(false);
    if (step == dt) check(late, "no post-transport cap violation on last owner");
    serial.checkOwnedRestart(true);
    return change;
}

struct Halos {
    std::size_t bytes, packets;
};

Halos evolve(bool reject, Halos clean = {}) {
    Mesh serial(width, 1, mode, tile);
    serial.reset(amr::makeLayout<2>(width, {{{1, 1}}}, mode, tile));
    serial.allocateSpecies(count);
    seed(serial, false, true);
    Resident gas(width, 1, mode, tile, {});
    gas.beginGasRead(serial.layout(), count);
    call(Phase::streams, gas.key(), false);
    gas.finishGasRead(true);
    auto const initial = compare(gas, serial);
    auto const key = gas.key();
    // At this diagnostic clock the full interval is one representable tick.
    // A veto exits the actual retry loop before it can hide the restored state.
    double const tick = std::ldexp(dt, 52);
    check(tick + dt > tick && (tick + dt) - tick == dt && tick + dt / 2 == tick,
        "invalid clock fixture");
    d::Result clock{tick};
    if (reject) {
        auto const baseline = call(Phase::observe, key, false);
        try {
            clock = gas.advance(clock.time, tick + dt, 1, 0., 0., false);
            check(false, "late veto accepted");
        } catch (std::runtime_error const &e) {
            check(std::string_view(e.what()).contains("AMR hydro time step stalled"), "unexpected veto");
        }
        check(clock.time == tick && !clock.cycles && !clock.updates && !clock.sourceHeat &&
            gas.key() == key, "rejected clock or mesh changed");
        gas.invalidateCache();
        balance(initial, compare(gas, serial));
        auto const failed = call(Phase::observe, key, false);
        Halos spent{};
        for (std::size_t i = 0; i < failed.size(); ++i) {
            auto const &r = failed[i].result;
            check(!r.updates && !r.fineSteps && r.sourceHeat == 0, "rejected work committed");
            spent.bytes += r.bytes - baseline[i].result.bytes;
            spent.packets += r.packets - baseline[i].result.packets;
        }
        check(spent.bytes == clean.bytes && spent.packets == clean.packets, "incomplete failed transport");
        // Same restored fields and same cap at a normal clock. This time
        // the native retry can take a half interval.
        clock.time = .125;
    }

    double const start = clock.time, accepted = reject ? dt / 2 : dt;
    clock = gas.advance(start, start + dt, 1, 0., 0., false);
    check(clock.cycles == 1 && clock.time == start + accepted && clock.fineSteps == 1 &&
        clock.updates == gas.cells() && clock.sourceHeat > 0 && gas.key() == key, "accepted clock");
    if (reject)
        check(clock.bytes == 2 * clean.bytes && clock.packets == 2 * clean.packets, "retry traffic");

    auto const reports = call(Phase::observe, key, false);
    std::size_t updates = 0;
    double heat = 0;
    for (auto const &reply : reports) {
        auto const &r = reply.result;
        check(r.updates && r.fineSteps == 1 && r.sourceHeat > 0, "missing owner transport or heat");
        updates += r.updates;
        heat += r.sourceHeat;
    }
    check(updates == clock.updates && heat == clock.sourceHeat, "owner budget mismatch");
    auto const remote = updates - reports.front().result.updates;
    check(d::sites() == 1 ? !remote && !clock.bytes && !clock.packets :
        remote && clock.bytes && clock.packets, "unexpected remote work");

    auto const change = staged(serial, gas, start, accepted);
    auto const final = compare(gas, serial);
    balance(initial, final, change);
    near(clock.sourceHeat, change.energy, 3.e-13L, "integrated source heat");
    long double isotopeError = 0;
    for (std::size_t s = 0; s < count; ++s)
        isotopeError = std::max(isotopeError,
            std::abs(final.isotope[s] - initial.isotope[s] - change.isotope[s]));
    // The compared state must move on the owner that exercised the veto.
    auto const &layout = problems::gasMesh<Mesh>(key);
    double motion = 0;
    for (std::size_t p = 0; p < serial.size(); ++p)
        if (layout.owner(p) + 1 == reports.size())
            for (double rho : serial.state(p)[2][0])
                motion = std::max(motion, std::abs(rho - 1));
    check(motion > 1.e-5, "no transport on last owner");
    std::printf("EVOLVE sites=%zu retry=%d dt=%.17g updates=%zu remote=%zu heat=%.17g "
        "lastHeat=%.17g lastDensityChange=%.8g energyError=%.3Lg isotopeError=%.3Lg "
        "bytes=%zu packets=%zu controlBytes=%zu controlPackets=%zu\n",
        d::sites(), int(reject), accepted, updates, remote, heat, reports.back().result.sourceHeat,
        motion, std::abs(final.energy - initial.energy - heat), isotopeError,
        clock.bytes, clock.packets, clock.transferBytes, clock.transferPackets);
    return {clock.bytes, clock.packets};
}

void run(bool mixed) {
    Mesh serial(width, 1, mode, tile);
    if (!mixed)
        serial.reset(amr::makeLayout<2>(width, {{{1, 1}}}, mode, tile));
    serial.allocateSpecies(count);
    seed(serial, mixed);
    Resident gas(width, 1, mode, tile, {});
    gas.beginGasRead(serial.layout(), count);
    call(Phase::seed, gas.key(), mixed);
    gas.finishGasRead(true);
    auto ledger = compare(gas, serial);
    Traffic traffic;
    auto const adapt = [&](double threshold) {
        auto const old = Traffic::map(gas);
        auto const coarse = parents(gas);
        auto const key = gas.key();
        check(serial.adapt(threshold), "serial regrid");
        check(gas.adapt(threshold) && gas.key() != key, "owner regrid");
        traffic.add(old, Traffic::map(gas));
        call(Phase::stale, key, mixed);
        auto const projected = parents(gas);
        for (std::size_t i = 0; i < coarse.size(); ++i) balance(coarse[i], projected[i]);
        auto const next = compare(gas, serial);
        balance(ledger, next);
        ledger = next;
    };
    if (mixed) adapt(.2);
    auto const refined = gas.cells();
    constexpr std::size_t baseCells = width * width;
    check(refined > baseCells && refined < baseCells * amr::refinementPower(2),
        "expected mixed levels");
    for (auto phase : {Phase::invalid, Phase::rejectHeat, Phase::mismatch}) {
        if (phase == Phase::mismatch && d::sites() == 1) continue;
        gas.invalidateCache();
        call(phase, gas.key(), mixed);
        balance(ledger, compare(gas, serial));
    }

    gas.invalidateCache();
    auto const replies = call(Phase::source, gas.key(), mixed);
    Budget sources;
    std::size_t total = 0, remote = 0;
    for (std::size_t j = 0; j < replies.size(); ++j) {
        auto const &r = replies[j];
        total += r.result.updates;
        if (j) remote += r.result.updates;
        sources.energy += r.result.sourceHeat;
        check(r.values.size() == count, "incomplete source budget");
        for (std::size_t s = 0; s < count; ++s) sources.isotope[s] += r.values[s];
    }
    check(sources.energy > 0, "missing heat");
    check(d::sites() == 1 || (remote && total > remote), "no remote source work");
    check(mixed ? total < refined : total == refined, "inactive leaves");
    std::size_t expected = 0;
    auto const independent = reference(serial, mixed, expected);
    check(total == expected, "missing or duplicate updates");
    auto const after = compare(gas, serial);
    balance(ledger, after, sources);
    near(sources.energy, independent.energy, 3.e-12L, "integrated parcel heat");
    long double isotopeError = 0;
    for (std::size_t s = 0; s < count; ++s)
        isotopeError = std::max(isotopeError, std::abs(sources.isotope[s] - independent.isotope[s]));
    near(isotopeError, 0, 3.e-13L, "integrated parcel isotope");
    ledger = after;
    adapt(2.);
    check(gas.cells() == width * width, "coarsen");
    if (d::sites() > 1 && mixed) check(traffic.rows > 0, "missing remote remap");
    constexpr auto bytes = sizeof(double) * (Mesh::State::fieldCount() + count) *
        kModeSize<2, Mesh::order>;
    std::printf("PASS sites=%zu ratio=%d %s refined=%zu updates=%zu remote=%zu heat=%.17Lg "
        "parcelHeatError=%.3Lg isotopeError=%.3Lg donors=%zu logicalBytes=%zu peerBuffers=%zu\n",
        d::sites(), amr::refinementRatio(), mixed ? "mixed" : "uniform", refined, total, remote, sources.energy,
        std::abs(sources.energy - independent.energy), isotopeError, traffic.rows,
        traffic.rows * bytes, traffic.packets);
    if (mixed) {
        for (std::size_t s = 0; s < count; ++s) {
            auto const slot = getOptions().burn.slot[s];
            auto const id = nuclear::isotopes()[s];
            std::printf("  Z=%d A=%d mass=%.15Lg source=%.15Lg\n", int(id.Z), int(id.A),
                ledger.isotope[slot], sources.isotope[slot]);
        }
    }
}
}    // namespace pilot

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    hpx::program_options::options_description options("AMR species pilot");
    options.add_options()("evolve", "Check a coupled step and late veto")
        ("sites", hpx::program_options::value<int>(), "Required number of localities");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map &vm) {
        int rc = 0;
        try {
            auto const &targets = amr::distributed::workerTargets();
            if (vm.count("sites"))
                pilot::check(vm["sites"].as<int>() == int(targets.size()), "wrong locality count");
            auto const setup = [&](int ratio, bool limit) {
                pilot::configure(ratio, limit);
                for (std::size_t i = 1; i < targets.size(); ++i)
                    hpx::async<configureSpeciesPilotAction>(targets[i], ratio, limit).get();
            };
            if (vm.count("evolve")) {
                setup(2, false);
                auto const clean = pilot::evolve(false);
                setup(2, true);
                pilot::evolve(true, clean);
            } else {
                for (int ratio : {2, 3}) {
                    setup(ratio, false);
                    pilot::run(false);
                    pilot::run(true);
                }
            }
        } catch (std::exception const &e) {
            std::fprintf(stderr, "AMR species owner check failed: %s\n", e.what());
            rc = 1;
        }
        hpx::finalize();
        return rc;
    }, argc, argv, params);
}
