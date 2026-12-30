// Synchronized reacting mesh adapter. Distributed HydroImpl owners must
// retain the global spatial index (keepIndex=true), not remote cell fields.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_console.hpp"
#include "distributed_tracers.hpp"
#include "supernova_hydro.hpp"

namespace supernova {
namespace tracer_detail {

namespace d = amr::distributed;

inline void checked(auto const &work, double key = 0.) {
    std::exception_ptr error;
    try {
        work();
    } catch (...) {
        error = std::current_exception();
    }
    auto const vote = d::maximum({double(bool(error)), key, -key, 0.});
    if (error) std::rethrow_exception(error);
    if (vote[0] || vote[1] != -vote[2])
        throw std::invalid_argument("Inconsistent reacting tracer mesh");
}

inline void validate(DistributedTracers const &history, auto const &mesh, int growth) {
    auto const &o = getOptions();
    auto const u = history.units();
    if (mesh.dimensions != 3 || !mesh.isHelmholtz || (d::sites() > 1 && !mesh.partitioned()) ||
        mesh.omega().rotating() || mesh.scale().enabled() ||
        mesh.speciesCount() != int(nuclear::count) || !o.burn.hydro ||
        o.burn.slot.size() != nuclear::count || !o.gravity.isolated ||
        u.density != o.hydro.densityUnit || u.velocity != o.hydro.velocityUnit ||
        growth < 0 || growth > 15 || std::ldexp(u.seconds, growth) != o.burn.timeUnit ||
        !std::isnormal(hydroUnits().length()) ||
        !amr::fitsRefinement(mesh.baseWidth(), mesh.maxLevel(), std::numeric_limits<int>::max()))
        throw std::invalid_argument("Expected isolated reacting 3D hydro in tracer units");
}

// Only one scalar per owned patch crosses to the console. Prefix in global
// patch order so that IDs match serial seedLeaves even for interleaved owners.
inline auto offsets(auto const &mesh, std::vector<double> counts) {
    auto rows = d::gatherRows(std::move(counts));
    checked([&] {
        if (d::rank()) return;
        std::vector<std::size_t> cursor(rows.size(), 2);
        double excluded = 0, total = 0;
        for (auto const &row : rows) excluded += row.at(0);
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const peer = mesh.owner(p);
            auto &entry = rows.at(peer).at(cursor.at(peer)++);
            total += std::exchange(entry, total);
        }
        if (!total || total > (std::uint64_t(1) << 53))
            throw std::invalid_argument("Invalid global leaf tracer count");
        for (std::size_t i = 0; i < rows.size(); ++i) {
            if (cursor[i] != rows[i].size()) throw std::runtime_error("Wrong tracer patch owner");
            rows[i][0] = excluded;
            rows[i][1] = total;
        }
    });
    return d::scatterRows(std::move(rows));
}

}    // namespace tracer_detail

inline double seedLeaves(DistributedTracers &history, auto const &mesh, double cut = 0.) {
    auto const &o = getOptions();
    auto const u = history.units();
    std::size_t local = 0;
    std::vector<double> counts{0., 0.};
    tracer_detail::checked([&] {
        tracer_detail::validate(history, mesh, 0);
        if (!(cut >= 0 && std::isfinite(cut)))
            throw std::invalid_argument("Invalid density cut");
        nuclear::Network const network(o.hydro.composition);
        for (std::size_t a = 0; a < nuclear::count; ++a)
            if (o.burn.slot[a] != network.transportSlot(a))
                throw std::invalid_argument("Unprepared tracer species slots");
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p)) continue;
            auto const &[level, box] = mesh.region(p);
            double const dx = u.length() / (mesh.baseWidth() * amr::refinementPower(level));
            double const volume = dx * dx * dx;
            auto const &rho = mesh.state(p)[3][0];
            auto const before = local;
            for (std::size_t i = 0; i < std::size_t(box.volume()); ++i) {
                double const density = rho[i] * u.density;
                if (density <= cut) counts[0] += density * volume;
                else ++local;
            }
            counts.push_back(double(local - before));
        }
    }, cut);
    auto const info = tracer_detail::offsets(mesh, std::move(counts));
    history.seed(std::uint64_t(info[1]), [&](auto const &emit) {
        std::size_t cursor = 2;
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p)) continue;
            auto id = std::uint64_t(info.at(cursor++));
            auto const &[level, box] = mesh.region(p);
            auto const stride = box.strides();
            auto const cells = std::size_t(box.volume());
            double const dx = u.length() / (mesh.baseWidth() * amr::refinementPower(level));
            double const volume = dx * dx * dx;
            auto const &rho = mesh.state(p)[3][0];
            auto const species = mesh.species(p);
            for (std::size_t i = 0; i < cells; ++i) {
                double const density = rho[i] * u.density;
                if (density <= cut) continue;
                Vector x;
                for (int d = 0; d < 3; ++d) {
                    int const j = box.lowerBound(d) + int(i / stride[d] % box.span(d));
                    x[d] = (j + .5) * dx - .5 * u.length();
                }
                nuclear::Fractions initial;
                for (std::size_t a = 0; a < nuclear::count; ++a)
                    initial[a] = species[o.burn.slot[a] * cells + i] / rho[i];
                emit(id++, x, density * volume, initial);
            }
        }
    }, local);
    return info[0];
}

// growth counts dyadic box enlargements since seeding. All history fields
// remain in the same physical coordinates, even though the code clock changes.
inline bool captureHydro(DistributedTracers &history, auto const &mesh, auto const &gravity,
    double codeTime, bool accepted = true, int growth = 0) {
    tracer_detail::checked([&] { tracer_detail::validate(history, mesh, growth); }, growth);
    auto const u = hydroUnits();
    int const level = mesh.maxLevel();
    int const width = mesh.baseWidth() * amr::refinementPower(level);
    auto const locate = [&](Vector const &x) {
        std::array<int, 3> j;
        for (int d = 0; d < 3; ++d) {
            double const a = x[d] / u.length() + .5;
            if (!(a >= 0 && a < 1))
                throw std::out_of_range("Tracer left the isolated hydro domain");
            j[d] = int(a * width);
        }
        return mesh.locateCell(level, j);
    };
    auto const owner = [&](Vector const &x) { return mesh.owner(locate(x).patch); };
    auto const velocity = [&](auto const &state, std::size_t i) {
        double const scale = u.velocity / state[3][0][i];
        return Vector{state[0][0][i] * scale, state[1][0][i] * scale, state[2][0][i] * scale};
    };
    auto const predict = [&](Vector const &x) {
        auto const [p, i] = locate(x);
        if (!mesh.owns(p)) throw std::runtime_error("Nonlocal tracer predictor");
        return velocity(mesh.state(p), i);
    };
    auto const sample = [&](Vector const &x) {
        auto const [p, i] = locate(x);
        if (!mesh.owns(p)) throw std::runtime_error("Nonlocal tracer sample");
        auto const &state = mesh.state(p);
        auto const thermal = state.equilibriumGas(mesh.species(p), i);
        double const v2 = u.velocity * u.velocity;
        return Sample{velocity(state, i), state[3][0][i] * u.density,
            thermal.temperature, thermal.energy * v2, gravity.potential(p, i) * v2};
    };
    return history.capture(codeTime * u.seconds, owner, predict, sample, accepted);
}

// Match the serial growth argument without converting a box count to a veto.
inline bool captureHydro(DistributedTracers &history, auto const &mesh, auto const &gravity,
    double codeTime, int growth) {
    return captureHydro(history, mesh, gravity, codeTime, true, growth);
}

}    // namespace supernova
