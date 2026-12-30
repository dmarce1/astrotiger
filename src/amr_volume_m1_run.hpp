// One HPX driver per locality. The native profiles are planar, but
// every leaf is evolved in 3D. Compress output only after checking the
// transverse copies, including copies held by different localities.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_volume_m1.hpp"

namespace problems::volume::adaptive_m1 {

template <class U>
struct RepeatedRows {
    using value_type = U;
    std::vector<U> base;
    U const& operator[](std::size_t i) const { return base[i % base.size()]; }
};

template <class U>
struct ProfileRows : RepeatedRows<U> {
    RepeatedRows<std::array<double, 5>> gas;
    std::vector<bool> refined;
    HydroTransfers transfers{};
    std::array<long double, 2> boundary{};
    long double source = 0;
};

using Profile = ProfileRows<M1>;

struct Summary {
    std::size_t cells = 0, fine = 0;
    std::size_t faces = 0, mixed = 0, active = 0, bytes = 0, packets = 0, corrected = 0;
    std::size_t outputBytes = 0, outputPackets = 0;

    void print(long long steps, int rank = 1) const {
        std::printf("volume_m%d sites=%zu cells=%zu fine_cells=%zu remote_faces=%zu "
            "remote_mixed=%zu active_mixed=%zu halo_bytes=%zu halo_packets=%zu "
            "report_bytes=%zu report_packets=%zu corrected=%zu steps=%lld backend=cpu\n",
            rank, d::sites(), cells, fine, faces, mixed, active, bytes, packets,
            outputBytes, outputPackets, corrected, steps);
    }
};

template <class U>
inline void collect(OwnerGrid<U> const& grid, bool final, Summary& summary, auto const& output) {
    auto const me = d::rank();
    auto const sites = d::sites();
    int const n = grid.job().width;
    // Disjoint keys [0,n) and [n,3n). Planes are packed in key order.
    constexpr int capacity = 3 * limit / 2;
    std::array<U, capacity> planes{};
    std::array<bool, capacity> filled{};
    // Only the final CSV and budget require the material state.
    bool const hydro = grid.job().hydro() && final;
    bool const moving = (grid.job().moving || hydro) && final;
    bool const wall = grid.job().walls() && final;
    bool const sourced = grid.job().suOlson && final;
    long double source = sourced ? grid.sourceEnergy() : 0;
    std::array<long double, 2> boundary{};
    if (wall) boundary = grid.boundaryEnergy();
    using MaterialRow = std::array<double, 3>;
    std::vector<MaterialRow> material(moving || wall ? 3 * n : 0);
    // Reflection has exactly zero energy flux on both walls. Validate
    // locally and send only the deposited volume energy in this case.
    bool bad = sourced && (boundary[0] != 0 || boundary[1] != 0 ||
        !(source >= 0 && std::isfinite(source)));
    bool const physical = hydro && grid.job().physicalGas();
    HydroTransfers transfers{};
    std::array<bool, 2> reported{};
    auto const touches = [n](auto const& keys, int side) {
        return side ? keys[n - 1] || keys[3 * n - 1] : keys[0] || keys[n];
    };
    auto const report = [&](int side, std::array<double, 3> const& values) {
        bad |= reported[side] && values != transfers[side];
        for (double v : values) bad |= !std::isfinite(v);
        transfers[side] = values;
        reported[side] = true;
    };
    auto const record = [&](int key, U const& u, MaterialRow const& g) {
        if (moving || wall) {
            bad |= filled[key] && material[key] != g;
            material[key] = g;
        }
        bad |= u[2] != 0 || u[3] != 0 || (filled[key] && u != planes[key]);
        if constexpr (momentOrder<U> > 1) bad |= u[5] != 0 || u[6] != 0 || u[8] != 0;
        if constexpr (momentOrder<U> == 3)
            bad |= u[10] != 0 || u[11] != 0 || u[13] != 0 || u[14] != 0 || u[15] != 0;
        filled[key] = true;
        planes[key] = u;
    };
    grid.visit([&](int p, int level, Index const& x, U const& u) {
        MaterialRow row{};
        if (moving) {
            auto const& g = grid.material(p, x);
            bad |= g[1] != 0 || g[2] != 0 || (!hydro && g[3] != 1);
            row = {g[0], g[4], hydro ? g[3] : 0.};
        } else if (wall) {
            row[1] = grid.heat(p, x);
        }
        record(n * level + x[0], u, row);
    });
    if (physical) {
        bad |= !grid.planarTransfer();
        auto const local = grid.transfers();
        for (int side : {0, 1})
            if (touches(filled, side)) report(side, local[side]);
    }
    if (sites > 1 && d::maximum({double(bad), 0, 0, 0})[0])
        throw std::runtime_error("Cartesian moment transverse symmetry was lost");
    auto const& t = grid.traffic();
    auto const addStats = [&](std::size_t remote, std::size_t mixed, std::size_t active,
                              std::size_t bytes, std::size_t packets, std::size_t corrected) {
        summary.faces += remote;
        summary.mixed += mixed;
        summary.active += active;
        summary.bytes += bytes;
        summary.packets += packets;
        summary.corrected += corrected;
    };
    std::vector<std::vector<double>> data(sites);
    if (me) {
        auto& buf = data[0];
        if (final) {
            buf = {double(t.remote), double(t.mixed), double(t.active),
                double(t.bytes), double(t.packets), double(t.corrected)};
            if (physical)
                for (int side : {0, 1})
                    if (reported[side])
                        for (double v : transfers[side]) buf.push_back(v);
            if (sourced) buf.push_back(double(source));
            else if (wall)
                for (auto v : boundary) buf.push_back(double(v));
        }
        for (int i = 0; i < 3 * n; ++i)
            if (filled[i]) {
                for (int f : planarFields<U>) buf.push_back(planes[i][f]);
                if (moving) buf.push_back(material[i][0]);
                if (moving || wall) buf.push_back(material[i][1]);
                if (hydro) buf.push_back(material[i][2]);
            }
    }
    if (sites > 1) data = d::exchange(std::move(data));
    std::exception_ptr failure;
    if (!me) {
        try {
            if (final) addStats(t.remote, t.mixed, t.active, t.bytes, t.packets, t.corrected);
            std::vector<std::array<bool, capacity>> used(sites);
            for (int p = 0; p < grid.patches(); ++p) {
                auto const& [l, box] = grid.mesh()[p];
                if (final) {
                    summary.cells += box.volume();
                    if (l) summary.fine += box.volume();
                }
                auto& keys = used[grid.owner(p)];
                for (int x = box.lowerBound(0); x < box.upperBound(0); ++x) keys[n * l + x] = true;
            }
            for (std::size_t s = 1; s < sites; ++s) {
                auto const& packet = data[s];
                summary.outputBytes += sizeof(double) * packet.size();
                summary.outputPackets += !packet.empty();
                std::size_t pos = 0;
                if (final) {
                    addStats(packet.at(0), packet.at(1), packet.at(2),
                        packet.at(3), packet.at(4), packet.at(5));
                    pos = 6;
                    if (physical)
                        for (int side : {0, 1}) {
                            if (!touches(used[s], side)) continue;
                            std::array<double, 3> values;
                            for (double& v : values) v = packet.at(pos++);
                            report(side, values);
                        }
                    if (sourced) source += packet.at(pos++);
                    else if (wall)
                        for (auto& v : boundary) v += packet.at(pos++);
                }
                for (int i = 0; i < 3 * n; ++i)
                    if (used[s][i]) {
                        U state{};
                        for (int f : planarFields<U>) state[f] = packet.at(pos++);
                        MaterialRow row{};
                        if (moving) row[0] = packet.at(pos++);
                        if (moving || wall) row[1] = packet.at(pos++);
                        if (hydro) row[2] = packet.at(pos++);
                        record(i, state, row);
                    }
                bad |= pos != packet.size();
            }
            if (final) {
                summary.faces /= 2;
                summary.mixed /= 2;
                summary.active /= 2;
            }
            ProfileRows<U> rows;
            rows.base.resize(n);
            if (physical) {
                bad |= !reported[0] || !reported[1];
                rows.transfers = transfers;
            }
            rows.boundary = boundary;
            rows.source = source;
            if (moving || wall) rows.gas.base.resize(n);
            if (hydro) rows.refined.resize(n);
            for (int i = 0; i < n; ++i) {
                int const j = n + 2 * i;
                if (filled[i]) {
                    bad |= filled[j] || filled[j + 1];
                    rows.base[i] = planes[i];
                } else {
                    bad |= !filled[j] || !filled[j + 1];
                    for (std::size_t f = 0; f < rows.base[i].size(); ++f)
                        rows.base[i][f] = 0.5 * (planes[j][f] + planes[j + 1][f]);
                }
                if (moving || wall) {
                    auto const avg = [&](int f) {
                        return filled[i] ? material[i][f] : .5 * (material[j][f] + material[j + 1][f]);
                    };
                    if (hydro) rows.refined[i] = !filled[i];
                    rows.gas.base[i] = {avg(0), 0., 0., hydro ? avg(2) : moving ? 1. : 0., avg(1)};
                }
            }
            if (!bad) output(rows, grid.steps(), grid.time(), final);
        } catch (...) {
            failure = std::current_exception();
            bad = true;
        }
    }
    if (d::maximum({double(bad), 0, 0, 0})[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Cartesian moment output failed or transverse symmetry was lost");
    }
}

template <class U>
inline Summary evolve(Job const& job, auto const& output) {
    OwnerGrid<U> grid(job);
    Summary summary;
    auto const report = [&](bool final) {
        if (final || (job.interval ? grid.steps() % job.interval == 0 : job.movie && !grid.steps()))
            collect(grid, final, summary, output);
    };
    report(false);
    double const end = grid.job().end;
    while (grid.time() < end) {
        if (!grid.step(std::min(end - grid.time(), grid.maxStep())))
            throw std::runtime_error("Nonrealizable Cartesian moment update");
        report(grid.time() == end);
    }
    return summary;
}

inline void remote(Job job) {
    evolve<M1>(job, [](auto const&, long long, double, bool) {});
}

inline void remoteM2(Job job) {
    evolve<M2>(job, [](auto const&, long long, double, bool) {});
}

inline void remoteM3(Job job) {
    evolve<M3>(job, [](auto const&, long long, double, bool) {});
}

}    // namespace problems::volume::adaptive_m1

HPX_PLAIN_ACTION(problems::volume::adaptive_m1::remote, amrVolumeM1_action);
HPX_PLAIN_ACTION(problems::volume::adaptive_m1::remoteM2, amrVolumeM2_action);
HPX_PLAIN_ACTION(problems::volume::adaptive_m1::remoteM3, amrVolumeM3_action);

namespace problems::volume::adaptive_m1 {

// Complete every remote action before propagating an error. The local
// driver has priority, then replies in launch order.
template <class Action>
inline Summary runOwners(auto const &job, auto const &local, auto... args) {
    job.check();
    std::vector<hpx::future<void>> replies;
    for (auto const &site : hpx::find_remote_localities())
        replies.push_back(hpx::async<Action>(site, job, args...));
    Summary result;
    std::exception_ptr failure;
    try {
        result = local();
    } catch (...) {
        failure = std::current_exception();
    }
    for (auto &reply : replies) {
        try {
            reply.get();
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
    if (failure) std::rethrow_exception(failure);
    return result;
}

template <class U = M1>
inline Summary launch(Job const& job, auto const& output) {
    using Action = std::conditional_t<momentOrder<U> == 1, amrVolumeM1_action,
        std::conditional_t<momentOrder<U> == 2, amrVolumeM2_action, amrVolumeM3_action>>;
    return runOwners<Action>(job, [&] { return evolve<U>(job, output); });
}

}    // namespace problems::volume::adaptive_m1
