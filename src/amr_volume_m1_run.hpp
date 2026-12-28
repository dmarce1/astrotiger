// One HPX driver per locality. Both named profiles are planar, but
// every leaf is evolved in 3D. Compress output only after checking the
// transverse copies, including copies held by different localities.
#pragma once

#include <algorithm>
#include <array>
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
struct ProfileRows {
    using value_type = U;
    std::vector<U> base;
    U const& operator[](std::size_t i) const { return base[i % base.size()]; }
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
    bool bad = false;
    auto const record = [&](int key, U const& u) {
        bad |= u[2] != 0 || u[3] != 0 || (filled[key] && u != planes[key]);
        if constexpr (std::is_same_v<U, M2>) bad |= u[5] != 0 || u[6] != 0 || u[8] != 0;
        filled[key] = true;
        planes[key] = u;
    };
    grid.visit([&](int, int level, Index const& x, U const& u) { record(n * level + x[0], u); });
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
        }
        for (int i = 0; i < 3 * n; ++i)
            if (filled[i]) {
                buf.push_back(planes[i][0]);
                buf.push_back(planes[i][1]);
                if constexpr (std::is_same_v<U, M2>) {
                    buf.push_back(planes[i][4]);
                    buf.push_back(planes[i][7]);
                }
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
                }
                for (int i = 0; i < 3 * n; ++i)
                    if (used[s][i]) {
                        U state{packet.at(pos), packet.at(pos + 1)};
                        pos += 2;
                        if constexpr (std::is_same_v<U, M2>) {
                            state[4] = packet.at(pos++);
                            state[7] = packet.at(pos++);
                        }
                        record(i, state);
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
    while (grid.time() < job.end) {
        if (!grid.step(std::min(job.end - grid.time(), grid.maxStep())))
            throw std::runtime_error("Nonrealizable Cartesian moment update");
        report(grid.time() == job.end);
    }
    return summary;
}

inline void remote(Job job) {
    evolve<M1>(job, [](auto const&, long long, double, bool) {});
}

inline void remoteM2(Job job) {
    evolve<M2>(job, [](auto const&, long long, double, bool) {});
}

}    // namespace problems::volume::adaptive_m1

HPX_PLAIN_ACTION(problems::volume::adaptive_m1::remote, amrVolumeM1_action);
HPX_PLAIN_ACTION(problems::volume::adaptive_m1::remoteM2, amrVolumeM2_action);

namespace problems::volume::adaptive_m1 {

template <class U = M1>
inline Summary launch(Job const& job, auto const& output) {
    using Action = std::conditional_t<std::is_same_v<U, M1>, amrVolumeM1_action, amrVolumeM2_action>;
    job.check();
    std::vector<hpx::future<void>> replies;
    for (auto const& site : hpx::find_remote_localities())
        replies.push_back(hpx::async<Action>(site, job));
    Summary result;
    std::exception_ptr failure;
    try {
        result = evolve<U>(job, output);
    } catch (...) {
        failure = std::current_exception();
    }
    for (auto& reply : replies) {
        try {
            reply.get();
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
    if (failure) std::rethrow_exception(failure);
    return result;
}

}    // namespace problems::volume::adaptive_m1
