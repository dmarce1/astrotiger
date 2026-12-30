// Collect base-grid output once per requested frame. Keep the angular
// and hydro fields on the owning locality throughout the update.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_volume_m1_run.hpp"
#include "amr_volume_shell.hpp"

namespace problems::volume::shell {

struct Summary : m::Summary {
    std::size_t resident = 0, ghosts = 0, reports = 0;

    void print(long long steps, int rank) const {
        std::printf("volume_m%d sites=%zu cells=%zu fine_cells=%zu remote_faces=%zu "
                    "remote_mixed=%zu active_mixed=%zu halo_bytes=%zu halo_packets=%zu "
                    "report_bytes=%zu report_packets=%zu corrected=%zu steps=%lld backend=cpu "
                    "resident_cells=%zu ghost_cells=%zu reductions=%zu\n",
            rank, d::sites(), cells, fine, faces, mixed, active, bytes, packets,
            outputBytes, outputPackets, corrected, steps, resident, ghosts,
            d::sites() > 1 ? 1 + std::size_t(steps) + reports : 0);
    }
};

template <class U>
struct Rows {
    using value_type = U;
    static constexpr int fullWidth = int(U{}.size()) + 5;
    int width;
    std::vector<double> data;
    Budget budget;

    // Intermediate slices use only E. The silent report preserves Hz
    // and both gas densities needed for native extrema and integrals.
    U operator[](int i) const {
        U u{};
        auto const *row = data.data() + i * width;
        if (width == fullWidth) std::copy_n(row, u.size(), u.begin());
        else {
            u[0] = row[0];
            if (width == 4) u[3] = row[1];
        }
        return u;
    }

    struct GasRows {
        Rows const &rows;

        std::array<double, 5> operator[](int i) const {
            auto const *end = rows.data.data() + (i + 1) * rows.width;
            if (rows.width == 4) return {0., 0., 0., end[-2], end[-1]};
            return {end[-5], end[-4], end[-3], end[-2], end[-1]};
        }
    };

    void restrictCell(double *out, Leaf<U> const &leaf, double weight) const {
        auto const &[u, gas] = leaf;
        if (width == fullWidth) {
            for (double v : u) *out++ += weight * v;
            for (int k = 0; k < 5; ++k) *out++ += weight * gas[k];
        } else {
            out[0] += weight * u[0];
            if (width == 4) {
                out[1] += weight * u[3];
                out[2] += weight * gas[3];
                out[3] += weight * gas[4];
            }
        }
    }
};

template <class U>
void collect(Grid<U> const &grid, bool final, Summary &summary, auto const &output) {
    auto const me = d::rank(), sites = d::sites();
    auto const &job = grid.job();
    int const n = job.width;
    int const width = !final ? 1 : job.full ? Rows<U>::fullWidth : 4;
    Rows<U> rows{width, {}, grid.budget()};
    auto const &t = grid.traffic();
    std::vector<std::vector<double>> data(sites);
    auto &packet = data[0];
    if (!me) {
        rows.data.resize(n * n * n * width);
    } else if (final) {
        std::size_t count = 0;
        for (int p = 0; p < grid.patches(); ++p) {
            if (!grid.owns(p)) continue;
            auto const &[l, box] = grid.layout()[p];
            count += box.volume() >> (3 * l);
        }
        packet.reserve(8 + rows.budget.size() + count * width);
        packet = {double(t.remote), double(t.mixed), double(t.active), double(t.bytes),
            double(t.packets), double(t.corrected), double(grid.resident()), double(grid.ghosts())};
        for (auto value : rows.budget) packet.push_back(double(value));
    }

    // Even block boundaries keep each base cell's children on a single
    // owner. Use the same traversal on receipt, without sending indices.
    auto const visit = [&](int p, auto const &consume) {
        auto const &[l, box] = grid.layout()[p];
        Index lo{}, hi{};
        for (int a = 0; a < 3; ++a) {
            lo[a] = box.lowerBound(a) >> l;
            hi[a] = box.upperBound(a) >> l;
        }
        forEach(Region(lo, hi), [&](Index const &x) {
            if (final || x[2] == n / 2 || (!job.movie && (x[0] == n / 2 || x[1] == n / 2)))
                consume((x[0] + n * (x[1] + n * x[2])) * width, l, x);
        });
    };
    for (int p = 0; p < grid.patches(); ++p) {
        if (!grid.owns(p)) continue;
        visit(p, [&](int offset, int l, Index const &x) {
            auto &buffer = me ? packet : rows.data;
            if (me) {
                offset = int(buffer.size());
                buffer.resize(offset + width);
            }
            auto *out = buffer.data() + offset;
            if (!l) rows.restrictCell(out, grid.sample(p, x), 1.);
            else
                for (int c = 0; c < 8; ++c)
                    rows.restrictCell(out, grid.sample(p, amr::childPoint(x, c)), .125);
        });
    }
    if (sites > 1) data = d::exchange(std::move(data));
    std::exception_ptr failure;
    if (!me) {
        try {
            ++summary.reports;
            std::vector<std::size_t> pos(sites);
            if (final) {
                summary.faces = t.remote;
                summary.mixed = t.mixed;
                summary.active = t.active;
                summary.bytes = t.bytes;
                summary.packets = t.packets;
                summary.corrected = t.corrected;
                summary.resident = grid.resident();
                summary.ghosts = grid.ghosts();
            }
            for (std::size_t s = 1; s < sites; ++s) {
                auto const &buf = data[s];
                summary.outputBytes += sizeof(double) * buf.size();
                summary.outputPackets += !buf.empty();
                if (final) {
                    summary.faces += buf.at(0);
                    summary.mixed += buf.at(1);
                    summary.active += buf.at(2);
                    summary.bytes += buf.at(3);
                    summary.packets += buf.at(4);
                    summary.corrected += buf.at(5);
                    summary.resident += buf.at(6);
                    summary.ghosts += buf.at(7);
                    pos[s] = 8;
                    for (auto &value : rows.budget) value += buf.at(pos[s]++);
                }
            }
            // A remote face is visited from both localities. Thick-face
            // corrections are counted only by the positive-face owner.
            if (final) {
                summary.faces /= 2;
                summary.mixed /= 2;
                summary.active /= 2;
            }
            for (int p = 0; p < grid.patches(); ++p) {
                if (final) {
                    auto const &[l, box] = grid.layout()[p];
                    summary.cells += box.volume();
                    if (l) summary.fine += box.volume();
                }
                auto const s = grid.owner(p);
                if (!s) continue;
                visit(p, [&](int offset, int, Index const &) {
                    for (int k = 0; k < width; ++k) rows.data[offset + k] = data[s].at(pos[s]++);
                });
            }
            for (std::size_t s = 1; s < sites; ++s)
                if (pos[s] != data[s].size()) throw std::runtime_error("Invalid Cartesian shell report size");
            if (final && summary.resident != summary.cells)
                throw std::runtime_error("Incomplete Cartesian shell ownership");
            output(rows, grid.setup(), grid.steps(), grid.time() / grid.setup().timeUnit, final);
        } catch (...) {
            failure = std::current_exception();
        }
    }
    if (sites > 1 && d::maximum({failure ? 1. : 0., 0, 0, 0})[0] && !failure)
        throw std::runtime_error("Cartesian shell output failed");
    if (failure) std::rethrow_exception(failure);
}

template <class U>
Summary evolve(Job const &job, auto const &output) {
    std::optional<Grid<U>> grid;
    Grid<U>::initialize(grid, job);
    Summary summary;
    auto const report = [&](bool final) {
        if (final || (job.interval ? grid->steps() % job.interval == 0 : job.movie && !grid->steps()))
            collect(*grid, final, summary, output);
    };
    report(false);
    while (grid->time() < grid->stop()) {
        grid->step();
        report(grid->time() >= grid->stop());
    }
    return summary;
}

inline void remote(Job job, int order) {
    auto const none = [](auto const &, Setup const &, long long, double, bool) {};
    if (order == 1) evolve<M1>(job, none);
    else if (order == 2) evolve<M2>(job, none);
    else if (order == 3) evolve<M3>(job, none);
    else throw std::invalid_argument("Invalid Cartesian shell moment order");
}

}    // namespace problems::volume::shell

HPX_PLAIN_ACTION(problems::volume::shell::remote, amrVolumeShell_action);

namespace problems::volume::shell {

template <class U>
Summary launch(Job const &job, auto const &output) {
    job.check();
    std::vector<hpx::future<void>> replies;
    for (auto const &site : hpx::find_remote_localities())
        replies.push_back(hpx::async<amrVolumeShell_action>(site, job, int(m::momentOrder<U>)));
    Summary result;
    std::exception_ptr failure;
    try {
        result = evolve<U>(job, output);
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

}    // namespace problems::volume::shell
