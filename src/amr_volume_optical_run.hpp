// HPX drivers share the mesh recipe. Only owners restrict leaf data,
// and only the console constructs the requested base-grid report.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <exception>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_volume_optical.hpp"
#include "amr_volume_m1_run.hpp"

namespace problems::volume::optical {

template <class U>
struct Rows {
    using value_type = U;
    int width;
    std::vector<double> data;
    Budget budget{};

    // Intermediate reports need E only. For silent final diagnostics
    // also retain Hz in M1 to match the native Cartesian reduction.
    int field(int k) const { return width == 2 && k == 1 ? 3 : fields<U>[k]; }

    U operator[](int i) const {
        U state{};
        for (int k = 0; k < width; ++k) state[field(k)] = data[i * width + k];
        return state;
    }
};

template <class U>
void collect(Grid<U> const& grid, bool final, m::Summary& summary, auto const& output) {
    auto const me = d::rank(), sites = d::sites();
    auto const& job = grid.job();
    auto const& base = grid.base();
    int const width = final && job.full ? int(fields<U>.size()) :
        final && m::momentOrder<U> == 1 ? 2 : 1;
    Rows<U> rows{width, {}, grid.budget()};
    auto const& t = grid.traffic();
    std::vector<std::vector<double>> data(sites);
    auto& packet = data[0];
    if (me && final) {
        std::size_t count = 0;
        for (int p = 0; p < grid.patches(); ++p)
            if (grid.owns(p)) {
                auto const& [l, box] = grid.layout()[p];
                count += box.volume() >> (3 * l);
            }
        packet.reserve(5 + rows.budget.size() + count * width);
        packet = {double(t.remote), double(t.mixed), double(t.active), double(t.bytes), double(t.packets)};
        for (auto value : rows.budget) packet.push_back(double(value));
    }
    if (!me) rows.data.resize(base.size() * width);

    // Children of a base cell always share a patch and owner. Walk the
    // same global patch order at both ends, so no indices go on the wire.
    auto const visit = [&](int p, auto const& consume) {
        auto const& [l, box] = grid.layout()[p];
        Index lo{}, hi{};
        for (int a = 0; a < 3; ++a) {
            lo[a] = box.lowerBound(a) >> l;
            hi[a] = box.upperBound(a) >> l;
        }
        forEach(Region(lo, hi), [&](Index const& x) {
            if (final || x[2] == base.n[2] / 2 ||
                (!job.movie && (x[0] == base.n[0] / 2 || x[1] == base.n[1] / 2))) {
                int const i = x[0] + base.stride[1] * x[1] + base.stride[2] * x[2];
                consume(i * width, l, x);
            }
        });
    };
    for (int p = 0; p < grid.patches(); ++p) {
        if (!grid.owns(p)) continue;
        visit(p, [&](int offset, int l, Index const& x) {
            auto& buffer = me ? packet : rows.data;
            if (me) {
                offset = int(buffer.size());
                buffer.resize(offset + width);
            }
            if (!l) {
                auto const& state = grid.sample(p, x);
                for (int k = 0; k < width; ++k) buffer[offset + k] = state[rows.field(k)];
            } else {
                for (int c = 0; c < 8; ++c) {
                    auto const& state = grid.sample(p, amr::childPoint(x, c));
                    for (int k = 0; k < width; ++k) buffer[offset + k] += .125 * state[rows.field(k)];
                }
            }
        });
    }
    if (sites > 1) data = d::exchange(std::move(data));
    std::exception_ptr failure;
    if (!me) {
        try {
            std::vector<std::size_t> pos(sites);
            if (final) {
                summary.faces = t.remote;
                summary.mixed = t.mixed;
                summary.active = t.active;
                summary.bytes = t.bytes;
                summary.packets = t.packets;
            }
            for (std::size_t s = 1; s < sites; ++s) {
                auto const& buf = data[s];
                summary.outputBytes += sizeof(double) * buf.size();
                summary.outputPackets += !buf.empty();
                if (final) {
                    summary.faces += buf.at(0);
                    summary.mixed += buf.at(1);
                    summary.active += buf.at(2);
                    summary.bytes += buf.at(3);
                    summary.packets += buf.at(4);
                    pos[s] = 5;
                    for (auto& value : rows.budget) value += buf.at(pos[s]++);
                }
            }
            if (final) {
                summary.faces /= 2;
                summary.mixed /= 2;
                summary.active /= 2;
            }
            for (int p = 0; p < grid.patches(); ++p) {
                auto const s = grid.owner(p);
                if (final) {
                    auto const& [l, box] = grid.layout()[p];
                    summary.cells += box.volume();
                    if (l) summary.fine += box.volume();
                }
                if (!s) continue;
                visit(p, [&](int offset, int, Index const&) {
                    for (int k = 0; k < width; ++k) rows.data[offset + k] = data[s].at(pos[s]++);
                });
            }
            for (std::size_t s = 1; s < sites; ++s)
                if (pos[s] != data[s].size()) throw std::runtime_error("Invalid optical report size");
            output(rows, grid.steps(), grid.time() * job.ratio, final);
        } catch (...) {
            failure = std::current_exception();
        }
    }
    if (sites > 1 && d::maximum({failure ? 1. : 0., 0, 0, 0})[0] && !failure)
        throw std::runtime_error("Cartesian optical output failed");
    if (failure) std::rethrow_exception(failure);
}

template <class U>
m::Summary evolve(Job const& job, auto const& output) {
    Grid<U> grid(job);
    m::Summary summary;
    auto const report = [&](bool final) {
        if (final || (job.interval ? grid.steps() % job.interval == 0 : job.movie && !grid.steps()))
            collect(grid, final, summary, output);
    };
    report(false);
    double const stop = job.stop(), step = grid.maxStep();
    while (grid.time() < stop) {
        grid.step(std::min(stop - grid.time(), step));
        report(grid.time() >= stop);
    }
    return summary;
}

inline void remote(Job job, int order) {
    auto const none = [](auto const&, long long, double, bool) {};
    if (order == 1) evolve<M1>(job, none);
    else if (order == 2) evolve<M2>(job, none);
    else if (order == 3) evolve<M3>(job, none);
    else if (order == 4) evolve<M4>(job, none);
    else throw std::invalid_argument("Invalid Cartesian optical moment order");
}

}    // namespace problems::volume::optical

HPX_PLAIN_ACTION(problems::volume::optical::remote, amrVolumeOptical_action);

namespace problems::volume::optical {

template <class U>
m::Summary launch(Job const& job, auto const& output) {
    job.check(m::momentOrder<U>);
    std::vector<hpx::future<void>> replies;
    for (auto const& site : hpx::find_remote_localities())
        replies.push_back(hpx::async<amrVolumeOptical_action>(site, job, int(m::momentOrder<U>)));
    m::Summary result;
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

}    // namespace problems::volume::optical
