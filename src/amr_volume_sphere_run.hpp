// Restrict on each owner and exchange only the selected base rows.
// Full angular fields travel to the console only for a final CSV.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_volume_m1_run.hpp"
#include "amr_volume_sphere.hpp"

namespace problems::volume::sphere {

struct Density {
    std::vector<double> values, heat;
    std::array<double, 5> operator[](int i) const {
        return {0, 0, 0, values.empty() ? 0 : values[i], heat.empty() ? 0 : heat[i]};
    }
};

template <class U>
struct Rows {
    using value_type = U;
    std::vector<double> data;
    Density gas;
    int fields;
    long double source, escape, initial;

    U operator[](int i) const {
        U u{};
        auto const j = i * fields;
        u[0] = data[j];
        if (fields == 2) u[3] = data[j + 1];
        if (fields > 2) std::copy_n(data.begin() + j, fields, u.begin());
        return u;
    }
};

template <class U>
inline void collect(Grid<U> const& grid, bool final, m::Summary& summary, auto const& output) {
    auto const me = d::rank(), sites = d::sites();
    auto const job = grid.job();
    int const n = job.width;
    bool const full = final && job.full;
    int const fields = full ? int(U{}.size()) : final ? 2 : 1;
    auto const& t = grid.traffic();
    Rows<U> rows{{}, {}, fields, grid.source(), grid.escape(), grid.initialReport()};
    std::vector<std::vector<double>> data(sites);
    auto const visit = [&](int p, auto const& consume) {
        auto const& [l, box] = grid.mesh()[p];
        Index lo, hi;
        for (int a = 0; a < 3; ++a) {
            lo[a] = box.lowerBound(a) >> l;
            hi[a] = box.upperBound(a) >> l;
        }
        forEach(amr::Region<3>(lo, hi), [&](Index const& x) {
            if (final || x[2] == n / 2 || (!job.movie && (x[0] == n / 2 || x[1] == n / 2)))
                consume(x[0] + n * (x[1] + n * x[2]), l, x);
        });
    };
    auto const children = [](int l, Index const& x, auto const& fn) {
        if (!l) return fn(x, 1.);
        for (int i = 0; i < 8; ++i)
            fn(Index{2 * x[0] + (i & 1), 2 * x[1] + ((i >> 1) & 1), 2 * x[2] + (i >> 2)}, .125);
    };
    if (me && final)
        data[0] = {double(t.remote), double(t.mixed), double(t.active), double(t.bytes),
            double(t.packets), double(t.corrected), double(rows.source), double(rows.escape)};
    if (me && final && !job.bath()) data[0].push_back(double(rows.initial));
    bool const thermal = final && job.shell();
    if (me && thermal) {
        // Preserve the low part of the three physical budget integrals.
        for (auto value : {rows.source, rows.escape, rows.initial})
            data[0].push_back(double(value - double(value)));
    }
    if (!me) {
        rows.data.resize(n * n * n * fields);
        if (thermal) rows.gas.heat.resize(n * n * n);
    }
    for (int p = 0; p < grid.patches(); ++p) {
        if (!grid.owns(p)) continue;
        visit(p, [&](int i, int l, Index const& x) {
            auto& buffer = me ? data[0] : rows.data;
            auto const start = me ? buffer.size() : std::size_t(i * fields);
            if (me) buffer.resize(start + fields + thermal);
            children(l, x, [&](Index const& child, double weight) {
                auto const& u = grid.sample(p, child);
                for (int f = 0; f < fields; ++f)
                    buffer[start + f] += weight * u[fields == 2 && f == 1 ? 3 : f];
                if (thermal)
                    (me ? buffer[start + fields] : rows.gas.heat[i]) += weight * grid.heat(p, child);
            });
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
                summary.corrected = t.corrected;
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
                    summary.corrected += buf.at(5);
                    auto const integral = [&](int j) {
                        long double value = buf.at(j);
                        if (thermal) value += buf.at(j + 3);
                        return value;
                    };
                    rows.source += integral(6);
                    rows.escape += integral(7);
                    if (!job.bath()) rows.initial += integral(8);
                    pos[s] = thermal ? 12 : job.bath() ? 8 : 9;
                }
            }
            if (final) {
                summary.faces /= 2;
                summary.mixed /= 2;
                summary.active /= 2;
            }
            // The deterministic stationary material needs no halo or
            // report bytes. Reconstruct it on exactly the same leaves.
            std::optional<Setup> coarse, fine;
            if (full && (job.bath() || thermal)) {
                rows.gas.values.resize(n * n * n);
                coarse.emplace(job.setup(m::momentOrder<U>));
                fine.emplace(job.setup(m::momentOrder<U>, 1));
            }
            for (int p = 0; p < grid.patches(); ++p) {
                auto const s = grid.owner(p);
                auto const& patch = grid.mesh()[p];
                if (final) {
                    summary.cells += patch.box.volume();
                    if (patch.level) summary.fine += patch.box.volume();
                }
                if (!s && !full) continue;
                visit(p, [&](int i, int l, Index const& x) {
                    if (s)
                        for (int f = 0; f < fields; ++f)
                            rows.data[i * fields + f] = data[s].at(pos[s]++);
                    if (thermal && s) rows.gas.heat[i] = data[s].at(pos[s]++);
                    if (full && (job.bath() || thermal)) {
                        auto const& setup = l ? *fine : *coarse;
                        children(l, x, [&](Index const& c, double weight) {
                            rows.gas.values[i] += weight * setup.initial(c[0], c[1], c[2]).rho;
                        });
                    }
                });
            }
            for (std::size_t s = 1; s < sites; ++s)
                if (pos[s] != data[s].size()) throw std::runtime_error("Bad sphere output packet");
            if (job.optical())
                rows.initial = final ? job.pulseIntegral(rows.initial, summary.fine != 0) : 0;
#ifndef NDEBUG
            if (final && !(std::isfinite(double(rows.initial)) && std::isfinite(double(rows.source)) &&
                    std::isfinite(double(rows.escape))))
                throw std::runtime_error("Nonfinite sphere budget");
#endif
            output(rows, grid.steps(), job.physical(grid.time()), final);
        } catch (...) {
            failure = std::current_exception();
        }
    }
    if (d::maximum({failure ? 1. : 0., 0, 0, 0})[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Sphere output failed");
    }
}

template <class U>
inline m::Summary evolve(Job const& job, auto const& output) {
    Grid<U> grid(job);
    m::Summary summary;
    auto const report = [&](bool final) {
        if (final || (job.interval ? grid.steps() % job.interval == 0 : job.movie && !grid.steps()))
            collect(grid, final, summary, output);
    };
    report(false);
    while (grid.time() < job.stop()) {
        if (!grid.step(std::min(job.stop() - grid.time(), grid.maxStep())))
            throw std::runtime_error("Nonrealizable Cartesian sphere update");
        report(grid.time() == job.stop());
    }
    return summary;
}

inline void remote(Job job, int order) {
    auto const none = [](auto const&, long long, double, bool) {};
    if (order == 1) evolve<M1>(job, none);
    else if (order == 2) evolve<M2>(job, none);
    else if (order == 3) evolve<M3>(job, none);
    else if (order == 4) evolve<M4>(job, none);
    else throw std::invalid_argument("Unsupported emitting sphere moment order");
}

}    // namespace problems::volume::sphere

HPX_PLAIN_ACTION(problems::volume::sphere::remote, amrVolumeSphere_action);

namespace problems::volume::sphere {

template <class U>
inline m::Summary launch(Job const& job, auto const& output) {
    job.check();
    std::vector<hpx::future<void>> replies;
    for (auto const& site : hpx::find_remote_localities())
        replies.push_back(hpx::async<amrVolumeSphere_action>(site, job, int(m::momentOrder<U>)));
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

}    // namespace problems::volume::sphere
