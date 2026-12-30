// Fixed periodic 3D diffusion. Only frame output gathers active DG polynomials.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <stdexcept>
#include <utility>
#include <valarray>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_moment_diffusion.hpp"
#include "silo_output.hpp"

namespace problems::amr_diffusion {

namespace d = amr::distributed;
using Cube = amr::moments::DiffusionCube;
using Modes = std::array<std::array<std::valarray<double>, Cube::modes>, Cube::fields>;
constexpr int n = Cube::base, b = Cube::block, values = Cube::fields * Cube::modes;
constexpr int header = 8;

// The fine patch starts at the origin. Project all ten modes onto the
// covered parents for the native base file. Also retain the fine modes.
struct Frame {
    Modes base, fine;

    void allocate(bool mixed) {
        for (auto& field : base)
            for (auto& mode : field) mode.resize(n * n * n);
        if (mixed)
            for (auto& field : fine)
                for (auto& mode : field) mode.resize(8 * b * b * b);
    }

    void put(int level, Cube::Point const& x, Cube::Row const& u) {
        auto const j = amr::Region<3>(n).flatten(level ? amr::parent(x) : x);
        if (!level) {
            for (int f = 0; f < Cube::fields; ++f)
                for (int m = 0; m < Cube::modes; ++m) base[f][m][j] = u[f][m];
            return;
        }
        auto const i = amr::Region<3>(2 * b).flatten(x);
        int const child = amr::childIndex(x);
        for (int f = 0; f < Cube::fields; ++f) {
            auto const v = amr::restrictChild<3, Cube::kModeCount>(u[f], child);
            for (int m = 0; m < Cube::modes; ++m) {
                fine[f][m][i] = u[f][m];
                base[f][m][j] += v[m];
            }
        }
    }

    void write(Cube const& grid) const {
        auto const names = Cube::State::getFieldNames();
        visualization::writeSilo<3, n>("radiation_diffusion", grid.cycle(), grid.time(),
            1. / n, base, names);
        if (grid.focus() >= 0)
            visualization::writeSilo<3, 2 * b>("radiation_diffusion.fine", grid.cycle(),
                grid.time(), 0.5 / n, fine, names);
    }
};

struct Stats {
    double low = std::numeric_limits<double>::max(), high = 0;
    long double energy = 0;
    std::size_t cells = 0, peak = 0, mixed = 0, active = 0, bytes = 0, packets = 0;

    void add(int level, double value) {
        low = std::min(low, value);
        high = std::max(high, value);
        energy += std::ldexp(static_cast<long double>(value), -3 * level);
    }

    void merge(std::vector<double> const& data) {
        low = std::min(low, data.at(0));
        high = std::max(high, data.at(1));
        energy += data.at(2);
        cells += std::size_t(data.at(3));
        peak = std::max(peak, std::size_t(data.at(3)));
        mixed += std::size_t(data.at(4));
        active += std::size_t(data.at(5));
        bytes += std::size_t(data.at(6));
        packets += std::size_t(data.at(7));
    }

    void print(Cube const& grid, bool output) const {
        auto const& t = grid.traffic();
        auto const peers = d::sites() - 1;
        auto const rows = output ? (cells - grid.cells()) * 2 : 0;
        auto const reductions = peers ? 1 + t.reductions + 1 + output : 0;
        auto const residual = energy / (n * n * n) - 1;
        if (!(std::abs(residual) <= 1e-10L))
            throw std::runtime_error("Radiation energy budget failed");
        std::printf("steps=%d tau=%g energy_min=%.17g energy_max=%.17g "
                    "cells=%zu fine_cells=%d sites=%zu remote_mixed=%zu active_mixed=%zu "
                    "halo_bytes=%zu halo_packets=%zu report_bytes=%zu report_packets=%zu "
                    "reductions=%zu peak_rows=%zu energy_residual=%.17Lg backend=cpu\n",
            grid.cycle(), Cube::tau, low, high, cells, grid.focus() < 0 ? 0 : 8 * b * b * b,
            d::sites(), t.stages ? mixed / (2 * t.stages) : 0, active / 2, bytes, packets,
            (rows * values + peers * header) * sizeof(double), peers * (1 + output),
            reductions, peak, residual);
    }
};

// The common patch sequence determines the packet order and coordinates.
// Send one final diagnostic header even if field output is disabled.
inline void collect(Cube const& grid, bool final, bool output) {
    auto const sites = d::sites();
    bool const root = d::rank() == 0;
    auto const& t = grid.traffic();
    Stats stats;
    stats.cells = stats.peak = grid.cells();
    stats.mixed = t.mixed;
    stats.active = t.active;
    stats.bytes = t.traces.bytes;
    stats.packets = t.traces.buffers;
    std::vector<std::vector<double>> data(sites);
    if (!root) {
        auto& packet = data[0];
        auto const offset = final ? header : 0;
        packet.reserve(offset + (output ? values * grid.cells() : 0));
        packet.resize(offset);
        grid.visit([&](int l, auto const&, Cube::Row const& u) {
            if (final) stats.add(l, u[3][0]);
            if (output)
                for (auto const& field : u)
                    packet.insert(packet.end(), field.begin(), field.end());
        });
        if (final) {
            std::array<double, header> const summary{stats.low, stats.high, double(stats.energy),
                double(stats.cells), double(t.mixed), double(t.active),
                double(t.traces.bytes), double(t.traces.buffers)};
            std::copy(summary.begin(), summary.end(), packet.begin());
        }
    }
    if (sites > 1) data = d::exchange(std::move(data));
    std::exception_ptr failure;
    if (root) {
        try {
            Frame frame;
            if (output) frame.allocate(grid.focus() >= 0);
            grid.visit([&](int l, auto const& x, Cube::Row const& u) {
                if (final) stats.add(l, u[3][0]);
                if (output) frame.put(l, x, u);
            });
            std::vector<std::size_t> at(sites, final ? header : 0);
            if (output && sites > 1) {
                int patch = 0;
                forEach(amr::Region<3>(n / b), [&](auto const& block) {
                    auto const src = grid.owners()[patch];
                    int const l = int(grid.focus() == patch++);
                    if (!src) return;
                    forEach(amr::Region<3>(b << l), [&](Cube::Point x) {
                        for (int a = 0; a < 3; ++a) x[a] += block[a] * (b << l);
                        Cube::Row u;
                        for (auto& field : u)
                            for (auto& v : field) v = data[src].at(at[src]++);
                        frame.put(l, x, u);
                    });
                });
            }
            for (std::size_t s = 1; s < sites; ++s) {
                if (at[s] != data[s].size()) throw std::runtime_error("Invalid diffusion report");
                if (final) stats.merge(data[s]);
            }
            if (output) frame.write(grid);
            if (final) stats.print(grid, output);
        } catch (...) {
            failure = std::current_exception();
        }
    }
    if (sites > 1 && d::maximum({failure ? 1. : 0., 0, 0, 0})[0] && !failure)
        throw std::runtime_error("Diffusion report failed");
    if (failure) std::rethrow_exception(failure);
}

inline void evolve(double stop, int focus, bool output) {
    auto grid = Cube::start(n, focus);
    if (output) collect(grid, false, true);
    while (grid.time() < stop)
        grid.step(std::min(stop - grid.time(), grid.maxStep()));
    collect(grid, true, output);
}

}    // namespace problems::amr_diffusion

HPX_PLAIN_ACTION(problems::amr_diffusion::evolve, amrDiffusion_action);

namespace problems::amr_diffusion {

inline void launch(Run const& run) {
    auto const& cfg = getOptions().amr;
    if (run.width != n || run.order != Cube::kModeCount || cfg.levels != 1 ||
        cfg.layout != "patch" || cfg.blockSize != b || cfg.ratio != 2 ||
        cfg.partition != AmrPartition::morton || cfg.regridInterval || cfg.subcycle ||
        cfg.batchCycles || cfg.regridByFineStep || getOptions().radiation.clightRsla != 1 ||
        !(run.finalTime > 0))
        throw std::invalid_argument("Expected fixed patch periodic M1 diffusion");
    int const focus = cfg.threshold <= 1 ? 0 : -1;
    std::vector<hpx::future<void>> replies;
    for (auto const& site : hpx::find_remote_localities())
        replies.push_back(hpx::async<amrDiffusion_action>(site, run.finalTime, focus, run.output));
    std::exception_ptr failure;
    try {
        evolve(run.finalTime, focus, run.output);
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
}

}    // namespace problems::amr_diffusion
