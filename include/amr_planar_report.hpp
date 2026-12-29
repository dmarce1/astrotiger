// Deterministic budgets in patch order. No rank-wide replica of the mesh.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_planar_step.hpp"

namespace amr::physical {

template <class State>
struct Report {
    static constexpr int D = State::kFields - 3;
    using Integral = std::array<double, D + 2>;
    Integral initial{}, final{}, error{};
    double impulseX = 0, impulse = 0, work = 0;
    DiskDiagnostics disk;
    std::array<Integral, 2 * D> flux{};
    std::size_t cells = 0, fine = 0, remote = 0, faces = 0, cf = 0, bytes = 0, packets = 0, fallback = 0;
    std::size_t reportBytes = 0, reportPackets = 0;
    double minRho = std::numeric_limits<double>::infinity(), minP = minRho, maxRho = 0;

private:
    std::vector<std::vector<double>> rows;
    std::vector<std::size_t> offset;

    // Layout and boundary order are identical on all sites. Send no indices.
    // Silent output carries only integrals and counters. Full output borrows
    // local cells and reads remote fields directly from the incoming packets.
    void pack(std::vector<double>& row, Mesh<State> const& mesh, Stepper<State> const& step,
        Domains const& domains, bool fields) const {
        double lo = std::numeric_limits<double>::infinity(), pmin = lo, hi = 0;
        std::size_t cross = 0, coarse = 0;
        for (auto const& f : mesh.plan.interfaces) {
            if (mesh.part.owns(f.left.patch) && !mesh.part.owns(f.right.patch)) {
                ++cross;
                coarse += f.half >= 0;
            }
        }
        bool const kepler = domains[0].name == "keplerian_disk";
        std::size_t size = 8 + (kepler ? 10 : 2) * step.sources.size() + step.boundaries.size() * (D + 2);
        for (int p = 0; p < int(mesh.layout.size()); ++p)
            if (mesh.part.owns(p)) size += 2 * (D + 2) + (fields ? mesh.cells[p].size() * State::kFields : 0);
        row.reserve(size);
        row = {double(cross), double(coarse), double(mesh.part.bytes), double(mesh.part.packets),
            double(step.tauUses), 0, 0, 0};
        auto b = step.boundaries.begin();
        auto src = step.sources.begin();
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            if (!mesh.part.owns(p)) continue;
            auto const& [level, box] = mesh.layout[p];
            auto const& d = domains[level];
            Integral start{}, finish{};
            DiskDiagnostics orbit;
            forEach(box, [&](auto const& x) {
                auto const u0 = physical::profile<State>(d, x);
                auto const& u = mesh.cells[p][box.flatten(x)];
                if (kepler) orbit.sample(d, d.x(x[0]), d.y(x[1]), u0, u);
                lo = std::min(lo, u.getDensity());
                hi = std::max(hi, u.getDensity());
                pmin = std::min(pmin, u.getPressure());
                for (int f = 0; f < D + 2; ++f) {
                    start[f] += u0[f];
                    finish[f] += u[f];
                }
            });
            for (auto const& sum : {start, finish})
                for (double v : sum) row.push_back(v * d.volume());
            if (src != step.sources.end()) {
                row.push_back(src->impulse);
                row.push_back(src->work);
                if (kepler)
                    row.insert(row.end(), {src->impulseX, orbit.initial, orbit.angular, orbit.rho,
                        orbit.velocity, orbit.pressure, orbit.circular, orbit.annulus});
                ++src;
            }
            while (b != step.boundaries.end() && b->patch == p) {
                row.insert(row.end(), b->total.begin(), b->total.end());
                ++b;
            }
            if (fields)
                for (auto const& u : mesh.cells[p]) row.insert(row.end(), u.begin(), u.end());
        }
        row[5] = lo;
        row[6] = hi;
        row[7] = pmin;
        if (row.size() != size || b != step.boundaries.end()) throw std::logic_error("Physical FV report packing");
    }

public:
    State value(Mesh<State> const& mesh, Cell c) const {
        if (mesh.part.owns(c.patch)) return mesh.cells[c.patch].at(c.index);
        auto const& row = rows.at(mesh.part.owner(c.patch));
        std::size_t pos = offset.at(c.patch) + c.index * State::kFields;
        State u;
        for (double& v : u) v = row.at(pos++);
        return u;
    }

    void collect(Mesh<State> const& mesh, Stepper<State> const& step, Domains const& d, bool output) {
        auto const sites = distributed::sites();
        std::vector<std::vector<double>> send;
        localPhase([&] {
            send.resize(sites);
            pack(send[0], mesh, step, d, output && distributed::rank() != 0);
        });
        rows = distributed::exchange(std::move(send));
        if (distributed::rank()) return;
        if (output) offset.resize(mesh.layout.size());
        std::vector<std::size_t> start(sites, 8);
        for (std::size_t s = 0; s < sites; ++s) {
            auto const& row = rows.at(s);
            if (s) {
                reportBytes += row.size() * sizeof(double);
                ++reportPackets;
            }
            faces += std::size_t(row.at(0));
            cf += std::size_t(row.at(1));
            bytes += std::size_t(row.at(2));
            packets += std::size_t(row.at(3));
            fallback += std::size_t(row.at(4));
            minRho = std::min(minRho, row.at(5));
            maxRho = std::max(maxRho, row.at(6));
            minP = std::min(minP, row.at(7));
        }
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            auto const& [level, box] = mesh.layout[p];
            auto const s = mesh.part.owner(p);
            auto const& row = rows[s];
            auto& pos = start[s];
            cells += box.volume();
            if (level) fine += box.volume();
            if (s) remote += box.volume();
            auto const add = [&](Integral& sum) {
                for (auto& v : sum) v += row.at(pos++);
            };
            add(initial);
            add(final);
            bool const kepler = d[level].name == "keplerian_disk";
            if (kepler || d[level].name == "rayleigh_taylor") {
                impulse += row.at(pos++);
                work += row.at(pos++);
            }
            if (kepler) {
                impulseX += row.at(pos++);
                disk.initial += row.at(pos++);
                disk.angular += row.at(pos++);
                disk.rho += row.at(pos++);
                disk.velocity += row.at(pos++);
                disk.pressure = std::max(disk.pressure, row.at(pos++));
                disk.circular += row.at(pos++);
                disk.annulus += row.at(pos++);
            }
            for (int a = 0; a < D; ++a) {
                if (!mesh.faces.physical[a]) continue;
                if (!box.lowerBound(a)) add(flux[2 * a]);
                if (box.upperBound(a) == extent(d[level], a)) add(flux[2 * a + 1]);
            }
            if (output && s) {
                offset[p] = pos;
                pos += box.volume() * State::kFields;
            }
        }
        for (std::size_t s = 0; s < sites; ++s)
            if (start[s] != rows[s].size()) throw std::logic_error("Physical FV report ordering");
        for (int f = 0; f < D + 2; ++f) {
            error[f] = final[f] - initial[f];
            for (int a = 0; a < D; ++a) error[f] -= flux[2 * a][f] - flux[2 * a + 1][f];
        }
        error[0] -= impulseX;
        error[1] -= impulse;
        error[D + 1] -= work;
    }
};

}    // namespace amr::physical
