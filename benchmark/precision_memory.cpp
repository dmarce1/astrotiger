// Run each case in a fresh process and compare raw field files with cmp.
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include <malloc.h>

#include "amr_exchange.hpp"
#include "cuda_hydro.hpp"
#include "cuda_mhd.hpp"
#include "fld_amr.hpp"
#include "gravity.hpp"
#include "mcfld/cuda_transport.hpp"
#include "options.hpp"
#include "precision_cuda.hpp"

namespace {

long long used() {
    auto const info = mallinfo2();
    return info.uordblks + info.hblkhd;
}

void emit(std::ofstream &out, double value) {
    out.write(reinterpret_cast<char const *>(&value), sizeof(value));
}

void mesh(std::string_view mode, std::ofstream &out) {
    bool const ghosts = mode.starts_with("ghost");
    int const n = mode == "ghost" ? 64 : 32;
    globalOptions.amr.ratio = mode.ends_with("3") ? 3 : 2;
    globalOptions.amr.parallel = false;
    globalOptions.amr.levels = mode == "ghost" ? 0 : 1;
    std::vector<std::vector<amr::PointD<3>>> tags;
    if (mode != "ghost") tags.push_back({{n / 2, n / 2, n / 2}});
    auto const blocks = amr::makeLayout<3>(n, std::move(tags), amr::LayoutMode::octree, 8);
    std::size_t count = 0;
    for (auto const &patch : blocks) count += patch.box.volume();
    if (ghosts) {
        auto const start = used();
        amr::ExchangePlanD<3> plan(blocks, n);
        auto const bytes = used() - start;
        std::size_t records = 0;
        for (auto const &halo : plan.halos) {
            records += halo.corners.size();
            for (auto const &axis : halo.faces) records += axis.size();
        }
        std::printf("cells %zu ghosts %zu ghost_size %zu heap_delta %lld\n",
            count, records, sizeof(amr::GhostD<3>), bytes);
        for (std::size_t p = 0; p < blocks.size(); ++p) {
            auto const &halo = plan.halos[p];
            auto const padded = blocks[p].box.pad(1);
            auto const dump = [&](auto const &entries) {
                emit(out, entries.size());
                for (auto const &g : entries) {
                    if constexpr (requires { g.point(padded); }) {
                        for (int x : g.point(padded)) emit(out, x);
                    } else {
                        for (int x : g.point) emit(out, x);
                    }
                    emit(out, g.child);
                    emit(out, g.count);
                    for (int i = 0; i < g.count; ++i) {
                        auto const donor = [&](auto const &h) {
                            if constexpr (requires { h.donor(g, i); }) return h.donor(g, i);
                            else return g.donors[i];
                        }(halo);
                        emit(out, donor.patch);
                        emit(out, donor.index);
                    }
                }
            };
            for (auto const &axis : halo.faces) dump(axis);
            dump(halo.corners);
        }
        for (auto const &f : plan.interfaces)
            for (int v : {f.left.patch, f.left.index, f.right.patch, f.right.index, f.axis, f.half})
                emit(out, v);
        return;
    }
    std::vector<double> values(2 * count);
    for (std::size_t i = 0; i < count; ++i) {
        values[2 * i] = 1. + .25 * std::sin(.01 * i);
        values[2 * i + 1] = 2. + .01 * i;
    }
    auto const start = used();
    fld::Composite solver(blocks, n, 1.1, false, {.cuda = mode.starts_with("gpu")});
    auto const bytes = used() - start;
    std::array const chi{2.2};
    for (int step = 0; step < 3; ++step) {
        auto const result = solver.advance(values, chi, .002);
        emit(out, result.relativeResidual);
        for (double x : values) emit(out, x);
    }
    std::printf("cells %zu heap_delta %lld\n", count, bytes);
}

#ifdef OCTOII_CUDA
// Trace both directions across each fine quadrant, including wrapped faces.
void rays(std::ofstream &out) {
    using namespace mcfld;
    Config c;
    c.nx = c.ny = c.nz = 2;
    c.length = make<Length>(1.);
    c.lightSpeed = make<Velocity>(1.);
    c.cv = make<SpecificHeat>(1.);
    c.radiationConstant = make<RadiationConstant>(.02);
    c.materialOpacity.model = OpacityModel::prescribed;
    c.packetsPerCell = 24;
    c.mode = RadiationMode::imc;
    c.boundary = Boundary::periodic;
    c.amrLevels = 1;
    auto leaves = uniformlyRooted(2);
    leaves.erase(leaves.begin());
    for (auto child : uniformlyRooted(2)) {
        child.level = 1;
        leaves.push_back(child);
    }
    Grid grid(c, LeafMesh::build(2, true, std::move(leaves), 15));
    auto const dt = make<Time>(.25);
    std::vector<Packet> packets;
    for (int d = 0; d < 3; ++d)
        for (int side : {-1, 1})
            for (int q = 0; q < 4; ++q) {
                Packet p;
                p.remaining = dt;
                p.energy = make<Energy>(1.);
                p.direction[d] = side;
                p.position[d] = make<Length>(side < 0 ? .625 : .875);
                p.position[(d + 1) % 3] = make<Length>(.125 + .25 * (q % 2));
                p.position[(d + 2) % 3] = make<Length>(.125 + .25 * (q / 2));
                p.cell = (1u << d) - 1;
                packets.push_back(p);
                p.cell = grid.across(p.cell, d, side, p.position);
                p.direction[d] = -side;
                p.position[d] = make<Length>(side < 0 ? .375 : .125);
                packets.push_back(p);
            }
    auto const result = transportCuda(grid, c, packets, std::vector<double>(grid.size(), 1.),
        std::vector<VelocityVector>(grid.size()), dt);
    if (packets.size() != 48 || result.crossings != 48)
        throw std::runtime_error("Incomplete Monte Carlo flights");
    for (auto const &p : packets) {
        emit(out, p.cell);
        emit(out, p.energy.value());
        emit(out, p.remaining.value());
        out.write(reinterpret_cast<char const *>(&p.randomState), sizeof(p.randomState));
        for (int d = 0; d < 3; ++d) {
            emit(out, p.position[d].value());
            emit(out, p.direction[d]);
        }
    }
}
#endif

void fmm(bool dense, std::ofstream &out) {
    constexpr int n = 32;
    std::vector<double> rho(n * n * n);
    if (dense)
        for (std::size_t i = 0; i < rho.size(); ++i)
            rho[i] = .01 + std::sin(.17 * i);
    rho[0] = 1.;
    rho[1] = -1.;
    rho.back() = .75;
    auto const start = used();
    gravity::Solver solver(n, 1., {.boundary = gravity::Boundary::multipole,
        .method = gravity::Method::fmm});
    solver.solve(rho);
    auto const bytes = used() - start;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                emit(out, solver.potential(i, j, k));
    std::printf("cells %zu heap_delta %lld\n", rho.size(), bytes);
}

}    // namespace

int main(int argc, char **argv) {
    if (argc != 3) return 2;
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(argv[2], std::ios::binary);
    std::string_view const mode = argv[1];
    std::printf("hydro2 %zu hydro3 %zu mhd3 %zu leaf %zu\n",
        sizeof(astro_cuda::hydro::Cell<2>), sizeof(astro_cuda::hydro::Cell<3>),
        sizeof(astro_cuda::mhd::Geometry<3>), sizeof(mcfld::cuda_detail::DeviceLeaf));
    if (mode == "dense" || mode == "sparse")
        fmm(mode == "dense", out);
    else if (mode == "ghost" || mode == "ghost2" || mode == "ghost3" ||
        mode == "fld2" || mode == "fld3" || mode == "gpu2" || mode == "gpu3")
        mesh(mode, out);
#ifdef OCTOII_CUDA
    else if (mode == "rays")
        rays(out);
#endif
    else
        return 2;
    out.close();
#ifdef OCTOII_CUDA
    if (mode.starts_with("gpu") || mode == "rays") {
        if (!peak) return 3;
        std::printf("peak_cuda_bytes %zu\n", peak);
    }
#endif
}
