// HPX owner cut through the only coarse/fine interface. A third locality
// deliberately has no patches but must enter every exchange and reduction.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_distribution.hpp"
#include "amr_transfer.hpp"
#include "options.hpp"

namespace {

namespace dist = amr::distributed;

// Left patch refined, right patch coarse. A full volume stencil needs r
// fine cells and one coarse cell. Neither physical end may add traffic.
bool wall(int r) {
    using Plan = amr::ExchangePlanD<1>;
    Plan::Layout const layout{{1, {0, 2 * r}}, {0, {2, 4}}};
    Plan plan(layout, 4, amr::Topology<1>{{true}});
    bool const split = dist::sites() > 1;
    dist::Partition<1> part(layout, plan, {0, split ? 1u : 0u});
    std::array<std::vector<double>, 2> data;
    for (int p : {0, 1}) {
        if (part.owns(p)) {
            for (int i = 0; i < layout[p].box.volume(); ++i)
                data[p].push_back(p ? 10. + i : 1. + i);
        } else {
            data[p].resize(part.ghostCount(p));
        }
    }
    auto const value = [&](amr::Cell c) -> double& { return data[c.patch].at(c.index); };
    part.halos(0, layout, 1, 0, [&](amr::Cell c, bool, auto transfer) { transfer(value(c)); });
    int ends = 0;
    bool valid = true;
    for (int p : {0, 1}) {
        if (!part.owns(p)) continue;
        plan.forEachPhysicalFace(layout, p, [&](amr::Cell c, int d, int sign) {
            ++ends;
            valid &= d == 0 && sign == (p ? 1 : -1) && value(c) == (p ? 11. : 1.);
        });
        for (auto const& g : plan.halos[p].faces[0]) {
            auto const mask = plan.physicalFaces(layout[p].level, g.point(layout[p].box.pad(1)));
            if (mask) {
                valid &= mask == (p ? 2u : 1u) && g.first.patch == p;
            } else if (p == 0) {
                valid &= g.child == 0 && value(g.first) == 10.;
            } else {
                valid &= g.count == r;
                for (int c = 0; c < g.count; ++c) valid &= value(plan.halos[p].donor(g, c)) == r + 1. + c;
            }
        }
    }
    int const patches = int(part.owns(0)) + int(part.owns(1));
    size_t const exports = split ? (part.owns(0) ? r : int(part.owns(1))) : 0;
    valid &= ends == patches && plan.interfaces.size() == size_t(patches != 0);
    valid &= part.bytes == exports * sizeof(double) && part.packets == size_t(exports != 0);
    std::printf("wall site=%zu r=%d patches=%d ends=%d bytes=%zu packets=%zu valid=%d\n",
        dist::rank(), r, patches, ends, part.bytes, part.packets, int(valid));
    return valid;
}

// Physical x and periodic y. Each coarse face touches r fine subfaces.
// F(j,k) is constant on tangential subface j and time substep k.
// Integrate it directly on the fine owner and project the same values
// onto the coarse space-time basis (Dumbser et al. 2013, eqs. 47-48).
bool mortar(int r) {
    using Plan = amr::ExchangePlanD<2>;
    Plan::Layout const layout{{0, {{0, 0}, {2, 4}}}, {1, {{2 * r, 0}, {4 * r, 4 * r}}}};
    auto lookup = amr::validateLayout(layout, 4, amr::Topology<2>{{true, false}});
    Plan plan(layout, 4, std::move(lookup), false);
    bool const split = dist::sites() > 1;
    dist::Partition<2> part(layout, plan, {0, split ? 1u : 0u});
    std::array<std::vector<double>, 2> data;
    for (int p : {0, 1}) {
        if (part.owns(p)) {
            for (int i = 0; i < layout[p].box.volume(); ++i)
                data[p].push_back(p ? 2. * i + 1 : i + 1.);
        } else {
            data[p].resize(part.interfaceCount(p));
        }
    }
    auto const value = [&](amr::Cell c) -> double& { return data[c.patch].at(c.index); };
    part.halos<dist::HaloStencil::interfaces>(0, layout, 1, 0,
        [&](amr::Cell c, bool, auto transfer) { transfer(value(c)); });
    int faces = 0;
    double fine = 0, coarse = 0, error = 0;
    std::array<std::array<double, 3>, 4> projected{};
    for (auto const& f : plan.interfaces) {
        if (f.axis != 0) continue;
        ++faces;
        if (f.left.patch != 0 || f.right.patch != 1 || f.half < 0 || f.half >= r) {
            error = 1;
            continue;
        }
        for (int k = 0; k < r; ++k) {
            double const flux = value(f.left) + value(f.right) + k;
            if (part.owns(1)) fine += flux / (r * r);
            if (part.owns(0)) {
                auto const m = amr::restrictChild<2, 2>(std::array{flux, 0., 0.}, r * f.half + k);
                auto& row = projected.at(f.left.index - 4);
                for (int i = 0; i < 3; ++i) row[i] += m[i];
            }
        }
    }
    if (part.owns(0)) {
        // On row y, F = 6 + (1 + 2r)y + 2j + k. Integrating a staircase
        // j against P1 gives (r^2 - 1)/(2r) after mass normalization.
        double const slope = (r * r - 1.) / (2 * r);
        for (int y = 0; y < 4; ++y) {
            std::array const exact{6. + (1 + 2 * r) * y + 1.5 * (r - 1), 2 * slope, slope};
            coarse += projected[y][0];
            for (int i = 0; i < 3; ++i) {
                double const diff = std::abs(projected[y][i] - exact[i]);
                error = std::isfinite(diff) ? std::max(error, diff) : 1.;
            }
        }
    }
    auto const totals = dist::maximum({coarse, fine, error, 0.});
    bool const active = part.owns(0) || part.owns(1);
    size_t const exports = split && active ? (part.owns(0) ? 4 : 4 * r) : 0;
    bool const valid = faces == (active ? 4 * r : 0) && part.bytes == exports * sizeof(double) &&
        part.packets == size_t(exports != 0) && totals[2] < 1.e-12 &&
        std::abs(totals[0] - totals[1]) < 1.e-12;
    std::printf("mortar site=%zu r=%d faces=%d bytes=%zu packets=%zu coarse=%.16g fine=%.16g "
                "modal_error=%.3g valid=%d\n",
        dist::rank(), r, faces, part.bytes, part.packets, totals[0], totals[1], totals[2], int(valid));
    return valid;
}

}    // namespace

int checkAmrBoundaries() {
    int errors = 0;
    for (int r : {2, 3}) {
        globalOptions.amr.ratio = r;
        errors += !wall(r);
        // Interleave the compact metadata exchange with ordinary double
        // packets, including self-delivery, idle owners and high bits.
        dist::Words send(dist::sites());
        for (size_t i = 0; i < send.size(); ++i)
            send[i] = {std::uint32_t(dist::rank()), std::uint32_t(i), 0xffffffffu, 0x80000001u};
        auto const received = dist::exchangeWords(std::move(send));
        for (size_t i = 0; i < received.size(); ++i) {
            std::vector<std::uint32_t> const expected{std::uint32_t(i), std::uint32_t(dist::rank()),
                0xffffffffu, 0x80000001u};
            errors += received[i] != expected;
        }
        errors += !mortar(r);
    }
    return errors;
}

HPX_PLAIN_ACTION(checkAmrBoundaries, checkAmrBoundaries_action);

int main(int argc, char** argv) {
    return hpx::init([](int, char**) {
        std::vector<hpx::future<int>> pending;
        for (auto const& id : hpx::find_remote_localities())
            pending.push_back(hpx::async<checkAmrBoundaries_action>(id));
        int errors = checkAmrBoundaries();
        for (auto& result : pending) errors += result.get();
        hpx::finalize();
        return errors ? 1 : 0;
    }, argc, argv);
}
