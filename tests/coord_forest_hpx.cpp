#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <vector>

#include <hpx/hpx_init.hpp>

#include "coord/forest_exchange.hpp"

namespace {

namespace dist = amr::distributed;
namespace po = hpx::program_options;
using namespace coord::forest;

using Tile = Mortar<3>;
using Routes = Exchange<3, 2, 1>;

void require(bool ok) {
    if (dist::maximum({double(!ok), 0., 0., 0.})[0])
        throw std::runtime_error("Forest ownership or tile coverage mismatch");
}

void run() {
    auto const me = dist::rank();
    auto const sites = dist::sites();
    auto const mesh = coreWedges<3>();
    auto const leaves = uniform<3>(std::array{1, 2, 1, 2, 1, 2, 1});
    std::vector<std::size_t> owners(leaves.size());
    auto const ignore = [](Index, RootFace) {};
    if (sites == 2) {
        // Each plan is valid in isolation, but disagrees with its peer.
        if (me) owners[0] = 1;
        bool rejected = false;
        try {
            Routes bad(mesh, leaves, owners, ignore);
        } catch (std::invalid_argument const &) {
            rejected = true;
        }
        require(rejected);
    }

    // The first two layouts invert every leaf owner. The final layout
    // checks an idle rank. Every rank participates in plan validation.
    for (int epoch = 0; epoch < 3; ++epoch) {
        for (std::size_t i = 0; i < owners.size(); ++i)
            owners[i] = epoch < 2 ? (i + epoch) % sites : 0;
        bool ok = true;
        std::vector<std::array<unsigned, 6>> boundary(leaves.size());
        Routes routes(mesh, leaves, owners, [&](Index i, RootFace f) {
            ok &= owners[i] == me && !boundary[i][f.face];
            boundary[i][f.face] = 15;
        });
        std::size_t solveCount = 0, remoteSolve = 0, remoteSupply = 0, hanging = 0;
        plan(mesh, leaves, [&](Tile const &m) {
            bool const local = owners[m.owner] == me;
            bool const crosses = owners[m.peer] != owners[m.owner];
            solveCount += local;
            remoteSolve += local && crosses;
            remoteSupply += !local && crosses;
            hanging += local && crosses && m.tile >= 0;
        }, ignore);
        if (sites == 2 && epoch < 2) ok &= remoteSolve && remoteSupply && hanging;
        for (int stage = 1; stage <= 2; ++stage) {
            auto mask = boundary;
            std::size_t solved = 0;
            auto const mark = [&](Index i, int f, int tile) noexcept {
                unsigned &used = mask[i][f];
                unsigned const bits = tile < 0 ? 15 : 1u << tile;
                ok &= owners[i] == me && !(used & bits);
                if (tile >= 0) ok &= used == bits - 1;
                used |= bits;
            };
            auto const key = [&](Tile const &m) noexcept {
                return double((m.peer * 8 + m.peerFace) * 16 + 4 * stage + m.tile + 1);
            };
            auto const traffic = routes.exchange(
                [&](Tile const &m, auto row) noexcept {
                    ok &= owners[m.peer] == me;
                    row[0] = key(m);
                    row[1] = double(me);
                },
                [&](Tile const &m, auto row, auto result) noexcept {
                    ok &= owners[m.owner] == me && row[0] == key(m) && row[1] == owners[m.peer];
                    ++solved;
                    result[0] = row[0] + 100000. * (1 + me) + m.owner;
                },
                [&](Tile const &m, int sign, auto result) noexcept {
                    ok &= result[0] == key(m) + 100000. * (1 + owners[m.owner]) + m.owner;
                    if (sign == 1) mark(m.owner, m.ownerFace, m.tile);
                    else if (sign == -1) mark(m.peer, m.peerFace, -1);
                    else ok = false;
                });
            for (std::size_t i = 0; i < mask.size(); ++i)
                for (unsigned bits : mask[i]) ok &= bits == (owners[i] == me ? 15u : 0u);
            ok &= solved == solveCount;
            ok &= traffic.bytes == (2 * remoteSupply + remoteSolve) * sizeof(double);
            ok &= traffic.packets == std::size_t(remoteSupply != 0) + (remoteSolve != 0);
            require(ok);
            if (stage == 2)
                std::printf("site=%zu epoch=%d solved=%zu remote=%zu hangingRemote=%zu "
                            "packets=%zu bytes=%zu\n",
                    me, epoch, solved, remoteSolve, hanging, traffic.packets, traffic.bytes);
        }
    }
}

}    // namespace

int main(int argc, char **argv) {
    po::options_description options("Forest locality checks");
    options.add_options()("sites", po::value<int>()->default_value(1), "Required locality count");
    hpx::init_params params;
    params.desc_cmdline = options;
    params.cfg = {"hpx.run_hpx_main!=1", "hpx.stacks.small_size=1048576"};
    return hpx::init([](po::variables_map &vm) {
        int status = 0;
        try {
            require(int(dist::sites()) == vm["sites"].as<int>() && dist::sites() <= 2);
            run();
        } catch (std::exception const &error) {
            std::fprintf(stderr, "Forest test failed: %s\n", error.what());
            status = 1;
        }
        auto const result = dist::maximum({double(status), 0., 0., 0.});
        if (!dist::rank()) hpx::finalize();
        return int(result[0]);
    }, argc, argv, params);
}
