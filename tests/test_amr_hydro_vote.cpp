#include <cstddef>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string_view>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_collectives.hpp"
#include "amr_hydro.hpp"
#include "amr_profile.hpp"
#include "srhd_problems.hpp"

// Drive both sites even when a check fails so the peer can leave its collective.
int checkHydroVote() {
    using namespace amr::distributed;
    using Mesh = amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLLC>;
    using Retry = Mesh::Grid::InvalidMean;
    constexpr auto sync = amr::TimeStepping::synchronized;
    constexpr double dt = 1.e-5;
    int errors = 0;
    auto const check = [&](bool ok, char const *message) {
        if (!ok) {
            ++errors;
            std::fprintf(stderr, "site %zu failed %s\n", rank(), message);
        }
    };
    for (bool idle : {false, true}) {
        Mesh reference(8, 0, amr::LayoutMode::octree, 4);
        reference.initialize(problems::srhdSod);
        std::vector<std::size_t> owners(reference.size(), 0);
        if (!idle) {
            owners.back() = 1;
        }
        Mesh worker(8, 0, reference.layout(), owners);
        auto const reset = [&] {
            for (std::size_t p = 0; p < owners.size(); ++p) {
                if (worker.owns(p)) {
                    worker.state(p) = reference.state(p);
                }
            }
        };

        // Site 0 rejects a mean. Site 1 can instead fail primitive recovery
        // at a quadrature point with a valid mean. Fatal must win if both fail.
        for (bool fatal : {false, true}) {
            if (idle && fatal) {
                continue;
            }
            reset();
            if (rank() == 0) {
                worker.state(0)[2][0][0] = -1;
            } else if (fatal) {
                worker.state(owners.size() - 1)[2][1][0] = 1.e5;
            }
            auto const before = profile::limits.calls;
            try {
                worker.advance(0, dt);
                check(false, "missing initial failure");
            } catch (Retry const &) {
                check(!fatal, "retry masked a fatal failure");
            } catch (std::domain_error const &e) {
                check(fatal && rank() == 1 &&
                    std::string_view(e.what()) == "Inadmissible SRHD conserved state", "local error");
            } catch (std::runtime_error const &e) {
                check(fatal && rank() == 0 && std::string_view(e.what()) ==
                    "Another AMR locality failed", "peer error");
            }
            check(profile::limits.calls == before + 1, "failed CFL vote count");
        }

        // Stop at the next failure vote to count a successful CFL sample
        // independently of the number of later RK stages and halo exchanges.
        reset();
        auto const before = profile::limits.calls;
        Mesh::Kick const stop{[](std::size_t p, auto &state, double) {
            state[2][0][0] = -1;
            if (p == 0) {
                throw std::domain_error("failed kick");
            }
        }};
        try {
            worker.advance(0, dt, sync, stop);
            check(false, "kick failure ignored");
        } catch (std::domain_error const &e) {
            check(rank() == 0 && std::string_view(e.what()) == "failed kick", "local kick");
        } catch (std::runtime_error const &e) {
            check(rank() == 1 && std::string_view(e.what()) ==
                "Another AMR locality failed", "peer kick");
        }
        check(profile::limits.calls == before + 2, "one CFL and one kick vote");
        check(!worker.lastFineSteps() && !worker.lastCellUpdates(), "rejected work counted");

        // No reset. Rollback must undo the corrupted kick, including on the
        // peer that completed it, before retrying once at half the step.
        Mesh::Kick const retry{[](std::size_t p, auto &state, double half) {
            if (half > 0.375 * dt) {
                state[2][0][0] = -1;
                if (p == 0) {
                    throw Retry();
                }
            }
        }};
        auto const actual = worker.advance(0, dt, sync, retry);
        auto const expected = reference.advance(0, dt / 2);
        check(actual == expected && actual == dt / 2, "retry step");
        check(worker.lastCellUpdates() == reference.lastCellUpdates(), "global updates");
        check(worker.lastFineSteps() == reference.lastFineSteps(), "fine steps");
        for (std::size_t p = 0; p < owners.size(); ++p) {
            if (!worker.owns(p)) {
                continue;
            }
            auto const &a = worker.state(p);
            auto const &b = reference.state(p);
            for (std::size_t f = 0; f < a.size(); ++f) {
                for (std::size_t m = 0; m < a[f].size(); ++m) {
                    check(std::memcmp(&a[f][m][0], &b[f][m][0],
                        a[f][m].size() * sizeof(double)) == 0, "retry state");
                }
            }
        }
    }
    return errors;
}

HPX_PLAIN_ACTION(checkHydroVote, checkHydroVote_action);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        auto const peers = hpx::find_remote_localities();
        if (peers.size() != 1) {
            hpx::finalize();
            return 2;
        }
        auto pending = hpx::async<checkHydroVote_action>(peers.front());
        int const errors = checkHydroVote();
        int const total = errors + pending.get();
        hpx::finalize();
        return total ? 1 : 0;
    }, argc, argv, params);
}
