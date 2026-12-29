// Private console side of the level-cut RK test.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_mhd_projection_neighbors.hpp"
#include "amr_mhd_stage_donors.hpp"
#include "amr_workers.hpp"

HPX_PLAIN_ACTION(sheet_owner::arm, armDonor_action);
HPX_PLAIN_ACTION(sheet_owner::prepare, prepareDonor_action);
HPX_PLAIN_ACTION(sheet_owner::resolve, resolveDonor_action);

namespace sheet_owner {

inline Word current = 0, outstanding = 0;

inline auto const &worker() {
    return amr::distributed::workerTargets().at(1);
}

inline void begin(Grid const &grid, Word step) {
    // Patch order is part of the contract of the implicit coarse indices.
    require(amr::distributed::sites() == 2 && hpx::get_locality_id() == 0 &&
        grid.size() == 288 && !outstanding && step > current, "expected the W8 sheet level cut");
    for (size_t p = 0; p < grid.size(); ++p) {
        require(grid.region(p).level == int(p >= 32), "wrong level order");
        if (p >= 32)
            continue;
        for (int c = 0; c < 8; ++c) {
            auto const x = Adjacent<true>::coordinate(grid, p, c);
            require(x[0] == int(p / 16 * 4 + c / 4) &&
                x[1] == int(p / 4 % 4 * 2 + c / 2 % 2) &&
                x[2] == int(p % 4 * 2 + c % 2), "wrong coarse order");
        }
    }
    require(hpx::async<armDonor_action>(worker(), step).get(), "unarmed peer");
    current = step;
    std::fprintf(stderr, "Arm step=%u bytes=5 packets=2\n", step);
}

struct Owners : Adjacent<true> {
    std::vector<Request> requests;
    Word token = 0;
    Reply vote;
    size_t packets = 0, payload = 0, peak = 0;
    bool staged = false, overdraw = false;

    size_t bytes() const {
        return Adjacent<true>::bytes() + requests.capacity() * sizeof(Request) + vote.bytes();
    }

    Reply ask() {
        require(!outstanding, "overlapping CT proposals");
        outstanding = ++token;
        auto r = hpx::async<prepareDonor_action>(worker(), token, requests).get();
        if (!r.accepted)
            outstanding = 0;
        packets += 2;
        payload += 4 + 10 * requests.size() + r.payload();
        peak = std::max(peak, bytes() + r.bytes());
        return r;
    }

    bool settle(Word seq, bool commit) {
        packets += 2;
        payload += 6;
        bool const accepted = hpx::async<resolveDonor_action>(worker(), seq, commit).get();
        if (accepted && outstanding == seq)
            outstanding = 0;
        return accepted;
    }

    // prepare() and the first six face visits only read fine cells on
    // locality zero. No coarse field is consulted for a funding decision.
    bool finish(Grid const &grid) {
        struct LevelCut {
            size_t operator[](size_t p) const { return p < 32; }
        } cut;
        auto const send = [&](auto const &x, size_t patch, int cell, double amount) {
            auto const code = std::uint16_t(x[0] * 256 + x[1] * 16 + x[2]);
            auto const &r = requests.emplace_back(Request{code, amount});
            require(requests.size() <= 1024 && r.donor() == 8 * patch + cell,
                "wrong donor address");
        };
        auto const n = selected.size();
        for (size_t i = 0; i < n; ++i)
            if (selected[i].shift > 0 && !supply(grid, selected[i], cut, send))
                return false;
        double balance = 0;
        for (auto const &s : selected) {
            require(s.p >= 32, "nonlocal fine cell");
            if (!s.shift)
                continue;
            double const old = grid.state(s.p)[4][0][s.c];
            double const next = old + s.shift;
            balance += next - old;
            donors += s.shift < 0;
            donorsWithoutFit += s.shift < 0 && !s.fitted;
            means.push_back({s.p, s.c, next, s.shift < 0});
        }
        require(mortar == requests.size() && cross == mortar &&
            std::abs(debit - volumeEnergy * 4096) < 2.e-15, "inconsistent fine requests");
        peak = bytes();
        token = current * 4;
        if (!requests.empty()) {
            // The last request exceeds the real budget. Reject the entire
            // batch, including valid earlier credits, before any edits.
            double const amount = requests.back().amount;
            requests.back().amount = 1.;
            auto const bad = ask();
            requests.back().amount = amount;
            require(!bad.accepted && bad.fits.empty() && bad.donors.empty() && bad.delta == 0,
                "overdraw accepted");
            overdraw = true;
        }
        vote = ask();
        if (!vote.accepted)
            return false;
        staged = true;
        residual = std::abs(balance + vote.delta);
        require(residual < 2.e-15 && std::abs(vote.delta + coarseEnergy) < 2.e-15,
            "unbalanced donor receipt");
        return true;
    }

    // Write only the approved coefficients into the solver's existing
    // staging mesh. The full-state comparisons in check() are oracle checks.
    void collect(Report &attempt) {
        for (auto const &d : vote.donors) {
            means.push_back({size_t(d.id / 8), d.id % 8, d.data[0], true});
            ++donors;
            ++donorsWithoutFit;
        }
        for (auto const &fit : vote.fits) {
            Modes u{};
            std::copy(fit.data.begin(), fit.data.end(), u.begin() + 1);
            edits.push_back({size_t(fit.id / 8), fit.id % 8, u});
            ++attempt.coarseCells;
        }
        attempt.minBefore = std::min(attempt.minBefore, vote.before);
        attempt.minAfter = std::min(attempt.minAfter, vote.after);
    }

    void stage() {
        if (staged)
            return;
        auto const again = ask();
        staged = again.accepted;
        require(again == vote, "changed vote after rollback");
        require(!settle(token - 1, true), "stale acceptance");
    }

    void resolve(bool commit) {
        require(staged && settle(token, commit), "lost donor transaction");
        staged = false;
        std::fprintf(stderr, "Vote step=%u seq=%u commit=%d overdraw=%d requests=%zu "
            "donors=%zu fits=%zu credit=%.17g debit=%.17g residual=%.17g bytes=%zu "
            "packets=%zu peak=%zu stash=%zu undo=%zu reply=%zu\n", current, token % 4,
            int(commit), int(overdraw), requests.size(), vote.donors.size(), vote.fits.size(),
            coarseEnergy, -vote.delta, residual, payload, packets, std::max(peak, bytes()),
            Slot::cells * Slot::stride * sizeof(double),
            vote.donors.size() * sizeof(Update<1>) + vote.fits.size() * sizeof(Update<9>),
            vote.payload());
    }
};

inline double retry(bool peer, Grid &grid, Report &report, Report const &failed,
    bool transfer, auto const &advance, auto const &rollback) {
    if (!peer)
        return sheet_pressure::retry<Adjacent<true>>(grid, report, failed, transfer, advance, rollback);
    // A failed receipt check or allocation can precede the usual solver
    // abort path. Resolve an outstanding vote outside the active handler.
    std::exception_ptr error;
    try {
        return sheet_pressure::retry<Owners>(grid, report, failed, transfer, advance, rollback);
    } catch (...) {
        error = std::current_exception();
    }
    if (outstanding) {
        hpx::async<resolveDonor_action>(worker(), outstanding, false).get();
        outstanding = 0;
    }
    std::rethrow_exception(error);
}

}    // namespace sheet_owner
