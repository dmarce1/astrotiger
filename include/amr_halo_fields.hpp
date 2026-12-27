// Cell data consumed across patch boundaries, per receiving level and stage.
#pragma once

#include "amr_distribution.hpp"

namespace amr::distributed {

enum class HydroTrace { state, endpoint, predictor, rkStart, rkFirst, rkSecond, limitedStart, limited };

// A volume ghost on a coarse patch requires all fine children. Fluxes
// and composition use only the children touching the interface. Entropy
// uses a diagonal neighbor's mean energy at the endpoint or midpoint.
struct HydroPacket {
    int state = 0;
    int history = 0;
    bool save = false;
    bool energy = false;
    bool energyHistory = false;
    bool species = false;
    bool speciesHistory = false;

    static constexpr HydroPacket select(HaloUse use, HydroTrace what, int level,
        int start, int modes, int lower) {
        if (level < start) return {};
        HydroPacket p;
        // Faces are solved on both ranks even if one level is waiting.
        // Limiting and entropy updates are done only on active receivers.
        unsigned const active = HaloUse::same | HaloUse::finer |
            (level > start ? HaloUse::coarser : 0);
        unsigned const volume = use.volume & active;
        unsigned const mixed = volume & ~HaloUse::same;
        bool const waiting = use.corner & HaloUse::finer;
        if (what == HydroTrace::predictor || what == HydroTrace::limitedStart || what == HydroTrace::limited) {
            p.state = use.interface ? modes : 0;
            p.energyHistory = what == HydroTrace::predictor && start >= 0 && waiting && !p.state;
            p.species = use.interface;
            p.speciesHistory = what == HydroTrace::limitedStart && start >= 0 &&
                (use.interface & active & ~HaloUse::same);
            return p;
        }
        // Restriction is triangular in total degree. Fine quadratic
        // modes cannot affect a coarse mean or slope. Prolongation and
        // the provisional mixed-face RK solve need the complete polynomial.
        bool const full = (mixed & HaloUse::finer) || (use.interface & mixed);
        if (what == HydroTrace::rkFirst || what == HydroTrace::rkSecond) {
            // The limiter evaluates a mixed donor from its saved start
            // and increments. Only peers at this level use its live modes.
            p.state = volume & HaloUse::same ? lower : 0;
            p.history = full ? modes : mixed ? lower : 0;
            p.energyHistory = waiting && !mixed;
            p.speciesHistory = use.interface & active & ~HaloUse::same;
            return p;
        }
        p.save = what == HydroTrace::rkStart && (mixed || waiting);
        bool const all = (mixed & HaloUse::finer) || (what == HydroTrace::rkStart && full);
        p.state = all ? modes : volume ? lower : 0;
        p.energy = !p.state && ((what == HydroTrace::endpoint && (use.corner & active)) ||
                                 (what == HydroTrace::rkStart && waiting));
        return p;
    }
};

}    // namespace amr::distributed
