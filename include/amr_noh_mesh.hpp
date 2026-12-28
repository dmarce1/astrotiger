#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "amr_distribution.hpp"
#include "literature_hydro.hpp"

namespace amr::noh {

// The reference planar test uses the two-momentum HLLC shock control.
using State = problems::literature_hydro::Monatomic;
using Layout = std::vector<PatchBox<1>>;
using Field = std::vector<std::vector<State>>;
using Integral = std::array<double, 4>;    // mx, my, rho, E
inline constexpr Topology<1> topology{{true}};

enum class Problem { wall, leblanc };

inline char const* name(Problem problem) {
    return problem == Problem::wall ? "noh_wall" : "leblanc";
}

struct Mesh {
    int width;
    Problem problem;
    Layout layout;
    ExchangePlanD<1> plan;
    distributed::Partition<1> part;
    Field cells;

    Mesh(int width, Layout layout, Problem problem = Problem::wall);
    double dx(int level) const {
        return (problem == Problem::wall ? 1. : 9.) / (width * refinementPower(level));
    }
    Field field() const;
};

// Replicated only at accepted step boundaries. Both boundary fluxes use +x.
struct History {
    int cycle = 0;
    double time = 0;
    // Signed +x fluxes at the left and right ends respectively. For
    // LeBlanc these are both outflow faces, with no prescribed flux.
    Integral wall{}, inlet{};
    std::uint64_t samples = 0, tauUses = 0, retries = 0, updates = 0;
    std::uint64_t regrids = 0, refined = 0, coarsened = 0, migrated = 0;
};

Mesh initial(int width, Problem problem = Problem::wall);
void mergeStep(History& global, History const& local);
Integral totals(Mesh const& mesh);
void adapt(Mesh& mesh, History& history);

// All localities participate. Only the console opens the file.
void writeCheckpoint(Mesh const& mesh, History const& history, int order, std::string const& path);
Mesh readCheckpoint(int width, int order, std::string const& path, double finalTime, History& history,
    Problem problem = Problem::wall);

}    // namespace amr::noh
