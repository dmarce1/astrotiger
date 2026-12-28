#pragma once

#include <array>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "amr_distribution.hpp"
#include "literature_hydro.hpp"

namespace amr::noh {

// The reference planar test uses the two-momentum HLLC shock control.
using State = problems::literature_hydro::Monatomic;
using Air = problems::literature_hydro::Air;
using Layout = std::vector<PatchBox<1>>;
using Field = std::vector<std::vector<State>>;
using Integral = std::array<double, 4>;    // mx, my, rho, E
inline constexpr Topology<1> topology{{true}};

enum class Problem { wall, leblanc, rarefaction, blasts, shu, left, right, standing };

inline char const* name(Problem problem) {
    switch (problem) {
    case Problem::wall: return "noh_wall";
    case Problem::leblanc: return "leblanc";
    case Problem::rarefaction: return "double_rarefaction";
    case Problem::blasts: return "interacting_blasts";
    case Problem::shu: return "shu_osher";
    case Problem::left: return "acoustic_left";
    case Problem::right: return "acoustic_right";
    case Problem::standing: return "acoustic_standing";
    }
    throw std::invalid_argument("Unknown 1D gas problem");
}

inline constexpr double waveAmplitude = 1.e-6;

inline bool acoustic(Problem p) {
    return p == Problem::left || p == Problem::right || p == Problem::standing;
}

inline Topology<1> boundaries(Problem p) {
    return acoustic(p) ? Topology<1>{} : topology;
}

inline bool air(Problem p) {
    return p == Problem::rarefaction || p == Problem::blasts || p == Problem::shu;
}

inline double length(Problem p) {
    return p == Problem::leblanc ? 9. : p == Problem::shu ? 10. : 1.;
}

template <class Gas>
struct LineMesh {
    using Field = std::vector<std::vector<Gas>>;
    int width;
    Problem problem;
    Layout layout;
    ExchangePlanD<1> plan;
    distributed::Partition<1> part;
    Field cells;

    LineMesh(int width, Layout layout, Problem problem = Problem::wall);
    double dx(int level) const {
        return length(problem) / (width * refinementPower(level));
    }
    Field field() const;
};

using Mesh = LineMesh<State>;
using AirMesh = LineMesh<Air>;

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

template <class Gas = State>
LineMesh<Gas> initial(int width, Problem problem = Problem::wall);
void mergeStep(History& global, History const& local);
template <class Gas>
Integral totals(LineMesh<Gas> const& mesh);
template <class Gas>
void adapt(LineMesh<Gas>& mesh, History& history);

// All localities participate. Only the console opens the file.
template <class Gas>
void writeCheckpoint(LineMesh<Gas> const& mesh, History const& history, int order, std::string const& path);
template <class Gas = State>
LineMesh<Gas> readCheckpoint(int width, int order, std::string const& path, double finalTime, History& history,
    Problem problem = Problem::wall);

}    // namespace amr::noh
