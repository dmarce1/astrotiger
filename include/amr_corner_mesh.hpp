#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "amr_fv_shocks.hpp"
#include "amr_noh_mesh.hpp"

namespace amr::corner {

using State = noh::State;
using Layout = std::vector<PatchBox<2>>;
using Field = noh::Field;
using Integral = noh::Integral;
inline constexpr Topology<2> topology{{true, true}};

// The budget starts from quadrature on the initial hierarchy, even on restart.
struct History : noh::History {
    Integral initial{};
};

struct Budget {
    int patch;
    Integral wall{}, inlet{};
};

struct Mesh {
    int width;
    Layout layout;
    ExchangePlanD<2> plan;
    distributed::Partition<2> part;
    Field cells;
    std::vector<problems::literature_hydro::Domain> domains;

    Mesh(int width, Layout layout);
    Field field() const;
    Point point(Cell owned) const;
};

// Mirror the normal component for each low physical face. A ghost beyond
// both low faces reverses both momenta. High sides prescribe a flux instead.
inline State reflect(State u, unsigned physicalFaces) {
    if (physicalFaces & 1u) u[0] = -u[0];
    if (physicalFaces & 4u) u[1] = -u[1];
    return u;
}

State boundary(Mesh const& mesh, Cell owned, State const& inside, int axis, int sign, double time);

// Both sides solve the same oriented Riemann problem. One state per
// remote subface in plan order, without indices or a return-flux packet.
// trace(c, sign, half) is a pure read. accept gets a +axis flux and its
// fractional face length, in the same order for all locality counts.
void interfaceFlux(Mesh &mesh, int axis, auto const &trace, auto const &accept,
    FieldShocks<2> const &shocks = {}, bool haveMeans = false) {
    auto const sites = distributed::sites();
    std::vector<std::vector<double>> incoming;
    std::vector<std::size_t> position;
    if (sites > 1 && !haveMeans) {
        std::vector<std::vector<double>> send(sites);
        for (auto const& [a, b, d, half] : mesh.plan.interfaces) {
            if (d != axis) continue;
            bool const left = mesh.part.owns(a.patch);
            if (left == mesh.part.owns(b.patch)) continue;
            auto const& state = left ? trace(a, 1, half) : trace(b, -1, half);
            auto& out = send[mesh.part.owner(left ? b.patch : a.patch)];
            out.insert(out.end(), state.begin(), state.end());
        }
        for (auto const& packet : send) {
            mesh.part.bytes += packet.size() * sizeof(double);
            mesh.part.packets += !packet.empty();
        }
        incoming = distributed::exchange(std::move(send));
        position.resize(sites);
    }
    auto const load = [&](Cell c, int sign, int half) -> State {
        if (haveMeans || mesh.part.owns(c.patch)) return trace(c, sign, half);
        auto const peer = mesh.part.owner(c.patch);
        State u;
        for (auto& v : u) v = incoming[peer].at(position[peer]++);
        return u;
    };
    double const fraction = 1. / refinementRatio();
    for (auto const& [a, b, d, half] : mesh.plan.interfaces) {
        if (d != axis) continue;
        auto const flux = solveFVRiemannProblem(load(a, 1, half), load(b, -1, half), d, shocks.face(a, b, d));
        int const dl = mesh.layout[a.patch].level - mesh.layout[b.patch].level;
        if (mesh.part.owns(a.patch)) accept(a, 1, half, flux, dl < 0 ? fraction : 1.);
        if (mesh.part.owns(b.patch)) accept(b, -1, half, flux, dl > 0 ? fraction : 1.);
    }
}

Mesh initial(int width);
Integral totals(Mesh const& mesh);
void adapt(Mesh& mesh, History& history);
// Supply one record per owned boundary patch in increasing patch index.
// Each side has the +axis flux integrated with RK weight, dt and face length.
void mergeStep(Mesh const& mesh, History& global, History const& local, std::span<Budget const> boundary);

void writeCheckpoint(Mesh const& mesh, History const& history, int order, std::string const& path);
Mesh readCheckpoint(int width, int order, std::string const& path, double finalTime, History& history);

}    // namespace amr::corner
