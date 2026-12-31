#pragma once

namespace amr {

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::enableDiode() requires(isHelmholtz && D == 3) {
    if (diode_.enabled)
        return;
    if (partition_)
        throw std::invalid_argument("Select diode hydro before partitioning the mesh");
    diode_.enabled = true;
    // Physical plans extrapolate the interior halo and omit the opposite
    // neighbor from fluxes, shock detection, work and the gravity limiter.
    exchange_ = planFor(layout_);
    faces_.clear();
    corrections_.clear();
    clearMassFluxes();
    indexDiode();
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::indexDiode() requires(isHelmholtz && D == 3) {
    diode_.strips.clear();
    diode_.faces = 0;
    for (int p = 0; p < int(size()); ++p) {
        if (!owns(p)) continue;
        auto const &[level, box] = layout_[p];
        int const n = width_ * refinementPower(level);
        size_t const first = diode_.faces;
        for (int d = 0; d < D; ++d) {
            int const sides = (box.lowerBound(d) == 0) + (box.upperBound(d) == n);
            diode_.faces += size_t(sides) * (box.volume() / box.span(d));
        }
        if (diode_.faces != first)
            diode_.strips.push_back({p, first});
    }
}

// Extrapolate the local face state. At an inward trace impose zero normal
// velocity at fixed internal energy. Only the pressure force survives there.
template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::diodeFlux(Cell c, int axis, int sign, double *transfer,
    double dt, int stage) requires(isHelmholtz && D == 3) {
    auto &grid = grids_[c.patch];
    auto &b = grid.species_;
    auto const side = dg::toFace(axis, sign);
    auto const partial = [&](int s, bool = false) {
        return dgTrace<double, D, order>(side,
            b.trial.template load<double, Grid::kModeVolume>(s, c.index));
    };
    auto const plasma = facePlasma<Grid::kNodeSurface>(b, c.index, [&](int s) {
        return dgSynthesize<double, D - 1, order, kSolverQuadrature>(partial(s));
    });
    std::array<std::array<double, Grid::kNodeSurface>, Grid::kFieldCount> nodes;
    for (int f = 0; f < Grid::kFieldCount; ++f) {
        auto const edge = dgTrace<double, D, order>(side, predict(c, f, {}));
        nodes[f] = dgSynthesize<double, D - 1, order, kSolverQuadrature>(edge);
    }
    for (int q = 0; q < Grid::kNodeSurface; ++q) {
        auto u = Grid::nodeState(nodes, q);
        auto const gas = u.recover(plasma[q]);
        if (!(gas.pressure > 0))
            throw typename Grid::InvalidMean();
        if (sign * u[axis] < 0)
            u[axis] = 0;
        auto const value = u.flux(axis, gas);
        for (int f = 0; f < Grid::kFieldCount; ++f)
            nodes[f][q] = value[f];
    }
    double const h = grid.cellWidth_;
    double const weight = RK::b(stage) * dt;
    double const areaTime = sign * weight * h * h;
    FaceFlux flux;
    for (int f = 0; f < Grid::kFieldCount; ++f) {
        flux[f] = dgAnalyze<double, D - 1, order, kSolverQuadrature>(nodes[f]);
        diode_.loss[f] += areaTime * flux[f][0];
    }
    // Integrate x F_py - y F_px about the box center. In the tangential
    // direction only the linear Legendre mode contributes to the offset.
    auto const &box = region(c.patch).box;
    auto const xy = c.index / box.span(2);
    auto const moment = [&](int d, auto const &component) {
        if (axis == d)
            return 0.5 * sign * component[0];
        using Table = DgModeTable<double, D - 1, order, Degree::total>;
        auto const j = d ? xy % box.span(1) : xy / box.span(1);
        double const x = h * (box.lowerBound(d) + j + 0.5) - 0.5;
        return x * component[0] + (h / 6) * component[Table::pairs[d - (axis < d)][0].high];
    };
    diode_.angular += areaTime * (moment(0, flux[1]) - moment(1, flux[0]));
    // An equal-width lift needs only the inside trace. Never register a
    // fictitious exterior cell in the two-sided mass or work registers.
    lift({c, c, axis, -1}, sign, flux, dt, stage);
    *transfer += weight / h * flux[D][0];
    if (speciesCount_ > 1) {
        auto const mean = [&](int s, bool) { return b.initial().density[s * b.cells + c.index]; };
        species::splitFlux<D - 1, order, Degree::total>(speciesCount_, flux[D], partial, mean,
            [&](int s, auto const &modal) {
                transfer[s + 1] += weight / h * modal[0];
                b.increments[stage].add(s, c.index, dgLift<double, D, order>(side, modal),
                    -sign * 2 * dt / h);
            });
    }
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::outflowPotential(std::vector<std::vector<double>> const &mid)
    requires(isHelmholtz && D == 3) {
    // Taking Phi_face = Phi_cell leaves no local potential drop. The
    // binding-energy change is the full midpoint potential times lost
    // mass, by symmetry of the isolated Poisson operator.
    if (diode_.enabled)
        diodeFaces(0, [&](Cell c, int, int sign, double *transfer) {
            double const h = grids_[c.patch].cellWidth_;
            diode_.loss[5] += sign * *transfer * h * h * h * mid[c.patch][c.index];
        });
}

}    // namespace amr
