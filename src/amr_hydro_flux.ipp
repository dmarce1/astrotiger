#pragma once

namespace amr {

namespace {
    // Extrapolating in time can make a trace negative. Match splitFlux's
    // blend toward the last accepted means, including on remote donors.
    template <size_t Q>
    auto facePlasma(species::Block const& b, size_t i, auto const& sample) {
        bool overshoot = false;
        auto result = stellar_eos::projectPlasma<double, Q>([&](int s) {
            auto const x = sample(s);
            for (auto value : x)
                overshoot |= value < 0;
            return x;
        });
        if (!overshoot)
            return result;
        auto const mean = [&](int s) { return b.initial().density[s * b.cells + i]; };
        std::array<species::Blend, Q> blend{};
        for (int s = 0; s < b.count; ++s) {
            auto const x = sample(s);
            for (size_t q = 0; q < Q; ++q)
                blend[q].include(x[q], mean(s));
        }
        return stellar_eos::projectPlasma<double, Q>([&](int s) {
            auto x = sample(s);
            for (size_t q = 0; q < Q; ++q)
                x[q] = blend[q].fraction(x[q], mean(s));
            return x;
        });
    }

    template <int modes>
    auto predictedSpecies(species::Block const& b, size_t index, int s, auto weights) {
        bool const predict = weights.k0 || weights.k1;
        auto q = (predict ? b.initial() : b.trial)
                     .template load<double, modes>(s, index);
        for (int j = 0; j < 2; ++j) {
            double const w = j ? weights.k1 : weights.k0;
            if (w) {
                auto const delta =
                    b.increments[j].template load<double, modes>(s, index);
                for (int m = 0; m < modes; ++m)
                    q[m] += w * delta[m];
            }
        }
        return q;
    }
}    // namespace

// One Riemann solve per fine quadrature point. Both lifts use that same
// flux, with the subface Jacobian on the coarse side and each cell's own h.
template <typename I, int D, template <typename, int> class Model>
typename HydroImpl<I, D, Model>::FaceFlux HydroImpl<I, D, Model>::solve(Interface const& face,
    Prediction coarse, Prediction fine, bool provisional, std::array<double, 2>* scale) const
    requires(!kAder)
{
    int const axis = face.axis;
    using Side = stellar_eos::PlasmaSamples<double, Grid::kNodeSurface>;
    std::conditional_t<isHelmholtz, std::array<Side, 2>, std::nullptr_t> plasma;
    auto const trace = [&](Cell cell, int sign, bool onCoarseSide) {
        std::array<std::array<double, Grid::kNodeSurface>, Grid::kFieldCount> values;
        auto const weights = onCoarseSide ? coarse : fine;
        auto const& block = grids_[cell.patch].species_;
        auto const partial = [&](int s) {
            return predictedSpecies<Grid::kModeVolume>(block, cell.index, s, weights);
        };
        double theta = 1;
        Modes modes;
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            modes[f] = predict(cell, f, weights);
        }
        if (weights.k0 != 0 || weights.k1 != 0 || (isHelmholtz && onCoarseSide)) {
            typename Grid::template State<double> mean;
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                mean[f] = modes[f][0];
            }
            if constexpr (isHelmholtz) {
                auto const average = facePlasma<1>(block, cell.index,
                    [&](int s) { return std::array{partial(s)[0]}; });
                theta = Grid::positiveScale(mean, modes, average[0]);
            } else {
                if (!mean.sanityCheck())
                    throw typename Grid::InvalidMean();
                theta = Grid::positiveScale(mean, modes);
            }
            if (scale)
                (*scale)[sign < 0] = theta;
            for (auto& field : modes) {
                for (int m = 1; m < Grid::kModeVolume; ++m) {
                    field[m] *= theta;
                }
            }
        }
        auto const sampleEdge = [&](auto const& coefficients) {
            auto edge = dgTrace<double, D, order>(dg::toFace(axis, sign), coefficients);
            if (onCoarseSide)
                edge = prolong<D - 1, order>(edge, face.half);
            return dgSynthesize<double, D - 1, order, kSolverQuadrature>(edge);
        };
        for (int f = 0; f < Grid::kFieldCount; ++f)
            values[f] = sampleEdge(modes[f]);
        if constexpr (isHelmholtz) {
            plasma[sign < 0] = facePlasma<Grid::kNodeSurface>(block, cell.index, [&](int s) {
                auto q = partial(s);
                for (int m = 1; m < Grid::kModeVolume; ++m)
                    q[m] *= theta;
                return sampleEdge(q);
            });
        }
        return values;
    };
    int const delta = region(face.right.patch).level - region(face.left.patch).level;
    auto left = trace(face.left, 1, delta > 0);
    auto const right = trace(face.right, -1, delta < 0);
    // The fine cell fixes the tangential coordinates on a mixed subface.
    Cell const owner = delta > 0 ? face.right : face.left;
    RotationSample<order> sample;
    if constexpr (D == 3 && hasTracer) {
        if (provisional) {
            // The coarse predictor wants its own endpoint rate at the fine coordinates.
            Cell const parent = delta > 0 ? face.left : face.right;
            sample.rate = &grids_[parent.patch].motion_.omega;
        }
    }
    auto const index = faceIndex(owner, sample);
    if constexpr (isHelmholtz)
        grids_[owner.patch].template projectEulerFlux<D - 1>(
            left, right, axis, index, sample, plasma.data());
    else
        grids_[owner.patch].template projectEulerFlux<D - 1>(
            left, right, axis, index, sample, nullptr, transverseShock(face));
    FaceFlux flux;
    for (int f = 0; f < Grid::kFieldCount; ++f) {
        std::copy_n(left[f].begin(), Grid::kModeSurface, flux[f].begin());
    }
    return flux;
}

// A space-time face has time first, then all tangential axes in spatial order.
// Space and time may require splitting opposite sides of the same face.
// Integrate the shared rectangle once, then lift it with opposite signs.
template <typename I, int D, template <typename, int> class Model>
typename HydroImpl<I, D, Model>::FaceFlux HydroImpl<I, D, Model>::aderFlux(
    Interface const &face, int timeChild, int timeDelta, RotationSample<order> sample, MassModes *mass) const
    requires(kAder)
{
    auto const trace = [&](Cell cell, int sign, bool coarse) {
        bool const longer = timeChild >= 0 && sign * timeDelta > 0;
        auto const& grid = grids_[cell.patch];
        auto const side = dg::toFace(face.axis + 1, sign);
        if (!coarse && !longer) {
            return grid.template aderTrace<double>(cell.index, side);
        }
        std::array<std::array<double, Grid::kNodeVolume>, Grid::kFieldCount> nodes;
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            auto const q = cell_simd::load<double>(grid.spaceTime_[f], cell.index);
            auto const edge = dgTrace<double, D + 1, order>(side, q);
            auto const part = !coarse ? prolongTime<order, D>(edge, timeChild) :
                !longer ? prolongSpatial<order, D>(edge, face.half) :
                          prolong<D, order>(edge, face.half * refinementRatio() + timeChild);
            nodes[f] = dgSynthesize<double, D, order, kSolverQuadrature>(part);
        }
        return nodes;
    };
    int const delta = region(face.right.patch).level - region(face.left.patch).level;
    auto left = trace(face.left, 1, delta > 0);
    auto const right = trace(face.right, -1, delta < 0);
    Cell const owner = delta > 0 ? face.right : face.left;
    auto const index = faceIndex(owner, sample);
    grids_[owner.patch].template projectEulerFlux<D>(
        left, right, face.axis, index, sample, nullptr, transverseShock(face));
    FaceFlux result;
    if (mass)
        std::copy_n(left[D].begin(), mass->size(), mass->begin());
    using Basis = ader::Basis<D - 1, order, Degree::total>;
    for (int f = 0; f < Grid::kFieldCount; ++f) {
        for (int m = 0; m < Grid::kModeSurface; ++m) {
            result[f][m] = left[f][Basis::average[m]];
        }
    }
    return result;
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::lift(
    Interface const& face, int sign, FaceFlux const& flux, double dt, int stage) {
    Cell const cell = sign > 0 ? face.left : face.right;
    if (!owns(cell.patch)) {
        return;
    }
    bool const coarse =
        region(cell.patch).level < region(sign > 0 ? face.right.patch : face.left.patch).level;
    auto& grid = grids_[cell.patch];
    auto& residual = [&]() -> Fields& {
        if constexpr (kAder) {
            return grid.np1State_;
        } else {
            return grid.stageStates_[stage];
        }
    }();
    double const scale = -sign * 2 * dt / grid.cellWidth_;
    for (int f = 0; f < Grid::kFieldCount; ++f) {
        auto const modal = coarse ? restrictChild<D - 1, order>(flux[f], face.half) : flux[f];
        auto const increment = dgLift<double, D, order>(dg::toFace(face.axis, sign), modal);
        for (int m = 0; m < Grid::kModeVolume; ++m) {
            residual[f][m][cell.index] += scale * increment[m];
        }
    }
}

// A subcycled mortar has two roles in SSPRK. The provisional flux helps
// predict the coarse trace. Only the fine time integrals survive reflux.
// ADER maps the full space-time trace to each fine substep before upwinding.
template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::transportSpecies(Interface const& face, MassModes const& mass,
    double dt, Stage stage, int timeChild, SpeciesFlux* correction, bool provisional,
    std::array<double, 2> scale) {
    constexpr int F = D - 1 + kAder;
    int const left = region(face.left.patch).level;
    int const right = region(face.right.patch).level;
    int const coarse = std::min(left, right);
    int const sign = left < right ? 1 : -1;
    int const r = refinementRatio();
    int const child = stage.substep(coarse);
    int const k = stage.index;
    auto const trace = [&](int s, bool fromLeft) {
        Cell const cell = fromLeft ? face.left : face.right;
        auto const& b = grids_[cell.patch].species_;
        bool const parent = left != right && region(cell.patch).level == coarse;
        auto const side = dg::toFace(face.axis + kAder, fromLeft ? 1 : -1);
        if constexpr (kAder) {
            auto const q =
                b.increments[0].template load<double, kModeSize<D + 1, order>>(s, cell.index);
            auto const edge = dgTrace<double, D + 1, order>(side, q);
            if (!parent)
                return edge;
            return timeChild < 0 ? prolongSpatial<order, D>(edge, face.half) :
                prolong<D, order>(edge, face.half * refinementRatio() + timeChild);
        } else {
            auto const weights = !correction ? Prediction{} :
                provisional                  ? (parent ? Prediction{} : stage.fine()) :
                                               (parent ? stage.coarse(coarse) : Prediction{});
            auto q = predictedSpecies<Grid::kModeVolume>(b, cell.index, s, weights);
            // Both predictors must see the same positivity scaling as
            // the gas before tracing to the finer space-time face.
            for (int m = 1; m < Grid::kModeVolume; ++m)
                q[m] *= scale[!fromLeft];
            auto const edge = dgTrace<double, D, order>(side, q);
            return parent ? prolong<D - 1, order>(edge, face.half) : edge;
        }
    };
    size_t const offset = (&face - exchange_.interfaces.data()) * speciesCount_;
    double const h =
        std::min(grids_[face.left.patch].cellWidth_, grids_[face.right.patch].cellWidth_);
    // The accepted mass integral has the same weight for every species.
    double const massScale = provisional ? 0. : (kAder ? 1 : RK::b(k)) * dt / h;
    auto const apply = [&](int s, auto const& modal) {
        SpeciesFlux value;
        for (int m = 0; m < Grid::kModeSurface; ++m) {
            if constexpr (kAder)
                value[m] = modal[ader::Basis<D - 1, order, Degree::total>::average[m]];
            else
                value[m] = modal[m];
        }
        auto const liftPartial = [&](int side, SpeciesFlux const& flux, double interval) {
            Cell const cell = side > 0 ? face.left : face.right;
            if (!owns(cell.patch))
                return;
            auto& grid = grids_[cell.patch];
            bool const parent = left != right && region(cell.patch).level == coarse;
            auto const edge = parent ? restrictChild<D - 1, order>(flux, face.half) : flux;
            auto& out = kAder ? grid.species_.trial : grid.species_.increments[k];
            out.add(s, cell.index, dgLift<double, D, order>(dg::toFace(face.axis, side), edge),
                -side * 2 * interval / grid.cellWidth_);
        };
        if (!provisional)
            speciesMass_[offset + s] += massScale * value[0];
        if (!correction) {
            liftPartial(1, value, dt);
            liftPartial(-1, value, dt);
            return;
        }
        auto& c = correction[s];
        if (!provisional)
            liftPartial(-sign, value, dt);
        if ((child == 0 && !k) || provisional)
            liftPartial(sign, value, r * dt);
        if (child == 0 && !k) {
            for (int m = 0; m < Grid::kModeSurface; ++m)
                c[m] = (1. / r - 1) * RK::b(k) * value[m];
        } else {
            double const weight = provisional ? -RK::b(k) : RK::b(k) / r;
            for (int m = 0; m < Grid::kModeSurface; ++m)
                c[m] += weight * value[m];
            if (child == r - 1 && k == 2)
                liftPartial(sign, c, r * dt / RK::b(k));
        }
    };
    auto const mean = [&](int s, bool fromLeft) {
        auto const cell = fromLeft ? face.left : face.right;
        auto const& b = grids_[cell.patch].species_;
        return b.initial().density[s * b.cells + cell.index];
    };
    species::splitFlux<F, order, Degree::total>(speciesCount_, mass, trace, mean, apply);
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::subcycleFlux(
    Interface const& face, FaceFlux& correction, double fineDt, Stage stage)
    requires(!kAder)
{
    int const left = region(face.left.patch).level;
    int const right = region(face.right.patch).level;
    int const coarse = std::min(left, right);
    int const sign = left == coarse ? 1 : -1;
    int const s = stage.index;
    int const r = refinementRatio();
    int const child = stage.substep(coarse);
    std::array<double, 2> scale{1., 1.};
    auto const flux =
        solve(face, stage.coarse(coarse), {}, false, speciesCount_ > 1 ? &scale : nullptr);
    // The provisional coarse solve is canceled by reflux. Only the
    // accepted fine-step fluxes contribute to the net mass transfer.
    if (!interfaceMass_.empty())
        recordMass(face, RK::b(s) * fineDt * flux[D][0]);
    auto* partial = speciesCount_ > 1 ?
        speciesCorrections_.data() + (&correction - corrections_.data()) * speciesCount_ :
        nullptr;
    if (partial)
        transportSpecies(face, flux[D], fineDt, stage, -1, partial, false, scale);
    lift(face, -sign, flux, fineDt, s);

    // The coarse predictor needs only K0 and K1. Register the negative
    // provisional flux and all fine integrals, in units of the coarse dt.
    // The very first stage is shared by both sides.
    if (child == 0 && s == 0) {
        lift(face, sign, flux, r * fineDt, s);
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            for (int m = 0; m < Grid::kModeSurface; ++m) {
                correction[f][m] = (1. / r - 1) * RK::b(s) * flux[f][m];
            }
        }
        return;
    }
    if (child == 0 && s == 1) {
        scale = {1., 1.};
        auto const provisional = solve(face, {}, stage.fine(), true, partial ? &scale : nullptr);
        if (partial)
            transportSpecies(face, provisional[D], fineDt, stage, -1, partial, true, scale);
        lift(face, sign, provisional, r * fineDt, s);
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            for (int m = 0; m < Grid::kModeSurface; ++m) {
                correction[f][m] -= RK::b(s) * provisional[f][m];
            }
        }
    }
    for (int f = 0; f < Grid::kFieldCount; ++f) {
        for (int m = 0; m < Grid::kModeSurface; ++m) {
            correction[f][m] += (RK::b(s) / r) * flux[f][m];
        }
    }
    if (child == r - 1 && s == 2) {
        // K2 has no provisional mixed-face flux. Fold in the correction
        // before the common RK combination and positivity limiter.
        lift(face, sign, correction, r * fineDt / RK::b(s), s);
    }
}

}    // namespace amr
