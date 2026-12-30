// Owner-local shock normals for runtime-sized DG and WENO patches.
#pragma once

namespace amr {

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::detectShocks(Stage stage) requires(hasTracer) {
    auto const active = [&](int p) { return stage.level(layout_, p) >= stage.firstLevel; };
    auto const mark = [&](Cell cell, int d) {
        auto &grid = grids_[cell.patch];
        auto &flags = grid.shockFlags_;
        if (flags.empty()) flags.resize(grid.np1State_[0][0].size());
        flags[cell.index] |= 1u << d;
    };
    if (partition_)
        for (size_t p = 0; p < size(); ++p)
            if (!owns(p) && active(p)) grids_[p].shockFlags_.clear();
    // The stage increment or space-time polynomial is still scratch here.
    // Preserve waiting levels until their last child flux has been lifted.
    onOwners([&](size_t p) {
        if (!active(p)) return;
        auto &grid = grids_[p];
        grid.shockFlags_.clear();
        auto &pressure = limiterStorage(p, stage.index)[0][0];
        auto const &u = grid.np1State_;
        auto const &box = region(p).box;
        auto const strides = box.strides();
        auto const &rho = u.getDensity()[0];
        forEachSimd<double>(box, [&]<typename V>(auto const &point) {
            size_t const i = box.flatten(point);
            typename Grid::template State<V> mean;
            for (int f = 0; f < Grid::kFieldCount; ++f)
                mean[f] = cell_simd::load<V>(u[f][0], i);
            cell_simd::store(pressure, i, mean.getPressure());
        });
        for (int d = 0; d < D; ++d) {
            int const stride = strides[d];
            int const span = stride * box.span(d);
            for (int base = 0; base < box.volume(); base += span) {
                for (int i = base; i < base + span - stride; ++i) {
                    int const j = i + stride;
                    if (strongTransverseShock(pressure[i], rho[i], u[d][0][i],
                            pressure[j], rho[j], u[d][0][j], State::kGamma)) {
                        mark({int(p), i}, d);
                        mark({int(p), j}, d);
                    }
                }
            }
        }
    });
    // Check actual touching children separately. Restricting the whole
    // ghost volume can hide a jump or pick up one behind the interface.
    auto const mean = [&](Cell c) {
        State u;
        if (active(c.patch)) {
            for (int f = 0; f < Grid::kFieldCount; ++f)
                u[f] = grids_[c.patch].np1State_[f][0][c.index];
        } else {
            auto const weights = stage.coarse(stage.level(layout_, c.patch));
            for (int f = 0; f < Grid::kFieldCount; ++f)
                u[f] = predict(c, f, weights)[0];
        }
        return u;
    };
    // Two faces touching different cells can both allocate a patch's
    // first byte array, so keep this boundary walk in face order.
    for (auto const &face : exchange_.interfaces) {
        Cell const l = face.left, r = face.right;
        bool const left = owns(l.patch) && active(l.patch);
        bool const right = owns(r.patch) && active(r.patch);
        if ((left || right) && strongTransverseShock(mean(l), mean(r), face.axis)) {
            if (left) mark(l, face.axis);
            if (right) mark(r, face.axis);
        }
    }
}

template <typename I, int D, template <typename, int> class Model>
bool HydroImpl<I, D, Model>::transverseShock(Interface const &face) const {
    if constexpr (hasTracer) {
        auto const flags = [&](Cell c) {
            auto const &bits = grids_[c.patch].shockFlags_;
            return bits.empty() ? 0 : bits[c.index];
        };
        return ((flags(face.left) | flags(face.right)) & ~(1u << face.axis)) != 0;
    }
    return false;
}

}    // namespace amr
