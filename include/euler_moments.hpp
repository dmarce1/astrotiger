// Projection of the limiter defect onto the linear Legendre modes.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>

#include "simd.hpp"

namespace euler {

// The mean is unchanged. On a cube the contribution of a linear mode u_i
// to integral(x_i u) is h^(D+1) u_i/6. Store six times the physical defect.
// Plane ij carries x_i m_j - x_j m_i, in lexicographic order.
template <typename T, int D, typename Table>
struct Moments {
    static constexpr int count = D * (D + 1) / 2;
    // Each weight set sums w*rho, w*m and a transverse momentum scale.
    static constexpr int stride = D + 1 + (D > 1);
    static constexpr int all = count + stride;
    std::array<T, all + stride> sums{};

    static T volume(T h) {
        T v = h;
        for (int d = 1; d < D; ++d) {
            v *= h;
        }
        return v;
    }

    void add(Moments const &part, T scale = 1) {
        for (size_t k = 0; k < sums.size(); ++k) {
            sums[k] += scale * part.sums[k];
        }
    }

    void drift(auto const &fields, T dtVolume) {
        for (int d = 0; d < D; ++d) {
            T momentum = 0;
            for (T const value : fields[d][0])
                momentum += value;
            sums[d] += 6 * dtVolume * momentum;
        }
    }

    // Fold each contribution into the running sum in cell order. Even an
    // ordered subtotal per pack changes the rounding when the width changes.
    template <typename V>
    void accumulate(int slot, V const &values) {
        if constexpr (std::experimental::is_simd_v<V>) {
            for (std::size_t lane = 0; lane < V::size(); ++lane)
                sums[slot] += values[lane];
        } else {
            sums[slot] += values;
        }
    }

    void accumulateLoss(auto const &delta) {
        int k = D;
        for (int i = 0; i < D; ++i) {
            int const x = Table::pairs[i][0].high;
            accumulate(i, delta(D, x));
            for (int j = i + 1; j < D; ++j) {
                int const y = Table::pairs[j][0].high;
                accumulate(k++, delta(j, x) - delta(i, y));
            }
        }
    }

    // A P1 correction changes a Bernstein control by at most its L1 norm.
    // Reserve both density and total-energy headroom. Favor cells already
    // carrying spatial variation so a localized flow keeps a quiet exterior.
    // Two spent mean rows hold the weights until tracer synchronization.
    template <typename V>
    void capacity(auto &scratch, size_t i, auto const &mean, V rhoMin, V energyMin, T floor,
        V thermalRoom = V(1)) {
        using std::max;
        using std::min;
        using std::sqrt;
        V const r = rhoMin / mean.getDensity();
        V const e = energyMin / mean.getEnergy();
        V const margin(std::sqrt(std::numeric_limits<T>::epsilon()));
        V const room = max(V(0), min(thermalRoom, min(r - floor, e - margin)));
        V const active = min(room, max(V(0), V(1) - min(r, e)));
        V const scale = sqrt(mean.getDensity()) * sqrt(mean.getEnergy());
        for (int slot = 0; slot < 2; ++slot) {
            V const w = slot ? room : active;
            cell_simd::store(scratch[slot][0], i, w);
            int const base = slot ? all : count;
            accumulate(base, w * mean.getDensity());
            for (int d = 0; d < D; ++d) {
                accumulate(base + 1 + d, w * mean[d]);
            }
            if constexpr (D > 1) {
                accumulate(base + 1 + D, w * scale);
            }
        }
    }

    bool changed() const {
        return std::any_of(sums.begin(), sums.begin() + count, [](T x) { return x != 0; });
    }

    struct Projection {
        std::array<T, count> coefficient{};
        int slot = 0;
        int spinSlot = 0;

        template <typename V>
        void apply(auto &fields, auto const &scratch, size_t index) const {
            using std::min;
            using std::sqrt;
            auto const w = cell_simd::load<V>(scratch[slot][0], index);
            auto const sw = cell_simd::load<V>(scratch[spinSlot][0], index);
            if (std::experimental::none_of(w + sw > T(0))) {
                return;
            }
            auto const rho = cell_simd::load<V>(fields[D][0], index);
            auto const energy = cell_simd::load<V>(fields[D + 1][0], index);
            std::array<V, D> momentum;
            // Neither rho * energy nor momentum squared need fit when
            // their geometric mean and the kinetic energy do.
            V const rootDensity = sqrt(rho);
            V const inverse = V(1) / rootDensity;
            V kinetic(0);
            for (int d = 0; d < D; ++d) {
                momentum[d] = cell_simd::load<V>(fields[d][0], index);
                V const scaled = momentum[d] * inverse;
                kinetic += (T(0.5) * scaled) * scaled;
            }
            // Advect a density correction at the mean velocity, retaining
            // constant pressure/velocity contacts even at high Mach number.
            kinetic = min(energy, kinetic);
            V const spinScale = sw * (rootDensity * sqrt(energy));
            auto const addMode = [&](int f, int axis, V value) {
                auto &row = fields[f][Table::pairs[axis][0].high];
                cell_simd::store(row, index, cell_simd::load<V>(row, index) + value);
            };
            int k = D;
            for (int i = 0; i < D; ++i) {
                V const factor = w * coefficient[i];
                addMode(D, i, rho * factor);
                addMode(D + 1, i, kinetic * factor);
                addMode(i, i, momentum[i] * factor);
                for (int j = i + 1; j < D; ++j) {
                    V const spin = spinScale * coefficient[k++];
                    addMode(j, i, momentum[j] * factor + spin);
                    addMode(i, j, momentum[i] * (w * coefficient[j]) - spin);
                }
            }
        }
    };

    // Subtract the angular momentum carried by the mass repair. Split the
    // remainder equally between the two transverse slopes of each plane.
    bool project(Projection &result) const {
        T demand = 0;
        for (int i = 0; i < D; ++i) {
            demand += std::abs(sums[i]);
        }
        result.slot = !(sums[count] > std::max(demand,
            std::sqrt(std::numeric_limits<T>::epsilon()) * sums[all]));
        int const base = result.slot ? all : count;
        if (!(sums[base] > demand)) {
            return false;
        }
        auto &a = result.coefficient;
        for (int i = 0; i < D; ++i) {
            a[i] = sums[i] / sums[base];
        }
        T transverse = 0;
        int k = D;
        for (int i = 0; i < D; ++i) {
            for (int j = i + 1; j < D; ++j) {
                a[k] = sums[k] - a[i] * sums[base + 1 + j] + a[j] * sums[base + 1 + i];
                transverse += std::abs(a[k]);
                ++k;
            }
        }
        if constexpr (D > 1) {
            // A shear may have zero mass defect and arbitrarily little
            // density/energy variation. Never concentrate its entire torque
            // into an unrelated cell with a small nonzero gradient.
            result.spinSlot = result.slot || !(sums[all - 1] > transverse);
            T const scale = result.spinSlot ? sums.back() : sums[all - 1];
            if (transverse > 0) {
                if (!(transverse <= 2 * scale)) {
                    return false;
                }
                for (int k = D; k < count; ++k) {
                    a[k] = T(0.5) * (a[k] / scale);
                }
            }
        }
        return true;
    }
};

}    // namespace euler
