// Cell-local ADER-DG predictor on the reference space-time element.
// Dumbser et al., Axioms 7 (2018), 63, Eqs. (5), (11), doi:10.3390/axioms7030063.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <type_traits>

#include "dg/dg_transforms.hpp"
#include "euler_state.hpp"

inline constexpr auto kSolverQuadrature = Quadrature::gaussLobatto;

struct Ader {
    static constexpr int stageCount() {
        return 0;
    }
    static constexpr int cfl() {
        return 1;
    }
};

namespace ader {

// Time is axis zero. Removing it leaves the spatial modes in their original order.
template <int dimensions, int order, Degree degree>
struct Basis {
    static constexpr int kModes = kModeSize<dimensions + 1, order, degree>;
    using Table = DgModeTable<double, dimensions + 1, order, degree>;

    struct Mode {
        int lower = -1, higher = -1, power = 0;
    };

    static constexpr auto links(int axis) {
        std::array<Mode, kModes> modes{};
        int j = 0;
        for (auto const& pair : Table::pairs[axis]) {
            int const low = Table::lowIndex(axis, j++);
            modes[low].higher = pair.high;
            modes[pair.high].lower = low;
            modes[pair.high].power = modes[low].power + 1;
        }
        return modes;
    }

    static constexpr auto time = links(0);
    static constexpr auto average = [] {
        std::array<int, kModeSize<dimensions, order, degree>> index{};
        int j = 0;
        for (int i = 0; i < kModes; ++i) {
            if (time[i].power == 0) {
                index[j++] = i;
            }
        }
        return index;
    }();
};

template <typename V, int dimensions, int order, Degree degree,
    template <typename> typename State>
struct Predictor {
    using T = typename State<V>::EleType;
    using Volume = Basis<dimensions, order, degree>;
    using Spatial = DgModeTable<T, dimensions, order, degree>;
    static constexpr int kFields = State<V>::fieldCount();
    static constexpr int kNodes = kNodeSize<dimensions + 1, order, kSolverQuadrature>;
    using Modes = State<std::array<V, kModeSize<dimensions, order, degree>>>;
    using Polynomial = State<std::array<V, Volume::kModes>>;
    using Nodes = std::array<std::array<V, kNodes>, kFields>;

    // Integral from -1 to tau of P_j is (P_{j+1} - P_{j-1})/(2j+1)
    // for j>0, and P_0 + P_1 for j=0. At the degree bound replace P_{j+1}
    // by P_j to preserve the final trace and all lower moments (weak time DG).
    static void integrate(auto& q, auto const& rhs, T scale) {
        static constexpr auto reciprocal = [] {
            std::array<T, order> inverse;
            for (int j = 0; j < order; ++j) {
                inverse[j] = T(1) / T(2 * j + 1);
            }
            return inverse;
        }();
        for (int i = 0; i < Volume::kModes; ++i) {
            auto const [low, high, j] = Volume::time[i];
            V const delta = rhs[i] * (scale * reciprocal[j]);
            q[high < 0 ? i : high] += delta;
            if (j == 0) {
                q[i] += delta;
            } else {
                q[low] -= delta;
            }
        }
    }

    // P_n' = sum (2m+1) P_m for m=n-1,n-3,... . The local equation
    // differentiates the projected physical flux, with no interface terms.
    static constexpr auto space = [] {
        std::array<std::array<typename Volume::Mode, Volume::kModes>, dimensions> axes;
        for (int d = 0; d < dimensions; ++d) {
            axes[d] = Volume::links(d + 1);
        }
        return axes;
    }();

    static void addDerivative(auto& divergence, auto const& flux, int dim) {
        auto const& axis = space[dim];
        for (auto const& pair : Volume::Table::pairs[dim + 1]) {
            int m = axis[pair.high].lower;
            while (m >= 0) {
                divergence[m] += T(2 * axis[m].power + 1) * flux[pair.high];
                int const next = axis[m].lower;
                m = next < 0 ? -1 : axis[next].lower;
            }
        }
    }

    template <typename Motion>
    static void fluxes(Polynomial const& q, Motion const& motion, auto const& consume) {
        Nodes nodes, flux;
        for (int f = 0; f < kFields; ++f) {
            DgKernels<V, dimensions + 1, order, kSolverQuadrature, degree>::synthesize(q[f], nodes[f]);
        }
        for (int d = 0; d < dimensions; ++d) {
            for (int i = 0; i < kNodes; ++i) {
                State<V> u;
                for (int f = 0; f < kFields; ++f) {
                    u[f] = nodes[f][i];
                }
                auto const value = [&] {
                    if constexpr (std::is_same_v<Motion, std::nullptr_t>) {
                        return u.flux(d);
                    } else {
                        return u.movingFlux(d, motion.template speed<false>(d, i));
                    }
                }();
                for (int f = 0; f < kFields; ++f) {
                    flux[f][i] = value[f];
                }
            }
            for (int f = 0; f < kFields; ++f) {
                consume(d, f, flux[f]);
            }
        }
    }

    // The optional prescribed source is independent of q. Project it once
    // and use the same integral in every sweep and in the conservative update.
    static void addSource(Polynomial& base, Modes& update, T dt, auto const& source) {
        Nodes nodes;
        source(nodes);
        for (int f = 0; f < kFields; ++f) {
            auto const& rhs = dgAnalyzeInPlace<V, dimensions + 1, order, kSolverQuadrature, degree>(nodes[f]);
            integrate(base[f], rhs, dt * T(0.5));
            for (size_t m = 0; m < Volume::average.size(); ++m) {
                update[f][m] += dt * rhs[Volume::average[m]];
            }
        }
    }

    // Adapt the prediction check in Felton et al., arXiv:1806.06756, Alg. 1.
    // The coarse trace is also sampled on fine space-time subfaces.
    // Bound rho, E and tau between quadrature nodes as well as at the nodes.
    static void limitPrediction(Polynomial& q, State<V> const& mean) {
        using std::abs;
        using std::min;
        auto const lowerBound = [&](auto const& modes, V const& center) {
            V bound = modes[0];
            for (int m = 1; m < Volume::kModes; ++m) {
                bound -= abs(modes[m]);
            }
            // |P_j| <= 1 often certifies the whole element cheaply.
            if (std::experimental::all_of(bound >= std::sqrt(std::numeric_limits<T>::epsilon()) * center)) {
                return bound;
            }
            if constexpr (degree == Degree::total) {
                return dgBernsteinMinimum<V, dimensions + 1, order>(modes);
            } else {
                auto const net = dgLegendre2Bernstein<V, dimensions + 1, order, degree>(modes);
                V minimum = net[0];
                for (size_t j = 1; j < net.size(); ++j) {
                    minimum = min(minimum, net[j]);
                }
                return minimum;
            }
        };
        State<V> lower;
        lower.setDensity(lowerBound(q.getDensity(), mean.getDensity()));
        lower.setEnergy(lowerBound(q.getEnergy(), mean.getEnergy()));
        lower.setTau(lowerBound(q.getTau(), mean.getTau()));
        V theta = findPositivityPreservingTheta(mean, lower);
        auto const limited = theta < T(1);
        if (std::experimental::any_of(limited)) {
            // Stay strictly inside the admissible set despite roundoff.
            std::experimental::where(limited, theta) *= T(1) - std::sqrt(std::numeric_limits<T>::epsilon());
            for (int f = 0; f < kFields; ++f) {
                std::experimental::where(limited, q[f][0]) = mean[f] + theta * (q[f][0] - mean[f]);
                for (int m = 1; m < Volume::kModes; ++m) {
                    q[f][m] *= theta;
                }
            }
        }
    }

    // Each spatial mode has a chain of temporal coefficients. Multiplying
    // by a variable angular rate couples these even in the time average.
    template <bool averageOnly>
    static void rotationSource(auto& dest, Polynomial const& q, T dt, auto const& motion) {
        if (!motion.profile) {
            int const count = averageOnly ? int(Volume::average.size()) : Volume::kModes;
            for (int m = 0; m < count; ++m) {
                int const j = averageOnly ? Volume::average[m] : m;
                motion.addSource(dest, m, dt, q[0][j], q[1][j], q[2][j]);
            }
            return;
        }
        for (int m = 0; m < int(Volume::average.size()); ++m) {
            int const first = Volume::average[m];
            for (int i = first; i >= 0; i = Volume::time[i].higher) {
                auto const& row = motion.profile->product[Volume::time[i].power];
                auto const weighted = [&](auto const& modes) {
                    V sum = modes[first] * row[0];
                    for (int j = Volume::time[first].higher; j >= 0; j = Volume::time[j].higher) {
                        sum += modes[j] * row[Volume::time[j].power];
                    }
                    return sum;
                };
                motion.addSource(dest, averageOnly ? m : i, dt,
                    weighted(q[0]), weighted(q[1]), weighted(q[2]));
                if constexpr (averageOnly) {
                    break;
                }
            }
        }
    }

    template <bool useLimiter = false, typename Source = std::nullptr_t,
        typename Motion = std::nullptr_t>
    static Polynomial predict(Modes& update, T dt, T dx, Source const& source = nullptr,
        Motion const& motion = nullptr) {
        Polynomial base{};
        for (int f = 0; f < kFields; ++f) {
            for (size_t m = 0; m < Volume::average.size(); ++m) {
                base[f][Volume::average[m]] = update[f][m];
            }
        }
        State<V> mean;
        if constexpr (useLimiter) {
            for (int f = 0; f < kFields; ++f) {
                mean[f] = update[f][0];
            }
        }
        if constexpr (!std::is_same_v<Source, std::nullptr_t>) {
            addSource(base, update, dt, source);
        }
        auto q = base;
        if constexpr (useLimiter && !std::is_same_v<Source, std::nullptr_t>) {
            limitPrediction(q, mean);
        }
        for (int sweep = 1; sweep < order; ++sweep) {
            Polynomial divergence{};
            fluxes(q, motion, [&](int d, int f, auto& flux) {
                dgAnalyzeInPlace<V, dimensions + 1, order, kSolverQuadrature, degree>(flux);
                addDerivative(divergence[f], flux, d);
            });
            if constexpr (!std::is_same_v<Motion, std::nullptr_t>) {
                // The rotating-basis source depends on the current iterate.
                // The time integration below multiplies the divergence by -dt/dx.
                rotationSource<false>(divergence, q, -T(0.5) * dx, motion);
            }
            q = base;
            for (int f = 0; f < kFields; ++f) {
                integrate(q[f], divergence[f], -dt / dx);
            }
            if constexpr (useLimiter) {
                limitPrediction(q, mean);
            }
        }
        return q;
    }

    template <typename Motion = std::nullptr_t>
    static void addVolume(Modes& update, Polynomial const& q, T scale,
        Motion const& motion = nullptr, T dt = 0) {
        if constexpr (!std::is_same_v<Motion, std::nullptr_t>) {
            rotationSource<true>(update, q, dt, motion);
        }
        if constexpr (order > 1) {
            fluxes(q, motion, [&](int d, int f, auto& flux) {
                dgAnalyzeDerivativeInPlace<V, dimensions + 1, order, kSolverQuadrature, degree>(d + 1, flux);
                // The compact weak derivative omits the constant test in direction d.
                // Tensor rows with time power zero are contiguous, total degree rows
                // use the same lower-mode prefix as the full space-time expansion.
                for (int j = 0; j < kDerivativeSize<dimensions, order, degree>; ++j) {
                    int const index = degree == Degree::tensor ? j : Volume::average[j];
                    update[f][Spatial::pairs[d][j].high] += scale * flux[index];
                }
            });
        }
    }
};

}    // namespace ader
