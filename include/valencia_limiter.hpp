// Local shock capture for the Valencia systems on the FO-CCZ4 Lobatto grid.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "dg/dg_layout.hpp"
#include "dg/dg_nodal.hpp"
#include "fo_ccz4_dg.hpp"
#include "valencia_atmosphere.hpp"

namespace valencia {

struct Statistics {
    std::size_t limitedCells = 0, rescaledCells = 0, atmosphereResets = 0;
    double massChange = 0, energyChange = 0; // signed integrals of changes in D and tau
    std::size_t predictorRescales = 0, predictorFallbacks = 0;
};

namespace detail {

// Minimum densitized tau for a given D and S_i. The zero-internal-energy
// kinetic bound is a lower bracket, not a new admissibility threshold.
// The hybrid recovery then solves its exact cold branch at fixed D and S_i.
inline double coldEnergy(fo_ccz4::State const &g, Conserved v, Eos eos, double cutoff) {
    Point const frame(g, {}, eos);
    double const d = v[mass];
    if (!(d > frame.volume * cutoff && v[tau] > 0 && std::isfinite(v[tau]))) return 0;
    double q2 = 0;
    for (int i = 0; i < 3; ++i) {
        auto const &r = frame.metric.inv[i];
        q2 += (v[i] / d) * ((r[0] * v[0] + r[1] * v[1] + r[2] * v[2]) / d);
    }
    q2 *= frame.phi2;
    if (q2 == 0) return d * cold(d / frame.volume).epsilon;
    if (!(q2 > 0 && std::isfinite(q2))) return 0;
    v[tau] = d * (q2 / (1 + std::sqrt(1 + q2)));
    double energy;
    Point const gas(g, v, eos, &energy);
    if (!(gas.primitive.rho > cutoff)) return 0;
    return energy;
}

struct Bounds {
    double lower, upper;
};

template <int D, int N, class Fields, class Slice = std::identity>
class Limiter {
    static constexpr Slice metric{};
    static constexpr int points = kSquareSize<D, N>;
    using Space = DgNodal<double, 1, N,
        N == 1 ? Quadrature::gaussLegendre : Quadrature::gaussLobatto>;
    static constexpr auto weights = [] {
        std::array<double, points> result{};
        for (int p = 0; p < points; ++p) {
            double w = 1;
            int index = p;
            for (int d = 0; d < D; ++d, index /= N) {
                w *= 0.5 * Space::weights[index % N];
            }
            result[p] = w;
        }
        return result;
    }();

    // Only a flag per cell persists between sweeps. All neighbors must be
    // inspected before the in-place corrector overwrites their traces.
    std::vector<unsigned char> flags_;

    static bool jump(auto const &left, auto const &right, double pl, double pr, double threshold) {
        // A cold, magnetically dominated flow can hide shocks in total energy.
        if (std::abs(pl - pr) > threshold * std::max(pl, pr)) {
            return true;
        }
        auto const &l = left.fluid;
        auto const &r = right.fluid;
        for (int f : {mass, tau}) {
            if (std::abs(l[f] - r[f]) > threshold * std::max(l[f], r[f])) {
                return true;
            }
        }
        // The dominant energy condition bounds |S_i| by E sqrt(g_ii).
        // Use the sum of the one-sided bounds for a signed jump. This
        // avoids mistaking smooth rotation through zero for a reversal.
        double const el = l[mass] + l[tau], er = r[mass] + r[tau];
        auto const &gl = metric(left.geometry), &gr = metric(right.geometry);
        double const il = std::exp(-gl[fo_ccz4::logPhi]);
        double const ir = std::exp(-gr[fo_ccz4::logPhi]);
        for (int i = 0; i < 3; ++i) {
            auto const ii = fo_ccz4::metric(i, i);
            double const ll = std::sqrt(gl[ii]) * il, lr = std::sqrt(gr[ii]) * ir;
            if (std::abs(l[i] - r[i]) > threshold * (el * ll + er * lr)) {
                return true;
            }
            if constexpr (Fields{}.size() > grmhd::magnetic) {
                // A field with energy density E has magnitude sqrt(2E).
                // Convert both stored fields to the same physical scale.
                auto const f = grmhd::magnetic + i;
                double const bl = l[f] * ll, br = r[f] * lr;
                double const bound = 2 * std::max(el * il * il * il, er * ir * ir * ir);
                if (std::abs(bl - br) > threshold * std::sqrt(bound)) {
                    return true;
                }
            }
        }
        return false;
    }

    static bool positiveMeanMass(auto const &u) {
        double mean = 0;
        for (int p = 0; p < points; ++p) {
            mean += weights[p] * u[p].fluid[mass];
        }
        return mean > 0;
    }

    // Contract every conservative component by the same factor about the
    // quadrature mean. Check recovery in the actual metric of each node.
    static bool rescale(auto &u, Eos eos, bool allowColdCorrection) {
        auto physical = [&](auto const &g, Fields const &v) {
            return v[mass] > 0 && admissible(g, v, eos, nullptr, allowColdCorrection);
        };
        Fields mean{};
        for (int p = 0; p < points; ++p) {
            for (std::size_t f = 0; f < mean.size(); ++f) {
                mean[f] += weights[p] * (u[p].fluid[f] - u[0].fluid[f]);
            }
        }
        for (std::size_t f = 0; f < mean.size(); ++f) {
            mean[f] += u[0].fluid[f];
        }
        return contract(u, [&](int) -> Fields const & { return mean; }, physical);
    }

    static bool contract(auto &u, auto const &center, auto const &physical) {
        auto trial = [&](int p, double theta) {
            auto const &base = center(p);
            Fields value;
            for (std::size_t f = 0; f < value.size(); ++f) {
                value[f] = std::lerp(base[f], u[p].fluid[f], theta);
            }
            return value;
        };
        double factor = 1;
        for (int p = 0; p < points; ++p) {
            auto const &g = metric(u[p].geometry);
            if (!physical(g, center(p))) {
                return false;
            }
            if (physical(g, trial(p, factor))) {
                continue;
            }
            double lo = 0, hi = factor;
            for (int i = 0; i < 32; ++i) {
                double const mid = 0.5 * (lo + hi);
                if (physical(g, trial(p, mid))) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            factor = lo * (1 - 1.e-10);
        }
        for (int p = 0; p < points; ++p) {
            if (!physical(metric(u[p].geometry), trial(p, factor))) {
                factor = 0;
                break;
            }
        }
        for (int p = 0; p < points; ++p) {
            u[p].fluid = trial(p, factor);
        }
        return true;
    }

    // Solve for new tau values without modifying the element. The donors
    // can be either the original nodes or a conservative limiting center.
    static bool balanceEnergy(auto const &u, auto const &fluid, Eos eos, double cutoff,
        std::array<double, points> &energy) {
        long double need = 0, spare = 0;
        try {
            for (int p = 0; p < points; ++p) {
                auto const &v = fluid(p);
                auto const &g = metric(u[p].geometry);
                energy[p] = coldEnergy(g, v, eos, cutoff);
                if (!(energy[p] > 0 && std::isfinite(energy[p]))) return false;
                long double const delta = weights[p] * (static_cast<long double>(v[tau]) - energy[p]);
                if (delta < 0) need -= delta;
                else spare += delta;
            }
        } catch (std::domain_error const &) {
            return false;
        } catch (std::runtime_error const &) {
            return false;
        }
        if (!(need > 0 && spare >= need)) return false;
        double const fraction = double(need / spare);
        long double error = 0, total = 0;
        for (int p = 0; p < points; ++p) {
            auto v = fluid(p);
            double const old = v[tau];
            if (old > energy[p]) energy[p] = std::lerp(old, energy[p], fraction);
            v[tau] = energy[p];
            if (!admissible(metric(u[p].geometry), v, eos)) return false;
            error += weights[p] * (static_cast<long double>(v[tau]) - old);
            total += weights[p] * old;
        }
        if (std::abs(error) > 16 * std::numeric_limits<double>::epsilon() * total) return false;
        return true;
    }

    // The coordinate mean of the densitized fields can fail recovery in
    // varying metrics. A constant state per unit proper volume gives a
    // different center with the same five Lobatto integrals. Its kinetic
    // energy requirement can vary with the metric even inside the EOS table.
    static bool rescaleVolume(auto &u, Eos eos, Atmosphere const &a) {
        if constexpr (!std::is_same_v<Fields, Conserved>) {
            return false;
        } else {
            if (!eos.hybrid || !a.enabled()) return false;
            std::array<double, points> volume;
            std::array<long double, Conserved{}.size()> sum{};
            long double weight = 0;
            double const cutoff = a.cutoff * a.density;
            for (int p = 0; p < points; ++p) {
                auto const &g = metric(u[p].geometry);
                auto const &v = u[p].fluid;
                volume[p] = Point(g, {}, eos).volume;
                if (!(v[mass] > cutoff * volume[p] && v[tau] > 0)) return false;
                weight += static_cast<long double>(weights[p]) * volume[p];
                for (std::size_t f = 0; f < sum.size(); ++f)
                    sum[f] += static_cast<long double>(weights[p]) * v[f];
            }
            Fields mean;
            for (std::size_t f = 0; f < sum.size(); ++f) mean[f] = double(sum[f] / weight);
            auto center = [&](int p) {
                Fields v;
                for (std::size_t f = 0; f < v.size(); ++f) v[f] = mean[f] * volume[p];
                return v;
            };
            auto physical = [&](auto const &g, Fields const &v) {
                if (!admissible(g, v, eos)) return false;
                auto trial = v;
                return !applyAtmosphere(g, trial, eos, a);
            };
            if (contract(u, center, physical)) return true;

            // Even at constant D/V the metric changes the kinetic energy
            // required by the momentum. Balance the center before limiting.
            std::array<double, points> energy;
            if (!balanceEnergy(u, center, eos, cutoff, energy)) return false;
            auto balanced = [&](int p) {
                auto v = center(p);
                v[tau] = energy[p];
                return v;
            };
            return contract(u, balanced, physical);
        }
    }

    // At an underresolved front keep one layer of adjacent elements on
    // the same safe update. Do not propagate flags recursively.
    void mark(std::size_t cell, int cells, bool periodic) {
        flags_[cell] = 1;
        std::size_t stride = 1;
        for (int d = 0; d < D; ++d, stride *= cells) {
            int const i = cell / stride % cells;
            auto const wrap = periodic ? (cells - 1) * stride : 0;
            flags_[i == 0 ? cell + wrap : cell - stride] = 1;
            flags_[i == cells - 1 ? cell - wrap : cell + stride] = 1;
        }
    }

public:
    Statistics stats{};

    bool limited(std::size_t cell) const {
        return !flags_.empty() && flags_[cell];
    }

    // LGL subcells have volume widths h*w_i/2. As in Hennemann et al.
    // (arXiv:2008.12044), the exterior flux is shared with ordinary DG.
    // Supply only the interior fluctuations here. Their self-fluxes cancel
    // the strong-form boundary correction at the two outer nodes.
    template <class Model>
    static void subcells(auto const &u, auto &rate, auto &flux, auto const &params,
        double inverseWidth, auto &&derivative) {
        // A system may specialize its limited internal volume while
        // preserving the shared strong-form DG exterior face operator.
        if constexpr (D == 3 && N == 3 && requires {
            Model::limitedVolume(u, rate, flux, params, inverseWidth, derivative);
        }) {
            if (Model::limitedVolume(u, rate, flux, params, inverseWidth, derivative)) {
                return;
            }
        }
        std::array<std::array<Bounds, D>, points> speeds;
        for (int p = 0; p < points; ++p) {
            rate[p] = Model::template rhs<D>(u[p], derivative(p), params, flux[p], speeds[p].data());
        }
        for (int d = D - 1, stride = 1; d >= 0; --d, stride *= N) {
            for (int p = 0; p < points; ++p) {
                int const i = p / stride % N;
                if (i == N - 1) {
                    continue;
                }
                int const q = p + stride;
                auto const &l = speeds[p][d], &r = speeds[q][d];
                auto const &fl = flux[p][d], &fr = flux[q][d];
                double const a = 2.0 * inverseWidth / Space::weights[i];
                double const b = 2.0 * inverseWidth / Space::weights[i + 1];
                withHll(u[p].fluid, u[q].fluid, fl, fr, std::min(l.lower, r.lower),
                    std::max(l.upper, r.upper), [&](std::size_t k, auto f) {
                        auto &left = rate[p].fluid[k], &right = rate[q].fluid[k];
                        left = double(std::fma(-a, f - fl[k], left));
                        right = double(std::fma(-b, fr[k] - f, right));
                    });
            }
        }
    }

private:
    // Reuse the DG face workspace while there are no live predictors.
    // Only the pressure trace is needed, in the otherwise unused tau slot.
    void detectJumps(auto const &elements, auto &scratch, int cells, std::size_t cell,
        std::array<double, points> const &pressure, double threshold, fo_ccz4::Box box, bool facesOnly) {
        // A resolved stellar pressure gradient can be large even with
        // continuous face traces. BSk24 and balanced adaptive stars
        // use only actual face jumps for shock detection.
        auto flag = [&](std::size_t index) {
            if (facesOnly) {
                flags_[index] = 1;
            } else {
                mark(index, cells, box.periodic);
            }
        };
        auto const &u = elements[cell];
        std::size_t step = 1, offset = N + 1;
        int stride = 1;
        for (int d = D - 1; d >= 0; --d, step *= cells, stride *= N) {
            int const i = cell / step % cells;
            auto &previous = scratch[offset + cell % step];
            auto *wrap = box.periodic ? &scratch[offset + step + cell % step] : nullptr;
            for (int p = 0; p < points; ++p) {
                if (p / stride % N != 0) {
                    if (!facesOnly && jump(u[p - stride], u[p], pressure[p - stride], pressure[p], threshold)) {
                        flag(cell);
                    }
                    continue;
                }
                int const hi = p + (N - 1) * stride;
                if (i == 0) {
                    if (wrap) {
                        (*wrap)[p].fluid[tau] = pressure[p];
                    }
                } else if (jump(elements[cell - step][hi], u[p], previous[p].fluid[tau],
                               pressure[p], threshold)) {
                    flag(cell - step);
                    flag(cell);
                }
                if (i + 1 < cells) {
                    previous[p].fluid[tau] = pressure[hi];
                } else if (wrap) {
                    auto const first = cell - i * step;
                    if (jump(u[hi], elements[first][p], pressure[hi], (*wrap)[p].fluid[tau],
                            threshold)) {
                        flag(cell);
                        flag(first);
                    }
                }
            }
            offset += box.traceCount(step);
        }
    }

    // Linearized gravity uses the same limiter with a gamma-law fluid.
    static Eos closure(auto const &params) {
        if constexpr (requires { params.eos(); }) {
            return params.eos();
        } else {
            return params.gamma;
        }
    }

public:
    // Limit the completed state before it is used by either the next
    // predictor or a diagnostic. Initialization never silently rescales data.
    void finish(auto &elements, auto &scratch, int cells, auto const &params, bool initial,
        fo_ccz4::Box box = {}, bool facesOnly = false) {
        if (initial) {
            stats = {};
        }
        bool const detect = N > 1 && params.limiter;
        if (!detect && !params.atmosphere.enabled()) {
            return;
        }
        if (detect) {
            flags_.assign(elements.size(), 0);
        }
        auto const eos = closure(params);
        double const volume = ipow(box.length, D) / elements.size();
        for (std::size_t cell = 0; cell < elements.size(); ++cell) {
            auto &u = elements[cell];
            std::array<double, points> pressure;
            auto recover = [&](bool allowColdCorrection) {
                for (int p = 0; p < points; ++p) {
                    if (!admissible(metric(u[p].geometry), u[p].fluid, eos, &pressure[p],
                            allowColdCorrection)) {
                        return false;
                    }
                }
                return true;
            };
            bool check = detect;
            if (detect && !initial) {
                // The atmosphere pass below repairs sub-cold energy at fixed
                // mass and momentum. Check the repaired state strictly.
                if (recover(eos.hybrid && params.atmosphere.enabled())) {
                    check = false;
                } else if (rescale(u, eos, eos.hybrid && params.atmosphere.enabled())
                    || redistributeEnergy(u, eos, params.atmosphere)
                    || rescaleVolume(u, eos, params.atmosphere)) {
                    ++stats.rescaledCells;
                    flags_[cell] = 1;
                } else if (!params.atmosphere.enabled() || !positiveMeanMass(u)) {
                    // A dilute exterior may need the floor, but never
                    // replace an entire cell with nonpositive mean mass.
                    throw std::domain_error("Inadmissible Valencia mean, reduce the timestep");
                }
            }
            if (params.atmosphere.enabled()) {
                for (int p = 0; p < points; ++p) {
                    auto &node = u[p];
                    double const d = node.fluid[mass], t = node.fluid[tau];
                    if (applyAtmosphere(metric(node.geometry), node.fluid, eos, params.atmosphere)) {
                        ++stats.atmosphereResets;
                        stats.massChange += volume * weights[p] * (node.fluid[mass] - d);
                        stats.energyChange += volume * weights[p] * (node.fluid[tau] - t);
                        check = detect;
                    }
                }
            }
            if (check && !recover(false)) {
                throw std::domain_error("Inadmissible Valencia state");
            }
            if (detect) {
                detectJumps(elements, scratch, cells, cell, pressure, params.shockThreshold, box, facesOnly || eos.hybrid);
            }
        }
    }

    // A common mean can lie outside the admissible set in just one
    // nodal metric. After contraction fails, pay the cold energy deficits
    // from this element's thermal surplus. No baryons or momentum move.
    static bool redistributeEnergy(auto &u, Eos eos, Atmosphere const &atmosphere) {
        if constexpr (!std::is_same_v<Fields, Conserved>) {
            return false;
        } else {
            if (!eos.hybrid || !atmosphere.enabled()) return false;
            double const cutoff = atmosphere.density * atmosphere.cutoff;
            std::array<double, points> energy;
            auto fluid = [&](int p) -> Fields const & { return u[p].fluid; };
            if (!balanceEnergy(u, fluid, eos, cutoff, energy)) return false;
            for (int p = 0; p < points; ++p) u[p].fluid[tau] = energy[p];
            return true;
        }
    }

    // A space-time slice has not contributed any face flux yet. Test
    // it before a floor can hide a negative predictor. For positive mass
    // try a conservative contraction first, then request a local retry.
    bool prepare(auto &slice, auto const &params) {
        auto const eos = closure(params);
        bool const atmosphere = params.atmosphere.enabled();
        if (params.limiter) {
            bool const cold = atmosphere && eos.hybrid;
            auto valid = [&](auto const &node) {
                return admissible(metric(node.geometry), node.fluid, eos, nullptr, cold);
            };
            if (!std::all_of(slice.begin(), slice.end(), valid)) {
                // Decide over the entire element, independent of which
                // inadmissible node was encountered first.
                auto positive = [](auto const &node) { return node.fluid[mass] > 0; };
                if (!std::all_of(slice.begin(), slice.end(), positive) || !rescale(slice, eos, cold)) {
                    return false;
                }
                ++stats.predictorRescales;
            }
        }
        if (!atmosphere) {
            return true;
        }
        for (auto &node : slice) {
            try {
                applyAtmosphere(metric(node.geometry), node.fluid, eos, params.atmosphere);
            } catch (std::domain_error const &) {
                return false;
            } catch (std::runtime_error const &) {
                return false;
            }
        }
        return true;
    }
};

} // namespace detail
} // namespace valencia
