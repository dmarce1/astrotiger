// Special-relativistic multigroup collisions projected on the M1–M4 basis.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <tuple>

#include "compton_gas.hpp"
#include "compton_quadrature.hpp"
#include "constants.hpp"
#include "kinetic_compton.hpp"
#include "lepton_sources.hpp"
#include "multigroup.hpp"
#include "photon_pairs.hpp"

namespace radiation::angular {

template <int rank>
auto basis(Vector const& v, bool slab) {
    auto const [x, y, z] = v;
    typename MultigroupExchange<rank>::Moments m{1, x, slab ? 0 : y, slab ? 0 : z};
    if constexpr (rank > 1) {
        m[4] = x * x;
        m[5] = x * m[2];
        m[6] = x * m[3];
        m[7] = slab ? (1 - x * x) / 2 : y * y;
        m[8] = y * m[3];
        if constexpr (rank >= 3) {
            for (int f = 4; f <= 8; ++f) {
                m[f + 5] = x * m[f];
            }
            m[14] = m[2] * m[7];
            m[15] = m[3] * m[7];
            if constexpr (rank == 4) {
                for (int f = 9; f <= 15; ++f) {
                    m[f + 7] = x * m[f];
                }
                m[23] = slab ? 1.5 * sqr(m[7]) : sqr(m[7]);
                m[24] = m[7] * m[8];
            }
        }
    }
    return m;
}

inline bool axial(auto const& u) {
    double const tol = 2e-12 * u[0];
    for (std::size_t f = 2; f < u.size(); ++f) {
        if (f == 4 || f == 9 || f == 16) {
            continue;
        }
        double const wanted = f == 7 ? (u[0] - u[4]) / 2 : f == 12 ? (u[1] - u[9]) / 2 :
            f == 19 ? (u[4] - u[16]) / 2 :
            f == 23 ? 3 * (u[0] - 2 * u[4] + u[16]) / 8 : 0.;
        if (std::abs(u[f] - wanted) > tol) {
            return false;
        }
    }
    return true;
}

// Same gray entropy law as the transport closure, fitted on the collision
// quadrature. The slab basis selects 1,x,x²,x³,x⁴ through rank. All other components there
// follow from the trace and axial symmetry.
template <int rank, bool slab>
void reconstruct(auto const& u, std::span<Ray const> rays, auto const& moments, auto* nodes) {
    constexpr int n = slab ? rank + 1 : (rank + 1) * (rank + 1);
    using Row = std::array<double, n>;
    Row alpha{1}, target;
    for (int k = 0; k < n; ++k) {
        target[k] = u[0] > 0 ? u[slab ? k * k : k] / u[0] : (k == 0 ? 1. : 0.);
    }
    if (!(u[0] > 0)) {
        for (auto v : u) {
            if (v != 0) {
                throw std::domain_error("Invalid empty Compton band");
            }
        }
        if constexpr (rank > 1) {
            target[slab ? 2 : 4] = 1. / 3;
            if constexpr (!slab) {
                target[7] = 1. / 3;
            }
            if constexpr (rank == 4) {
                target[slab ? 4 : 16] = 1. / 5;
                if constexpr (!slab) {
                    target[19] = 1. / 15;
                    target[23] = 1. / 5;
                }
            }
        }
    }
    // At the free-streaming boundary the entropy multipliers are
    // singular. Use the exact one-ray measure, sharing coincident nodes.
    if (u[0] > 0 && sqr(u[1] / u[0]) + sqr(u[2] / u[0]) + sqr(u[3] / u[0]) > 1 - 4e-14) {
        double sum = 0;
        for (std::size_t i = 0; i < rays.size(); ++i) {
            bool match = true;
            for (int k = 1; k < n; ++k) {
                match &= std::abs(target[k] - moments[i][slab ? k * k : k]) < 1e-13;
            }
            nodes[i].fraction = match ? rays[i].weight : 0.;
            sum += nodes[i].fraction;
        }
        if (!(sum > 0)) {
            throw gray::UnresolvedAngularPressure("Unresolved Compton beam");
        }
        for (std::size_t i = 0; i < rays.size(); ++i) {
            nodes[i].fraction /= sum;
        }
        return;
    }
    auto const evaluate = [&](Row const& a, Row& residual, std::array<Row, n>* gram) {
        residual = {};
        for (std::size_t i = 0; i < rays.size(); ++i) {
            double z = 0;
            auto const& m = moments[i];
            for (int k = 0; k < n; ++k) {
                z += a[k] * m[slab ? k * k : k];
            }
            if (!(z > 1e-20)) {
                return std::numeric_limits<double>::infinity();
            }
            double const mass = rays[i].weight / sqr(sqr(z));
            nodes[i].fraction = mass;
            for (int k = 0; k < n; ++k) {
                double const term = mass * m[slab ? k * k : k];
                residual[k] += term;
                if (gram) {
                    double const h = 4 * term / z;
                    for (int j = 0; j <= k; ++j) {
                        (*gram)[k][j] += h * m[slab ? j * j : j];
                    }
                }
            }
        }
        double norm = 0;
        for (int k = 0; k < n; ++k) {
            residual[k] -= target[k];
            norm = std::max(norm, std::abs(residual[k]));
        }
        return norm;
    };
    for (int it = 0; it < 64; ++it) {
        std::array<Row, n> h{};
        Row step;
        double const norm = evaluate(alpha, step, &h);
        if (norm < 2e-14) {
            for (std::size_t i = 0; i < rays.size(); ++i) {
                nodes[i].fraction /= (1 + step[0]);
            }
            return;
        }
        if (!gray::solve(h, step)) {
            break;
        }
        bool accepted = false;
        for (double f = 1; f > 1e-10; f *= .5) {
            Row trial, r;
            for (int k = 0; k < n; ++k) {
                trial[k] = alpha[k] + f * step[k];
            }
            if (evaluate(trial, r, nullptr) < norm) {
                alpha = trial;
                accepted = true;
                break;
            }
        }
        if (!accepted) {
            break;
        }
    }
    throw gray::UnresolvedAngularPressure("Compton moments outside the resolved angular cone");
}

// Use lab ray energies and a fixed lab photon representative per group.
// At equilibrium I_g = w a_R T^4 B_g(D nu/T)/D^4 and x = D h nu / kT.
// The occupation is a Lorentz scalar. Store phase weights logarithmically
// so a Wien-tail photon can still recoil even when its equilibrium underflows.
template <int rank>
void populate(auto& cache, auto& work, auto const& groups, auto const& bands,
    std::span<Ray const> rays, auto const& moments, bool slab, double t, double bb) {
    auto const m = rays.size();
    cache.nodes.resize(m * bands.size());
    for (std::size_t g = 0; g < bands.size(); ++g) {
        auto& p = work[g];
        auto* nodes = cache.nodes.data() + g * m;
        if (slab) {
            reconstruct<rank, true>(p.state, rays, moments, nodes);
        } else {
            reconstruct<rank, false>(p.state, rays, moments, nodes);
        }
        p.blackbody = p.weight = 0;
        for (std::size_t i = 0; i < m; ++i) {
            auto& node = nodes[i];
            double const d = rays[i].doppler;
            if (d > 1 && bands[g].photon >= std::numeric_limits<double>::max() / d) {
                throw std::domain_error("Unresolved boosted photon energy");
            }
            double const lo = g ? d * groups[g - 1].upper / t : 0;
            double const hi = d * groups[g].upper / t;
            double const fraction = planckBand(lo, hi).fraction;
            double const scale = rays[i].weight / sqr(sqr(d));
            node.x = d * bands[g].photon / t;
            double const logPhase = std::log(scale) + kn::logFraction(lo, hi, fraction) +
                std::log(-std::expm1(-node.x));
            node.logWeight = logPhase - std::log(bands[g].photon);
            node.occupation = 0;
            if (p.state[0] > 0 && node.fraction > 0) {
                double const logN = std::log(p.state[0]) + std::log(node.fraction) - std::log(bb) -
                    node.x - logPhase;
                if (!(logN < std::log(std::numeric_limits<double>::max()))) {
                    throw std::domain_error("Unresolved Compton occupation");
                }
                node.occupation = std::exp(logN);
            }
            // Sample the comoving absorption opacity at the boosted midpoint.
            auto const group = std::upper_bound(groups.begin(), groups.end(), d * bands[g].photon,
                [](double x, auto const& b) { return x < b.upper; });
            node.loss = d * group->absorption;
            node.emission = node.loss * scale * bb * fraction;
            p.blackbody += node.emission;
            p.weight += node.loss * node.fraction;
        }
    }
}

inline void assemble(auto& cache, auto const& bands, std::span<Ray const> rays, auto const& moments,
    Vector const& beta, double theta, double rest, double opacity, bool slab, double leptons) {
    auto const n = bands.size(), m = rays.size();
    cache.gain.resize(n * n);
    for (auto& g : cache.gain) {
        g.fill(0.);
    }
    if (opacity == 0) {
        return;
    }
    auto const transfer = [&](auto& donor, auto const& receiver, auto& gain, double rate) {
        donor.loss += rate;
        double const weight = rate * donor.fraction;
        for (std::size_t f = 0; f < gain.size(); ++f) {
            gain[f] += weight * receiver[f];
        }
    };
    auto const couple = [&](std::size_t i, std::size_t j, double const* forward,
                            double const* back) {
        for (std::size_t g = 0; g < n; ++g) {
            auto& a = cache.nodes[g * m + i];
            for (std::size_t h = i == j ? g + 1 : 0; h < n; ++h) {
                auto& b = cache.nodes[h * m + j];
                double up = forward[g * n + h], down = back[h * n + g];
                if (up == 0 && down == 0) {
                    continue;
                }
                // Project reciprocal probabilities onto detailed balance
                // W_a P_ab = W_b P_ba. Combine both induced products before
                // lagging the lower occupation. Order by fluid photon energy,
                // even for two different directions in the same lab group.
                double const delta = b.logWeight - a.logWeight;
                double const r = std::exp(-std::abs(delta));
                auto& larger = delta > 0 ? up : down;
                auto& smaller = delta > 0 ? down : up;
                larger = (larger + r * smaller) / (1 + r * r);
                smaller = r * larger;
                if (a.x < b.x) {
                    down *= 1 + a.occupation * (-std::expm1(a.x - b.x));
                } else if (a.x > b.x) {
                    up *= 1 + b.occupation * (-std::expm1(b.x - a.x));
                }
                transfer(a, moments[j], cache.gain[g * n + h], leptons * up);
                transfer(b, moments[i], cache.gain[h * n + g], leptons * down);
            }
        }
    };
    integratePairs(cache, bands, rays, beta, theta, rest, opacity, slab, couple);
}

// Eliminate the coupled lab photon counts at fixed angular shapes. A single
// energy solve per iterate, independent of the number of quadrature rays.
// Within-band transfers cancel here but remain in the higher moments.
template <bool separate = false>
inline void energies(auto& matrix, auto& cache, auto const& work, auto const& bands,
    double step, double unit, auto const &initial) {
    auto& rows = cache.counts;
    auto const n = bands.size(), stride = rows.size();
    for (std::size_t i = 0; i < n; ++i) {
        auto const& p = work[i];
        rows[i].energy = (p.initial[0] + step * p.blackbody) / bands[i].photon;
        for (std::size_t j = 0; j < n; ++j) {
            matrix[i * stride + j] = i == j ? 1 + step * p.weight : step * cache.gain[i * n + j][0];
        }
    }
    for (std::size_t k = 0; k < initial.size(); ++k) {
        auto const& bin = cache.leptons[k];
        auto* row = matrix.data() + (n + k) * stride;
        // eliminate() includes these transfers in the donor diagonal.
        // One charge-blind recoil table, two diagonal blocks. There
        // are no electron-to-positron transitions.
        auto const size = separate ? initial.size() / 2 : initial.size();
        auto const first = separate && k >= size ? size : 0;
        if constexpr (separate) {
            std::fill_n(row + n + (size - first), size, 0.);
        }
        for (std::size_t l = 0; l < size; ++l) {
            row[n + first + l] = cache.transitions.empty() ? 0 :
                step * cache.transitions[(k - first) * size + l];
        }
        row[n + k] = 1;
        rows[n + k].energy = unit * initial[k];
        // Capture and 3γ decay each add one extra photon to the
        // constituent count. Lag just the surplus in the outer iteration
        // so the remaining implicit transfers have positive pivots.
        double const extra = bin.extra > 0 ? bin.extra / (bin.decay + bin.extra) : 0;
        for (std::size_t i = 0; i < n; ++i) {
            matrix[i * stride + n + k] = step * cache.injection[(k - first) * n + i];
            double const gain = step * cache.output[k * n + i];
            row[i] = gain * (1 - extra);
            rows[i].energy += gain * extra * unit * cache.abundance[k];
        }
    }
    if (step > 0) {
        kn::eliminate(matrix, rows);
    }
}

template <int rank, bool separate = false>
int exchange(std::span<typename MultigroupExchange<rank>::Moments> state,
    typename MultigroupExchange<rank>::Gas const& gas, double rho, double mu, double gamma,
    double dt, double ratio, bool slab, typename MultigroupExchange<rank>::Gas* updated,
    auto const& groups, auto const& bands, auto& work, auto& matrix, auto& cache,
    std::span<double> bins, PairModel const &model, std::span<double> plus = {}) {
    auto const size = model.leptonTransport ? model.counts() : bins.size();
    auto &z = cache.abundance;
    auto const abundance = leptons::gather<separate>(z, bins.first(size), plus.first(separate ? size : 0));
    auto const minusFlux = bins.subspan(size);
    auto const plusFlux = plus.subspan(separate ? size : 0);
    auto const flux = [&] {
        if constexpr (!separate) {
            if (!model.leptonTransport) {
                return minusFlux;
            }
        }
        return leptons::gather<separate>(cache.flux, minusFlux, plusFlux);
    }();
    if (model.leptonTransport) {
        cache.trialFlux.assign(flux.size(), 0.);
        cache.fluxRate.assign(flux.size(), 0.);
    }
    using Moments = typename MultigroupExchange<rank>::Moments;
    if (gamma > 2) {
        throw std::invalid_argument("Relativistic gas requires 1 < gamma <= 2");
    }
    auto const c = getCodeConstants();
    double const b = z.empty() ? 0 : pairMassUnit(mu, c);
    auto& trial = cache.trial;
    trial.resize(z.size());
    cache.leptons.resize(z.size());
    auto const mix0 = leptons::mixture(z, model, b, gamma);
    auto const stress = [&](std::span<double const> counts, std::span<double const> angles) {
        if constexpr (separate) {
            auto u = leptons::stress(counts, angles, model, .5 * b);
            auto const v = leptons::stress(counts.subspan(size), angles.subspan(minusFlux.size()),
                model, .5 * b);
            for (int i = 0; i < 4; ++i) {
                u[i] += v[i];
            }
            return u;
        } else {
            return model.leptonTransport ? leptons::stress(counts, angles, model, b) : leptons::State{};
        }
    };
    auto const original = stress(z, cache.flux);
    auto initial = comptonGas(gas, rho, c.c, mix0.mass);
    if (model.leptonTransport) {
        leptons::subtract(initial, original);
    }
    auto material = initial;
    double const rest = kompaneets::electronTemperature(c);
    double const unit = rho * sqr(c.c) / ratio;
    double const step = dt * c.c / ratio;
    // Photon density in reduced Compton volumes per unit normalized
    // E/epsilon. Evaluate in extended range before canceling code units.
    double density = 0;
    if (model.inverseThreePhoton) {
        long double const me = electronMass();
        long double const length = c.hbar / (me * c.c);
        long double const scale = (rho / me) * length * length * length / ratio;
        if (!(scale > 0 && scale <= std::numeric_limits<double>::max())) {
            throw std::domain_error("Invalid quantum density for inverse pair production");
        }
        density = static_cast<double>(scale);
    }
    auto const n = bands.size();
    auto& rows = cache.counts;
    rows.resize(n + z.size());
    matrix.resize(rows.size() * rows.size());
    if (!updated) {
        cache.rates.resize(n);
    }
    double previousEnergy = 0, previousResidual = 0;
    Vector pole{};
    double peak = .8 * .8;
    slab &= gas[1] == 0 && gas[2] == 0;
    for (std::size_t g = 0; g < n; ++g) {
        moment_detail::normalize(work[g].initial, state[g], unit);
        work[g].state = work[g].initial;
        slab &= axial(state[g]);
        auto const& u = work[g].initial;
        for (double value : u) {
            if (
#ifndef NDEBUG
                !std::isfinite(value) ||
#endif
                !(std::abs(value) <= (1 + 1e-12) * u[0])) {
                throw std::domain_error("Invalid Compton moments");
            }
        }
        if (u[0] > 0) {
            Vector const f{u[1] / u[0], u[2] / u[0], u[3] / u[0]};
            if (dot(f, f) > peak) {
                pole = f;
                peak = dot(f, f);
            }
        }
    }
    for (int it = 0; it < 256; ++it) {
        auto const fluid = material.primitive(gamma);
        auto const& beta = fluid.velocity;
        auto const mix = leptons::mixture(z, model, b, gamma);
        double const temperature =
            comptonTemperature(fluid, c, mu, material[3], mix.thermal, mix.pressure);
        if (!(temperature > 0)) {
            throw std::domain_error("Missing thermal energy in pair plasma");
        }
        double const theta = temperature / rest;
        double const bb = moment_detail::weightedFourth(c.aR / unit, temperature);
        if (!(theta > 0 && bb > 0 && std::isfinite(bb) && dot(beta, beta) < 1)) {
            throw std::domain_error("Invalid relativistic Compton material");
        }
        auto const grid = directions<rank>(beta, slab, slab ? Vector{} : pole);
        std::span<Ray const> const rays(grid.data(), slab ? 16 : grid.size());
        std::array<Moments, std::tuple_size_v<decltype(grid)>> moments;
        for (std::size_t i = 0; i < rays.size(); ++i) {
            moments[i] = basis<rank>(rays[i].lab, slab);
        }
        populate<rank>(cache, work, groups, bands, rays, moments, slab, temperature, bb);
        double const chi = groups[0].scattering;
        // Keep the slab cache normalized to the pair-free opacity.
        assemble(cache, bands, rays, moments, beta, theta, rest, chi, slab, 1 + 2 * mix.thermal);
        if (!z.empty()) {
            double const w = material[3] / fluid.rho;
            double const properTime =
                model.positronium ? getUnits().code2s() * ratio / (c.c * w) : 0.;
            pairs::assemble<separate>(cache, bands, work, rays, slab, rest, theta, w, chi, ratio, b,
                model, density, properTime, beta);
            if (model.cooling) {
                pairs::cool<separate>(cache, bands, work, rays, moments, beta, slab, rest,
                    model.leptonTransport ? chi * w : chi, b, model.gammas, model.leptonTransport);
            }
        }
        double const countUnit = (separate ? b : 2 * b) / rest;
        energies<separate>(matrix, cache, work, bands, step, countUnit, abundance);
        bool done = true;
        double maxLoss = 0;
        for (std::size_t k = 0; k < z.size(); ++k) {
            auto& bin = cache.leptons[k];
            trial[k] = rows[n + k].energy / countUnit;
            done &= std::abs(trial[k] - z[k]) <= 3e-13 * trial[k];
            maxLoss = std::max(maxLoss, bin.decay);
            auto const shellIndex = separate && k >= size ? k - size : k;
            bin.rate = -bin.decay * trial[k];
            for (std::size_t g = 0; g < n; ++g) {
                bin.rate += cache.injection[shellIndex * n + g] * rows[g].energy / countUnit;
            }
        }

        if (!cache.transitions.empty()) {
            for (std::size_t k = 0; k < z.size(); ++k) {
                auto& bin = cache.leptons[k];
                double loss = bin.decay;
                auto const first = separate && k >= size ? size : 0;
                for (std::size_t l = 0; l < size; ++l) {
                    double const rate = cache.transitions[(k - first) * size + l];
                    loss += rate;
                    double const flow = rate * trial[k];
                    bin.rate -= flow;
                    cache.leptons[first + l].rate += flow;
                }
                maxLoss = std::max(maxLoss, loss);
            }
        }

        // Positive angular splitting with the updated energy and pair counts.
        if (model.leptonTransport) {
            double const pairUnit = 2 * b / rest;
            done &= leptons::updateFlux(cache, model, minusFlux, n, pairUnit, step, ratio, maxLoss);
            if constexpr (separate) {
                done &= leptons::updateFlux<true>(cache, model, plusFlux, n, pairUnit, step, ratio, maxLoss);
            }
        }
        auto const shell = stress(trial, cache.trialFlux);
        auto next = initial;
        for (int d = 0; d < 3; ++d) {
            next[d] += original[d] - shell[d];
        }
        next[4] += original[3] - shell[3];
        auto const nextMix = leptons::mixture(trial, model, b, gamma);
        next[3] = 1 + nextMix.mass;
        next[4] -= nextMix.mass - mix0.mass;
        for (std::size_t g = 0; g < n; ++g) {
            auto& p = work[g];
            auto const* nodes = cache.nodes.data() + rays.size() * g;
            double loss = 0;
            for (std::size_t i = 0; i < rays.size(); ++i) {
                loss = std::max(loss, nodes[i].loss);
            }
            double const energy = rows[g].energy * bands[g].photon;
            Moments rhs{};
            for (std::size_t h = 0; h < n; ++h) {
                double const weight = rows[h].energy * bands[g].photon;
                auto const& gain = cache.gain[h * n + g];
                for (std::size_t f = 0; f < rhs.size(); ++f) {
                    rhs[f] += weight * gain[f];
                }
            }
            for (std::size_t i = 0; i < rays.size(); ++i) {
                auto const& a = nodes[i];
                double pairGain = 0;
                if (i % 2) {
                    for (std::size_t k = 0; k < z.size(); ++k) {
                        auto const j = (k * (rays.size() / 2) + i / 2) * n + g;
                        pairGain += cache.annihilation[j] * rows[n + k].energy * bands[g].photon;
                    }
                }
                double const source = a.emission + pairGain - a.loss * energy * a.fraction;
                for (std::size_t f = 0; f < rhs.size(); ++f) {
                    rhs[f] += source * moments[i][f];
                }
            }
            if (!updated) {
                cache.rates[g] = rhs;
                maxLoss = std::max(maxLoss, loss);
            }
            if (dt == 0) {
                continue;
            }
            double const scale = p.state[0] > 0 ? energy / p.state[0] : 0;
            Moments candidate{energy};
            for (std::size_t f = 1; f < rhs.size(); ++f) {
                double const old = p.initial[f];
                double const shape =
                    p.state[0] > 0 ? scale * p.state[f] : (f == 4 || f == 7 ? energy / 3 :
                        f == 16 || f == 23 ? energy / 5 : f == 19 ? energy / 15 : 0.);
                candidate[f] = (old + step * (rhs[f] + loss * shape)) / (1 + step * loss);
            }
            for (std::size_t f = 0; f < rhs.size(); ++f) {
                done &= std::abs(candidate[f] - p.state[f]) <= 3e-13 * energy;
            }
            p.state = candidate;
            // Subtract exactly the same discrete four-momentum acquired by
            // the lab radiation. D is unchanged during this local solve.
            next[4] -= energy - p.initial[0];
            for (int d = 0; d < 3; ++d) {
                next[d] -= candidate[d + 1] - p.initial[d + 1];
            }
        }
        if (dt > 0) {
            // A hot emitter can radiate more than its heat on the first
            // trial. Use a secant for energy and backtrack in the convex
            // SRHD cone. Accept only the undamped conservative endpoint.
            double const residual = material[4] - next[4];
            auto const admissible = [&] {
                if (!next.realizable()) {
                    return false;
                }
                if (model.gammas.empty()) {
                    return true;
                }
                auto const primitive = next.primitive(gamma);
                return primitive.pressure * (next[3] / primitive.rho) >
                    leptons::mixture(trial, model, b, gamma).pressure;
            };
            done &= std::abs(residual) <= 2e-12 * material.margin() && admissible();
            if (!done) {
                double const delta = material[4] - previousEnergy;
                double const slope = it && delta != 0 ? (residual - previousResidual) / delta : 1;
                previousEnergy = material[4];
                previousResidual = residual;
                if (slope > 1) {
                    next[4] = material[4] - residual / slope;
                }
                for (int cut = 0; !admissible() || next.margin() < .2 * material.margin();
                    ++cut) {
                    if (cut == 64) {
                        throw std::domain_error("Inadmissible relativistic Compton gas update");
                    }
                    for (std::size_t k = 0; k < z.size(); ++k) {
                        trial[k] = .5 * (z[k] + trial[k]);
                    }
                    for (std::size_t j = 0; j < flux.size(); ++j) {
                        cache.trialFlux[j] = .5 * (cache.flux[j] + cache.trialFlux[j]);
                    }
                    for (int d = 0; d < 5; ++d) {
                        next[d] = .5 * (material[d] + next[d]);
                    }
                }
                z.swap(trial);
                if (model.leptonTransport) {
                    cache.flux.swap(cache.trialFlux);
                }
                material = next;
                continue;
            }
            material = next;
        }
        for (std::size_t g = 0; g < n; ++g) {
            auto const& p = work[g];
            // Do not difference nearly equal states for a thin IMEX diagonal.
            if (!updated && step * maxLoss <= 1) {
                for (std::size_t f = 0; f < p.state.size(); ++f) {
                    state[g][f] = cache.rates[g][f] * unit * (c.c / ratio);
                }
            } else {
                moment_detail::finishExchange(
                    state[g], state[g], p.initial, p.state, unit, dt, !updated);
            }
        }
        if (updated) {
            for (int d = 0; d < 3; ++d) {
                (*updated)[d] = (material[d] + shell[d]) * (rho * c.c);
            }
            (*updated)[3] = (material[4] + nextMix.mass + shell[3]) * (rho * sqr(c.c));
        }
        for (std::size_t k = 0; k < z.size(); ++k) {
            abundance[k] = updated ? trial[k] : step * maxLoss <= 1 ?
                cache.leptons[k].rate * (c.c / ratio) : (trial[k] - abundance[k]) / dt;
        }
        for (std::size_t j = 0; j < flux.size(); ++j) {
            flux[j] = updated ? cache.trialFlux[j] : step * maxLoss <= 1 ?
                cache.fluxRate[j] * (c.c / ratio) : (cache.trialFlux[j] - flux[j]) / dt;
        }
        return dt == 0 ? 0 : it + 1;
    }
    throw std::runtime_error("Relativistic angular Compton exchange failed to converge");
}

}    // namespace radiation::angular
