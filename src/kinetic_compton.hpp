// Klein-Nishina cooling and recoil of isotropic nonthermal pairs.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>

#include "compton_quadrature.hpp"
#include "photon_pairs.hpp"

namespace radiation::angular::pairs {

// Total scattering for the DG face optical depth. As in kn::tabulate,
// integrate the incident relative flux and the rest-frame cross section
// in u=log(nu_in/nu_out). Cache one number per shell and photon group.
inline double shellOpacity(double gamma, double photon) {
    double const p = std::sqrt((gamma - 1) * (gamma + 1));
    double total = 0;
    kn::integrate<12>(-1., 1., [&](double mu, double wm) {
        double const d = std::fma(-p, mu, gamma), x = photon * d;
        double const flux = .5 * wm * d / gamma;
        kn::integrate<12>(0., std::log1p(2 * x), [&](double u, double w) {
            double const shift = std::expm1(u), r = 1 / (1 + shift);
            double const z = std::clamp(1 - shift / x, -1., 1.);
            total += .375 * flux * (w / x) * (1 + r * (r - (1 - z) * (1 + z)));
        });
    });
    return total;
}

// Deposit the scattered lepton, omitting the part staying in its source
// bin. Split small kicks directly in delta gamma so Thomson cooling survives
// even when gamma + delta rounds back to gamma.
inline void kick(double* row, std::span<double const> gammas, std::size_t k, double delta,
    double rate) {
    if (delta == 0 || (k == 0 && delta < 0) || (k + 1 == gammas.size() && delta > 0)) {
        return;
    }
    auto const adjacent = delta < 0 ? k - 1 : k + 1;
    double const gap = gammas[adjacent] - gammas[k];
    if (std::abs(delta) <= std::abs(gap)) {
        row[adjacent] += rate * (delta / gap);
    } else {
        split(gammas, gammas[k] + delta, [&](std::size_t l, double f) {
            if (l != k) {
                row[l] += rate * f;
            }
        });
    }
}

// Each spontaneous collision moves one photon and one free lepton. Freeze
// each collision partner for the other species' implicit count solve. Use
// the same directional samples for both, without Maxwellian reciprocity.
template <bool separate = false>
inline void cool(auto& cache, auto const& bands, auto const& work, std::span<Ray const> rays,
    auto const& moments, Vector const& beta, bool slab, double rest, double chi, double b,
    std::span<double const> gammas, bool lab = false) {
    if (chi == 0 || gammas.empty()) {
        return;
    }
    auto const m = rays.size(), n = bands.size(), free = gammas.size();
    auto const stride = separate ? free : cache.abundance.size();    // May also contain bound states.
    auto const block = n * n, kicks = n * free;
    // Each slab endpoint holds at most as many doubles as one 16-group
    // thermal table. Stream one direction pair for 3D or wider grids.
    // Transport bins and recoil now live in the lab. The moving gas
    // changes the lab quadrature even for a fixed shell, so never reuse
    // the two comoving rapidity tables across different lab grids.
    bool const moving = lab && dot(beta, beta) > 0;
    bool const tabulate = !moving && slab && n <= 16 && free <= 64 &&
        m * free * (m * block + kicks) <= 65536;

    auto const apply = [&](double* data, auto const& grid, bool fill, double weight) {
        for (std::size_t k = 0; k < free; ++k) {
            // Both charges have the same Klein-Nishina cross section and
            // recoil matrix. Only the photon opacity sees their sum.
            double const scale = (separate ? cache.abundance[k] + cache.abundance[free + k] :
                2 * cache.abundance[k]) * weight;
            std::array<Electron, 8> shell;
            std::size_t count = 0;
            if (fill) {
                double const gamma = gammas[k];
                if (gamma == 1) {
                    shell[count++] = {1., 1., 0., 0.};
                } else {
                    double const p = std::sqrt((gamma - 1) * (gamma + 1));
                    electronShell(gamma, p, 1., [&](Electron e) { shell[count++] = e; });
                }
            }
            for (std::size_t i = 0; i < m; ++i) {
                // Only the photon gain needs the outgoing direction. Sum
                // the recoil over all outgoing rays as the table is built.
                auto* lepton = data + (tabulate ? m * block : block);
                if (fill) {
                    std::fill_n(lepton, kicks, 0.);
                }
                for (std::size_t j = 0; j < m; ++j) {
                    auto* photon = data + (tabulate ? j * block : 0);
                    if (fill) {
                        auto const recoil = [&](std::size_t g, double delta, double rate) {
                            kick(lepton + g * free, gammas, k, delta, rate);
                        };
                        auto const ray = [&](std::size_t t) {
                            auto const& r = grid[t];
                            return moving ? Ray{r.lab, r.lab, r.weight, 1.} : r;
                        };
                        scatter(photon, bands, ray(i), ray(j), std::span(shell.data(), count),
                            rest, chi, slab, recoil);
                    }
                    if (scale == 0) {
                        continue;
                    }
                    for (std::size_t g = 0; g < n; ++g) {
                        auto& donor = cache.nodes[g * m + i];
                        for (std::size_t h = 0; h < n; ++h) {
                            double const rate = scale * photon[g * n + h];
                            if (rate == 0 || (g == h && i == j)) {
                                continue;
                            }
                            donor.loss += rate;
                            auto& gain = cache.gain[g * n + h];
                            double const q = rate * donor.fraction;
                            for (std::size_t f = 0; f < gain.size(); ++f) {
                                gain[f] += q * moments[j][f];
                            }
                        }
                    }
                }
                // The 2z factor on photon rates cancels 2b in the lepton
                // count unit. D_in and the lab time conversion are already
                // in scatter and the common c/ratio source factor.
                auto* row = cache.transitions.data() + k * stride;
                for (std::size_t g = 0; g < n; ++g) {
                    double const q = weight * cache.nodes[g * m + i].fraction *
                        work[g].state[0] / (b * (bands[g].photon / rest));
                    for (std::size_t l = 0; l < free; ++l) {
                        row[l] += q * lepton[g * free + l];
                    }
                }
                if (tabulate) {
                    data = lepton + kicks;
                }
            }
        }
    };

    if (!tabulate) {
        cache.pair.resize(block + kicks);
        apply(cache.pair.data(), rays, true, 1.);
        return;
    }
    // Unlike the Maxwellian table, the monoenergetic shells are independent
    // of gas temperature. Only the two adjacent rapidities are needed.
    double const v = 64 * std::atanh(beta[0]);
    for (int side = 0; side < 2; ++side) {
        double const x = std::floor(v) + side;
        double const weight = 1 - std::abs(v - x);
        if (weight == 0) {
            continue;
        }
        auto& table = cache.cold[static_cast<int>(x) & 1];
        if (table.rates.empty() || table.rapidity != x) {
            table.rates.resize(m * free * (m * block + kicks));
            auto const grid = directions({std::tanh(x / 64), 0., 0.}, true);
            apply(table.rates.data(), std::span<Ray const>(grid.data(), m), true, weight);
            table.rapidity = x;
        } else {
            apply(table.rates.data(), rays, false, weight);
        }
    }
}

}    // namespace radiation::angular::pairs
