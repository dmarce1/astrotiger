// Conservative gravitational work at synchronized endpoints.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_exchange.hpp"
#include "amr_parallel.hpp"

namespace amr::gravity_work {

// The mean can donate this much energy without exhausting the thermal
// energy anywhere in the polynomial. Bound the fluctuations in the
// mean-velocity frame so a uniform boost does not consume the reserve.
// Each product of Legendre polynomials has absolute value at most one.
inline double reserve(auto const &u, size_t i) {
    double const rho = u[3][0][i];
    if (!(rho > 0)) {
        return 0;
    }
    std::array<double, 3> v, fluctuation{};
    double speed2 = 0;
    for (int d = 0; d < 3; ++d) {
        v[d] = u[d][0][i] / rho;
        speed2 += v[d] * v[d];
    }
    double lower = rho;
    double thermal = u[4][0][i] - 0.5 * rho * speed2;
    for (size_t m = 1; m < u[3].size(); ++m) {
        double const r = u[3][m][i];
        lower -= std::abs(r);
        double e = u[4][m][i] + 0.5 * speed2 * r;
        for (int d = 0; d < 3; ++d) {
            double const p = u[d][m][i];
            e -= v[d] * p;
            fluctuation[d] += std::abs(p - v[d] * r);
        }
        thermal -= std::abs(e);
    }
    if (!(lower > 0 && thermal > 0)) {
        return 0;
    }
    double kinetic = 0;
    for (double p : fluctuation) {
        kinetic += p * p;
    }
    // Leave room for cancellation when converting back to lab energy.
    return std::max(0., thermal - 0.5 * kinetic / lower -
        32 * std::numeric_limits<double>::epsilon() * u[4][0][i]);
}

// Work is an energy density in each leaf. A debit that exceeds the
// available heat can borrow only from cells sharing a physical face.
// Delay updates to the gas until all owners have an admissible result.
template <typename Mesh>
void apply(Mesh &mesh, std::vector<std::vector<double>> &work) {
    using Field = std::vector<std::vector<double>>;
    Field balance, share;
    std::vector<unsigned char> status(mesh.size());
    bool moved = true;
    for (int sweep = 0;; ++sweep) {
        // The common case needs no face traversal or scratch fields.
        forPatches(mesh.size(), [&](std::size_t p) {
            if (!mesh.owns(p)) {
                return;
            }
            auto const &u = mesh.state(p);
            status[p] = 0;
            for (std::size_t i = 0; i < work[p].size(); ++i) {
                double const delta = work[p][i];
                double const energy = u[4][0][i];
                double const next = energy + delta;
                if (!std::isfinite(next)) {
                    status[p] = 2;
                    return;
                }
                // Compare representable energies so the last rounding of
                // several face transfers cannot create a spurious request.
                if (delta < 0 && next < energy - reserve(u, i)) {
                    status[p] = 1;
                }
            }
        });
        std::array<double, 4> flags{double(*std::max_element(status.begin(), status.end())),
            double(moved), 0, 0};
        if (mesh.partitioned()) {
            flags = distributed::maximum(flags);
        }
        if (flags[0] == 0) {
            break;
        }
        if (flags[0] == 2) {
            throw std::domain_error("Nonfinite gravitational work");
        }
        if (sweep == 24 || !flags[1]) {
            throw std::domain_error("Insufficient neighboring heat for gravitational work");
        }

        // Use extensive balances in base-cell volume units. Each fine
        // subface sees the same coarse budget, including across owners.
        if (balance.empty()) {
            balance.resize(mesh.size());
            share.resize(mesh.size());
        }
        forPatches(mesh.size(), [&](std::size_t p) {
            if (!mesh.owns(p)) {
                return;
            }
            auto const &u = mesh.state(p);
            double const scale = refinementPower(mesh.region(p).level);
            double const volume = 1. / (scale * scale * scale);
            balance[p].resize(work[p].size());
            share[p].assign(work[p].size(), 0.);
            for (std::size_t i = 0; i < work[p].size(); ++i) {
                balance[p][i] = volume * (reserve(u, i) + work[p][i]);
            }
        });
        mesh.exchangeGravityPotential(balance);
        auto const active = [&](auto const &visit) {
            mesh.visitNeighbors([&](Cell l, Cell r) {
                double const a = balance[l.patch][l.index];
                double const b = balance[r.patch][r.index];
                if (a > 0 && b < 0) {
                    visit(l, r, std::min(a, -b));
                } else if (b > 0 && a < 0) {
                    visit(r, l, std::min(b, -a));
                }
            });
        };
        // Scale every offer by the stricter of the two cell budgets.
        // A donor cannot send more heat than it has, and competing
        // requests can use any unclaimed heat on the next sweep.
        active([&](Cell donor, Cell sink, double offer) {
            for (Cell c : {donor, sink}) {
                if (mesh.owns(c.patch)) {
                    share[c.patch][c.index] += offer;
                }
            }
        });
        forPatches(mesh.size(), [&](std::size_t p) {
            if (mesh.owns(p)) {
                for (std::size_t i = 0; i < share[p].size(); ++i) {
                    auto &total = share[p][i];
                    if (total > 0) {
                        // The full offer is affordable even if dividing
                        // by a tiny request would overflow.
                        double const available = std::abs(balance[p][i]);
                        total = available >= total ? 1. : available / total;
                    }
                }
            }
        });
        mesh.exchangeGravityPotential(share);
        moved = false;
        active([&](Cell donor, Cell sink, double offer) {
            double const amount = offer *
                std::min(share[donor.patch][donor.index], share[sink.patch][sink.index]);
            auto const transfer = [&](Cell c, double change) {
                if (mesh.owns(c.patch)) {
                    auto &delta = work[c.patch][c.index];
                    double const prior = delta;
                    double const scale = refinementPower(mesh.region(c.patch).level);
                    delta += (scale * scale * scale) * change;
                    moved |= prior != delta;
                }
            };
            transfer(donor, -amount);
            transfer(sink, amount);
        });
    }
    forPatches(mesh.size(), [&](std::size_t p) {
        if (mesh.owns(p)) {
            auto &energy = mesh.state(p)[4][0];
            for (std::size_t i = 0; i < work[p].size(); ++i) {
                energy[i] += work[p][i];
            }
            if constexpr (requires { mesh.limitGravityWork(p); })
                mesh.limitGravityWork(p);
        }
    });
}

}    // namespace amr::gravity_work
