// Axisymmetric P_N. Store integrals against P_l, so u[0] = E and, for N >= 1, u[1] = F/c.
#pragma once

#include <cstddef>
#include <span>
#include <vector>

namespace radiation {

class PnSlab {
public:
    explicit PnSlab(int degree);

    std::size_t fields() const {
        return lower_.size();
    }

    // Fluxes in light-speed units. All spans have fields() entries and
    // output must be disjoint from inputs. No scratch allocation per face.
    void flux(std::span<double const> u, std::span<double> out) const;
    void upwind(
        std::span<double const> left, std::span<double const> right, std::span<double> out) const;

    // Convert Legendre moments to integrals against 1, mu, ..., mu^N.
    // May also request the closed moment of degree N+1. P0 additionally
    // gives the isotropic pressure E/3, despite its zero flux.
    void rawMoments(std::span<double const> u, std::span<double> out) const;

private:
    std::vector<double> lower_;
    std::vector<double> basis_, weights_;

    double component(std::span<double const> u, std::size_t l) const {
        return (l ? lower_[l] * u[l - 1] : 0.) +
            (l + 1 < fields() ? (1 - lower_[l]) * u[l + 1] : 0.);
    }
};

}    // namespace radiation
