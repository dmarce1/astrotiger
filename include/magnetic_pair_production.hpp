// Local one-photon pair creation in a prescribed, purely magnetic field.
// See docs/MAGNETIC_PAIR_PRODUCTION.md for the rate domain and operator splitting.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "physical_constants.hpp"
#include "compton_gas.hpp"
#include "grrad_angles.hpp"
#include "multigroup.hpp"

namespace radiation {

class MagneticPairOpacity {
public:
    static constexpr double criticalGauss = PhysicalConstants::criticalMagneticField<double>();

    explicit MagneticPairOpacity(grrad::Vec const &gauss) {
        double const strength = std::hypot(gauss[0], gauss[1], gauss[2]);
        b_ = strength / criticalGauss;
        if (!(b_ < 1)) {
            throw std::invalid_argument("Magnetic pair fit requires a finite subcritical field");
        }
        if (b_ > 0) {
            for (int d = 0; d < 3; ++d) {
                axis_[d] = gauss[d] / strength;
            }
            correction_ = .42 * std::pow(b_, -.0038);
        }
    }

    // Inverse cm. Photon energy in electron rest energies. The incident
    // direction is a unit vector in the same orthonormal frame as B.
    double operator()(double epsilon, grrad::Vec const &n) const {
        if (!(epsilon >= 0 && std::isfinite(epsilon) &&
                std::abs(n[0] * n[0] + n[1] * n[1] + n[2] * n[2] - 1) <= 1.e-12)) {
            throw std::invalid_argument("Expected a photon energy and a unit direction");
        }
        return rate(epsilon, n);
    }

private:
    template <int rank>
    friend class MagneticPairProduction;

    grrad::Vec axis_{};
    double b_, correction_{};

    double rate(double epsilon, grrad::Vec const &n) const {
        // Use the cross product to resolve narrow pulsar beams even when
        // the cosine rounds to unity.
        auto const [x, y, z] = axis_;
        double const nx = y * n[2] - z * n[1];
        double const ny = z * n[0] - x * n[2];
        double const nz = x * n[1] - y * n[0];
        double const sine = std::min(std::sqrt(nx * nx + ny * ny + nz * nz), 1.);
        double const transverse = .5 * epsilon * sine;
        if (transverse < 1) {
            return 0;
        }
        double const chi = b_ * transverse;
        if (chi >= 1) {
            throw std::domain_error("Magnetic pair fit requires chi < 1");
        }
        // Even the uncorrected exponential rounds to zero at this cut.
        if (chi < 1. / 600) {
            return 0;
        }
        // Timokhin & Harding (2019), Eqs. 2-5 and Appendix B.
        constexpr double reducedComptonCm = PhysicalConstants::electronReducedComptonWavelength<double>();
        constexpr double scale = .23 * fineStructure / reducedComptonCm;
        double const f = 1 + correction_ * std::pow(transverse, -2.7);
        return scale * b_ * sine * std::exp((-4. / 3) * f / chi);
    }
};

// One instance per worker. Thermal pairs share the material four-momentum.
// External supports of the field take the transverse impulse without work.
template <int rank>
class MagneticPairProduction {
    using Solver = MultigroupExchange<rank>;
    using Moments = typename Solver::Moments;
    using Gas = typename Solver::Gas;

public:
    explicit MagneticPairProduction(MultigroupExchange<rank> const &solver, int latitudes = 16)
      : angles_(rank, false, latitudes)
      , groups_(solver.groups().size())
      , counts_(solver.pairModel().bins()) {
        if (!solver.full() || !solver.pairGammas().empty()) {
            throw std::invalid_argument("Magnetic conversion requires full thermal pair exchange");
        }
        auto const c = getCodeConstants();
        double const rest = electronMass() * c.c * c.c / c.kB;
        // Same fixed midpoints and final-band width as MultigroupExchange.
        double lower = 0, width = 0;
        for (std::size_t g = 0; g < groups_; ++g) {
            double const upper = solver.groups()[g].upper;
            if (std::isfinite(upper)) {
                width = upper - lower;
            }
            double const epsilon = (lower + .5 * width) / rest;
            if (epsilon >= 2) {
                if (bands_.empty()) {
                    bands_.reserve(groups_ - g);
                }
                bands_.push_back({epsilon, {}});
            }
            lower = upper;
        }
    }

    // Use the local lab frame, physical c, undensitized state and proper
    // duration in code units. Return momentum density gained by the field.
    [[nodiscard]] grrad::Vec advance(std::span<Moments> state, Gas &gas, double density,
        double mu, std::span<double> pairs, MagneticPairOpacity const &field, double dt) {
        if (state.size() != groups_ || pairs.size() != counts_ ||
            !(density > 0 && std::isfinite(density) && mu > 0 && std::isfinite(mu) &&
                dt >= 0 && std::isfinite(dt) && pairs[0] >= 0 && std::isfinite(pairs[0]))) {
            throw std::invalid_argument("Invalid magnetic pair state or time step");
        }
        if (dt == 0 || field.b_ == 0 || bands_.empty()) {
            return {};
        }

        state = state.last(bands_.size());
        auto const c = getCodeConstants();
        double const path = dt * c.c * getUnits().code2cm();
        Gas gain{};
        double count = 0;
        for (std::size_t g = 0; g < bands_.size(); ++g) {
            auto &band = bands_[g];
            if (state[g][0] == 0) {
                continue;
            }
            auto const lost = attenuate(state[g], band, field, path);
            count += lost[0] / band.epsilon;
            gain[3] += lost[0];
            for (int d = 0; d < 3; ++d) {
                gain[d] += lost[d + 1] / c.c;
            }
        }

        if (gain[3] == 0) {
            return {};
        }
        double const unit = density * pairMassUnit(mu, c) * c.c * c.c;
        auto const &axis = field.axis_;
        double const parallel =
            gain[0] * axis[0] + gain[1] * axis[1] + gain[2] * axis[2];
        grrad::Vec recoil;
        for (int d = 0; d < 3; ++d) {
            double const momentum = parallel * axis[d];
            gas[d] += momentum;
            recoil[d] = gain[d] - momentum;
        }
        gas[3] += gain[3];
        pairs[0] += count / unit;
        for (std::size_t g = 0; g < bands_.size(); ++g) {
            if (state[g][0] != 0) {
                state[g] = bands_[g].next;
            }
        }
        return recoil;
    }

private:
    struct Band {
        double epsilon;
        Moments next;
    };

    grrad::Angles angles_;
    std::vector<double> intensity_;
    std::vector<Band> bands_;
    std::size_t groups_, counts_;

    // expm1 retains an optically thin source. exp retains a faint residual.
    static std::array<double, 2> fractions(double tau) {
        if (tau < .5) {
            double const loss = -std::expm1(-tau);
            return {loss, 1 - loss};
        }
        double const keep = std::exp(-tau);
        return {1 - keep, keep};
    }

    Moments attenuate(Moments const &u, Band &band, MagneticPairOpacity const &field, double path) {
        Moments loss{};
        if (auto const n = angles_.beam(u)) {
            auto const [lost, kept] = fractions(path * field.rate(band.epsilon, *n));
            for (std::size_t j = 0; j < u.size(); ++j) {
                loss[j] = u[j] * lost;
                band.next[j] = u[j] * kept;
            }
            return loss;
        }

        intensity_.resize(angles_.size());
        angles_.reconstruct(u, intensity_);
        band.next.fill(0);
        // The attenuation is even under n -> -n. Reuse the opacity
        // and raw angular basis for both samples of each antipodal pair.
        auto const half = angles_.size() / 2;
        for (std::size_t q = 0; q < half; ++q) {
            auto const n = angles_.direction(q);
            auto const [lost, kept] = fractions(path * field.rate(band.epsilon, n));
            double const plus = angles_.weight(q) * intensity_[q];
            double const minus = angles_.weight(q) * intensity_[q + half];
            Moments basis;
            angles_.basis(n, basis);
            for (std::size_t j = 0; j < u.size(); ++j) {
                bool const odd = (j >= 1 && j < 4) || (j >= 9 && j < 16);
                double const component = (odd ? plus - minus : plus + minus) * basis[j];
                loss[j] += lost * component;
                band.next[j] += kept * component;
            }
        }
        // Put the angular reconstruction residual on the larger side of
        // the split, preserving exact zero loss and complete absorption.
        if (loss[0] < band.next[0]) {
            for (std::size_t j = 0; j < u.size(); ++j) {
                band.next[j] = u[j] - loss[j];
            }
        } else {
            for (std::size_t j = 0; j < u.size(); ++j) {
                loss[j] = u[j] - band.next[j];
            }
        }
        return loss;
    }
};

}    // namespace radiation
