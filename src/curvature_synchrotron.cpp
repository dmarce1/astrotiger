#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <functional>
#include <numbers>
#include <span>
#include <stdexcept>

#include "physical_constants.hpp"
#include "compton_gas.hpp"
#include "curvature_synchrotron.hpp"

namespace radiation::emission {
namespace {

    constexpr double lambda = PhysicalConstants::electronReducedComptonWavelength<double>();    // Reduced Compton wavelength in cm
    constexpr double criticalGauss = PhysicalConstants::criticalMagneticField<double>();
    constexpr double scale = (2. / 3) * fineStructure * PhysicalConstants::speedOfLight<double>() / lambda;
    constexpr double pi = std::numbers::pi, root3 = std::numbers::sqrt3;
    constexpr double energyNorm = 9 * root3 / (8 * pi), numberNorm = 3 / (5 * pi);

    // For x <= 2 integrate the two series for K_{5/3} analytically. A term
    // c*x^(p-2) in K gives -c*x^p/(p-1) in F, then integrate F and F/x.
    struct Coefficients {
        std::array<Rate, 12> terms;

        explicit Coefficients(double nu) {
            double c = std::exp2(-nu - 1) * std::tgamma(-nu);
            for (int k = 0; auto &term : terms) {
                double const p = nu + 2 * k + 2;
                double const f = -c / (p - 1);
                term = {f / (p + 1), f / p};
                ++k;
                c /= 4 * k * (k + nu);
            }
        }
        Rate operator()(double x2) const {
            auto result = terms.back();
            for (auto i = terms.size() - 1; i-- > 0;) {
                result.power = result.power * x2 + terms[i].power;
                result.photons = result.photons * x2 + terms[i].photons;
            }
            return result;
        }
    };

    Rate lowerIntegral(double x) {
        if (x == 0) {
            return {};
        }
        static Coefficients const first(-5. / 3), second(5. / 3);
        double const r = std::cbrt(x), x2 = x * x;
        auto const a = first(x2), b = second(x2);
        double const s = x2 * x * r * r, linear = (pi / root3) * x;
        return {energyNorm * x * (r * a.power + s * b.power - .5 * linear),
            numberNorm * (r * a.photons + s * b.photons - linear)};
    }

    // For larger x integrate the two upper tails together. DLMF 10.32.9,
    // after exchanging integrals. The integrand is even and decays doubly
    // exponentially. Reuse the same nodes for every energy edge in a range.
    struct TailRule {
        struct Node {
            double a, energy, number;
        };
        std::array<Node, 33> nodes;

        explicit TailRule(double h) {
            for (int i = 0; auto &node : nodes) {
                double const u = h * i;
                double const a = std::cosh(u);
                double const w = (i == 0 ? .5 : 1.) * h * std::cosh((5. / 3) * u) / (a * a);
                node = {a, energyNorm * w / a, numberNorm * w};
                ++i;
            }
        }
    };

    Rate upperIntegral(double x) {
        if (x >= 745) {
            return {};
        }
        static TailRule const rules[]{
            TailRule(.125), TailRule(.0625), TailRule(.03125), TailRule(.015625)};
        auto const &rule = rules[x < 32 ? 0 : x < 128 ? 1 : x < 512 ? 2 : 3];
        Rate sum;
        for (auto const &[a, energy, number] : rule.nodes) {
            double const t = a * x;
            if (t > x + 42) {
                break;
            }
            double const e = std::exp(-t);
            sum.power += energy * (1 + t) * e;
            sum.photons += number * e;
        }
        return sum;
    }

    // Use lower differences in the soft bands and upper differences in the
    // exponential tail. Keep just the previous edge, including for open bands.
    struct Edge {
        bool tail;
        Rate fraction;

        explicit Edge(double x)
          : tail(x > 2)
          , fraction(tail ? upperIntegral(x) : lowerIntegral(x)) {}

        Rate complement() const {
            return {1 - fraction.power, 1 - fraction.photons};
        }
        Rate lower() const {
            return tail ? complement() : fraction;
        }
        Rate upper() const {
            return tail ? fraction : complement();
        }
        Rate since(Edge const &last) const {
            auto const a = tail ? last.upper() : fraction;
            auto const b = tail ? fraction : last.fraction;
            return {std::max(0., a.power - b.power), std::max(0., a.photons - b.photons)};
        }
    };

    void checkEdges(std::span<double const> edges) {
        if (edges.size() < 2 || !(edges.front() >= 0)) {
            throw std::invalid_argument("Expected a nonnegative emission window");
        }
        for (std::size_t i = 1; i < edges.size(); ++i) {
            if (!(edges[i] > edges[i - 1])) {
                throw std::invalid_argument("Emission edges must increase");
            }
        }
    }

}    // namespace

Orbit::Orbit(double bend, double field, double transverse, int phases)
  : bend_(bend)
  , gyro_(field * transverse)
  , field_(field)
  , minimum_(gyro_ > 0 ? 10 / transverse : 10)
  , phases_(bend_ > 0 && gyro_ > 0 ? phases : 1) {
    if (!(bend >= 0 && std::isfinite(bend) && field >= 0 && std::isfinite(field) &&
            transverse >= 0 && transverse <= 1)) {
        throw std::invalid_argument("Invalid trajectory curvature, magnetic field or pitch");
    }
}

Orbit Orbit::curvature(double radiusCm) {
    if (!(radiusCm > 0)) {
        throw std::invalid_argument("Expected a positive curvature radius");
    }
    return Orbit(lambda / radiusCm, 0, 0, 1);
}

Orbit Orbit::synchrotron(double gauss, double sinPitch) {
    return Orbit(0, gauss / criticalGauss, sinPitch, 1);
}

Orbit Orbit::mixed(double driftRadiusCm, double gauss, double betaPerp, int phases) {
    if (!(driftRadiusCm > 0 && gauss > 0 && betaPerp <= .1 && phases >= 2)) {
        throw std::invalid_argument(
            "Mixed orbit needs a drift path, field, small gyration and >=2 phases");
    }
    return Orbit(lambda / driftRadiusCm, gauss / criticalGauss, betaPerp, phases);
}

void Orbit::validate(double gamma) const {
    if (!(gamma >= minimum_ && std::isfinite(gamma))) {
        throw std::domain_error("Lepton below the relativistic continuum limit or invalid gamma");
    }
    double const d = gamma * bend_, chi = gamma * (d + gyro_);
    if (chi > .01) {
        throw std::domain_error("Classical emission requires maximum chi <= 0.01");
    }
    if (bend_ > 0 && field_ > 0 &&
        (d > .1 * field_ || (4 * pi / 3) * fineStructure * chi * chi > .1 * field_)) {
        throw std::domain_error(
            "Mixed orbit requires small drift and slow cooling over a gyration");
    }
}

Spectrum Orbit::spectrum(double gamma, std::span<double const> edges, std::span<Rate> bands) const {
    checkEdges(edges);
    if (edges.size() - 1 != bands.size()) {
        throw std::invalid_argument("One output rate required per photon interval");
    }
    validate(gamma);
    return integrate(gamma, edges, bands);
}

Spectrum Orbit::integrate(
    double gamma, std::span<double const> edges, std::span<Rate> bands) const {
    std::ranges::fill(bands, Rate{});
    double const d = gamma * bend_ * gamma, g = gamma * gyro_;
    Spectrum result;
    result.loss = scale * (d * d + g * g);
    result.critical = 1.5 * gamma * (d + g);
    if (result.loss == 0) {
        return result;
    }
    // Kelner, Prosekin & Aharonian (2015), Eqs. 56-58. The midpoint
    // phase rule integrates chi^2 exactly. Avoid cancellation near d=g.
    for (int i = 0; i < phases_; ++i) {
        double chi = d + g;
        if (phases_ > 1) {
            double const s = std::sin((i + .5) * (.5 * pi / phases_));
            chi = std::sqrt((d - g) * (d - g) + 4 * d * g * s * s);
        }
        double const inverse = 1 / (1.5 * gamma * chi);
        double const power = (scale / phases_) * chi * chi;
        double const count = (energyNorm / numberNorm) * power * inverse;
        auto const add = [&](Rate &rate, Rate fraction) {
            rate.power += power * fraction.power;
            rate.photons += count * fraction.photons;
        };
        Edge previous(edges.front() * inverse);
        add(result.below, previous.lower());
        for (std::size_t j = 0; j < bands.size(); ++j) {
            Edge const next(edges[j + 1] * inverse);
            add(bands[j], next.since(previous));
            previous = next;
        }
        add(result.above, previous.upper());
    }
    return result;
}

template <int rank>
Cooling<rank>::Cooling(PairModel const &model, std::span<FrequencyGroup const> groups, double lower)
  : model_(model)
  , edges_(groups.size() + 1)
  , bands_(groups.size()) {
    if (!model_.leptonTransport || model_.boundBins() || model_.cutoff != 0 ||
        model_.leptonOrder != rank || model_.gammas.empty() || model_.gammas.front() != 1 ||
        !std::isfinite(model_.gammas.back())) {
        throw std::invalid_argument("Expected separate free leptons at the photon rank");
    }
    checkEdges(model_.gammas);
    auto const c = getCodeConstants();
    double const conversion = c.kB / (electronMass() * c.c * c.c);
    edges_[0] = lower * conversion;
    for (std::size_t j = 0; j < groups.size(); ++j) {
        edges_[j + 1] = groups[j].upper * conversion;
    }
    checkEdges(edges_);
}

template <int rank>
Budget Cooling<rank>::advance(std::span<Moments> photons, Gas &gas, double density, double mu,
    std::span<double> electrons, std::span<double> positrons, Orbit const &orbit, double dt,
    std::span<double> emittedByBand) {
    auto const overlap = [](auto a, auto b) {
        auto const less = std::less<void const *>{};
        return less(a.data(), b.data() + b.size()) && less(b.data(), a.data() + a.size());
    };
    auto const material = std::span(gas);
    if (photons.size() != bands_.size() || electrons.size() != model_.bins() ||
        positrons.size() != model_.bins() || overlap(electrons, positrons) ||
        overlap(photons, material) || overlap(photons, electrons) || overlap(photons, positrons) ||
        overlap(material, electrons) || overlap(material, positrons) ||
        (!emittedByBand.empty() &&
            (emittedByBand.size() != bands_.size() || overlap(emittedByBand, electrons) ||
                overlap(emittedByBand, positrons) || overlap(emittedByBand, photons) ||
                overlap(emittedByBand, material))) ||
        !(density > 0 && std::isfinite(density) && mu > 0 && std::isfinite(mu) && dt >= 0 &&
            std::isfinite(dt))) {
        throw std::invalid_argument("Invalid emission state or time step");
    }

    Budget budget;
    auto const &grid = model_.gammas;
    if (dt == 0 || (orbit.bend_ == 0 && orbit.gyro_ == 0)) {
        return budget;
    }
    // Both classical upper bounds increase with gamma. Check once before
    // mutating anything. The lowest supported node is the cooling floor.
    orbit.validate(grid.back());
    if (grid[grid.size() - 2] < orbit.minimum_) {
        throw std::domain_error("Cooling requires at least two continuum nodes");
    }

    auto const c = getCodeConstants();
    double const unit = density * pairMassUnit(mu, c) * c.c * c.c;
    double const seconds = dt * getUnits().code2s();
    std::array<double, 3> recoil{};
    for (std::size_t k = grid.size() - 1; k > 0 && grid[k - 1] >= orbit.minimum_; --k) {
        assert(electrons[k] >= 0 && positrons[k] >= 0);
        if (electrons[k] == 0 && positrons[k] == 0) {
            continue;
        }
        double const hi = grid[k], lo = grid[k - 1], gap = hi - lo;
        auto const spec = orbit.integrate(hi, edges_, bands_);
        if (spec.loss == 0) {
            continue;
        }

        // Backward Euler with one-way upwind number flux. Each donor
        // already contains the inflow from the shell above it.
        double const z = seconds * spec.loss / gap;
        double const keep = 1 / (1 + z);
        double const send = z < 1 ? z * keep : 1 - keep;
        Moments moved{};
        for (auto species : {electrons, positrons}) {
            for (std::size_t f = 0; f < moved.size(); ++f) {
                auto &from = species[model_.index(k, f)];
                double const amount = send * from;
                species[model_.index(k - 1, f)] += amount;
                from *= keep;
                moved[f] += amount;
            }
        }

        // Gas includes the actual discrete lepton stress. Subtract that
        // change and report the residual relative to tangent emission.
        double const p = std::sqrt((hi - 1) * (hi + 1)), q = std::sqrt((lo - 1) * (lo + 1));
        double const extra = (1 / (hi + p) + 1 / (lo + q)) / (p + q);
        double const energy = gap * unit;
        budget.energy += energy * moved[0];
        for (int d = 0; d < 3; ++d) {
            double const photonMomentum = energy * moved[1 + d] / c.c;
            recoil[d] += photonMomentum;
            budget.impulse[d] += extra * photonMomentum;
        }

        double const duration = gap / spec.loss;
        auto const escaped = [&](Escape &out, Rate rate) {
            double const factor = unit * (duration * rate.power);
            double const count = moved[0] * (duration * rate.photons);
            out.energy += factor * moved[0];
            out.photons += count;
            budget.photons += count;
            for (int d = 0; d < 3; ++d) {
                out.momentum[d] += factor * moved[1 + d] / c.c;
            }
        };
        escaped(budget.below, spec.below);
        escaped(budget.above, spec.above);
        for (std::size_t j = 0; j < bands_.size(); ++j) {
            double const factor = unit * (duration * bands_[j].power);
            double const count = moved[0] * (duration * bands_[j].photons);
            budget.photons += count;
            if (!emittedByBand.empty()) {
                emittedByBand[j] += count;
            }
            for (std::size_t f = 0; f < moved.size(); ++f) {
                photons[j][f] += factor * moved[f];
            }
        }
    }
    gas[3] -= budget.energy;
    for (int d = 0; d < 3; ++d) {
        gas[d] -= recoil[d] + budget.impulse[d];
    }
    return budget;
}

template class Cooling<1>;
template class Cooling<2>;
template class Cooling<3>;
template class Cooling<4>;

}    // namespace radiation::emission
