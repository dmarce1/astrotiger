#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <type_traits>

#include "physical_constants.hpp"
#include "abel_internal.hpp"

namespace abel {
namespace {

    constexpr double eV = PhysicalConstants::electronVolt<double>();
    constexpr double boltzmann = PhysicalConstants::boltzmann<double>();

    bool valid(double value) {
        return value >= 0. && std::isfinite(value);
    }

    template <std::size_t N>
    double fit(double x, double const (&coefficient)[N]) {
        return std::exp(detail::polynomial(x, coefficient));
    }

}    // namespace

Rates rates(double kelvin, PhotoRates const& photo) {
    detail::checkPhoto(photo);
    return detail::baseRates(detail::RateTemperature(kelvin), photo, true);
}

detail::RateTemperature::RateTemperature(double temperature)
  : kelvin(temperature) {
    if (!(kelvin >= 1. && kelvin <= 1.e8))
        throw std::invalid_argument("Abel rates require 1 to 1e8 K");
    ev = kelvin * (boltzmann / eV);
    logKelvin = std::log10(kelvin);
    root = std::sqrt(kelvin);
}

void detail::checkPhoto(PhotoRates const& photo) {
    if (!std::ranges::all_of(photo, valid))
        throw std::invalid_argument("Abel rates require finite nonnegative photorates");
}

Rates detail::baseRates(
    RateTemperature const& temperature, PhotoRates const& photo, bool original) {
    auto const& [kelvin, t, u, root] = temperature;
    double const x = std::log(t);
    double const u2 = u * u;
    Rates result{{}, photo};
    auto& k = result.collision;

    if (original) {
        // Table 1. Ionization cutoffs from section 3.1. Combine exponents in
        // dielectronic recombination to avoid zero times infinity in cold gas.
        k[0] = kelvin < 1000. ?
            0. :
            fit(x,
                {-32.71396786, 13.536556, -5.73932875, 1.56315498, -0.2877056, 3.48255977e-2,
                    -2.63197617e-3, 1.11954395e-4, -2.03914985e-6});
        k[1] = fit(x,
            {-28.6130338, -0.72411256, -2.02604473e-2, -2.38086188e-3, -3.21260521e-4,
                -1.42150291e-5, 4.98910892e-6, 5.75561414e-7, -1.85676704e-8, -3.07113524e-9});
        k[2] = kelvin < 4000. ?
            0. :
            fit(x,
                {-44.09864886, 23.91596563, -10.7532302, 3.05803875, -0.56851189, 6.79539123e-2,
                    -5.00905610e-3, 2.06723616e-4, -3.64916141e-6});
        k[3] = 3.925e-13 * std::pow(t, -0.6353) +
            1.544e-9 / (t * std::sqrt(t)) * (std::exp(-40.496 / t) + 0.3 * std::exp(-48.596 / t));
        k[4] = fit(x,
            {-68.71040990, 43.93347633, -18.4806699, 4.70162649, -0.76924663, 8.113042e-2,
                -5.32402063e-3, 1.97570531e-4, -3.16558106e-6});
        k[5] =
            3.36e-10 / root * std::pow(kelvin / 1000., -0.2) / (1. + std::pow(kelvin / 1.e6, 0.7));
    }
    // Table 2. Attachment uses base-ten logarithms of kelvins. The high
    // temperature branch of radiative association uses natural logs of eV.
    if (original || attachment.outside(kelvin)) {
        k[6] = kelvin <= 6000. ?
            1.429e-18 * std::pow(10., u * polynomial(u, {0.7620, 0.1523, -0.03274})) :
            3.802e-17 * std::pow(10., u2 * polynomial(u2, {0.1998, -0.005447, 4.0415e-5}));
    }
    if (original || kelvin > associativeDetachmentEnd) {
        k[7] = t <= 0.1 ? 1.428e-9 :
                          fit(x,
                              {-20.06913897, 0.22898, 3.5998377e-2, -4.55512e-3, -3.10511544e-4,
                                  1.0732940e-4, -8.36671960e-6, 2.23830623e-7});
    }
    if (original || kelvin > radiativeAssociationEnd) {
        if (t < 0.577) {
            k[8] = 3.833e-16 * std::pow(t, 1.8);
        } else {
            double const y = std::log(0.20651 * t);
            k[8] = 5.81e-16 * std::exp(-0.2891 * y * y);
        }
    }
    k[9] = 6.4e-10;

    // Table 3. Use the Dove-Mandy denominator in k13 as in Grackle case 0.
    if (original || chargeTransfer.outside(kelvin)) {
        k[10] = fit(x,
            {-24.24914687, 3.40082444, -3.89800396, 2.04558782, -0.541618285, 8.41077503e-2,
                -7.87902615e-3, 4.13839842e-4, -9.36345888e-6});
    }
    if (original || electronImpact.outside(kelvin)) {
        k[11] = 5.6e-11 * root * std::exp(-102124. / kelvin);
    }
    if (original || neutralImpact.outside(kelvin)) {
        k[12] = 1.067e-10 * std::pow(t, 2.012) * std::exp(-4.463 / t) /
            std::pow(std::fma(0.2472, t, 1.), 3.512);
    }
    k[13] = fit(x,
        {-18.01849334, 2.3608522, -0.28274430, 1.62331664e-2, -3.36501203e-2, 1.17832978e-2,
            -1.65619470e-3, 1.06827520e-4, -2.63128581e-6});
    if (original || detachment.outside(kelvin)) {
        k[14] = t <= 0.1 ?
            2.5634e-9 * std::pow(t, 1.78186) :
            fit(x,
                {-20.37260896, 1.13944933, -0.14210135, 8.4644554e-3, -1.4327641e-3, 2.0122503e-4,
                    8.6639632e-5, -2.5850097e-5, 2.4555012e-6, -8.0683825e-8});
    }
    k[15] = 7.e-7 / root;
    k[16] = t < 1.719 ? 2.291e-10 * std::pow(t, -0.4) :
                        8.4258e-10 * std::pow(t, -1.4) * std::exp(-1.301 / t);
    if (original || kelvin > dissociativeRecombinationEnd) {
        k[17] = kelvin < 617. ? 1.e-8 : 1.32e-6 * std::pow(kelvin, -0.76);
    }
    k[18] = 5.e-6 / root;
    return result;
}

namespace {

    // Hydrogenic ground state, with the finite limit at threshold.
    double hydrogenic(double ratio, double atThreshold) {
        if (ratio <= 1.) {
            return ratio == 1. ? atThreshold : 0.;
        }
        double const eps = std::sqrt(ratio - 1.);
        double const r2 = 1. / (ratio * ratio);
        return atThreshold * r2 * r2 * std::exp(4. - 4. * std::atan(eps) / eps) /
            -std::expm1(-2. * std::numbers::pi / eps);
    }

    // Equations (8)-(12). Each band is restricted to the tabulated interval.
    std::array<double, 2> directDissociation(double e, double orthoParaRatio) {
        double para = 0., ortho = 0.;
        if (e >= 14.675 && e < 17.7) {
            para = std::pow(10., std::fma(-0.9182618, e, 13.5311));
            if (e < 16.820) {
                para += std::pow(10., std::fma(-1.05139, e, 15.1289));
            } else if (e < 17.6) {
                para += std::pow(10., -31.41 + e * e * e * (1.8042e-2 - 4.2339e-5 * e * e));
            }
        }
        if (e >= 14.159 && e < 17.2) {
            ortho = std::pow(10., std::fma(-0.85088597, e, 12.87367)) +
                std::pow(10.,
                    e < 15.302 ? std::fma(-0.819429, e, 12.0218406) :
                                 std::fma(-1.082438, e, 16.04644));
        }
        double const fraction = 1. / (1. + orthoParaRatio);
        // Form the ortho weight directly, even when the para fraction rounds to one.
        return {1.e-18 * fraction * para, 1.e-18 * (orthoParaRatio * fraction) * ortho};
    }

}    // namespace

Environment environment(std::span<PhotonBin const> bins, double lymanWernerFlux,
    double orthoParaRatio, double redshift) {
    if (!valid(lymanWernerFlux) || !valid(orthoParaRatio)) {
        throw std::invalid_argument("Invalid Lyman-Werner flux or ortho/para ratio");
    }
    Environment result;
    result.redshift = redshift;
    if (!valid(redshift))
        throw std::invalid_argument("Invalid Abel redshift");
    auto& k = result.photo;
    auto& heating = result.heating;
    k[7] = 1.1e8 * lymanWernerFlux;
    heating[3] = 6.4e-13 * k[7];    // Abel et al., eq. (16)
    for (auto const [e, flux] : bins) {
        if (!(e > 0.) || !std::isfinite(e) || !valid(flux)) {
            throw std::invalid_argument("Invalid Abel photon bin");
        }
        auto const ionize = [&](int i, double threshold, double crossSection) {
            double const rate = flux * crossSection;
            k[i] += rate;
            heating[i] += rate * (eV * (e - threshold));
        };
        ionize(0, 13.6, hydrogenic(e / 13.6, 6.30e-18));
        if (e >= 24.6) {
            double const r = 24.6 / e;
            ionize(1, 24.6, 7.42e-18 * std::pow(r, 2.05) * (1.66 - 0.66 * r));
        }
        ionize(2, 54.4, hydrogenic(e / 54.4, 1.575e-18));
        if (e > 0.755) {
            double constexpr planck = PhysicalConstants::planckEv<double>();    // eV s
            double const a = (1. - 0.755 / e) * (planck / e);
            k[3] += flux * (7.928e5 * a * std::sqrt(a));
        }
        if (e >= 15.42) {
            double const sigma = e < 16.5 ? std::fma(6.2e-18, e, -9.4e-17) :
                e < 17.7                  ? std::fma(1.4e-18, e, -1.48e-17) :
                                            2.5e-14 * std::pow(e, -2.71);
            k[4] += flux * sigma;
        }
        if (e >= 2.65) {
            // Tegmark et al. (1997), eq. (39), fit to the same Stancil data.
            double const x = 2.762 * std::log(e / 11.05);
            k[5] += flux * 7.401e-18 *
                std::pow(10., -x * x * detail::polynomial(x, {1., 0.0302, 0.0158}));
        }
        if (e > 30. && e < 90.) {
            k[6] += flux *
                std::pow(10., detail::polynomial(e, {-16.926, -0.04528, 2.238e-4, 4.245e-7}));
        }
        auto const [para, ortho] = directDissociation(e, orthoParaRatio);
        k[8] += flux * (para + ortho);
        heating[3] += flux * eV * (para * (e - 14.675) + ortho * (e - 14.159));
    }
    if (!std::ranges::all_of(k, valid) || !std::ranges::all_of(heating, valid)) {
        throw std::overflow_error("Abel photorate overflow");
    }
    return result;
}

PhotoRates photoRates(
    std::span<PhotonBin const> bins, double lymanWernerFlux, double orthoParaRatio) {
    return environment(bins, lymanWernerFlux, orthoParaRatio).photo;
}

namespace {

    // Cancel spectators and combine repeated products at compile time. "missing"
    // means a missing particle (in particular, a prescribed photon field).
    constexpr unsigned char missing = modern::count;
    struct Reaction {
        struct Change {
            unsigned char species;
            signed char amount;
        };
        unsigned char a, b;
        std::array<Change, 4> changes{};
        unsigned char size = 0;

        consteval Reaction(unsigned char first, unsigned char second, unsigned char p,
            unsigned char q = missing, unsigned char r = missing)
          : a(first)
          , b(second) {
            std::array<signed char, missing + 1> net{};
            --net[a];
            --net[b];
            ++net[p];
            ++net[q];
            ++net[r];
            for (unsigned char i = 0; i < missing; ++i) {
                if (net[i]) {
                    changes[size++] = {i, net[i]};
                }
            }
        }
    };

    // In Appendix A order. The two dissociation channels at the end share
    // products but have different spectra and independent incident rates.
    constexpr Reaction collisions[] = {
        {H, electron, Hp, electron, electron},
        {Hp, electron, H},
        {He, electron, Hep, electron, electron},
        {Hep, electron, He},
        {Hep, electron, Hepp, electron, electron},
        {Hepp, electron, Hep},
        {H, electron, Hm},
        {H, Hm, H2, electron},
        {H, Hp, H2p},
        {H2p, H, H2, Hp},
        {H2, Hp, H2p, H},
        {H2, electron, H, H, electron},
        {H2, H, H, H, H},
        {Hm, electron, H, electron, electron},
        {Hm, H, H, H, electron},
        {Hm, Hp, H, H},
        {Hm, Hp, H2p, electron},
        {H2p, electron, H, H},
        {H2p, Hm, H2, H},
    };
    constexpr Reaction radiative[] = {
        {H, missing, Hp, electron},
        {He, missing, Hep, electron},
        {Hep, missing, Hepp, electron},
        {Hm, missing, H, electron},
        {H2, missing, H2p, electron},
        {H2p, missing, H, Hp},
        {H2p, missing, Hp, Hp, electron},
        {H2, missing, H, H},
        {H2, missing, H, H},
    };
    static_assert(std::size(collisions) == Rates{}.collision.size());
    static_assert(std::size(radiative) == PhotoRates{}.size());

    using modern::D;
    using modern::Dp;
    using modern::HD;
    constexpr Reaction isotope[] = {
        {D, Hp, Dp, H},
        {Dp, H, D, Hp},
        {Dp, H2, HD, Hp},
        {HD, Hp, Dp, H2},
        {D, H2, HD, H},
        {HD, H, D, H2},
        {D, Hm, HD, electron},
    };

    Rates const& common(Rates const& k) {
        return k;
    }
    Rates const& common(modern::Rates const& k) {
        return k.base;
    }

    // Eliminate increments rather than populations (Anninos et al. 1997).
    // The extended system also conserves D nuclei independently of H.
    template <typename State>
    struct Kinetics {
        using Densities = State;
        static constexpr bool extended = std::is_same_v<State, modern::Densities>;
        using Rates = std::conditional_t<extended, modern::Rates, abel::Rates>;
        static constexpr auto independent = [] {
            if constexpr (extended)
                return std::array<unsigned char, 8>{Hp, Hm, H2, H2p, Hep, Hepp, Dp, HD};
            else
                return std::array<unsigned char, 6>{Hp, Hm, H2, H2p, Hep, Hepp};
        }();
        static constexpr auto rank = independent.size();
        static constexpr auto row = [] {
            std::array<std::size_t, std::tuple_size_v<State>> index{};
            index.fill(rank);
            for (std::size_t i = 0; i < rank; ++i) {
                index[independent[i]] = i;
            }
            return index;
        }();
        using Jacobian = std::array<Densities, rank>;

        static void complete(Densities& d) {
            d[H] = -d[Hp] - d[Hm] - 2. * (d[H2] + d[H2p]);
            d[He] = -d[Hep] - d[Hepp];
            d[electron] = d[Hp] - d[Hm] + d[H2p] + d[Hep] + 2. * d[Hepp];
            if constexpr (extended) {
                d[H] -= d[HD];
                d[D] = -d[Dp] - d[HD];
                d[electron] += d[Dp];
            }
        }

        // Compute f and optionally df/dn together. Differentiating the mass
        // action product directly also works when either reactant is absent.
        static Densities evaluate(
            Densities const& n, Rates const& coeff, Jacobian* jacobian = nullptr) {
            Densities f{};
            auto const& k = common(coeff);
            auto const apply = [&](Reaction const& reaction, double rate) {
                auto const a = reaction.a;
                auto const b = reaction.b;
                double const da = b == missing ? rate : rate * n[b];
                double const flux = da * n[a];
                for (unsigned i = 0; i < reaction.size; ++i) {
                    auto const [s, amount] = reaction.changes[i];
                    f[s] += amount * flux;
                    if (jacobian && row[s] != rank) {
                        (*jacobian)[row[s]][a] += amount * da;
                        if (b != missing) {
                            (*jacobian)[row[s]][b] += amount * rate * n[a];
                        }
                    }
                }
            };
            for (std::size_t i = 0; i < k.collision.size(); ++i) {
                apply(collisions[i], k.collision[i]);
            }
            for (std::size_t i = 0; i < k.photo.size(); ++i) {
                if (k.photo[i] != 0.) {
                    apply(radiative[i], k.photo[i]);
                }
            }
            if constexpr (extended) {
                // Grackle 3.4.1 solve_rate_cool_g.F uses hydrogenic rates for D.
                static constexpr Reaction ionizationD{D, electron, Dp, electron, electron};
                static constexpr Reaction recombinationD{Dp, electron, D};
                static constexpr Reaction photoD{D, missing, Dp, electron};
                apply(ionizationD, k.collision[0]);
                apply(recombinationD, k.collision[1]);
                apply(photoD, k.photo[0]);
                static constexpr Reaction impactH{H, H, Hp, H, electron};
                static constexpr Reaction impactHe{H, He, Hp, He, electron};
                apply(impactH, coeff.ionizeH);
                apply(impactHe, coeff.ionizeHe);
                static constexpr Reaction solomon{HD, missing, H, D};
                apply(solomon, coeff.hdDissociation);
                for (std::size_t i = 0; i < std::size(isotope); ++i)
                    apply(isotope[i], coeff.deuterium[i]);
                // The identical-particle convention is already in the rate fit.
                double const hh = n[H] * n[H];
                double const flux = hh * (coeff.threeH * n[H] + coeff.threeH2 * n[H2]);
                f[H2] += flux;
                f[H] -= 2. * flux;
                if (jacobian) {
                    auto& r = (*jacobian)[row[H2]];
                    r[H] += 3. * coeff.threeH * hh + 2. * coeff.threeH2 * n[H] * n[H2];
                    r[H2] += coeff.threeH2 * hh;
                }
            }
            return f;
        }

        // In-place partial-pivoted LU of I - gamma h J, shared by both stages.
        struct Stages {
            Jacobian a{};
            std::array<unsigned char, rank> pivot{};

            bool factor(double h) {
                double constexpr gamma = 1. + std::numbers::sqrt2 / 2.;
                double const scale = -gamma * h;
                for (std::size_t i = 0; i < rank; ++i) {
                    // Chain rule for the independent columns of df/dn.
                    auto& r = a[i];
                    double const dh = r[H], dhe = r[He], de = r[electron];
                    r[0] = r[Hp] - dh + de;
                    r[1] = r[Hm] - dh - de;
                    r[2] = r[H2] - 2. * dh;
                    r[3] = r[H2p] - 2. * dh + de;
                    r[4] = r[Hep] - dhe + de;
                    r[5] = r[Hepp] - dhe + 2. * de;
                    if constexpr (extended) {
                        r[6] = r[Dp] - r[D] + de;
                        r[7] = r[HD] - r[D] - dh;
                    }
                    for (std::size_t j = 0; j < rank; ++j) {
                        r[j] *= scale;
                    }
                    a[i][i] += 1.;
                }
                for (unsigned char i = 0; i < rank; ++i) {
                    auto p = i;
                    for (unsigned char j = i + 1; j < rank; ++j) {
                        if (std::abs(a[j][i]) > std::abs(a[p][i])) {
                            p = j;
                        }
                    }
                    if (a[p][i] == 0. || !std::isfinite(a[p][i])) {
                        return false;
                    }
                    pivot[i] = p;
                    if (p != i) {
                        std::swap(a[i], a[p]);
                    }
                    for (std::size_t j = i + 1; j < rank; ++j) {
                        a[j][i] /= a[i][i];
                        for (std::size_t l = i + 1; l < rank; ++l) {
                            a[j][l] -= a[j][i] * a[i][l];
                        }
                    }
                }
                return true;
            }

            void solve(Densities& b) const {
                for (std::size_t i = 0; i < rank; ++i) {
                    std::swap(b[independent[i]], b[independent[pivot[i]]]);
                }
                for (std::size_t i = 0; i < rank; ++i) {
                    for (std::size_t j = 0; j < i; ++j) {
                        b[independent[i]] -= a[i][j] * b[independent[j]];
                    }
                }
                for (std::size_t i = rank; i-- > 0;) {
                    for (std::size_t j = i + 1; j < rank; ++j) {
                        b[independent[i]] -= a[i][j] * b[independent[j]];
                    }
                    b[independent[i]] /= a[i][i];
                }
                complete(b);
            }
        };

        // Verwer et al. (1999), eq. (3.4), with stage increments scaled by h.
        // The first stage supplies the embedded first-order estimate.
        static double trial(Densities const& n, Rates const& k, double h, double floor,
            Densities& next, auto&& stageRates) {
            double constexpr reject = std::numeric_limits<double>::infinity();
            Stages stages;
            auto first = evaluate(n, k, &stages.a);
            if (!stages.factor(h)) {
                return reject;
            }
            for (auto i : independent) {
                first[i] *= h;
            }
            stages.solve(first);
            for (std::size_t i = 0; i < n.size(); ++i) {
                next[i] = n[i] + first[i];
                if (!valid(next[i])) {
                    return reject;
                }
            }
            double error = 0.;
            auto const& predicted = stageRates(next, error);
            if (!std::isfinite(error))
                return reject;
            auto second = evaluate(next, predicted);
            for (auto i : independent) {
                second[i] = h * second[i] - 2. * first[i];
            }
            stages.solve(second);
            for (std::size_t i = 0; i < n.size(); ++i) {
                double const correction = 0.5 * (first[i] + second[i]);
                next[i] += correction;
                if (!valid(next[i])) {
                    return reject;
                }
                error = std::max(error, std::abs(correction) / (floor + std::max(n[i], next[i])));
            }
            return error;
        }
    };

    template <typename State>
    void checkInputs(State const& n, typename Kinetics<State>::Rates const& coeff) {
        auto const& k = common(coeff);
        if (!std::ranges::all_of(n, valid) || !std::ranges::all_of(k.collision, valid) ||
            !std::ranges::all_of(k.photo, valid))
            throw std::invalid_argument("Abel densities and rates must be finite and nonnegative");
        if constexpr (Kinetics<State>::extended) {
            if (!std::ranges::all_of(coeff.deuterium, valid) || !valid(coeff.threeH) ||
                !valid(coeff.threeH2) || !valid(coeff.hdDissociation) || !valid(coeff.ionizeH) ||
                !valid(coeff.ionizeHe))
                throw std::invalid_argument("Invalid extended chemistry rates");
        }
    }

    // Lepp & Shull (1983), Table 1, as used in Anninos et al. Appendix B.
    double lineCooling(double t, double h, double m) {
        if (m == 0.)
            return 0.;
        double const x = std::log10(t) - 4.;
        double const root = std::sqrt(t);
        double const a = t / 577.;
        double const qH =
            t < 1635. ? 1.4e-13 * std::exp(t / 125. - a * a) : 1.e-12 * root * std::exp(-1000. / t);
        double const qM = 1.45e-12 * root * std::exp(-28728. / (t + 1190.));
        double const vLow = 8.18e-13 * std::exp(-6840. / t) * std::fma(m, qM, h * qH);
        double const vHigh = 1.10e-18 * std::exp(-6744. / t);
        double const rHigh = t < 1087. ?
            std::pow(10., detail::polynomial(x, {-19.24, 0.474, -1.247})) :
            3.90e-19 * std::exp(-6118. / t);
        double const rLow = (std::pow(m, 0.77) + 1.2 * std::pow(h, 0.77)) *
            (t < 4031. ? std::pow(10., detail::polynomial(x, {-22.90, -0.553, -1.148})) :
                         1.38e-22 * std::exp(-9243. / t));
        auto const bridge = [](double low, double high) {
            double const small = std::min(low, high);
            return small == 0. ? 0. : small / (1. + small / std::max(low, high));
        };
        return m * (bridge(vLow, vHigh) + bridge(rLow, rHigh));
    }

    template <typename State>
    ThermalRates thermal(State const& n, double t, Rates const& rates, Environment const& field) {
        auto const& k = rates.collision;
        double const ne = n[electron];
        constexpr bool modernModel = Kinetics<State>::extended;
        double const neutral = n[H] + (modernModel ? n[D] : 0.);
        double const ionized = n[Hp] + (modernModel ? n[Dp] : 0.);
        double const root = std::sqrt(t);
        double const suppression = ne / (1. + std::sqrt(t / 1.e5));
        double const excited = ne * std::pow(t, -0.1687);
        double const gaunt = 5.5 - std::log10(t);
        double const z = 1. + field.redshift;
        ThermalRates q{};
        // Anninos et al. (1997), Appendix B. k6 contains the same temperature
        // dependence as the H+ and He++ radiative recombination terms, divided by T.
        q.excitation = suppression *
            (7.5e-19 * std::exp(-118348. / t) * neutral +
                9.1e-27 * excited * std::exp(-13179. / t) * n[modernModel ? Hep : He] +
                5.54e-17 * std::pow(t, -0.397) * std::exp(-473638. / t) * n[Hep]);
        double hIonization = PhysicalConstants::hydrogenIonization<double>() * n[H];
        if constexpr (modernModel)
            hIonization += PhysicalConstants::deuteriumIonization<double>() * n[D];
        q.ionization = ne * (k[0] * hIonization +
            PhysicalConstants::heliumIonization<double>() * k[2] * n[He] +
            PhysicalConstants::heliumPlusIonization<double>() * k[4] * n[Hep]) +
            5.01e-27 * suppression * excited * std::exp(-55338. / t) * n[Hep];
        double const cooling = modernModel ?
            8.7e-27 * root * std::pow(t / 1.e3, -0.2) / (1. + std::pow(t / 1.e6, 0.7)) :
            (8.7e-27 / 3.36e-10) * t * k[5];
        q.recombination = ne *
            (cooling * (ionized + 4. * n[Hepp]) +
                (1.55e-26 * std::pow(t, 0.3647) +
                    1.24e-13 / (t * root) * (1. + 0.3 * std::exp(-94000. / t)) *
                        std::exp(-470000. / t)) *
                    n[Hep]);
        q.bremsstrahlung = 1.43e-27 * root * (1.1 + 0.34 * std::exp(-gaunt * gaunt / 3.)) * ne *
            (ionized + n[Hep] + (modernModel ? 4. : 1.) * n[Hepp]);
        // Keep the CMB temperature adopted by the Anninos cooling model.
        constexpr long double cmb = 2.73L;
        constexpr double compton = static_cast<double>(PhysicalConstants::comptonEnergyExchange() *
            cmb * cmb * cmb * cmb);
        q.compton = compton * z * z * z * z * (t - static_cast<double>(cmb) * z) * ne;

        // Abel et al. sections 3, 5 and 6.1. Use the stated 1.83 eV for reaction
        // 10 and its event rate (the displayed formation expression omits k10).
        if constexpr (!modernModel) {
            q.lines = lineCooling(t, n[H], n[H2]);
            q.formation = eV * n[H] * (3.53 * k[7] * n[Hm] + 1.83 * k[9] * n[H2p]);
        }
        q.dissociation = eV * n[H2] * (1.83 * k[10] * n[Hp] + 4.476 * (k[11] * ne + k[12] * n[H]));
        q.detachment = eV * 0.755 * n[Hm] * (k[13] * ne + k[14] * n[H]);
        auto const& heat = field.heating;
        double molecularHeat = heat[3];
        if constexpr (modernModel) {
            // Separate direct heating before attenuation to retain tiny shielded signals.
            if (field.photo[7] != rates.photo[7]) {
                double const solomon = 6.4e-13 * field.photo[7];
                molecularHeat = heat[3] >= solomon ?
                    (heat[3] - solomon) + 6.4e-13 * rates.photo[7] :
                    heat[3] * (rates.photo[7] / field.photo[7]);
            }
        }
        q.photoheating =
            heat[0] * neutral + heat[1] * n[He] + heat[2] * n[Hep] + molecularHeat * n[H2];
#ifndef NDEBUG
        if (!std::isfinite(q.net()))
            throw std::overflow_error("Abel thermal source overflow");
#endif
        return q;
    }

    modern::ThermalRates thermal(modern::Densities const& n, double t, modern::Rates const& rates,
        Environment const& field) {
        auto base = thermal(n, t, rates.base, field);
        return modern::molecularTerms(n, t, rates, field, base);
    }

    Rates coefficients(Densities const&, double t, Environment const& field) {
#ifndef NDEBUG
        detail::checkPhoto(field.photo);
#endif
        return detail::baseRates(detail::RateTemperature(t), field.photo, true);
    }

    modern::Rates coefficients(modern::Densities const& n, double t, Environment const& field) {
#ifndef NDEBUG
        return modern::shieldedRates(t, n, field);
#else
        auto k = modern::ratesForStage(t, n, field.photo);
        modern::applyShield(k, t, n, field);
        return k;
#endif
    }

    double temperature(auto const& n, double internal, double gamma) {
        return (gamma - 1.) * internal / (boltzmann * std::accumulate(n.begin(), n.end(), 0.));
    }

    bool inRange(double t) {
        return t >= 1. && t <= 1.e8;
    }

    void checkField(Environment const& field) {
        // An expanding frame can pass a=1. Its CMB still has 1+z=1/a>0.
        if (!(field.redshift > -1. && std::isfinite(field.redshift)) || !valid(field.shieldingLength) ||
            !std::ranges::all_of(field.heating, valid) || !std::ranges::all_of(field.photo, valid))
            throw std::invalid_argument("Invalid Abel radiation field");
    }

    template <typename State>
    State checkedSource(State const& n, typename Kinetics<State>::Rates const& k) {
        checkInputs(n, k);
        auto const f = Kinetics<State>::evaluate(n, k);
        if (!std::ranges::all_of(f, [](double value) { return std::isfinite(value); })) {
            throw std::overflow_error("Abel source overflow");
        }
        return f;
    }

    void checkInterval(double seconds, double tolerance) {
        if (!valid(seconds) || !(tolerance > 0. && tolerance < 1.))
            throw std::invalid_argument("Invalid Abel time interval or tolerance");
    }

    template <bool coupled, typename Densities>
    void integrate(Densities& n, typename Kinetics<Densities>::Rates const& initial,
        double& internal, double gamma, double seconds, Environment const& field,
        double tolerance) {
        using Rates = typename Kinetics<Densities>::Rates;
        if constexpr (!coupled)
            checkInterval(seconds, tolerance);
        double const scale = std::ranges::max(n);
        if (seconds == 0. || scale == 0.) {
            return;
        }
        double const floor = std::max(1.e-10 * scale, std::numeric_limits<double>::min());
        double time = 0., h = seconds;
        Rates k = initial;
        double heating = 0.;
        auto refresh = [&] {
            if constexpr (coupled) {
                double const t = temperature(n, internal, gamma);
                if (!inRange(t))
                    throw std::out_of_range("Abel chemistry requires 1 to 1e8 K");
                k = coefficients(n, t, field);
                heating = thermal(n, t, k, field).net();
            }
        };
        refresh();
        for (unsigned attempt = 0; attempt < 100000 && time + h > time; ++attempt) {
            Densities next;
            // ROS2-W with only the chemical Jacobian block retained. Energy
            // follows the explicit trapezoidal rule using the same two stages.
            double updated = internal;
            if constexpr (coupled) {
                if (heating != 0.)
                    h = std::min(h, 0.095 * internal / std::abs(heating));
                if (!(time + h > time))
                    break;
            }
            Rates predicted;
            auto stage = [&](Densities const& predictor, double& error) -> Rates const& {
                if constexpr (coupled) {
                    double const heat = h * heating;
                    double const t = temperature(predictor, internal + heat, gamma);
                    if (!inRange(t)) {
                        error = std::numeric_limits<double>::infinity();
                        return k;
                    }
                    predicted = coefficients(predictor, t, field);
                    double const delta =
                        0.5 * h * (thermal(predictor, t, predicted, field).net() - heating);
                    updated += heat + delta;
                    error = std::abs(delta) / internal;
                    return predicted;
                }
                return k;
            };
            double error = Kinetics<Densities>::trial(n, k, h, floor, next, stage);
            if constexpr (coupled) {
                if (error <= tolerance &&
                    (!inRange(temperature(next, updated, gamma)) ||
                        std::abs(updated - internal) > 0.1 * internal))
                    error = std::numeric_limits<double>::infinity();
            }
            if (error <= tolerance) {
                n = next;
                internal = updated;
                if (h >= seconds - time)
                    return;
                time += h;
                refresh();
            }
            double const factor =
                error == 0. ? 5. : std::clamp(0.9 * std::sqrt(tolerance / error), 0.1, 5.);
            h = std::min(seconds - time, h * factor);
        }
        throw std::runtime_error("Abel chemistry could not complete the requested interval");
    }

}    // namespace

Densities source(Densities const& n, Rates const& k) {
    return checkedSource(n, k);
}

modern::Densities modern::source(Densities const& n, Rates const& k) {
    return checkedSource(n, k);
}

Densities advance(Densities n, Rates const& k, double seconds, double tolerance) {
    checkInputs(n, k);
    double unused = 0.;
    integrate<false>(n, k, unused, 0., seconds, {}, tolerance);
    return n;
}

ThermalRates thermalRates(Densities const& n, double kelvin, Environment const& field) {
    checkField(field);
    auto const k = rates(kelvin, field.photo);
    checkInputs(n, k);
    return thermal(n, kelvin, k, field);
}

modern::ThermalRates modern::thermalRates(
    Densities const& n, double kelvin, Environment const& field) {
    checkField(field);
    auto const k = shieldedRates(kelvin, n, field);
    checkInputs(n, k);
    return thermal(n, kelvin, k, field);
}

detail::ThermalStep::ThermalStep(double g, double dt, Environment const& radiation, double tol)
  : gamma(g), seconds(dt), tolerance(tol), field(radiation) {
    checkField(field);
    checkInterval(seconds, tolerance);
    if (!(gamma > 1. && std::isfinite(gamma)))
        throw std::invalid_argument("Invalid Abel thermal state");
}

template <class State>
void detail::ThermalStep::advance(State& n, double& internal) const {
#ifndef NDEBUG
    checkInputs(n, {});
    checkField(field);
#endif
    if (!(internal > 0. && std::isfinite(internal) && std::ranges::max(n) > 0.))
        throw std::invalid_argument("Invalid Abel thermal state");
    integrate<true>(n, {}, internal, gamma, seconds, field, tolerance);
}

template void detail::ThermalStep::advance(modern::Densities&, double&) const;

static void advanceCoupled(auto& n, double& internal, double gamma, double seconds,
    Environment const& field, double tolerance) {
    checkInputs(n, {});
    detail::ThermalStep const step(gamma, seconds, field, tolerance);
    auto next = n;
    double energy = internal;
    step.advance(next, energy);
    n = next;
    internal = energy;
}

void advanceThermal(Densities& n, double& internal, double gamma, double seconds,
    Environment const& field, double tolerance) {
    advanceCoupled(n, internal, gamma, seconds, field, tolerance);
}

void modern::advanceThermal(Densities& n, double& internal, double gamma, double seconds,
    Environment const& field, double tolerance) {
    advanceCoupled(n, internal, gamma, seconds, field, tolerance);
}

Network::Network(chemistry::Composition const& composition) {
    constexpr std::array<std::string_view, electron> names{
        "H", "H+", "H-", "H2", "H2+", "He", "He+", "He++"};
    constexpr double amu = PhysicalConstants::atomicMass<double>();    // g, CODATA 2022
    if (composition.size() != names.size()) {
        throw std::invalid_argument("Abel chemistry requires eight transported species");
    }
    for (std::size_t s = 0; s < names.size(); ++s) {
        auto const particle = chemistry::Particle::parse(names[s]);
        for (unsigned char i = 0; i < names.size(); ++i) {
            auto const slot = composition[i];
            if (slot.size() == 1 && slot[0].particle == particle) {
                index_[s] = i;
                mass_[s] = amu * particle.mass();
                break;
            }
        }
        if (mass_[s] == 0.) {
            throw std::invalid_argument(
                "Abel chemistry requires one pure field for each H/He species");
        }
    }
}

Densities Network::densities(std::span<double const> species, std::size_t cell) const {
    std::size_t const cells = species.size() / electron;
    if (species.size() % electron != 0 || cell >= cells) {
        throw std::invalid_argument("Invalid Abel species planes or cell");
    }
    Densities n{};
    for (std::size_t s = 0; s < electron; ++s) {
        n[s] = species[index_[s] * cells + cell] / mass_[s];
    }
    n[electron] = n[Hp] + n[H2p] + n[Hep] + 2. * n[Hepp] - n[Hm];
    if (!std::ranges::all_of(n, valid)) {
        throw std::invalid_argument("Invalid Abel density or negative free electron count");
    }
    return n;
}

void Network::advance(std::span<double> species, std::size_t cell, Rates const& k, double seconds,
    double tolerance) const {
    auto const initial = densities(species, cell);
    auto const final = abel::advance(initial, k, seconds, tolerance);
    std::size_t const cells = species.size() / electron;
    for (std::size_t s = 0; s < electron; ++s) {
        if (final[s] != initial[s]) {
            species[index_[s] * cells + cell] = final[s] * mass_[s];
        }
    }
}

double Network::react(std::span<double, electron> partial, double internal, double gamma,
    double seconds, Environment const& field, double tolerance) const {
    return react(partial, internal, detail::ThermalStep(gamma, seconds, field, tolerance));
}

double Network::react(std::span<double, electron> partial, double internal,
    detail::ThermalStep const& step) const {
    auto const initial = densities(partial, 0);
    auto n = initial;
    double energy = internal;
    step.advance(n, energy);
    for (std::size_t s = 0; s < electron; ++s) {
        if (n[s] != initial[s])
            partial[index_[s]] = n[s] * mass_[s];
    }
    return energy - internal;
}

}    // namespace abel
