#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <tuple>
#include <type_traits>

#include "angular_compton.hpp"
#include "constants.hpp"
#include "doppler.hpp"
#include "klein_nishina.hpp"
#include "kompaneets.hpp"
#include "moment_exchange.hpp"
#include "multigroup.hpp"
#include "planck.hpp"
#include "radiation_state.hpp"

namespace radiation {
namespace {

    using namespace moment_detail;

    Vector flux(auto const& u) {
        return {u[1], u[2], u[3]};
    }

    // W in the M1 pressure tensor P = (W-E) I + HH/W.
    double enthalpy(std::array<double, 4> const& u) {
        double const scale = RadiationState<double>::squareScale(u[0]);
        double const e = u[0] * scale;
        double const f2 = sqr(u[1] * scale) + sqr(u[2] * scale) + sqr(u[3] * scale);
        if (!(e >= 0 && f2 <= (1 + 2e-12) * sqr(e))) {
            throw std::domain_error("Invalid M1 group moments");
        }
        return (2 * e + std::sqrt(4 * sqr(e) - 3 * std::min(sqr(e), f2))) / 3 / scale;
    }

    // The finite-band emission term -kappa [nu B_nu] n.beta contributes
    // to odd moments only. Isotropic second and fourth angular integrals give
    // 1/3 and 1/15. The Q traces recover the same correction as H.
    void correctEdges(auto& u, Vector const& b, double weight) {
        for (int d = 0; d < 3; ++d) {
            u[1 + d] -= weight * b[d] / 3;
        }
        if constexpr (std::tuple_size_v<std::remove_reference_t<decltype(u)>> == 16) {
            std::array const trace{3 * b[0], b[1], b[2], b[0], 0., 3 * b[1], b[2]};
            for (int i = 0; i < 7; ++i) {
                u[9 + i] -= weight * trace[i] / 15;
            }
        }
    }

    template <int rank>
    double comovingEnergy(auto const& u, Vector const& b, double b2, double g) {
        if constexpr (rank == 1) {
            double const W = enthalpy(u);
            double const t = W > 0 ? 1 - g / W : 1;
            return u[0] - g - (1 + b2) * t * (g - W * b2);
        } else {
            return (u[0] - 2 * g + dot(b, contract(u, b))) / (1 - b2);
        }
    }

    // Evaluate the continuous collision operator, also used for small implicit
    // increments that would lose precision in the difference of two states.
    template <int rank>
    auto rate(auto const& work, FrequencyGroup group, Vector const& b, double b2, bool slab,
        double power) {
        auto const& u = work.state;
        auto const h = flux(u);
        double const g = dot(b, h), k = group.absorption, w = group.extinction();
        typename MultigroupExchange<rank>::Moments du{};
        if constexpr (rank == 1) {
            double const W = enthalpy(u);
            double const t = W > 0 ? 1 - g / W : 1;
            double const shift = (1 + b2) * t * (g - W * b2);
            du[0] = k * (work.blackbody - u[0] + g + shift) - w * shift + power;
            for (int d = 0; d < 3; ++d) {
                du[1 + d] = w * t * (W * b[d] - h[d]) + du[0] * b[d];
            }
        } else {
            auto const pb = contract(u, b);
            double const shift = ((1 + b2) * g - b2 * u[0] - dot(b, pb)) / (1 - b2);
            double const J = u[0] - g - shift;
            double const A = k * work.blackbody + group.scattering * J + power;
            du[0] = k * (work.blackbody - J) - w * shift + power;
            for (int d = 0; d < 3; ++d) {
                du[1 + d] = A * b[d] - w * (h[d] - pb[d]);
            }
            angularTerms(closeForExchange(u, slab), b, b2,
                [&](int f, double r, double higher) { du[f] = A * r - w * (u[f] - higher); });
        }
        correctEdges(du, b, k * work.edge);
        return du;
    }

    // Eliminate the implicit work term with beta dot Delta H. At fixed angular
    // iterate the local right-hand side is offset + weight B_g(T). The thermal
    // edge correction is lagged. Scattering edges enter the tridiagonal solve.
    template <int rank>
    void coefficients(
        auto& work, Vector const& b, double b2, double k, double w, bool first, auto* transfer) {
        auto const& u = work.state;
        auto const& old = work.initial;
        double const g = dot(b, flux(u));
        double const bdH = g - dot(b, flux(old));
        // Start optically thick absorption with a positive angular split.
        // In scattering-dominated bands switch to the contracted equation
        // once the flux has relaxed, avoiding a slow source iteration.
        if (k == w || (k > 1 && (first || k >= w / 2))) {
            double const s = std::sqrt(b2);
            // Include the isotropic scattering gain implicitly when the new
            // energy is also feeding neighboring bands. Otherwise a nearly
            // empty receiver can export radiation before its gain catches up.
            double const denom = transfer ? 1 + k + w * s : 1 + w * (1 + s);
            if (transfer) {
                transfer->diagonal = denom;
                transfer->projection = 0;
            }
            double scattered = 0;
            if (w > k) {
                double const J = comovingEnergy<rank>(u, b, b2, g);
                scattered = (w - k) * (transfer ? J - u[0] : J);
            }
            work.offset = (old[0] + w * (g + s * u[0]) + scattered) / denom;
            work.weight = k / denom;
        } else if constexpr (rank == 1) {
            double const W = enthalpy(u);
            double const t = W > 0 ? 1 - g / W : 1;
            double const shift = (1 + b2) * t * (g - W * b2);
            double const L = 1 + (1 + b2) * b2;
            work.offset =
                (L * old[0] + (1 + b2) * (bdH + k * work.edge * b2 / 3) + k * (g + shift)) /
                (L + k);
            work.weight = k / (L + k);
            if (transfer) {
                transfer->diagonal = (L + k) / L;
                transfer->projection = std::sqrt(b2) * (1 + b2) / L;
            }
        } else {
            double const shift = 2 * g - dot(b, contract(u, b));
            work.offset = (old[0] + bdH + k * (shift + work.edge * b2 / 3)) / (1 + k);
            work.weight = (1 - b2) * k / (1 + k);
            if (transfer) {
                transfer->diagonal = 1 + k;
                transfer->projection = std::sqrt(b2);
            }
        }
    }

    // With zero material velocity and zero group fluxes the source is
    // isotropic. Normalize the weights first since w * E can overflow
    // at finite equilibrium. For a large step and opacity divide both
    // numerator and denominator by the step as well.
    template <int rank>
    auto stationaryUpdate(auto const& work, FrequencyGroup group, double step, bool slab) {
        if constexpr (rank == 1)
            enthalpy(work.state);
        else
            closeForExchange(work.state, slab);

        auto next = work.initial;
        next[0] = work.weight <= .5 ?
            next[0] + work.weight * (work.blackbody - next[0]) :
            work.offset + work.weight * work.blackbody;
        if constexpr (rank > 1) {
            bool const rescale = step > 1 && group.extinction() > 1;
            double const unit = rescale ? 1 / step : 1;
            double const factor = rescale ? 1 : step;
            double const denom = unit + factor * group.extinction();
            for (std::size_t f = 4; f < next.size(); ++f)
                next[f] = next[f] * unit / denom;
            double const gain = (factor * group.absorption / denom) * work.blackbody +
                (factor * group.scattering / denom) * next[0];
            next[4] += gain / 3;
            next[7] += gain / 3;
        }
        return next;
    }

    template <int rank>
    auto angularUpdate(auto const& work, Vector const& b, double b2, double k, double w, bool slab,
        auto const* transfer, Vector const& axis, double step) {
        auto const& u = work.state;
        auto const& old = work.initial;
        auto const h = flux(u);
        double const g = dot(b, h);
        typename MultigroupExchange<rank>::Moments next;
        next[0] = transfer ? transfer->energy : work.offset + work.weight * work.blackbody;
        // Only the local part of delta E contributes to the original emission.
        double const de = next[0] - old[0] - (transfer ? step * transfer->net[0] : 0);
        // Split out a nonnegative lagged angular weight (|beta| + n.beta) I
        // exactly as in the gray backward Euler iteration.
        double const s = std::sqrt(b2);
        double const denom = 1 + w * (1 + s);
        // When the contracted energy falls abruptly, lag the angular
        // shape at the smaller energy. Otherwise a large old pressure
        // can put the next flux outside its cone. At convergence scale=1.
        double const scale = k != w && next[0] < u[0] ? next[0] / u[0] : 1;
        double const emission = k == w ?
            k * work.blackbody :
            de + w * (next[0] - scale * g + s * (next[0] - scale * u[0]));
        auto const pb = [&] {
            if constexpr (rank == 1) {
                double const W = enthalpy(u);
                double const r = W > 0 ? g / W : 0;
                Vector result;
                for (int d = 0; d < 3; ++d) {
                    result[d] = (W - u[0]) * b[d] + r * h[d];
                }
                return result;
            } else {
                return contract(u, b);
            }
        }();
        for (int d = 0; d < 3; ++d) {
            next[1 + d] = (old[1 + d] + emission * b[d] + w * scale * (pb[d] + s * h[d])) / denom;
        }
        if constexpr (rank > 1) {
            angularTerms(closeForExchange(u, slab), b, b2, [&](int f, double r, double higher) {
                next[f] = (old[f] + emission * r + w * scale * (higher + s * u[f])) / denom;
            });
        }
        correctEdges(next, b, k * work.edge / denom);
        if (transfer) {
            doppler::addAngular<rank>(next, transfer->net, axis, step / denom);
        }
        return next;
    }

}    // namespace

template <int rank>
MultigroupExchange<rank>::MultigroupExchange(
    std::span<FrequencyGroup const> groups, Redistribution redistribution, Compton mode,
    PairModel const& model)
  : model_(model)
  , doppler_(redistribution == Redistribution::doppler)
  , groups_(groups.begin(), groups.end())
  , work_(groups.size()) {
    model_.leptonOrder = rank;
    if (rank == 4 && mode != Compton::full) {
        throw std::invalid_argument("Grouped M4 requires full relativistic collisions");
    }
    if ((model.cutoff != 0 && !(model.cutoff >= 1.e-6 && model.cutoff < 2. / 3)) ||
        ((model.positronium || !model.gammas.empty() || model.cutoff != 0) &&
            mode != Compton::full)) {
        throw std::invalid_argument("Pair spectra require full Comptonization and a valid cutoff");
    }
    if (!(model.leptonScattering >= 0 && std::isfinite(model.leptonScattering)) ||
        (!model.leptonTransport && model.leptonScattering != 0) ||
        (model.leptonTransport && (model.gammas.empty() ||
            (model.inverseThreePhoton && !model.anisotropicLeptons)))) {
        throw std::invalid_argument("Lepton transport requires kinetic bins and directional inverse rates");
    }
    if (model.higherPositronium && !model.excitedPositronium) {
        throw std::invalid_argument("The n=3 cascade requires excited positronium");
    }
    if (model.anisotropicLeptons && (!model.anisotropicThreePhoton || model.gammas.empty())) {
        throw std::invalid_argument("Directional leptons require kinetic directional absorption");
    }
    if ((model.excitedPositronium || model.photoionization || model.relativisticPositronium) &&
        !model.positronium) {
        throw std::invalid_argument("Positronium processes require bound populations");
    }
    if (model.anisotropicThreePhoton && !model.inverseThreePhoton) {
        throw std::invalid_argument("Directional three-photon absorption requires inverse rates");
    }
    if (model.cooling && model.gammas.empty()) {
        throw std::invalid_argument("Nonthermal Compton scattering requires pair gamma bins");
    }
    if (model.inverseThreePhoton && model.cutoff == 0) {
        throw std::invalid_argument("Inverse three-photon absorption requires a resolved cutoff");
    }
    if (!model.gammas.empty()) {
        if (model.gammas.size() < 2 || model.gammas.front() != 1.) {
            throw std::invalid_argument("Pair gamma nodes must start at one and span two or more bins");
        }
        double previous = 0;
        for (double value : model.gammas) {
            if (!(value > previous && std::isfinite(value))) {
                throw std::invalid_argument("Expected increasing finite pair Lorentz factors");
            }
            previous = value;
        }
    }
    bool const compton = mode != Compton::none;
    double lower = 0;
    for (auto const& g : groups_) {
        if (!(g.upper > lower && g.absorption >= 0 && g.scattering >= 0 &&
                g.absorption <= std::numeric_limits<double>::max() - g.scattering)) {
            throw std::invalid_argument(
                "Expected increasing group edges and finite nonnegative opacities");
        }
        lower = g.upper;
    }
    if (mode != Compton::full && (doppler_ || compton) && groups.size() > 1 &&
        std::any_of(groups.begin(), groups.end(), [](auto const& g) { return g.scattering > 0; })) {
        transfer_.resize(groups.size());
    }
    if (!std::isinf(lower)) {
        throw std::invalid_argument("The final group must extend to infinity");
    }
    if (compton) {
        // Bound-state decay and lepton transport remain active even at zero photon opacity.
        if (groups.size() < 2 ||
            (groups[0].scattering == 0 && !model.positronium && !model.leptonTransport)) {
            throw std::invalid_argument(
                "Comptonization requires multiple bands and Thomson scattering");
        }
        if (mode == Compton::full || mode == Compton::relativistic) {
            auto const n = groups.size();
            auto const stride = n + model.counts();
            if (stride > kernel_.matrix.max_size() / stride) {
                throw std::length_error("Too many groups for relativistic Comptonization");
            }
            if (mode == Compton::full) {
                angular_.resize(1);
            } else {
                kernel_.matrix.resize(n * n);
            }
            kernel_.bins.resize(n);
            kernel_.low.resize(n * n);
            kernel_.high.resize(n * n);
        }
        thermal_.resize(groups.size());
        lower = 0;
        double width = 0;
        for (std::size_t g = 0; g < groups.size(); ++g) {
            if (mode == Compton::full || mode == Compton::relativistic) {
                kernel_.bins[g].transport = groups[g].scattering;
            }
            if (groups[g].scattering != groups[0].scattering) {
                throw std::invalid_argument(
                    "Comptonization requires frequency-independent scattering");
            }
            // Close the open tail with the preceding finite width. Keep the
            // photon energies fixed when the material temperature changes.
            if (std::isfinite(groups[g].upper)) {
                width = groups[g].upper - lower;
            }
            double const photon = lower + width / 2;
            if (!(photon > lower && photon < groups[g].upper)) {
                throw std::invalid_argument("Compton group has no representable midpoint");
            }
            thermal_[g].photon = photon;
            lower = groups[g].upper;
        }
    }
}

template <int rank>
void MultigroupExchange<rank>::updateTransport(
    double temperature, double pairs, std::span<double const> kinetic,
    std::span<double const> atoms) {
    if (atoms.size() != ionizingBins()) {
        throw std::invalid_argument("Expected mean bound populations for transport");
    }
    if (kinetic.size() != (model_.cooling ? model_.gammas.size() : 0)) {
        throw std::invalid_argument("Expected mean free lepton abundances for transport");
    }
    if (!relativistic() || groups_[0].scattering == 0) {
        return;
    }
    double const rest = kompaneets::electronTemperature(getCodeConstants());
    double const f = kn::interpolate(kernel_, groups_, thermal_, temperature, rest);
    auto const n = groups_.size();
    if (!kinetic.empty() && kernel_.shell.empty()) {
        kernel_.shell.resize(n * kinetic.size());
        for (std::size_t k = 0; k < kinetic.size(); ++k) {
            for (std::size_t i = 0; i < n; ++i) {
                kernel_.shell[k * n + i] = 2 * groups_[i].scattering *
                    angular::pairs::shellOpacity(model_.gammas[k], thermal_[i].photon / rest);
            }
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        double total = 0;
        for (std::size_t j = i * n; j < (i + 1) * n; ++j) {
            total += std::lerp(kernel_.low[j], kernel_.high[j], f);
        }
        total *= 1 + 2 * pairs;
        for (std::size_t k = 0; k < kinetic.size(); ++k) {
            total += kinetic[k] * kernel_.shell[k * n + i];
        }
        for (std::size_t k = 0; k < atoms.size(); ++k) {
            using namespace angular::pairs::ps;
            if (atoms[k] != 0) {
                total += groups_[i].scattering * atoms[k] *
                    photoCrossSection(channel(k, model_.relativisticPositronium), thermal_[i].photon / rest);
            }
        }
        kernel_.bins[i].transport = total;
    }
}

MultigroupStage::MultigroupStage(double weight, double index, double lightRatio)
  : mu(weight), gamma(index), ratio(lightRatio) {
    if (!(mu > 0 && gamma > 1 && ratio >= 1 && std::isfinite(mu) && std::isfinite(gamma) &&
            std::isfinite(ratio))) {
        throw std::invalid_argument("Invalid multigroup exchange parameters");
    }
}

MultigroupStep::MultigroupStep(double density, double step, MultigroupStage const& stage)
  : rho(density), mu(stage.mu), gamma(stage.gamma), dt(step), ratio(stage.ratio) {
    if (!(rho > 0 && dt >= 0 && std::isfinite(rho) && std::isfinite(dt))) {
        throw std::invalid_argument("Invalid multigroup exchange parameters");
    }
}

MultigroupStep::MultigroupStep(double density, double weight, double index, double step, double lightRatio)
  : MultigroupStep(density, step, MultigroupStage(weight, index, lightRatio)) {}

template <int rank>
int MultigroupExchange<rank>::exchange(std::span<Moments> state, Gas const& gas,
    MultigroupStep const& step, bool slab, Gas* updated, std::span<double> pairs) {
    if ((!pairs.empty() && !full()) ||
        (pairs.empty() ? model_.positronium || !model_.gammas.empty() || model_.cutoff != 0 :
                         pairs.size() != model_.bins()) ||
        (!pairs.empty() && !leptons::admissible(pairs, model_, slab))) {
        throw std::invalid_argument("Expected nonnegative pair abundances matching the pair model");
    }
    return exchangeValidatedPairs(state, gas, step, slab, updated, pairs);
}

template <int rank>
int MultigroupExchange<rank>::exchangeValidatedPairs(std::span<Moments> state, Gas const& gas,
    MultigroupStep const& step, bool slab, Gas* updated, std::span<double> pairs) {
    auto const& [rho, mu, gamma, dt, ratio] = step;
#ifndef NDEBUG
    MultigroupStep(rho, mu, gamma, dt, ratio);
#endif
    if (state.size() != groups_.size()) {
        throw std::invalid_argument("Invalid multigroup exchange parameters");
    }
    if (updated && dt == 0) {
        return 0;
    }

    if (full()) {
        return angular::exchange<rank>(state, gas, rho, mu, gamma, dt, ratio, slab, updated,
            groups_, thermal_, work_, kernel_.matrix, angular_.front(), pairs, model_);
    }
    if constexpr (rank <= 3) {
        return lowSpeed(state, gas, rho, mu, gamma, dt, ratio, slab, updated);
    }
    throw std::logic_error("Grouped M4 requires full Comptonization");
}

template <int rank>
int MultigroupExchange<rank>::exchangeSeparate(std::span<Moments> state, Gas const &gas,
    MultigroupStep const &step, bool slab, Gas *updated, std::span<double> electrons,
    std::span<double> positrons) {
    if (!full() || !model_.leptonTransport || model_.positronium || model_.cutoff != 0) {
        throw std::invalid_argument("Separate charges require two-photon kinetic transport");
    }
    auto const stride = groups_.size() + 2 * model_.freeBins();
    if (stride > kernel_.matrix.max_size() / stride) {
        throw std::length_error("Too many groups for separate lepton exchange");
    }
    // A transverse kinetic current can cancel the background momentum
    // in the totals. Slab closure requires axial symmetry of each shell.
    if (slab && electrons.size() == model_.bins() && positrons.size() == model_.bins()) {
        for (auto species : {electrons, positrons}) {
            for (std::size_t k = 1; k < model_.freeBins() && slab; ++k) {
                Moments u;
                for (std::size_t f = 0; f < u.size(); ++f) {
                    u[f] = species[model_.index(k, f)];
                }
                slab = angular::axial(u);
            }
        }
    }
    auto const less = std::less<double const *>{};
    if (state.size() != groups_.size() || !leptons::admissible(electrons, model_, slab) ||
        !leptons::admissible(positrons, model_, slab) ||
        (less(electrons.data(), positrons.data() + positrons.size()) &&
            less(positrons.data(), electrons.data() + electrons.size()))) {
        throw std::invalid_argument("Expected disjoint, admissible electron and positron states");
    }
    auto const &[rho, mu, gamma, dt, ratio] = step;
    if (updated && dt == 0) {
        return 0;
    }
    return angular::exchange<rank, true>(state, gas, rho, mu, gamma, dt, ratio, slab, updated,
        groups_, thermal_, work_, kernel_.matrix, angular_.front(), electrons, model_, positrons);
}

template <int rank>
int MultigroupExchange<rank>::lowSpeed(std::span<Moments> state, Gas const& gas, double rho,
    double mu, double gamma, double dt, double ratio, bool slab, Gas* updated) requires (rank <= 3) {
    using namespace moment_detail;
    auto const c = getCodeConstants();
    double const gasUnit = rho * sqr(c.c), radUnit = gasUnit / ratio;
    // The temperature factor need not fit by itself when the specific
    // heat has the reciprocal scale. Preserve the usual rounding otherwise.
    bool const wide = mu < 0x1p-500 || mu > 0x1p500 || gamma > 0x1p300 ||
        c.amu < 0x1p-450 || c.amu > 0x1p200;
    long double const tempFactor = wide ?
        (gamma - 1) * static_cast<long double>(mu) * c.amu / c.kB * sqr(c.c) :
        (gamma - 1) * mu * c.amu / c.kB * sqr(c.c);
    auto const temperatureAt = [&](double h) {
        return wide ? double(tempFactor * h) : double(tempFactor) * h;
    };
    double const cdt = dt * c.c / ratio;
    Vector const b0{gas[0] / (rho * c.c), gas[1] / (rho * c.c), gas[2] / (rho * c.c)};
    double const heat0 = gas[3] / gasUnit - 0.5 * dot(b0, b0);
    if (!(heat0 > 0 && std::isfinite(heat0) && dot(b0, b0) < 1)) {
        throw std::domain_error("Invalid initial material in multigroup exchange");
    }

    bool const compton = !thermal_.empty();
    bool const relativistic = !kernel_.bins.empty();
    auto const effectiveGroup = [&](std::size_t g) {
        auto group = groups_[g];
        if (relativistic) {
            group.scattering = kernel_.bins[g].scattering;
        }
        return group;
    };
    double const rest = compton ? kompaneets::electronTemperature(c) : 0;
    if (compton && !relativistic && (temperatureAt(heat0) >= rest || thermal_.back().photon >= rest)) {
        throw std::domain_error(
            "Kompaneets scattering requires nonrelativistic temperatures and photon energies");
    }
    bool absorbing = false;
    bool stationary = !compton && b0 == Vector{};
    for (std::size_t g = 0; g < state.size(); ++g) {
        auto& p = work_[g];
        normalize(p.initial, state[g], radUnit);
        if (stationary && flux(p.initial) != Vector{})
            stationary = false;
        p.state = p.initial;
        p.blackbody = p.edge = 0;
        absorbing |= groups_[g].absorption > 0;
    }

    // With fixed lab edges, T dB_g/dT = 4 B_g - [nu B_nu]_g.
    // Store both terms at the trial temperature for the angular update.
    auto const temperatureSolve = [&](double total, double guess, bool moving) {
        if (!(total > 0 && std::isfinite(total))) {
            throw std::domain_error("Nonpositive multigroup heat budget");
        }
        if (!absorbing) {
            return total;
        }
        // A hot trial can overflow B or dB/dh even when the solution is
        // finite. Keep such trials in extended range until the Newton step.
        auto const correction = [&](auto h) {
            using T = decltype(h);
            T const temperature = T(tempFactor) * h;
            T const blackbody = T(c.aR) / radUnit * temperature * temperature *
                temperature * temperature;
            T residual = h - total, slope = 1;
            PlanckBandSweep bands;
            double lower = 0;
            bool fits = true;
            for (std::size_t g = 0; g < state.size(); ++g) {
                auto& p = work_[g];
                double const upper = groups_[g].upper / temperature;
                if (groups_[g].absorption > 0) {
                    double const width = groups_[g].upper - (g ? groups_[g - 1].upper : 0.);
                    auto const band = bands.integrate(lower, upper, width, temperature);
                    T const energy = blackbody * band.fraction;
                    T const edge = blackbody * (4 * band.fraction - band.derivative);
                    if constexpr (std::is_same_v<T, long double>) {
                        constexpr double limit = std::numeric_limits<double>::max();
                        fits &= energy <= limit && std::abs(edge) <= limit;
                    }
                    if (fits) {
                        p.blackbody = energy;
                        p.edge = edge;
                    }
                    double const weight = moving ? transfer_[g].response * p.weight : p.weight;
                    residual += weight * energy;
                    slope += weight * blackbody * band.derivative / h;
                }
                lower = upper;
            }
            T const step = residual / slope;
            if (!fits && std::abs(step) <= 4e-15 * h)
                throw std::overflow_error("Unrepresentable multigroup emission");
            return static_cast<double>(step);
        };
        double lo = 0, hi = total;
        double heat = std::min(guess, total);
        // On the ordinary path T^4 contributes at most 800 exponent
        // bits, the normalization and inverse heat at most 100 each.
        bool const ordinary = !wide && total <= 0x1p100 && tempFactor <= 0x1p100 &&
            c.aR * 0x1p-100 <= radUnit && c.aR >= std::numeric_limits<double>::min() * radUnit;
        for (int it = 0; it < 96; ++it) {
            double const step = ordinary && heat >= 0x1p-100 ?
                correction(heat) : correction(static_cast<long double>(heat));
            if (std::abs(step) <= 4e-15 * heat)
                return heat;
            (step > 0 ? hi : lo) = heat;
            // In the radiation-dominated limit Newton can remove only
            // a quarter of the heat per iteration. Bisect the ordered
            // positive doubles for the last 64 steps, including exponents.
            if (it >= 31) {
                auto const low = std::bit_cast<std::uint64_t>(lo);
                auto const high = std::bit_cast<std::uint64_t>(hi);
                if (high - low <= 1)
                    break;
                heat = std::bit_cast<double>(std::midpoint(low, high));
                continue;
            }
            double const trial = heat - step;
            // With negligible emission, the Newton step can land exactly
            // on the available energy. Evaluate it before bisecting.
            bool const atBudget = stationary && trial == total && hi == total && heat < hi;
            heat = (lo < trial && trial < hi) || atBudget ? trial : lo + 0.5 * (hi - lo);
        }
        throw std::runtime_error("Multigroup temperature solve failed to converge");
    };

    double heat = heat0;
    Vector dh{};
    // A narrow, optically thick band can retain very little of its scattered
    // gain. Allow additional iterations for the coupled angular shapes.
    int const maxIterations = transfer_.empty() ? 96 : 256;
    for (int iteration = 0; iteration < maxIterations; ++iteration) {
        Vector const b{b0[0] - dh[0], b0[1] - dh[1], b0[2] - dh[2]};
        double const b2 = dot(b, b);
        if (!(b2 < 1)) {
            throw std::domain_error("Superluminal material in multigroup exchange");
        }
        double const lorentz = rank == 1 ? 1 + 0.5 * b2 : 1 / std::sqrt(1 - b2);
        double const step = cdt * lorentz;
        // In units of rho c² and rho c²/R the conservation laws give
        // beta = beta_0 - sum Delta H_g and e = available - sum Delta E_g.
        double const available = heat0 + dot(b, dh) + 0.5 * dot(dh, dh);
        bool const moving = doppler_ && !transfer_.empty() && b2 > 0;
        bool const coupled = moving || compton;
        double const speed = std::sqrt(b2);
        Vector const axis = moving ? Vector{b[0] / speed, b[1] / speed, b[2] / speed} : Vector{};
        double total = available;
        if (relativistic) {
            // The available isotropic scattering gain is sigma J. Use the
            // same comoving energy J in the redistribution kernel. Lag J/E
            // with the angular shape, leaving the donor energy implicit.
            for (std::size_t g = 0; g < state.size(); ++g) {
                auto const& u = work_[g].state;
                kernel_.bins[g].frame = b2 > 0 && u[0] > 0 ?
                    comovingEnergy<rank>(u, b, b2, dot(b, flux(u))) / u[0] : 1;
            }
        }
        auto const assemble = [&](double trial) {
            double lower = 0;
            for (std::size_t g = 0; g < state.size(); ++g) {
                auto& p = work_[g];
                auto const group = effectiveGroup(g);
                if (stationary) {
                    // Without recoil, coherent scattering cancels from the
                    // energy equation. Use the absorbed fraction directly,
                    // even when 1 + k rounds to one.
                    if (step > 1 && group.absorption > 1) {
                        double const denom = 1 / step + group.absorption;
                        p.weight = group.absorption / denom;
                        p.offset = p.initial[0] / step / denom;
                    } else {
                        double const k = step * group.absorption;
                        p.weight = k / (1 + k);
                        p.offset = p.initial[0] / (1 + k);
                    }
                    total += p.weight * p.initial[0];
                    continue;
                }
                coefficients<rank>(p, b, b2, step * group.absorption, step * group.extinction(),
                    iteration == 0, coupled ? &transfer_[g] : nullptr);
                if (!moving) {
                    if (compton) {
                        transfer_[g].up = transfer_[g].down = {};
                    } else {
                        total += p.initial[0] - p.offset;
                    }
                    continue;
                }
                // Freeze the donor angular shape and normalized spectral traces
                // for this iteration, but solve for all donor energies implicitly.
                auto const& u = p.state;
                double const pressure = [&] {
                    if constexpr (rank == 1) {
                        double const w = enthalpy(u);
                        return w > 0 ? w - u[0] + dot(axis, flux(u)) * (dot(axis, flux(u)) / w) : 0.;
                    } else {
                        return dot(axis, contract(u, axis));
                    }
                }();
                double const upper = group.upper / temperatureAt(trial);
                // Only a same-bin event remains available for a separate
                // coherent Doppler shift after thermal redistribution.
                double const coherent = relativistic ?
                    std::max(0., group.scattering - kernel_.bins[g].loss) : group.scattering;
                doppler::outgoing<rank>(
                    transfer_[g], u, axis, speed, lower, upper, coherent, pressure);
                lower = upper;
            }
        };
        if (!relativistic) {
            assemble(heat);
        }
        if (compton) {
            auto const update = [&](double trial) {
                double const temperature = temperatureAt(trial);
                double const blackbody = weightedFourth(c.aR / radUnit, temperature);
                if (relativistic) {
                    kn::rates(kernel_, groups_, thermal_, work_, temperature, blackbody, rest);
                    assemble(trial);
                    if (step > 0) {
                        kn::solve(kernel_, thermal_, transfer_, work_, step, speed);
                    }
                } else {
                    kompaneets::rates(thermal_, groups_, work_, temperature, blackbody,
                        groups_[0].scattering / rest);
                    if (step > 0) {
                        kompaneets::solve(thermal_, transfer_, work_, step, speed);
                    }
                }
                if (step == 0) {
                    for (std::size_t g = 0; g < state.size(); ++g) {
                        transfer_[g].energy = work_[g].state[0];
                    }
                }
            };
            heat = kompaneets::temperatureSolve(transfer_, work_, step, available, heat, update);
            doppler::differences(transfer_);
        } else if (moving) {
            doppler::factor(transfer_, step);
            for (std::size_t g = 0; g < state.size(); ++g) {
                total += work_[g].initial[0] - transfer_[g].response * work_[g].offset;
            }
        }
        bool provisional = false;
        if (!compton) {
            if (moving && !absorbing) {
                // Coherent scattering has sum dE = beta . sum dH (with
                // a small M1 correction). Cancel that work analytically
                // so lagged flux in a transparent receiver cannot consume
                // the heat of a cold gas before momentum has converged.
                heat = heat0 + 0.5 * dot(dh, dh);
                if constexpr (rank == 1) {
                    heat += dot(b, dh) * sqr(b2) / (1 + b2 + sqr(b2));
                }
            } else if (iteration == 0 && absorbing && b2 > 0 && total <= 0 && std::isfinite(total)) {
                // Drag can give radiation more than the initial heat before
                // dh accounts for the lost kinetic energy. Use the zero
                // emission initialized above for a momentum predictor only.
                provisional = true;
            } else {
                heat = temperatureSolve(total, heat, moving);
            }
            if (moving) {
                doppler::solve(transfer_, work_);
            }
        }

        Vector nextDh{};
        double nextDe = 0;
        double activeEnergy = 0;
        bool converged = !provisional;
        if (dt > 0) {
            for (std::size_t g = 0; g < state.size(); ++g) {
                auto& p = work_[g];
                auto const group = effectiveGroup(g);
                if (!moving && group.extinction() == 0) {
                    continue;
                }
                auto const next = stationary ? stationaryUpdate<rank>(p, group, step, slab) :
                    angularUpdate<rank>(p, b, b2, step * group.absorption,
                        step * group.extinction(), slab, coupled ? &transfer_[g] : nullptr, axis, step);
                converged &= compareMoments(next, p.state, iteration == 0).within;
                activeEnergy += next[0];
                nextDe += next[0] - p.initial[0];
                for (int d = 0; d < 3; ++d) {
                    nextDh[d] += next[1 + d] - p.initial[1 + d];
                }
                p.state = next;
            }
            // Compare against the actual candidate, including its kinetic
            // energy change. The temperature root and rounded changes
            // can differ at the energy scale used by compareMoments.
            double const finalHeat = heat0 + dot(b0, nextDh) - 0.5 * dot(nextDh, nextDh) - nextDe;
            if (iteration == 0 && converged && (stationary ? heat == heat0 :
                    std::abs(heat0 - heat) <= 1e-10 * heat) &&
                std::abs(finalHeat - heat) > 1e-10 * heat) {
                for (auto& p : work_) {
                    p.state = p.initial;
                }
                nextDh = {};
                nextDe = 0;
            } else if (!converged || (!stationary && !(finalHeat > 0 &&
                           std::abs(finalHeat - heat) <= 1e-10 * heat + 2e-14 * activeEnergy))) {
                dh = nextDh;
                continue;
            }
        }

        if (compton && !updated) {
            if (relativistic) {
                // Elimination overwrites the matrix. Use the converged
                // spectrum for the stimulated term in instantaneous rates.
                if (step > 0) {
                    double const temperature = temperatureAt(heat);
                    kn::rates(kernel_, groups_, thermal_, work_, temperature,
                        weightedFourth(c.aR / radUnit, temperature), rest);
                }
                kn::powers(kernel_, thermal_, work_);
            } else {
                kompaneets::powers(thermal_, transfer_);
            }
        }
        if (compton && !relativistic && temperatureAt(heat) >= rest) {
            throw std::domain_error("Thermal Comptonization reached relativistic temperature");
        }

        // Finish every angular inversion before committing any group. For
        // stiff diagonals take rates from the stage equation to avoid
        // multiplying a small residual by an arbitrarily large optical depth.
        for (std::size_t g = 0; g < state.size(); ++g) {
            auto& p = work_[g];
            auto const group = effectiveGroup(g);
            if (!moving && group.extinction() == 0) {
                if (!updated) {
                    p.state.fill(0);
                }
                continue;
            }
            // In narrow bands frequency diffusion can be much stiffer
            // than angular scattering. Avoid differencing large face rates.
            double const thermalLoss = compton && !relativistic ?
                thermal_[g].photon * (thermal_[g].up + thermal_[g].down) : 0;
            double const loss = group.extinction() + thermalLoss;
            if (!updated && (step <= 1 || loss <= 1) && step * loss <= 1) {
                p.state = rate<rank>(p, group, b, b2, slab, compton ? thermal_[g].power : 0);
                if (moving) {
                    p.state[0] += transfer_[g].net[0];
                    doppler::addAngular<rank>(p.state, transfer_[g].net, axis, 1);
                }
                for (auto& value : p.state) {
                    value *= radUnit * lorentz * (c.c / ratio);
                }
            } else {
                if constexpr (rank == 1) {
                    enthalpy(p.state);
                } else {
                    closeForExchange(p.state, slab);
                }
                finishExchange(p.state, state[g], p.initial, p.state, radUnit, dt, !updated);
                // Round small changes in stored units. Normalizing and then
                // converting the entire group can change the last bit twice.
                if (stationary && updated && heat != heat0 && p.weight <= .5)
                    p.state[0] = state[g][0] + radUnit * (p.weight * (p.blackbody - p.initial[0]));
            }
        }
        for (std::size_t g = 0; g < state.size(); ++g) {
            if (!updated || moving || groups_[g].extinction() != 0) {
                state[g] = work_[g].state;
            }
        }
        if (updated) {
            for (int d = 0; d < 3; ++d) {
                (*updated)[d] -= rho * c.c * nextDh[d];
            }
            // At rest the temperature solve already enforces energy balance.
            // Differencing rounded group energies can lose the entire change.
            if (stationary) {
                if (heat != heat0)
                    (*updated)[3] = gasUnit * heat;
            } else {
                (*updated)[3] -= gasUnit * nextDe;
            }
        }
        return dt == 0 ? 0 : iteration + 1;
    }
    throw std::runtime_error("Multigroup angular exchange failed to converge");
}

template class MultigroupExchange<1>;
template class MultigroupExchange<2>;
template class MultigroupExchange<3>;
template class MultigroupExchange<4>;

}    // namespace radiation
