// Project the transported partial densities to ion and electron numbers.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <span>
#include <type_traits>
#include <vector>

#include "options.hpp"

namespace stellar_eos {

template <typename T = double>
chemistry::Plasma<T> fixedPlasma() {
    auto const& h = getOptions().hydro;
    return {T(h.abar), T(h.zbar)};
}

// Own a single buffer per quadrature pack, only for local Saha. The
// element lists are contiguous in point, SIMD lane, then element order.
template <typename V, std::size_t Q>
struct PlasmaSamples {
    struct Means {
        V abar, zbar;
    };
    std::array<Means, Q> means;
    std::vector<chemistry::IonAbundance> elements;

    // These views borrow the batch's storage. Require a named owner.
    chemistry::Plasma<V> operator[](std::size_t q) const & {
        auto const width = elements.size() / Q;
        return {means[q].abar, means[q].zbar, std::span(elements).subspan(q * width, width)};
    }
    chemistry::Plasma<V> operator[](std::size_t) const && = delete;

    // An AMR mortar packs consecutive scalar face nodes into one SIMD solve.
    template <typename T>
    chemistry::Plasma<T> pack(std::size_t q) const & requires(std::is_same_v<V, double>) {
        if constexpr (std::experimental::is_simd_v<T>) {
            auto const width = elements.size() / Q;
            return {T([&](auto lane) { return means[q + lane].abar; }),
                T([&](auto lane) { return means[q + lane].zbar; }),
                std::span(elements).subspan(q * width, T::size() * width)};
        } else {
            return (*this)[q];
        }
    }
    template <typename T>
    chemistry::Plasma<T> pack(std::size_t) const && = delete;
};

// Sample a species once for the entire quadrature rule. No additional
// transported fields or halo data are needed for the ionization solve.
template <typename V, std::size_t Q>
auto projectPlasma(auto const& sample) {
    PlasmaSamples<V, Q> result;
    auto const& h = getOptions().hydro;
    if (!h.localPlasma()) {
        result.means.fill({V(h.abar), V(h.zbar)});
        return result;
    }
    auto const& c = h.composition;
    if (c.size() == 1 && !h.localSaha) {
        auto const& w = c.abundances(0);
        result.means.fill({V(1 / w.nuclei), V(w.protons / w.nuclei)});
        return result;
    }

    constexpr auto lanes = [] {
        if constexpr (std::experimental::is_simd_v<V>)
            return V::size();
        else
            return std::size_t(1);
    }();
    auto const lane = [](V const& x, std::size_t i) {
        if constexpr (std::experimental::is_simd_v<V>)
            return x[i];
        else
            return x;
    };
    auto const& map = h.sahaProjection;
    auto const count = h.localSaha ? map.charges.size() : 0;
    if (count)
        result.elements.resize(Q * lanes * count);
    std::array<V, Q> mass{}, ions{}, protons{};
    auto const accumulate = [&](std::array<V, Q> const* scale) {
        using std::fma;    // Same reduction order for scalar and SIMD samples.
        std::size_t next = 0;
        for (std::size_t s = 0; s < c.size(); ++s) {
            auto const& w = c.abundances(s);
            std::array<V, Q> values;
            // HPX omits a sole species, whose fraction is exactly one.
            if (c.size() == 1)
                values.fill(V(1));
            else
                values = sample(s);
            for (std::size_t q = 0; q < Q; ++q) {
                // Clip rejected predictor overshoots in the EOS sample only.
                auto& x = values[q];
                std::experimental::where(x < 0, x) = V(0);
                if (scale)
                    x *= (*scale)[q];
                mass[q] += x;
                ions[q] = fma(x, V(w.nuclei), ions[q]);
                protons[q] = fma(x, V(w.protons), protons[q]);
            }
            if (!count)
                continue;
            while (next < map.weights.size() && map.weights[next].species == s) {
                auto const& a = map.weights[next++];
                auto const charge = map.charges[a.element];
                bool const deuterium = a.element == map.deuterium;
                for (std::size_t q = 0; q < Q; ++q) {
                    for (std::size_t i = 0; i < lanes; ++i) {
                        auto& element = result.elements[(q * lanes + i) * count + a.element];
                        element.charge = charge;
                        element.deuterium = deuterium;
                        element.number = std::fma(lane(values[q], i), a.number, element.number);
                    }
                }
            }
        }
    };
    accumulate(nullptr);
    // Rare underflow case. Rerun with a common power-of-two factor in
    // affected lanes so even subnormal partial densities retain their ratios.
    constexpr double tiny = 65536 * std::numeric_limits<double>::min();
    if (std::ranges::any_of(mass, [&](auto const& x) {
            return std::experimental::any_of(x > 0 && x < tiny);
        })) {
        std::array<V, Q> scale;
        scale.fill(V(1));
        for (std::size_t q = 0; q < Q; ++q)
            std::experimental::where(mass[q] < tiny, scale[q]) = V(0x1p64);
        mass.fill(V(0));
        ions.fill(V(0));
        protons.fill(V(0));
        for (auto& e : result.elements)
            e.number = 0;
        accumulate(&scale);
    }
    for (std::size_t q = 0; q < Q; ++q) {
        // A zero composition fails the usual Helmholtz admissibility test.
        V divisor = ions[q];
        std::experimental::where(!(divisor > 0), divisor) = V(1);
        result.means[q] = {mass[q] / divisor, protons[q] / divisor};
        if (count) {
            for (std::size_t i = 0; i < lanes; ++i) {
                double const total = lane(mass[q], i);
                if (total > 0)
                    for (std::size_t j = 0; j < count; ++j)
                        result.elements[(q * lanes + i) * count + j].number /= total;
            }
        }
    }
    return result;
}

}    // namespace stellar_eos
