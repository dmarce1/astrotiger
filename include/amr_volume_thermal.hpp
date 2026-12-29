// Fixed-density, two-region material shared by the Cartesian Ensman runs.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "thermal_root.hpp"
#include "volume_radiation.hpp"

namespace problems::volume::sphere {

enum class Thermal { none, heating, cooling };

// Same backward Euler thermal solve as the native Cartesian driver.
// E is in radiation units and the conserved combination is heat + ratio E.
inline double thermalEnergy(double before, double& heat, double z, double ratio, double capacity, double aR) {
    double const weight = ratio * z / (1 + z);
    double const t = radiation::thermalRoot((heat + weight * before) / capacity, weight * aR / capacity);
    heat = t * capacity;
    return (before + z * aR * ipow(t, 4)) / (1 + z);
}

struct FixedMaterial {
    struct Medium {
        double density, capacity;
        Opacities opacity;
    };
    struct Emitter {
        int cell;
        double rate, volume;
    };

    std::array<Medium, 2> media;
    double aR;
    std::vector<double> heat, trial;
    std::vector<Emitter> sources;

    FixedMaterial(Setup const& base, std::size_t cells)
      : aR(base.aR), heat(cells), trial(cells) {
        for (int dense : {0, 1}) {
            int const i = dense ? base.width / 2 : 0;
            double const rho = base.initial(i, i, i).rho;
            media[dense] = {rho, rho * base.cv, base.opacity(rho)};
        }
        if (!(media[1].density > media[0].density && media[0].density > 0 &&
                media[1].opacity.chi >= media[0].opacity.chi && media[0].opacity.chi > 0))
            throw std::domain_error("Invalid thermal sphere media");
    }

    // Ghost density is fixed by geometry. Only the region bit is stored there.
    bool initialize(int i, State const& s, double h) {
        bool const dense = s.rho == media[1].density;
        if (s.rho != media[dense].density || !(s.heat > 0 && std::isfinite(s.heat)) ||
            !(s.source >= 0 && std::isfinite(s.source)))
            throw std::domain_error("Invalid thermal sphere initial state");
        if (std::size_t(i) < heat.size()) {
            heat[i] = s.heat;
            if (s.source) sources.push_back({i, s.source, h * h * h});
        }
        return dense;
    }

    long double deposit(auto& u, double dt, double ratio) const {
        long double total = 0;
        for (auto const& src : sources) {
            double const power = dt * src.rate;
            isotropic(u[src.cell], power / ratio);
            total += static_cast<long double>(src.volume) * power;
        }
        return total;
    }

    void apply(int i, bool dense, auto& u, double dt, double ratio) {
        auto const& m = media[dense];
        auto const depth = [&](double chi) {
            double const scale = chi > 1 && dt >= std::numeric_limits<double>::max() / chi ?
                (dt / ratio) * chi : dt * chi / ratio;
            if (!(scale >= 0 && std::isfinite(scale))) throw std::domain_error("Invalid optical depth");
            return scale;
        };
        double const z = depth(m.opacity.kappa);
        double const before = u[0];
        trial[i] = heat[i];
        double const energy = z > 0 ? thermalEnergy(before, trial[i], z, ratio, m.capacity, aR) : before;
        if (!(trial[i] > 0 && std::isfinite(trial[i]))) throw std::domain_error("Invalid sphere heat");
        plane::scatter(u, depth(m.opacity.chi));
        isotropic(u, energy - before);
        u[0] = energy;
    }
};

}    // namespace problems::volume::sphere
