// Thermal reservoirs coupled to a runtime spectrum. Frequencies in h nu / k_B.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include "dust_radiation_pressure.hpp"
#include "planck.hpp"

namespace dust {

class ThermalModel {
    struct Opacity { double absorption, pressure; };
    std::vector<Grain> sizes_;
    std::vector<double> cv_, upper_;
    std::vector<Opacity> opacity_;
    double ratio_, c_, aR_;
    bool active_ = false;

public:
    // Bin-major table. All coefficients within a band are constant.
    ThermalModel(std::span<Grain const> sizes, std::span<double const> cv,
        std::span<double const> upper, std::span<Optics const> optics, double ratio = 1)
      : sizes_(sizes.begin(), sizes.end()), cv_(cv.begin(), cv.end()),
        upper_(upper.begin(), upper.end()), ratio_(ratio) {
        auto const constants = getCodeConstants();
        c_ = constants.c;
        aR_ = constants.aR;
        if (sizes.empty() || sizes.size() != cv.size() || upper.empty() ||
            upper.back() != std::numeric_limits<double>::infinity() ||
            optics.size() / groups() != bins() || optics.size() % groups() ||
            !(aR_ > 0 && std::isfinite(aR_) && c_ > 0 && std::isfinite(c_) &&
                ratio >= 1 && std::isfinite(ratio)))
            throw std::invalid_argument("Invalid dust thermal model dimensions or constants");
        double lower = 0;
        for (double edge : upper) {
            if (!(edge > lower)) throw std::invalid_argument("Unordered thermal group edges");
            lower = edge;
        }
        opacity_.reserve(optics.size());
        for (std::size_t k = 0; k < bins(); ++k) {
            if (!(cv[k] > 0 && std::isfinite(cv[k])))
                throw std::invalid_argument("Invalid grain specific heat");
            auto const column = sizes[k].radius * sizes[k].materialDensity;
            for (auto const &o : optics.subspan(k * groups(), groups())) {
                double const pressure = RadiationPressure::pressureOpacity(sizes[k], o);
                double const absorb = double(.75L * o.absorption / column);
                if (o.absorption && !absorb)
                    throw std::range_error("Unrepresentable dust absorption opacity");
                opacity_.push_back({absorb, pressure});
                active_ |= pressure > 0;
            }
        }
    }

    std::span<Grain const> grains() const { return sizes_; }
    std::span<double const> capacities() const { return cv_; }
    std::size_t bins() const { return cv_.size(); }
    std::size_t groups() const { return upper_.size(); }
    double cv(std::size_t k) const { return cv_.at(k); }
    double upper(std::size_t g) const { return upper_.at(g); }
    double ratio() const { return ratio_; }
    double c() const { return c_; }
    double aR() const { return aR_; }
    bool active() const { return active_; }
    double absorption(std::size_t k, std::size_t g) const {
        return opacity_[k * groups() + g].absorption;
    }
    double pressure(std::size_t k, std::size_t g) const {
        return opacity_[k * groups() + g].pressure;
    }
    double temperature(State const &u, std::size_t k) const {
        validate(u);
        return u.rho ? double(static_cast<long double>(u.thermal) / u.rho / cv(k)) : 0.;
    }
};

// A connected set of overlapping leaves. Arrays are cell-major, with
// consecutive bins or consecutive M1 groups. This is scratch space. Owners
// stage the complete result before publishing either mesh.
class ThermalSystem {
public:
    struct Overlap {
        std::size_t dustCell, lightCell;
        double dustFraction, lightFraction;
    };
    std::vector<State> dust;
    std::vector<RadiationPressure::Light> light;
    std::vector<Overlap> overlaps;

    explicit ThermalSystem(ThermalModel const &model) : m_(model) {}
    void clear() {
        dust.clear();
        light.clear();
        overlaps.clear();
    }
    void solve(double dt);

private:
    struct Set {
        std::size_t pivot;
        long double budget = 0, balance = 0, scale = 0, response = 0;
    };
    ThermalModel const &m_;
    // Reuse workspace between local blocks and HPX donors.
    std::array<std::vector<long double>, 9> fields_;
    std::array<std::vector<long double>, 4> krylov_;
    std::vector<Set> sets_;
    std::vector<std::size_t> labels_;
    std::vector<unsigned char> seen_;
    std::vector<radiation::PlanckBand> bands_;
    std::vector<Vector> kick_;
    std::vector<double> duration_, absorbedWork_;
    void pressure(double dt);
    void heat(double dt);
};

}    // namespace dust
