// Thermal reservoirs coupled to a runtime spectrum. Frequencies in h nu / k_B.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include "amr_dust_order.hpp"
#include "dust_material.hpp"
#include "planck.hpp"

namespace dust {

class ThermalModel {
public:
    struct Band {
        double absorption, pressure;
        long double derivative;    // d kappa_abs / dT
    };

private:
    struct Opacity { double absorption, pressure; };
    grain_order::Materials order_;
    std::vector<Grain> sizes_;
    std::vector<double> cv_, upper_;
    std::vector<HeatCapacity> laws_;
    std::vector<Opacity> opacity_;
    std::vector<std::vector<Optics>> tables_;
    double ratio_, c_, aR_;
    bool active_ = false, varying_ = false, variableHeat_ = false;

    ThermalModel(std::span<Grain const> sizes, std::span<double const> upper, double ratio)
      : sizes_(sizes.begin(), sizes.end()), upper_(upper.begin(), upper.end()), ratio_(ratio) {
        auto const constants = getCodeConstants();
        c_ = constants.c;
        aR_ = constants.aR;
        if (sizes.empty() || upper.empty() ||
            upper.back() != std::numeric_limits<double>::infinity() ||
            sizes.size() > opacity_.max_size() / groups() ||
            !(aR_ > 0 && std::isfinite(aR_) && c_ > 0 && std::isfinite(c_) &&
                ratio >= 1 && std::isfinite(ratio)))
            throw std::invalid_argument("Invalid dust thermal model dimensions or constants");
        double lower = 0;
        for (double edge : upper) {
            if (!(edge > lower)) throw std::invalid_argument("Unordered thermal group edges");
            lower = edge;
        }
        opacity_.reserve(bins() * groups());
        laws_.reserve(bins());
        cv_.reserve(bins());
    }

    void add(std::size_t k, std::span<Optics const> rows) {
        auto const &law = laws_.back();
        cv_.push_back(law.knots().front().cv);
        variableHeat_ |= !law.constant();
        if (rows.size() / groups() != law.knots().size() || rows.size() % groups())
            throw std::invalid_argument("Expected one optical triple per temperature and band");
        auto const column = sizes_[k].radius * sizes_[k].materialDensity;
        bool varies = false;
        for (std::size_t j = 0; j < rows.size(); ++j) {
            auto const &o = rows[j];
            double const pressure = RadiationPressure::pressureOpacity(sizes_[k], o);
            double const absorb = double(.75L * o.absorption / column);
            if (o.absorption && !absorb)
                throw std::range_error("Unrepresentable dust absorption opacity");
            active_ |= pressure > 0;
            if (j < groups()) opacity_.push_back({absorb, pressure});
            else {
                auto const &first = rows[j % groups()];
                varies |= o.scattering != first.scattering || o.asymmetry != first.asymmetry ||
                    o.absorption != first.absorption;
                // Forward-only scattering and zero scattering at adjacent knots
                // can have a nonzero transport opacity between the two.
                auto const &prev = rows[j - groups()];
                active_ |= (o.scattering || prev.scattering) &&
                    (o.asymmetry != 1 || prev.asymmetry != 1);
            }
        }
        if (varies) {
            if (tables_.empty()) tables_.resize(bins());
            tables_[k].assign(rows.begin(), rows.end());
            varying_ = true;
        }
    }

public:
    ThermalModel(std::span<Grain const> sizes, std::span<double const> cv,
        std::span<double const> upper, std::span<Optics const> optics, double ratio = 1)
      : ThermalModel(sizes, upper, ratio) {
        if (cv.size() != bins() || optics.size() != bins() * groups())
            throw std::invalid_argument("Invalid dust thermal model dimensions");
        for (std::size_t k = 0; k < bins(); ++k) {
            laws_.emplace_back(cv[k]);
            add(k, optics.subspan(k * groups(), groups()));
        }
        order_.bind(sizes, [&](auto k) { return optics.subspan(k * groups(), groups()); }, laws_);
    }

    ThermalModel(std::span<Grain const> sizes, std::span<double const> upper,
        std::span<MaterialTable const> tables, double ratio = 1)
      : ThermalModel(sizes, upper, ratio) {
        if (tables.size() != bins())
            throw std::invalid_argument("Expected one thermal material table per grain size");
        for (std::size_t k = 0; k < bins(); ++k) {
            laws_.emplace_back(tables[k].temperature, tables[k].cv);
            add(k, tables[k].optics);
        }
        order_.bind(sizes, [&](auto k) { return std::span(tables[k].optics); }, laws_);
    }

    grain_order::Materials const &order() const { return order_; }
    std::span<Grain const> grains() const { return sizes_; }
    std::span<HeatCapacity const> laws() const { return laws_; }
    std::span<double const> capacities() const {
        if (variableHeat_) throw std::logic_error("Temperature required for grain heat capacities");
        return cv_;
    }
    std::size_t bins() const { return sizes_.size(); }
    std::size_t groups() const { return upper_.size(); }
    double upper(std::size_t g) const { return upper_.at(g); }
    double ratio() const { return ratio_; }
    double c() const { return c_; }
    double aR() const { return aR_; }
    bool active() const { return active_; }
    bool varyingOpacity() const { return varying_; }
    bool varyingHeat() const { return variableHeat_; }
    double cv(std::size_t k) const {
        if (!laws_.at(k).constant()) throw std::logic_error("Temperature required for grain heat capacity");
        return cv_[k];
    }
    long double cv(std::size_t k, long double t) const { return laws_.at(k).cv(t); }
    long double energy(std::size_t k, long double t) const { return laws_.at(k).energy(t); }
    double temperature(State const &u, std::size_t k) const {
        validate(u);
        return u.rho ? double(laws_.at(k).temperature(static_cast<long double>(u.thermal) / u.rho)) : 0.;
    }

    std::span<Optics const> table(std::size_t k) const {
        if (tables_.empty()) return {};
        return tables_[k];
    }

    Band band(std::size_t k, std::size_t g, long double t) const {
        auto const rows = table(k);
        if (rows.empty()) {
            auto const &o = opacity_[k * groups() + g];
            return {o.absorption, o.pressure, 0};
        }
        auto const j = laws_[k].interval(t);
        auto const knots = laws_[k].knots();
        auto o = rows[j * groups() + g];
        auto const column = sizes_[k].radius * sizes_[k].materialDensity;
        long double derivative = 0;
        if (j + 1 < knots.size()) {
            auto const &b = rows[(j + 1) * groups() + g];
            long double const dt = static_cast<long double>(knots[j + 1].temperature) -
                knots[j].temperature;
            long double const f = (t - knots[j].temperature) / dt;
            auto const mix = [f](long double x, long double y) { return double(std::lerp(x, y, f)); };
            derivative = .75L * (static_cast<long double>(b.absorption) - o.absorption) / (column * dt);
            o = {mix(o.scattering, b.scattering), mix(o.asymmetry, b.asymmetry),
                mix(o.absorption, b.absorption)};
        }
        return {double(.75L * o.absorption / column),
            RadiationPressure::pressureOpacity(sizes_[k], o), derivative};
    }
    double absorption(std::size_t k, std::size_t g, long double t) const {
        return band(k, g, t).absorption;
    }
    double pressure(std::size_t k, std::size_t g, long double t) const {
        return band(k, g, t).pressure;
    }
    double absorption(std::size_t k, std::size_t g) const {
        if (!table(k).empty()) throw std::logic_error("Temperature required for grain opacity");
        return opacity_[k * groups() + g].absorption;
    }
    double pressure(std::size_t k, std::size_t g) const {
        if (!table(k).empty()) throw std::logic_error("Temperature required for grain opacity");
        return opacity_[k * groups() + g].pressure;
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

    // Local drivers use native slots. Owner scratch and HPX packets
    // share a canonical order, with no copy of the material tables.
    enum class Layout { native, canonical };
    explicit ThermalSystem(ThermalModel const &model, Layout layout = Layout::native)
      : m_(model) {
        if (layout == Layout::canonical) slots_ = model.order().slots();
    }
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
    std::span<std::size_t const> slots_;
    std::size_t material(std::size_t k) const { return slots_.empty() ? k : slots_[k]; }
    // Reuse workspace between local blocks and HPX donors.
    std::array<std::vector<long double>, 9> fields_;
    std::array<std::vector<long double>, 4> krylov_;
    std::vector<Set> sets_;
    std::vector<std::size_t> labels_;
    std::vector<unsigned char> seen_;
    std::vector<radiation::PlanckBand> bands_;
    std::vector<Vector> kick_;
    std::vector<double> duration_, absorbedWork_, scattered_;
    std::vector<long double> temperature_, capacity_, residualScale_;
    std::vector<ThermalModel::Band> opacity_;

    ThermalModel::Band opacity(std::size_t i, std::size_t g) const {
        if (!opacity_.empty()) return opacity_[i * m_.groups() + g];
        return m_.band(material(i % m_.bins()), g, m_.varyingOpacity() ? temperature_[i] : 0);
    }
    void pressure(double dt);
    void heat(double dt);
};

}    // namespace dust
