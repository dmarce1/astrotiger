// Direct grain pressure and a local, split gas + dust + M1 driver.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <vector>

#include "amr_radiation_hydro.hpp"
#include "dust.hpp"
#include "dust_radiation_pressure.hpp"

namespace dust {

namespace radiation_detail {

    // On a lattice with N_rad * N_dust intervals, both cell boundaries
    // are integers even for nonnested widths. Never allocate the lattice.
    inline void overlaps(Mesh const &mesh_, amr::PointD<3> const &x, int nr, auto const &visit) {
        using Wide = std::int64_t;
        int const nd = mesh_.width();
        if (nr == nd) {
            visit(mesh_.index(x), 1., 1.);
            return;
        }
        std::array<Wide, 3> lo, hi;
        amr::PointD<3> begin, end;
        for (int d = 0; d < 3; ++d) {
            lo[d] = Wide(x[d]) * nd;
            hi[d] = lo[d] + nd;
            begin[d] = int(lo[d] / nr);
            end[d] = int((hi[d] - 1) / nr + 1);
        }
        double const rad = 1. / (double(nd) * nd * nd);
        double const dust = 1. / (double(nr) * nr * nr);
        auto extent = [&](int d, int j) {
            Wide const left = Wide(j) * nr;
            return double(std::min(hi[d], left + nr) - std::max(lo[d], left));
        };
        for (int i = begin[0]; i < end[0]; ++i) {
            double const dx = extent(0, i);
            for (int j = begin[1]; j < end[1]; ++j) {
                double const area = dx * extent(1, j);
                auto index = mesh_.index({i, j, begin[2]});
                for (int k = begin[2]; k < end[2]; ++k, ++index) {
                    double const volume = area * extent(2, k);
                    visit(index, volume * rad, volume * dust);
                }
            }
        }
    }

}    // namespace radiation_detail

// The two meshes cover the unit cube. Gas is not used for this map.
class Radiation {
    using Point = amr::PointD<3>;
    using Light = RadiationPressure::Light;
    Mesh &mesh_;
    amr::M1Mesh &light_;
    RadiationPressure pressure_;
    std::vector<Vector> impulse_;
    std::vector<Light> next_;

    void radiationCells(auto const &visit) {
        std::size_t n = 0;
        for (std::size_t p = 0; p < light_.size(); ++p) {
            auto const &[level, box] = light_.region(p);
            int const width = light_.baseWidth() * amr::refinementPower(level);
            forEach(box, [&](Point const &x) {
                visit(x, width, light_.state(p)[box.flatten(x)], next_[n++]);
            });
        }
    }

public:
    Radiation(Mesh &mesh, std::span<Grain const> grains, amr::M1Mesh &light,
        std::span<Optics const> optics, double ratio = 1)
      : mesh_(mesh), light_(light), pressure_(grains, optics, ratio) {
        checkMeshes();
    }

    RadiationPressure const &pressure() const { return pressure_; }

    std::size_t checkMeshes() const {
        if (mesh_.bins() != pressure_.bins() || !light_.size())
            throw std::invalid_argument("Missing radiation or changed dust bin count");
        std::size_t count = 0;
        for (std::size_t p = 0; p < light_.size(); ++p) {
            if (!light_.owns(p) || light_.state(p).size() != std::size_t(light_.region(p).box.volume()))
                throw std::invalid_argument("Expected complete local M1 patches");
            count += light_.state(p).size();
        }
        return count;
    }

    void exchange(double dt) {
        if (!(dt >= 0 && std::isfinite(dt)))
            throw std::invalid_argument("Invalid dust radiation interval");
        auto const count = checkMeshes();
        if (!dt || !pressure_.active()) return;

        // Integrate H over each dust cell. Its incident rays can span
        // arbitrarily many radiation patches and refinement levels.
        impulse_.assign(mesh_.size(), Vector{});
        next_.resize(count, Light(0.));
        radiationCells([&](Point const &x, int n, Light const &old, Light &scratch) {
            double chi = 0;
            radiation_detail::overlaps(mesh_, x, n, [&](std::size_t i, double fraction, double) {
                auto const bins = mesh_.cell(i);
                double sum = 0;
                for (std::size_t k = 0; k < bins.size(); ++k)
                    sum = std::fma(pressure_.opacity(k), bins[k].rho, sum);
                chi = std::fma(fraction, sum, chi);
            });
            auto const [damping, duration] = pressure_.relax(chi, dt);
            // Reuse the staging space for the factors until the energy pass.
            scratch[0] = damping;
            scratch[1] = duration;
            if (!duration) return;
            radiation_detail::overlaps(mesh_, x, n, [&](std::size_t i, double, double fraction) {
                double const weight = fraction * duration;
                for (int d = 0; d < 3; ++d)
                    impulse_[i][d] = std::fma(weight, old[d], impulse_[i][d]);
            });
        });

        // Use the same midpoint velocity for all rays hitting one dust
        // cell. Squaring separate kicks here would miss the cross terms.
        radiationCells([&](Point const &x, int n, Light const &old, Light &scratch) {
            Vector debit{};
            radiation_detail::overlaps(mesh_, x, n, [&](std::size_t i, double fraction, double) {
                auto const m = pressure_.moments(mesh_.cell(i));
                auto const w = pressure_.work(m, impulse_[i], scratch[1]);
                for (int d = 0; d < 3; ++d)
                    debit[d] = std::fma(fraction, w[d], debit[d]);
            });
            scratch = pressure_.radiation(old, scratch[0], debit);
        });

        // Preflight every kick before either mesh changes. Repeating the
        // inexpensive FMA avoids storing three more doubles per bin.
        auto kick = [&](bool publish) {
            for (std::size_t i = 0; i < mesh_.size(); ++i) {
                auto const bins = mesh_.cell(i);
                for (std::size_t k = 0; k < bins.size(); ++k) {
                    auto const p = pressure_.momentum(bins[k], k, impulse_[i]);
                    if (publish) bins[k].momentum = p;
                }
            }
        };
        kick(false);
        kick(true);
        radiationCells([](Point const &, int, Light &u, Light const &next) { u = next; });
    }
};

// One gas and dust transport step, followed by light substeps. Each
// pressure impulse enters the right-hand side of the implicit drag solve.
template <class Gas>
class RadiationHydro {
    Gas &gas_;
    Mesh &mesh_;
    amr::M1Mesh &light_;
    Hydro<Gas> drag_;
    amr::RadiationHydro<Gas> m1_;
    Radiation grains_;
    std::size_t cycles_ = 0;

public:
    RadiationHydro(Gas &gas, Mesh &mesh, std::span<Grain const> grains, amr::M1Mesh &light,
        std::span<Optics const> optics, double mu, Opacities gasOpacity = {}, double ratio = 1)
      : gas_(gas), mesh_(mesh), light_(light), drag_(gas, mesh, grains),
        m1_(gas, light, mu, gasOpacity, ratio), grains_(mesh, grains, light, optics, ratio) {}

    std::size_t lastRadiationCycles() const { return cycles_; }

    void exchange(double dt) {
        grains_.checkMeshes();
        m1_.exchange(dt);
        grains_.exchange(dt);
        drag_.exchange(dt);
    }

    double advance(double time, double finalTime,
        amr::TimeStepping method = amr::TimeStepping::synchronized) {
        if (!grains_.pressure().active()) {
            double const dt = drag_.advanceWith(m1_, time, finalTime, method);
            cycles_ = m1_.lastRadiationCycles();
            return dt;
        }
        if (!(std::isfinite(time) && std::isfinite(finalTime) && time < finalTime))
            throw std::invalid_argument("Expected an increasing dust radiation interval");
        grains_.checkMeshes();
        double const limit = mesh_.timeStep();
        double end = std::min(finalTime, time + limit);
        if (end - time > limit) end = std::nextafter(end, time);
        if (!(end > time))
            throw std::runtime_error("Dust radiation time step underflow");
        double const dt = gas_.advance(time, end, method);
        if (!(dt > 0 && dt <= end - time && dt <= limit && time + dt > time && std::isfinite(dt)))
            throw std::runtime_error("Invalid gas interval for dust radiation");
        mesh_.transport(dt);
        cycles_ = 0;
        double elapsed = 0;
        while (elapsed < dt) {
            double const step = light_.advance(dt - elapsed, method, 0, grains_.pressure().ratio(),
                false, RadiationPressure::check, elapsed, 1.);
            exchange(step);
            elapsed += step;
            ++cycles_;
        }
        return dt;
    }
};

}    // namespace dust
