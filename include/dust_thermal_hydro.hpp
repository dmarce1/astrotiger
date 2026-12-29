// A shared M1 hierarchy for all groups, independent of dust and gas.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "dust_collisions.hpp"
#include "dust_radiation.hpp"
#include "dust_thermal.hpp"

namespace dust {

class ThermalRadiation {
    using Point = amr::PointD<3>;
    using Box = amr::Region<3>;
    Mesh &mesh_;
    std::span<amr::M1Mesh> light_;
    ThermalModel model_;

public:
    ThermalRadiation(Mesh &mesh, std::span<amr::M1Mesh> light, ThermalModel model)
      : mesh_(mesh), light_(light), model_(std::move(model)) {
        checkMeshes();
    }
    ThermalModel const &model() const { return model_; }

    void checkMeshes() const {
        if (light_.size() != model_.groups() || mesh_.bins() != model_.bins() ||
            !light_.front().size())
            throw std::invalid_argument("Mismatched thermal bin or group count");
        auto const &first = light_.front();
        for (auto const &band : light_) {
            if (band.baseWidth() != first.baseWidth() || band.maxLevel() != first.maxLevel() ||
                band.size() != first.size())
                throw std::invalid_argument("Expected one shared M1 hierarchy");
            for (std::size_t p = 0; p < first.size(); ++p) {
                auto const &[level, box] = first.region(p);
                if (!band.owns(p) || band.region(p).level != level || band.region(p).box != box ||
                    band.state(p).size() != std::size_t(box.volume()))
                    throw std::invalid_argument("Inconsistent local M1 group layout");
            }
        }
    }

    void exchange(double dt) {
        if (!(dt >= 0 && std::isfinite(dt)))
            throw std::invalid_argument("Invalid thermal radiation interval");
        checkMeshes();
        if (!dt || !model_.active()) return;

        // Partition only at faces common to both meshes. Even for widths
        // 4 and 6 a dust leaf touching several M1 cells is solved once.
        auto const &first = light_.front();
        int count = mesh_.width();
        auto const width = [&](std::size_t p) {
            return first.baseWidth() * amr::refinementPower(first.region(p).level);
        };
        for (std::size_t p = 0; p < first.size(); ++p) count = std::gcd(count, width(p));
        Box const blocks(Point{count, count, count});
        auto const cube = [&](Point x, int side) {
            for (auto &v : x) v *= side;
            return Box(x, {x[0] + side, x[1] + side, x[2] + side});
        };
        struct Piece { std::size_t patch, next; };
        constexpr std::size_t end = std::size_t(-1);
        std::vector<std::size_t> heads(blocks.volume(), end);
        std::vector<Piece> pieces;
        std::size_t fields = mesh_.size() * mesh_.bins();
        for (std::size_t p = 0; p < first.size(); ++p) {
            int const side = width(p) / count;
            auto const &box = first.region(p).box;
            fields += first.state(p).size() * light_.size();
            Point lo, hi;
            for (int d = 0; d < 3; ++d) {
                lo[d] = box.lowerBound(d) / side;
                hi[d] = (box.upperBound(d) - 1) / side + 1;
            }
            forEach(Box(lo, hi), [&](Point const &x) {
                auto &head = heads[blocks.flatten(x)];
                pieces.push_back({p, head});
                head = pieces.size() - 1;
            });
        }
        ThermalSystem system(model_);
        // Keep four changed quantities per bin and group until every
        // nonlinear solve and every realizability check has succeeded.
        using Row = std::array<double, 4>;
        std::vector<Row> next;
        next.reserve(fields);
        auto traverse = [&](bool publish) {
            std::size_t cursor = 0;
            forEach(blocks, [&](Point const &block) {
                auto const region = cube(block, mesh_.width() / count);
                system.clear();
                forEach(region, [&](Point const &x) {
                    auto bins = mesh_.cell(mesh_.index(x));
                    if (!publish) system.dust.insert(system.dust.end(), bins.begin(), bins.end());
                    else for (auto &u : bins) {
                        auto const &row = next[cursor++];
                        u.momentum = {row[0], row[1], row[2]};
                        u.thermal = row[3];
                    }
                });
                for (auto l = heads[blocks.flatten(block)]; l != end; l = pieces[l].next) {
                    auto const p = pieces[l].patch;
                    int const nr = width(p);
                    auto const &box = first.region(p).box;
                    auto const part = intersection(box, cube(block, nr / count));
                    forEach(part, [&](Point const &x) {
                        auto const i = box.flatten(x);
                        if (publish) {
                            for (auto &band : light_)
                                band.state(p)[i] = RadiationPressure::Light(next[cursor++]);
                            return;
                        }
                        auto const j = system.light.size() / light_.size();
                        for (auto &band : light_) system.light.push_back(band.state(p)[i]);
                        radiation_detail::overlaps(mesh_, x, nr, [&](std::size_t index, double fr, double fd) {
                            std::size_t const n = mesh_.width();
                            Point const y{int(index / (n * n)), int(index / n % n), int(index % n)};
                            system.overlaps.push_back({std::size_t(region.flatten(y)), j, fd, fr});
                        });
                    });
                }
                if (publish) return;
                system.solve(dt);
                for (auto const &u : system.dust)
                    next.push_back({u.momentum[0], u.momentum[1], u.momentum[2], u.thermal});
                for (auto const &u : system.light) next.push_back(u);
            });
        };
        traverse(false);
        traverse(true);
    }
};

template <class Gas>
class ThermalHydro {
    Gas &gas_;
    Mesh &mesh_;
    std::span<amr::M1Mesh> light_;
    ThermalRadiation grains_;
    Hydro<Gas> drag_;
    std::optional<Collisions<Gas>> collisions_;
    std::size_t cycles_ = 0;

public:
    ThermalHydro(Gas &gas, Mesh &mesh, std::span<amr::M1Mesh> light, ThermalModel model,
        double mu = 1, double accommodation = 0)
      : gas_(gas), mesh_(mesh), light_(light), grains_(mesh, light, std::move(model)),
        drag_(gas, mesh, grains_.model().grains()) {
        auto const &m = grains_.model();
        if (accommodation != 0)
            collisions_.emplace(gas, mesh, m.grains(), m.capacities(), mu, accommodation);
    }

    std::size_t lastRadiationCycles() const { return cycles_; }

    void exchange(double dt) {
        grains_.exchange(dt);
        drag_.exchange(dt);
        if (collisions_) collisions_->exchange(dt);
    }

    double advance(double time, double finalTime,
        amr::TimeStepping method = amr::TimeStepping::synchronized) {
        if (!(std::isfinite(time) && std::isfinite(finalTime) && time < finalTime))
            throw std::invalid_argument("Expected increasing thermal hydro interval");
        grains_.checkMeshes();
        double const limit = mesh_.timeStep();
        double end = std::min(finalTime, time + limit);
        if (end - time > limit) end = std::nextafter(end, time);
        if (!(end > time)) throw std::runtime_error("Dust thermal step underflow");
        double const dt = gas_.advance(time, end, method);
        if (!(dt > 0 && dt <= end - time && dt <= limit && time + dt > time && std::isfinite(dt)))
            throw std::runtime_error("Invalid gas interval for dust thermal coupling");
        mesh_.transport(dt);
        cycles_ = 0;
        for (double elapsed = 0; elapsed < dt; ++cycles_) {
            double step = 0;
            for (auto &band : light_) {
                double const accepted = band.advance(dt - elapsed, method, 0, grains_.model().ratio(),
                    false, RadiationPressure::check, elapsed, 1.);
                if (step && step != accepted) throw std::runtime_error("M1 group timestep mismatch");
                step = accepted;
            }
            exchange(step);
            elapsed += step;
        }
        return dt;
    }
};

}    // namespace dust
