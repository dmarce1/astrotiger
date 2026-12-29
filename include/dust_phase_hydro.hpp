// Conservative phase exchange on independent gas, dust and multigroup M1
// layouts. No gas-radiation intersections or common finest mesh are needed.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "dust_phase_mixture.hpp"
#include "dust_thermal_hydro.hpp"

namespace dust {

template <class Gas, bool Mixed = false>
class PhaseHydro {
    using System = std::conditional_t<Mixed, MixtureSystem, PhaseSystem>;
    using Record = std::conditional_t<Mixed, MixtureGas, PhaseGas>;
    struct Empty {};
    struct Fields {
        std::vector<double> core, solid;
    };
    [[no_unique_address]] std::conditional_t<Mixed, Fields, Empty> fields_;
    using Euler = typename Gas::State;
    using Point = amr::PointD<3>;
    using Box = amr::Region<3>;
    using Light = RadiationPressure::Light;
    Gas &gas_;
    Mesh &mesh_;
    std::span<amr::M1Mesh> light_;
    ThermalModel model_;
    std::conditional_t<Mixed, PhaseMixture, PhaseMaterial> material_;
    std::conditional_t<Mixed, std::vector<int>, std::array<int, 1>> vapor_;
    std::vector<double> seeds_;

    static int width(auto const &mesh, std::size_t p) {
        return mesh.baseWidth() * amr::refinementPower(mesh.region(p).level);
    }

    void check() const {
        for (auto k : vapor_)
            if (k < 0 || k >= gas_.speciesCount())
                throw std::invalid_argument("Invalid vapor species");
        if (!gas_.size() ||
            model_.bins() != mesh_.bins() || seeds_.size() != mesh_.size() * mesh_.bins() ||
            (!light_.empty() && (light_.size() != model_.groups() || !light_.front().size())))
            throw std::invalid_argument("Inconsistent dust phase mesh or vapor field");
        for (std::size_t p = 0; p < gas_.size(); ++p)
            if (!gas_.owns(p))
                throw std::invalid_argument("PhaseHydro requires a locally owned gas mesh");
        for (auto const &band : light_) {
            auto const &first = light_.front();
            if (band.baseWidth() != first.baseWidth() || band.maxLevel() != first.maxLevel() ||
                band.size() != first.size())
                throw std::invalid_argument("Inconsistent dust phase radiation hierarchy");
            for (std::size_t p = 0; p < first.size(); ++p) {
                auto const &[level, box] = first.region(p);
                if (!band.owns(p) || band.region(p).level != level || band.region(p).box != box ||
                    band.state(p).size() != std::size_t(box.volume()))
                    throw std::invalid_argument("Inconsistent dust phase radiation cells");
            }
        }
    }

    PhaseGas read(std::size_t p, std::size_t i) const {
        auto const &u = gas_.state(p);
        auto const &species = gas_.speciesField(p);
        auto const count = gas_.speciesCount();
        if (i >= species.cells || species.density.size() != species.cells * count ||
            species.higher.size() != species.density.size() * (u[3].size() - 1))
            throw std::domain_error("Inconsistent phase species storage");
        Euler mean;
        for (int a = 0; a < 6; ++a) mean[a] = u[a][0][i];
        if (!(mean[3] > 0 && mean[5] > 0 && std::isfinite(mean[4]) && std::isfinite(mean[5])))
            throw std::domain_error("Invalid gas input for phase change");
        long double sum = 0;
        for (int k = 0; k < count; ++k) {
            auto const v = species.density[k * species.cells + i];
            if (!(v >= 0)) throw std::domain_error("Invalid phase species density");
            sum += v;
        }
        if (std::abs(sum - mean[3]) > 1.e-12L * mean[3])
            throw std::domain_error("Phase species do not sum to gas mass");
        return {mean[3], species.density[vapor_.front() * species.cells + i], {mean[0], mean[1], mean[2]},
            mean.recoverInternalEnergy(mean.energyResidual(1 / mean[3]))};
    }

    // The source is cell averaged. Preserve all other species means. When
    // mass moves, reconstruct positive profiles at the accepted mean
    // composition, velocity and specific internal energy using the old
    // normalized gas density shape.
    void write(std::size_t p, std::size_t i, Record const &g, bool publish,
        std::span<double const> values = {}) {
        auto &u = gas_.state(p);
        auto &species = gas_.speciesField(p);
        auto const old = read(p, i);
        if (old.rho == g.rho && old.momentum == g.momentum && old.thermal == g.thermal) {
            if constexpr (Mixed) {
                bool same = true;
                for (std::size_t m = 0; m < vapor_.size(); ++m)
                    same &= values[m] == species.density[vapor_[m] * species.cells + i];
                if (same) return;
            } else if (old.vapor == g.vapor) return;
        }
        auto kinetic = [](auto const &a) {
            long double sum = 0;
            for (auto v : a.momentum) sum += static_cast<long double>(v) * v;
            return .5L * sum / a.rho;
        };
        double const energy = double(u[4][0][i] + (kinetic(g) - kinetic(old)) +
            (static_cast<long double>(g.thermal) - old.thermal));
        double const tracer = Euler::entropyTracer(g.thermal);
        if (!(energy > 0 && tracer > 0 && std::isfinite(energy) && std::isfinite(tracer)))
            throw std::range_error("Unrepresentable gas phase energy");
        if (!publish) return;
        if constexpr (Mixed) {
            for (std::size_t m = 0; m < vapor_.size(); ++m)
                species.density[vapor_[m] * species.cells + i] = values[m];
        } else species.density[vapor_.front() * species.cells + i] = g.vapor;
        auto const modes = u[3].size();
        for (std::size_t m = 1; m < modes; ++m) {
            double const weight = u[3][m][i] / old.rho;
            for (int a = 0; a < 3; ++a) u[a][m][i] = weight * g.momentum[a];
            u[3][m][i] = weight * g.rho;
            u[4][m][i] = weight * energy;
            u[5][m][i] = weight * tracer;
            for (int k = 0; k < gas_.speciesCount(); ++k)
                species.higher[(k * (modes - 1) + m - 1) * species.cells + i] =
                    weight * species.density[k * species.cells + i];
        }
        for (int a = 0; a < 3; ++a) u[a][0][i] = g.momentum[a];
        u[3][0][i] = g.rho;
        u[4][0][i] = energy;
        u[5][0][i] = tracer;
    }

    // Transport the constituent densities with exactly the same face
    // decisions as dust mass. Two unit tracers recover both signed donor
    // coefficients, including an equal ram-pressure tie. Reuse one bin.
    void transportComposition(double dt) requires Mixed {
        if (mesh_.width() == 1) return;
        auto const bins = mesh_.bins(), count = vapor_.size();
        std::size_t const n = mesh_.width();
        std::array<std::size_t, 3> const stride{n * n, n, 1};
        std::vector<double> delta(mesh_.size() * (count + 1));
        for (std::size_t k = 0; k < bins; ++k) {
            if (k) std::fill(delta.begin(), delta.end(), 0.);
            auto const field = [&](std::size_t i, std::size_t m) -> double & {
                auto const b = i * bins + k;
                return m == count ? fields_.core[b] : fields_.solid[b * count + m];
            };
            for (std::size_t i = 0; i < mesh_.size(); ++i) {
                for (int d = 0; d < 3; ++d) {
                    auto const j = i / stride[d] % n == n - 1 ? i - (n - 1) * stride[d] : i + stride[d];
                    auto const &a = mesh_(i, k), &b = mesh_(j, k);
                    if (a.momentum[d] <= 0 && b.momentum[d] >= 0) continue;
                    auto const left = transport_detail::transfer<true>(a, b, d, dt, mesh_.width(), 1., 0.);
                    auto const right = transport_detail::transfer<true>(a, b, d, dt, mesh_.width(), 0., 1.);
                    for (std::size_t m = 0; m <= count; ++m) {
                        double const flux = left.seed * field(i, m) + right.seed * field(j, m);
                        delta[i * (count + 1) + m] -= flux;
                        delta[j * (count + 1) + m] += flux;
                    }
                }
            }
            for (std::size_t i = 0; i < mesh_.size(); ++i)
                for (std::size_t m = 0; m <= count; ++m)
                    field(i, m) += delta[i * (count + 1) + m];
        }
    }

public:
    PhaseHydro(Gas &gas, Mesh &mesh, std::span<amr::M1Mesh> light, ThermalModel model,
        PhaseMaterial material, int vaporSpecies) requires (!Mixed)
      : gas_(gas), mesh_(mesh), light_(light), model_(std::move(model)),
        material_(std::move(material)), vapor_{vaporSpecies}, seeds_(mesh.size() * mesh.bins()) {
        check();
        [[maybe_unused]] PhaseSystem const valid(model_, material_, Euler::kGammaMinusOne);
        for (std::size_t i = 0; i < mesh.size(); ++i)
            for (std::size_t k = 0; k < mesh.bins(); ++k)
                seeds_[i * mesh.bins() + k] = mesh(i, k).rho;
    }

    PhaseHydro(Gas &gas, Mesh &mesh, std::span<amr::M1Mesh> light, ThermalModel model,
        PhaseMixture material, std::span<int const> species) requires Mixed
      : gas_(gas), mesh_(mesh), light_(light), model_(std::move(model)),
        material_(std::move(material)), vapor_(species.begin(), species.end()),
        seeds_(mesh.size() * mesh.bins()) {
        check();
        [[maybe_unused]] System const valid(model_, material_, Euler::kGammaMinusOne);
        if (vapor_.size() != material_.materials.size() ||
            seeds_.size() > fields_.solid.max_size() / vapor_.size())
            throw std::invalid_argument("Invalid number of vapor fields");
        for (std::size_t m = 0; m < vapor_.size(); ++m)
            if (std::find(vapor_.begin(), vapor_.begin() + m, vapor_[m]) != vapor_.begin() + m)
                throw std::invalid_argument("Duplicate vapor field");
        fields_.core.resize(seeds_.size());
        fields_.solid.resize(seeds_.size() * vapor_.size());
        // Initially pure material zero at the configured sizes. Callers
        // may replace all three fields before the first step.
        for (std::size_t i = 0; i < seeds_.size(); ++i) {
            double const rho = mesh(i / mesh.bins(), i % mesh.bins()).rho;
            long double const r = model_.grains()[i % mesh.bins()].radius;
            fields_.solid[i * vapor_.size()] = rho;
            seeds_[i] = double(rho / ((4.L / 3) * std::numbers::pi_v<long double> * r * r * r *
                material_.materials[0].density));
        }
    }

    std::span<double> number() requires Mixed { return seeds_; }
    std::span<double> core() requires Mixed { return fields_.core; }
    std::span<double> solid() requires Mixed { return fields_.solid; }
    std::span<double const> number() const requires Mixed { return seeds_; }
    std::span<double const> core() const requires Mixed { return fields_.core; }
    std::span<double const> solid() const requires Mixed { return fields_.solid; }
    double temperature(std::size_t i, std::size_t k) const requires Mixed {
        if (i >= mesh_.size() || k >= mesh_.bins()) throw std::out_of_range("Invalid dust cell or bin");
        auto const j = i * mesh_.bins() + k;
        return System::temperature(material_, mesh_(i, k).thermal, fields_.core[j],
            solid().subspan(j * vapor_.size(), vapor_.size()));
    }

    std::span<double> seeds() requires (!Mixed) { return seeds_; }
    std::span<double const> seeds() const requires (!Mixed) { return seeds_; }
    double radius(std::size_t i, std::size_t k) const {
        if (i >= mesh_.size() || k >= mesh_.bins()) throw std::out_of_range("Invalid dust cell or bin");
        if constexpr (Mixed) {
            auto const j = i * mesh_.bins() + k;
            return System::radius(material_, seeds_[j], fields_.core[j],
                solid().subspan(j * vapor_.size(), vapor_.size()));
        }
        double const mass = seeds_.at(i * mesh_.bins() + k);
        return mass ? model_.grains()[k].radius * std::cbrt(mesh_(i, k).rho / mass) : 0.;
    }

    void exchange(double dt) {
        check();
        if (!(dt >= 0 && std::isfinite(dt))) throw std::invalid_argument("Invalid phase interval");
        if (!dt) return;
        // Split the solve at common faces only. A gas cell touching many
        // dust bins appears exactly once, with one shared vapor budget.
        int count = mesh_.width();
        for (std::size_t p = 0; p < gas_.size(); ++p) count = std::gcd(count, width(gas_, p));
        if (!light_.empty())
            for (std::size_t p = 0; p < light_.front().size(); ++p)
                count = std::gcd(count, width(light_.front(), p));
        Box const blocks(Point{count, count, count});
        auto const cube = [](Point x, int side) {
            for (auto &v : x) v *= side;
            return Box(x, {x[0] + side, x[1] + side, x[2] + side});
        };
        struct Piece { std::size_t patch, next; };
        constexpr auto end = std::size_t(-1);
        std::vector<Piece> pieces;
        std::vector<std::size_t> gasHead(blocks.volume(), end), lightHead;
        auto const index = [&](auto const &mesh, auto &heads) {
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                int const side = width(mesh, p) / count;
                auto const &box = mesh.region(p).box;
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
        };
        index(gas_, gasHead);
        if (!light_.empty()) {
            lightHead.assign(blocks.volume(), end);
            index(light_.front(), lightHead);
        }
        System sys(model_, material_, Euler::kGammaMinusOne);
        std::vector<Record> gasNext;
        std::vector<double> vaporNext, solidNext, coreNext, numberNext;
        std::vector<State> dustNext;
        std::vector<Light> lightNext;
        dustNext.reserve(seeds_.size());
        // Stage the entire source before publishing any of the three meshes.
        auto const traverse = [&](bool publish) {
            std::size_t gi = 0, di = 0, ri = 0;
            forEach(blocks, [&](Point const &block) {
                sys.clear();
                auto const region = cube(block, mesh_.width() / count);
                forEach(region, [&](Point const &x) {
                    auto const i = mesh_.index(x);
                    for (std::size_t k = 0; k < mesh_.bins(); ++k) {
                        auto &u = mesh_(i, k);
                        auto const h = i * mesh_.bins() + k;
                        auto &seed = seeds_[h];
                        if (publish) {
                            u = dustNext[di];
                            if constexpr (Mixed) {
                                seed = numberNext[di];
                                fields_.core[h] = coreNext[di];
                                std::copy_n(solidNext.data() + di * vapor_.size(), vapor_.size(),
                                    fields_.solid.data() + h * vapor_.size());
                            } else if (!u.rho) seed = 0;
                            ++di;
                        } else {
                            sys.dust.push_back(u);
                            if constexpr (Mixed) {
                                sys.number.push_back(seed);
                                sys.core.push_back(fields_.core[h]);
                                auto const row = solid().subspan(h * vapor_.size(), vapor_.size());
                                sys.solid.insert(sys.solid.end(), row.begin(), row.end());
                            } else sys.seeds.push_back(seed);
                        }
                    }
                });
                auto const visit = [&](auto const &mesh, auto head, auto &links, auto const &cell, bool gather) {
                    for (auto l = head; l != end; l = pieces[l].next) {
                        auto const p = pieces[l].patch;
                        int const w = width(mesh, p);
                        auto const &box = mesh.region(p).box;
                        forEach(intersection(box, cube(block, w / count)), [&](Point const &x) {
                            auto const j = cell(p, box.flatten(x));
                            if (!gather) return;
                            radiation_detail::overlaps(mesh_, x, w, [&](std::size_t i, double fp, double fd) {
                                std::size_t const n = mesh_.width();
                                Point const y{int(i / (n * n)), int(i / n % n), int(i % n)};
                                links.push_back({std::size_t(region.flatten(y)), j, fd, fp});
                            });
                        });
                    }
                };
                auto const key = blocks.flatten(block);
                auto const gasCell = [&](auto p, auto i) {
                    auto const j = sys.gas.size();
                    if constexpr (Mixed) {
                        if (publish) {
                            write(p, i, gasNext[gi], true,
                                std::span(vaporNext).subspan(gi * vapor_.size(), vapor_.size()));
                            ++gi;
                        } else {
                            auto const g = read(p, i);
                            sys.gas.push_back({g.rho, g.momentum, g.thermal});
                            auto const &sp = gas_.speciesField(p);
                            for (int k : vapor_) sys.vapor.push_back(sp.density[k * sp.cells + i]);
                        }
                    } else if (publish) write(p, i, gasNext[gi++], true);
                    else sys.gas.push_back(read(p, i));
                    return j;
                };
                visit(gas_, gasHead[key], sys.gasLinks, gasCell, !publish);
                if (!light_.empty()) {
                    visit(light_.front(), lightHead[key], sys.lightLinks, [&](auto p, auto i) {
                        auto const j = sys.light.size() / light_.size();
                        for (auto &band : light_) {
                            if (publish) band.state(p)[i] = lightNext[ri++];
                            else sys.light.push_back(band.state(p)[i]);
                        }
                        return j;
                    }, !publish);
                }
                if (publish) return;
                sys.solve(dt);
                std::size_t row = 0;
                visit(gas_, gasHead[key], sys.gasLinks, [&](auto p, auto i) {
                    if constexpr (Mixed)
                        write(p, i, sys.gas[row], false,
                            std::span(sys.vapor).subspan(row * vapor_.size(), vapor_.size()));
                    else write(p, i, sys.gas[row], false);
                    return row++;
                }, false);
                if constexpr (Mixed) {
                    vaporNext.insert(vaporNext.end(), sys.vapor.begin(), sys.vapor.end());
                    numberNext.insert(numberNext.end(), sys.number.begin(), sys.number.end());
                    solidNext.insert(solidNext.end(), sys.solid.begin(), sys.solid.end());
                    coreNext.insert(coreNext.end(), sys.core.begin(), sys.core.end());
                }
                gasNext.insert(gasNext.end(), sys.gas.begin(), sys.gas.end());
                dustNext.insert(dustNext.end(), sys.dust.begin(), sys.dust.end());
                lightNext.insert(lightNext.end(), sys.light.begin(), sys.light.end());
            });
        };
        traverse(false);
        traverse(true);
    }

    double advance(double time, double stop,
        amr::TimeStepping method = amr::TimeStepping::synchronized) {
        check();
        if (!(std::isfinite(time) && std::isfinite(stop) && time < stop))
            throw std::invalid_argument("Invalid phase hydro interval");
        auto const limit = mesh_.timeStep();
        double end = std::min(stop, time + limit);
        if (end - time > limit) end = std::nextafter(end, time);
        if (!(end > time)) throw std::runtime_error("Dust phase timestep underflow");
        auto const dt = gas_.advance(time, end, method);
        if (!(dt > 0 && dt <= end - time && dt <= limit))
            throw std::runtime_error("Invalid phase gas interval");
        if constexpr (Mixed) transportComposition(dt);
        mesh_.transport(dt, seeds_);
        if (light_.empty()) exchange(dt);
        else for (double t = 0; t < dt;) {
            double step = 0;
            for (auto &band : light_) {
                auto const next = band.advance(dt - t, method, 0, model_.ratio(),
                    false, RadiationPressure::check, t, 1.);
                if (step && step != next) throw std::runtime_error("M1 group timestep mismatch");
                step = next;
            }
            if (!(t + step > t)) throw std::runtime_error("Dust phase light step stalled");
            exchange(step);
            t += step;
        }
        return dt;
    }
};

template <class Gas>
class MixtureHydro : public PhaseHydro<Gas, true> {
public:
    using PhaseHydro<Gas, true>::PhaseHydro;
};

template <class Gas>
MixtureHydro(Gas &, Mesh &, std::span<amr::M1Mesh>, ThermalModel, PhaseMixture, std::span<int const>)
    -> MixtureHydro<Gas>;

}    // namespace dust
