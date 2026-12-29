// Fixed Cartesian radiation spheres. The emitting bath starts in vacuum.
// The equilibrium bulb has fixed incoming data on all six exterior faces.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_volume_m1.hpp"
#include "amr_volume_thermal.hpp"

namespace problems::volume::sphere {

namespace m = adaptive_m1;
namespace d = amr::distributed;
using m::Cell;
using m::Layout;

enum class Pulse { none, point, line };

struct Job {
    int width, block;
    bool tree, opaque;
    double threshold, ratio, end;
    int interval = 0;
    bool movie = false, full = false, equilibrium = false;
    Pulse pulse = Pulse::none;
    Thermal thermal = Thermal::none;

    bool shell() const { return thermal != Thermal::none; }

    bool optical() const { return pulse != Pulse::none; }
    bool bath() const { return !equilibrium && !optical() && !shell(); }
    amr::Topology<3> topology() const { return {{true, true, pulse != Pulse::line}}; }

    // Match opticalRun's reduced clock. Only physical durations enter
    // transport, energy budgets and snapshots.
    double stop() const { return optical() ? end / ratio : shell() ? end * getUnits().s2code() : end; }
    double physical(double t) const { return optical() ? t * ratio : t; }

    double pulseDensity(double h) const {
        double const size = 2 * h;
        return 1 / (size * size * (pulse == Pulse::line ? 4 : size));
    }

    // All illuminated cells lie on the same level. Weight the measured
    // count once, after the exact sum, even on an unrefined mesh.
    long double pulseIntegral(long double count, bool refined) const {
        int const n = width << refined;
        if (count != (pulse == Pulse::line ? 4 * n : 8))
            throw std::runtime_error("Inconsistent optical source coverage");
        double const h = 4. / n;
        return static_cast<long double>(ratio) * h * h * h * pulseDensity(h) * count;
    }

    void serialize(auto& ar, unsigned) {
        ar & width & block & tree & opaque & threshold & ratio & end & interval & movie & full & equilibrium & pulse & thermal;
    }

    void check() const {
        m::Job{width, block, false, tree, threshold, ratio, end, interval}.check();
        if ((movie && full) || (opaque && !bath()) || (equilibrium && optical()) ||
            (shell() && (thermal < Thermal::heating || thermal > Thermal::cooling ||
                equilibrium || optical() || !(stop() > 0))) ||
            (optical() && pulse != Pulse::point && pulse != Pulse::line) || !std::isfinite(physical(stop())))
            throw std::invalid_argument("Inconsistent sphere mode");
    }

    Setup setup(int order, int level = 0) const {
        if (optical()) throw std::logic_error("No material setup for an optical pulse");
        if (shell()) {
            if (order > 3) throw std::invalid_argument("Thermal spheres support M1 through M3");
            return Setup(thermal == Thermal::heating ? "ensman_heating" : "ensman_cooling", order, width << level);
        }
        return Setup(equilibrium ? "equilibrium_sphere" : "emitting_sphere",
            order, width << level, opaque ? "opaque" : "");
    }
};

// The unit isotropic pulse occupies the central two cells in each
// transverse dimension at the resolution of the emitting leaves.
inline Layout pulseLayout(Job const& job) {
    std::vector<std::vector<Index>> tags(1);
    if (job.threshold <= 1) {
        int const mid = job.width / 2;
        bool const line = job.pulse == Pulse::line;
        for (int k = line ? 0 : mid - 1; k < (line ? job.width : mid + 1); k += line ? job.block : 1)
            for (int j : {mid - 1, mid})
                for (int i : {mid - 1, mid}) tags[0].push_back({i, j, k});
    }
    auto const mode = job.tree ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    return amr::makeLayout<3>(job.width, std::move(tags), mode, job.block, job.topology());
}

// Use the closest cell to the centre of each tile. For the light bulb,
// compare its cell-averaged source to the peak. For the vacuum turn-on,
// keep the inner half of the binary bath and use normalized opacity.
// The usual patch buffer / octree balancing follows this fixed selection.
inline Layout layout(Job const& job, Setup const& base) {
    std::vector<std::vector<Index>> tags(1);
    int const n = job.width, b = job.block;
    auto const indicator = [&](int i, int j, int k) {
        auto const a = base.initial(i, j, k);
        return job.shell() ? a.radiation[0] : a.source;
    };
    double const peak = job.bath() ? 1. : indicator(n / 2, n / 2, n / 2);
    if (!(peak > 0 && std::isfinite(peak))) throw std::invalid_argument("Invalid sphere source");
    forEach(amr::Region<3>(n / b), [&](Index x) {
        int r2 = 0;
        for (auto& i : x) {
            i = std::clamp(n / 2, i * b, i * b + b - 1);
            int const s = 2 * i + 1 - n;
            r2 += s * s;
        }
        if (!job.bath() ? indicator(x[0], x[1], x[2]) / peak >= job.threshold :
            16 * r2 < n * n && base.initial(x[0], x[1], x[2]).rho >= job.threshold)
            tags[0].push_back(x);
    });
    auto const mode = job.tree ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    return amr::makeLayout<3>(n, std::move(tags), mode, b, job.topology());
}

// Cache only the missing tensor. A full angular solve is reused for
// all directions and subfaces, including at a received interface cell.
template <class U>
struct Closure {
    using Higher = std::conditional_t<std::is_same_v<U, M4>, radiation::FifthMoment,
        typename m::Closure<U>::Higher>;
    std::vector<Higher> tensor;

    void close(int key, U const& u) {
        if (u[0] == 0) return;
        if constexpr (std::is_same_v<U, M2>) tensor[key] = radiation::closeM2(u);
        else if constexpr (std::is_same_v<U, M3>) tensor[key] = radiation::closeM3(u);
        else tensor[key] = radiation::closeM4(u);
    }

    U flux(U const& u, int axis, int key) const {
        if (u[0] == 0) return {};
        if constexpr (std::is_same_v<U, M2>) return radiation::m2Flux(u, tensor[key], axis);
        else if constexpr (std::is_same_v<U, M3>) return radiation::m3Flux(u, tensor[key], axis);
        else return radiation::m4Flux(u, tensor[key], axis);
    }
};

template <class U>
class Grid {
    static constexpr int order = m::momentOrder<U>;
    static_assert(std::is_same_v<U, M1> || std::is_same_v<U, M2> ||
        std::is_same_v<U, M3> || std::is_same_v<U, M4>);
    [[no_unique_address]] std::conditional_t<order == 1, m::FirstMoment, Closure<U>> closure_;
    Job job_;
    Layout layout_;
    std::vector<amr::Interface> interfaces_;
    std::optional<d::Partition<3>> part_;
    std::vector<int> offset_;
    std::vector<unsigned char> bath_;
    std::optional<FixedMaterial> material_;
    std::vector<U> state_, trial_;
    // The bulb needs no material or source halo. Keep one power per
    // owned cell and one incoming half-state per physical face cell.
    std::vector<double> power_;
    std::vector<U> incoming_;
    // The final report carries either an exact illuminated-cell count
    // (at most 512) or the equilibrium sphere's integrated energy.
    long double initialReport_ = 0;
    m::Traffic stats_;
    double h_ = 0, chi_ = 0, maxStep_ = 0, time_ = 0;
    long long steps_ = 0;
    long double source_ = 0, escape_ = 0;
    bool refresh_ = false;

    int key(Cell c) const { return offset_[c.patch] + c.index; }

    static U radiationState(State const& s) {
        U u{};
        if constexpr (order <= 3) std::copy_n(s.radiation.begin(), u.size(), u.begin());
        else throw std::invalid_argument("Equilibrium sphere supports M1 through M3");
        return u;
    }

    // Use exactly the same patch, axis and side order at setup and step.
    void boundary(int p, auto const& visit) const {
        auto const& [l, box] = layout_[p];
        int const n = job_.width << l;
        for (int a = 0; a < (job_.pulse == Pulse::line ? 2 : 3); ++a)
            for (int sign : {-1, 1}) {
                int const edge = sign < 0 ? 0 : n - 1;
                if (edge < box.lowerBound(a) || edge >= box.upperBound(a)) continue;
                forEach(box.slice(a, edge), [&](Index const& x) {
                    visit(x, a, sign, offset_[p] + int(box.flatten(x)));
                });
            }
    }

    void initializeBulb(int p, Setup const& setup) {
        auto const& [level, box] = layout_[p];
        double const h = h_ / (1 << level);
        forEach(box, [&](Index const& x) {
            int const i = offset_[p] + box.flatten(x);
            auto const s = setup.initial(x[0], x[1], x[2]);
            if (s.rho || s.heat || !(s.source >= 0 && std::isfinite(s.source)))
                throw std::invalid_argument("Expected a pure scattering light bulb");
            state_[i] = radiationState(s);
            power_[i] = s.source;
            initialReport_ += static_cast<long double>(job_.ratio) * h * h * h * state_[i][0];
        });
        boundary(p, [&](Index x, int axis, int sign, int) {
            x[axis] += sign;
            auto ghost = radiationState(setup.initial(x[0], x[1], x[2]));
            add(ghost, -sign, fluxes(ghost, false)[axis]);
            incoming_.push_back(ghost);
        });
    }

    void initializePulse(int p, int finest) {
        auto const& [level, box] = layout_[p];
        int const mid = (job_.width << level) / 2;
        bool const line = job_.pulse == Pulse::line;
        double const density = job_.pulseDensity(h_ / (1 << level));
        forEach(box, [&](Index const& x) {
            auto const central = [mid](int i) { return i == mid - 1 || i == mid; };
            if (central(x[0]) && central(x[1]) && (line || central(x[2]))) {
                if (level != finest) throw std::logic_error("Partial optical pulse refinement");
                isotropic(state_[offset_[p] + box.flatten(x)], density);
                ++initialReport_;
            }
        });
    }

    void prepareMaterial(Setup const& base) {
        auto const opacity = base.opacity(1);
        if (job_.shell()) {
            if (base.material != Material::thermal || !base.radial || base.rhoFloor ||
                !std::isinf(base.sourceEnd) || !(base.cv > 0 && base.aR > 0))
                throw std::invalid_argument("Unexpected thermal sphere setup");
        } else if (job_.equilibrium) {
            if (base.material != Material::none || !base.radial || base.length != 2 ||
                base.timeUnit != 1 || base.energyUnit != 1 || base.densityUnit != 1 ||
                opacity.kappa != 0 || opacity.chi != 5 || base.opacity(0).chi != opacity.chi)
                throw std::invalid_argument("Unexpected equilibrium sphere setup");
        } else if (base.material != Material::bath || !base.radial || base.length != 4 || base.timeUnit != 1 ||
            base.energyUnit != 1 || base.densityUnit != 1 || base.opacity(0).chi != 0 ||
            !(opacity.chi == opacity.kappa && opacity.chi > 0 && std::isfinite(opacity.chi)))
            throw std::invalid_argument("Unexpected emitting sphere setup");
        for (int axis = 0; axis < 3; ++axis)
            for (int sign : {-1, 1})
                if (base.boundary(axis, sign) != (job_.equilibrium ? Boundary::fixed : Boundary::vacuum))
                    throw std::invalid_argument("Unexpected sphere boundary");
        chi_ = opacity.chi;
        h_ = base.length / job_.width;
        layout_ = layout(job_, base);
    }

    void prepare(bool distributed) {
        std::optional<Setup> base, fine;
        if (job_.optical()) {
            if (order == 4 && job_.pulse == Pulse::line)
                throw std::invalid_argument("Line source supports M1 through M3");
            h_ = 4. / job_.width;
            layout_ = pulseLayout(job_);
            refresh_ = true;
        } else {
            base.emplace(job_.setup(order));
            fine.emplace(job_.setup(order, 1));
            prepareMaterial(*base);
        }
        amr::ExchangePlanD<3> plan(layout_, job_.width,
            amr::validateLayout(layout_, job_.width, 1, job_.topology()), false);
        if (distributed)
            part_.emplace(layout_, plan, d::partition(layout_, 1, d::sites(), false, AmrPartition::level), true);
        interfaces_ = std::move(plan.interfaces);
        for (auto const& e : interfaces_) {
            if (owns(e.left.patch) == owns(e.right.patch)) continue;
            ++stats_.remote;
            stats_.mixed += e.half >= 0;
        }
        int finest = 0, cells = 0;
        offset_.resize(layout_.size());
        for (int p = 0; p < patches(); ++p) {
            finest = std::max(finest, layout_[p].level);
            if (owns(p)) {
                offset_[p] = cells;
                cells += layout_[p].box.volume();
            }
        }
        // Only owned cells need a trial field. Append deduplicated face
        // donors to the input array. Static opacity needs no wire fields.
        trial_.resize(cells);
        for (int p = 0; p < patches(); ++p)
            if (!owns(p)) {
                offset_[p] = cells;
                cells += part_->interfaceCount(p);
            }
        state_.resize(cells);
        if (job_.equilibrium) {
            refresh_ = true;
            power_.resize(trial_.size());
            std::size_t count = 0;
            for (int p = 0; p < patches(); ++p)
                if (owns(p)) boundary(p, [&](Index const&, int, int, int) { ++count; });
            incoming_.reserve(count);
        } else if (job_.shell()) {
            refresh_ = true;
            material_.emplace(*base, trial_.size());
            bath_.resize(cells);
        } else if (job_.bath()) bath_.resize(cells);
        if constexpr (order > 1) closure_.tensor.resize(cells);
        for (int p = 0; p < patches(); ++p) {
            auto const& [l, box] = layout_[p];
            if (job_.optical()) {
                if (owns(p)) initializePulse(p, finest);
                continue;
            }
            auto const& setup = l ? *fine : *base;
            auto const stride = box.strides();
            if (job_.equilibrium) {
                if (owns(p)) initializeBulb(p, setup);
                continue;
            }
            int const count = owns(p) ? box.volume() : part_->interfaceCount(p);
            for (int i = 0; i < count; ++i) {
                int const j = owns(p) ? i : part_->donorIndex({p, i});
                Index x;
                for (int a = 0; a < 3; ++a)
                    x[a] = box.lowerBound(a) + j / stride[a] % box.span(a);
                auto const s = setup.initial(x[0], x[1], x[2]);
                if (material_) {
                    int const cell = offset_[p] + i;
                    double const h = h_ / (1 << l);
                    bath_[cell] = material_->initialize(cell, s, h);
                    if (owns(p)) {
                        state_[cell] = radiationState(s);
                        initialReport_ += (static_cast<long double>(job_.ratio) * state_[cell][0] + s.heat) * h * h * h;
                    }
                    continue;
                }
                if (s.radiation != decltype(s.radiation){} || (s.rho != 0 && s.rho != 1))
                    throw std::invalid_argument("Expected binary emitter in vacuum");
                bath_[offset_[p] + i] = s.rho != 0;
            }
        }
        int const n = job_.width << finest;
        if (!std::isfinite(initialReport_)) throw std::invalid_argument("Nonfinite sphere energy");
        double const length = job_.optical() ? 4 : base->length;
        double const step = Box({n, n, n}, {length, length, length}).step();
        maxStep_ = job_.optical() ? step : step / (1 / job_.ratio);
    }

    void close(int i, U const& u) {
        auto const finite = [](double v) { return std::isfinite(v); };
        if constexpr (order == 4) {
            // A successful full fit is itself the general M4 realizability
            // check. Avoid repeating it after the sufficient P4 test fails.
            // The flux cache skips vacuum, so check every vacuum component.
            if (u == U{}) return;
            if (!(u[0] > 0) || !std::ranges::all_of(u, finite))
                throw std::domain_error("Invalid sphere M4 state");
            closure_.close(i, u);
            if (!std::ranges::all_of(closure_.tensor[i].s, finite))
                throw std::domain_error("Invalid sphere M4 closure");
        } else {
            if (!std::ranges::all_of(u, finite) || !admissible(u, false))
                throw std::domain_error("Nonrealizable sphere state");
            if constexpr (order > 1) closure_.close(i, u);
        }
    }

    void face(int i, int j, int a, double spacing, double left, double right) {
        double const chi = material_ ? material_->media[bath_[i] && bath_[j]].opacity.chi :
            job_.equilibrium || (job_.bath() && bath_[i] && bath_[j]) ? chi_ : 0.;
        bool const applied = m::glf(state_[i], state_[j], a, spacing * chi,
            left, right, left ? &trial_[i] : nullptr, right ? &trial_[j] : nullptr, closure_, i, j, false);
        stats_.corrected += applied && left != 0;
    }

    void interior(int p, double dt, long double& escaped, std::size_t& edge) {
        auto const& [l, box] = layout_[p];
        auto const stride = box.strides();
        double const h = h_ / (1 << l), lambda = dt / (job_.ratio * h);
        forEach(box, [&](Index const& x) {
            int const i = offset_[p] + box.flatten(x);
            for (int a = 0; a < 3; ++a)
                if (x[a] + 1 < box.upperBound(a))
                    face(i, i + stride[a], a, h, lambda, lambda);
        });
        boundary(p, [&](Index const&, int a, int sign, int i) {
            auto const& u = state_[i];
            auto const f = closure_.flux(u, a, i);
            // The outward GLF flux is (u + sign*f - incoming)/2. As on
            // interior faces, subtract the local outward physical flux.
            if (job_.equilibrium) {
                auto const& in = incoming_.at(edge++);
                escaped += .5 * dt * h * h * (u[0] + sign * f[0] - in[0]);
                for (std::size_t k = 0; k < u.size(); ++k)
                    trial_[i][k] += .5 * lambda * (sign * f[k] - u[k] + in[k]);
            } else {
                escaped += .5 * dt * h * h * (u[0] + sign * f[0]);
                for (std::size_t k = 0; k < u.size(); ++k)
                    trial_[i][k] += .5 * lambda * (sign * f[k] - u[k]);
            }
        });
    }

public:
    explicit Grid(Job job, bool serial = false) : job_(job) {
        bool const distributed = !serial && d::sites() > 1;
        bool bad = false;
        try {
            job.check();
            prepare(distributed);
        } catch (...) {
            if (!distributed) throw;
            bad = true;
        }
        if (distributed) {
            double const shape = 16384. * order + 128. * job.width + job.block;
            double const cadence = 512. * job.interval + 128 * int(job.thermal) + 32 * int(job.pulse) +
                16 * job.equilibrium + 8 * job.full +
                4 * job.movie + 2 * job.tree + job.opaque;
            std::array<double, 4> const settings{shape, cadence, job.threshold, job.ratio};
            bad |= settings != d::maximum(settings);
            auto const vote = d::maximum({double(bad), job.end, -job.end, 0});
            if (vote[0] || vote[1] != -vote[2]) throw std::invalid_argument("Inconsistent sphere setup");
        }
    }

    int patches() const { return int(layout_.size()); }
    bool owns(int p) const { return !part_ || part_->owns(p); }
    std::size_t owner(int p) const { return part_ ? part_->owner(p) : 0; }
    Layout const& mesh() const { return layout_; }
    Job const& job() const { return job_; }
    m::Traffic const& traffic() const { return stats_; }
    double time() const { return time_; }
    long long steps() const { return steps_; }
    double maxStep() const { return maxStep_; }
    double heat(int p, Index const& x) const {
        if (!material_ || !owns(p)) throw std::logic_error("No local sphere heat");
        return material_->heat[offset_[p] + layout_[p].box.flatten(x)];
    }
    long double initialReport() const { return initialReport_; }
    long double source() const { return source_; }
    long double escape() const { return escape_; }

    U const& sample(int p, Index const& x) const {
        if (!owns(p)) throw std::logic_error("Nonlocal sphere sample");
        return state_[offset_[p] + layout_[p].box.flatten(x)];
    }

    bool step(double tick, bool veto = false) {
        double const dt = job_.physical(tick);
        bool const bad = !(tick > 0 && tick <= maxStep_ && std::isfinite(dt) && dt / job_.ratio > 0 &&
            time_ + tick > time_ && std::isfinite(time_ + tick)) || steps_ == std::numeric_limits<long long>::max();
        std::array<double, 4> const local{double(bad), tick, -tick, 0};
        auto const check = part_ ? d::maximum(local) : local;
        if (check[0] || check[1] != -check[2]) throw std::invalid_argument("Invalid sphere step");

        long double escaped = 0, source = 0;
        try {
            if (part_) {
                part_->halos<d::HaloStencil::interfaces>(0, layout_, U{}.size(), 0,
                    [&](Cell c, bool, auto const& transfer) {
                        for (auto& v : state_[key(c)]) transfer(v);
                    });
                stats_.bytes = part_->bytes;
                stats_.packets = part_->packets;
            }
            // The previous successful trial closed the owned states.
            // A failed vote dirties the cache, never the accepted field.
            for (int i = refresh_ ? 0 : int(trial_.size()); i < int(state_.size()); ++i) close(i, state_[i]);
            std::copy_n(state_.begin(), trial_.size(), trial_.begin());
            std::size_t edge = 0;
            for (int p = 0; p < patches(); ++p)
                if (owns(p)) interior(p, dt, escaped, edge);
            if (edge != incoming_.size()) throw std::logic_error("Sphere boundary mismatch");
            double const h[] = {h_, .5 * h_};
            double const lambda[] = {dt / (job_.ratio * h[0]), dt / (job_.ratio * h[1])};
            for (auto const& e : interfaces_) {
                int const p = e.left.patch, q = e.right.patch;
                int const i = key(e.left), j = key(e.right);
                int const l = layout_[p].level, r = layout_[q].level;
                if (l != r && owns(p) != owns(q) && state_[i] != state_[j]) ++stats_.active;
                face(i, j, e.axis, .5 * (h[l] + h[r]),
                    owns(p) ? lambda[l] * (l < r ? .25 : 1.) : 0.,
                    owns(q) ? lambda[r] * (r < l ? .25 : 1.) : 0.);
            }
            // A finite physical step can have an unrepresentable dt * chi.
            // Keep the usual rounding order away from the overflow boundary.
            if (material_) source = material_->deposit(trial_, dt, job_.ratio);
            double const z = job_.optical() || material_ ? tick : dt < std::numeric_limits<double>::max() / chi_ ?
                dt * chi_ / job_.ratio : (dt / job_.ratio) * chi_;
            for (int p = 0; p < patches(); ++p) {
                if (!owns(p)) continue;
                auto const& [l, box] = layout_[p];
                double const weight = job_.ratio * h[l] * h[l] * h[l];
                int const end = offset_[p] + box.volume();
                for (int i = offset_[p]; i < end; ++i) {
                    auto& u = trial_[i];
                    if (material_) {
                        material_->apply(i, bath_[i], u, dt, job_.ratio);
                    } else if (job_.optical()) {
                        plane::scatter(u, tick);
                    } else if (job_.equilibrium) {
                        double const power = power_[i] * dt;
                        isotropic(u, power / job_.ratio);
                        plane::scatter(u, z);
                        source += h[l] * h[l] * h[l] * power;
                    } else if (bath_[i]) {
                        double const before = u[0], energy = (before + z) / (1 + z);
                        plane::scatter(u, z);
                        isotropic(u, energy - before);
                        u[0] = energy;
                        source += weight * (energy - before);
                    }
                    close(i, u);
                }
            }
            veto |= !std::isfinite(source + source_) || !std::isfinite(escaped + escape_);
        } catch (std::exception const&) {
            veto = true;
        }
        if (part_ ? d::maximum({double(veto), 0, 0, 0})[0] != 0 : veto) {
            ++stats_.vetoes;
            refresh_ = true;
            return false;
        }
        std::copy(trial_.begin(), trial_.end(), state_.begin());
        if (material_) material_->heat.swap(material_->trial);
        refresh_ = false;
        source_ += source;
        escape_ += escaped;
        time_ += tick;
        ++steps_;
        return true;
    }
};

}    // namespace problems::volume::sphere
