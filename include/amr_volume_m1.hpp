// Owner-local finite-volume transport for the Cartesian
// M1, M2 and M3 setups. The base and refined patches use the native gray state order.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_apex.hpp"
#include "amr_distribution.hpp"
#include "amr_partition.hpp"
#include "amr_volume_exchange.hpp"
#include "amr_volume_hydro_faces.hpp"
#include "amr_volume_marshak.hpp"
#include "constants.hpp"
#include "volume_radiation.hpp"

namespace problems::volume::adaptive_m1 {

namespace d = amr::distributed;
using Layout = std::vector<amr::PatchBox<3>>;
using Cell = amr::Cell;
using Region = amr::Region<3>;
constexpr int limit = 128;

enum class Flow { periodic, tube, subcritical, supercritical };

inline Flow flowFor(std::string_view name) {
    if (name == "pressure_tube") return Flow::tube;
    if (name == "subcritical_shock") return Flow::subcritical;
    if (name == "supercritical_shock") return Flow::supercritical;
    return Flow::periodic;
}

struct Job {
    int width, block;
    bool front, tree;
    double threshold, ratio, end;
    int interval = 0;
    bool movie = false, moving = false, marshak = false, suOlson = false;
    bool pulse = false, acoustic = false;

    Flow flow = Flow::periodic;

    bool physicalGas() const { return flow != Flow::periodic; }
    bool hydro() const { return pulse || acoustic || physicalGas(); }

    void serialize(auto& ar, unsigned) {
        ar & width & block & front & tree & threshold & ratio & end & interval & movie & moving & marshak
           & suOlson & pulse & acoustic & flow;
    }

    bool walls() const { return marshak || suOlson; }
    amr::Topology<3> topology() const { return {{walls() || physicalGas(), false, false}}; }

    std::string_view name() const {
        if (flow == Flow::tube) return "pressure_tube";
        if (flow == Flow::subcritical) return "subcritical_shock";
        if (flow == Flow::supercritical) return "supercritical_shock";
        if (pulse) return "advected_pulse";
        if (acoustic) return "radiative_acoustic";
        if (suOlson) return "su_olson";
        if (marshak) return "marshak";
        if (moving) return "radiation";
        return front ? "radiation_front" : "gaussian_pulse";
    }

    void check() const {
        if (flow < Flow::periodic || flow > Flow::supercritical ||
            int(moving) + front + marshak + suOlson + pulse + acoustic + physicalGas() > 1 ||
            width < 4 || width > limit / 2 ||
            block < 2 || block % 2 || width % block || interval < 0 ||
            amr::refinementRatio() != 2 || !(threshold > 0 && std::isfinite(threshold)) ||
            !(ratio >= 1 && std::isfinite(ratio) && end > 0 && std::isfinite(end) && end / ratio > 0))
            throw std::invalid_argument("Invalid Cartesian moment AMR configuration");
    }
};

// The native profiles are planar. Tag both sides of each jump
// in the initial energy (Su-Olson uses source power), relative to its peak.
// The standard layout builder buffers and clusters these tiles.
inline Layout layout(Job const& job, Setup const& base) {
    int const n = job.width, b = job.block;
    std::vector<std::vector<Index>> tags(1);
    // Use the density contrast to resolve the central depression
    // even for a wave whose fractional amplitude is only 1e-6.
    double high = 0;
    if (job.pulse || job.acoustic)
        for (int i = 0; i < n; ++i) high = std::max(high, base.initial(i, 0, 0).rho);
    auto const indicator = [&](int i) {
        auto const state = base.initial(i, 0, 0);
        // Shock density starts constant. Resolve the hot side of the
        // radiation profile for both kinds of physical gas boundary.
        if (job.pulse || job.acoustic) return high - state.rho;
        return job.suOlson ? state.source : state.radiation[0];
    };
    double peak = 0;
    for (int i = 0; i < n; ++i) peak = std::max(peak, indicator(i));
    if (!(peak > 0 && std::isfinite(peak))) throw std::runtime_error("Invalid Cartesian moment peak");
    std::array<bool, limit / 2> marked{};
    // In the initially uniform Marshak case the jump is at the bath.
    // Compare each wall with its own adjacent cell, never across x.
    if (job.marshak) {
        peak = std::max({peak, base.bath(-1), base.bath(1)});
        marked[0] = std::abs(indicator(0) - base.bath(-1)) / peak >= job.threshold;
        marked[(n - 1) / b] |= std::abs(indicator(n - 1) - base.bath(1)) / peak >= job.threshold;
    }
    double prior = indicator(job.walls() ? 0 : n - 1);
    for (int i = job.walls() ? 1 : 0; i < n; ++i) {
        double const u = indicator(i);
        if (job.hydro()) {
            if (u / peak >= job.threshold) marked[i / b] = true;
        } else if (std::abs(u - prior) / peak >= job.threshold) {
            marked[(i ? i - 1 : n - 1) / b] = true;
            marked[i / b] = true;
        }
        prior = u;
    }
    for (int i = 0; i < n; i += b)
        if (marked[i / b])
            for (int j = 0; j < n; j += b)
                for (int k = 0; k < n; k += b) tags[0].push_back({i, j, k});
    auto const mode = job.tree ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    return amr::makeLayout<3>(n, std::move(tags), mode, b, job.topology());
}

template <class U>
inline bool valid(U const& u) {
    return std::ranges::all_of(u, [](double a) { return std::isfinite(a); }) && admissible(u, true);
}

template <class U>
inline constexpr int momentOrder = std::is_same_v<U, M1> ? 1 :
    std::is_same_v<U, M2> ? 2 : std::is_same_v<U, M3> ? 3 : 4;

// Keep both transverse traces as independent data, even when their
// analytic values could be inferred by symmetry.
template <class U>
inline constexpr auto planarFields = [] {
    if constexpr (std::is_same_v<U, M3>) return std::array{0, 1, 4, 7, 9, 12};
    else if constexpr (std::is_same_v<U, M2>) return std::array{0, 1, 4, 7};
    else return std::array{0, 1};
}();

// Each planar x column usually needs just one inversion per level.
// Reuse the polar-axis closure only on exact equality of all moments,
// including the off-diagonal stresses. Nonaxial input takes the native
// full angular inversion in closeM2Slab or closeM3Slab.
template <class U>
struct Closure {
    using Higher = std::conditional_t<std::is_same_v<U, M2>, radiation::ThirdMoment, radiation::FourthMoment>;
    struct Entry {
        U state{};
        Higher q{};
    };
    std::vector<Entry> columns;

    // Allow exact reconstruction of every omitted field, even for a
    // later return to a full packet. Preserve negative zero as data.
    static bool transverse(U const& u) {
        auto const bits = std::bit_cast<std::array<std::uint64_t, U{}.size()>>(u);
        auto flags = bits[2] | bits[3] | bits[5] | bits[6] | bits[8];
        if constexpr (std::is_same_v<U, M3>)
            flags |= bits[10] | bits[11] | bits[13] | bits[14] | bits[15];
        return flags != 0;
    }

    Higher const& at(int key, U const& u) {
        auto& e = columns[key];
        if (u != e.state) {
            if constexpr (std::is_same_v<U, M2>) e.q = radiation::closeM2Slab(u);
            else e.q = radiation::closeM3Slab(u);
            e.state = u;
        }
        return e.q;
    }

    U flux(U const& u, int axis, int key) {
        if constexpr (std::is_same_v<U, M2>) return radiation::m2Flux(u, at(key, u), axis);
        else return radiation::m3Flux(u, at(key, u), axis);
    }
};

struct FirstMoment {
    M1 flux(M1 const& u, int axis, int) const { return fluxes(u, false)[axis]; }
};

// Subtract the physical flux of each cell from its outward numerical
// flux. These physical terms cancel over the closed cell, including all
// four subfaces of a coarse face. Equal neighbors cancel exactly.
// Return whether the native admissible-donor optical correction applied.
template <class U>
inline bool glf(U const& a, U const& b, int axis, double tau, double left, double right,
    U* outA, U* outB, auto& closure, int i, int j, bool slab = true) {
    if (a == b) return false;
    auto const fa = closure.flux(a, axis, i), fb = closure.flux(b, axis, j);
    U jump;
    for (std::size_t f = 0; f < jump.size(); ++f) jump[f] = b[f] - a[f];
    bool thick = false;
    if (tau > 1 && jump[0] != 0) {
        bool const forward = jump[0] < 0;
        double const loss = std::abs(jump[0]) * (1 - 1 / (tau * tau));
        U donor = forward ? a : b;
        add(donor, forward ? 1. : -1., forward ? fa : fb);
        isotropic(donor, -loss);
        if (admissible(donor, slab)) {
            isotropic(jump, forward ? loss : -loss);
            thick = true;
        }
    }
    for (std::size_t f = 0; f < jump.size(); ++f) {
        double const delta = fa[f] - fb[f];
        if (outA) (*outA)[f] += (0.5 * left) * (delta + jump[f]);
        if (outB) (*outB)[f] += (0.5 * right) * (delta - jump[f]);
    }
    return thick;
}

struct Traffic {
    std::size_t remote = 0, mixed = 0, bytes = 0, packets = 0;
    std::size_t active = 0, corrected = 0, vetoes = 0;
};

template <class U>
class OwnerGrid {
    static_assert(std::is_same_v<U, M1> || std::is_same_v<U, M2> || std::is_same_v<U, M3>);
    static constexpr int order = momentOrder<U>;
    [[no_unique_address]] std::conditional_t<(order > 1), Closure<U>, FirstMoment> closure_;
    Job job_;
    Layout layout_;
    std::vector<amr::Interface> interfaces_;
    std::optional<d::Partition<3>> part_;
    std::vector<std::vector<U>> state_, trial_;
    std::optional<MovingGas<U>> gas_;
    std::optional<WallMaterial> wall_;
    std::unique_ptr<HydroFaces<U>> physical_;
    double length_ = 1, chi_ = 0, maxStep_ = 0, time_ = 0;
    long long steps_ = 0;
    Traffic stats_;
    bool compact_ = false;
    double cfl_ = 0;

    void interior(int p, double lambda, double dt) {
        auto const& [level, box] = layout_[p];
        auto const stride = box.strides();
        // Keep the native unit-box divide. Multiplying by a rounded
        // reciprocal changes the donor correction for the periodic gas.
        double const h = length_ / (job_.width << level);
        double const tau = (chi_ * length_) / (job_.width << level);
        auto const& data = state_[p];
        auto& next = trial_[p];
        next = data;
        forEach(box, [&](Index const& x) {
            auto const i = box.flatten(x);
            for (int axis = 0; axis < 3; ++axis) {
                if (x[axis] + 1 == box.upperBound(axis)) continue;
                auto const j = i + stride[axis];
                int const key = job_.width * level + x[0];
                double const depth = job_.hydro() ? gas_->face(p, i, p, j, axis, dt / h, dt / h, h) : tau;
                stats_.corrected += glf(data[i], data[j], axis, depth, lambda, lambda,
                    &next[i], &next[j], closure_, key, key + (axis == 0));
            }
        });
    }

    bool accepted(std::array<double, 4> local) const {
        auto const b = part_ ? d::maximum(local) : local;
        return !b[0] && b[1] == -b[2];
    }

    bool commitAllowed(bool bad, bool transverse) {
        if (order > 1 || job_.hydro()) {
            // The initialization / trial vote also selects the next
            // packet format. An aborted vote retains the previous format.
            double const speed = job_.hydro() && !bad ? gas_->speed(transverse) : 0.;
            std::array<double, 4> const local{double(bad || !std::isfinite(speed)), double(transverse), speed, 0};
            auto const vote = part_ ? d::maximum(local) : local;
            if (vote[0]) return false;
            compact_ = !vote[1];
            if (job_.hydro()) maxStep_ = cfl_ / std::max(1 / job_.ratio, vote[2]);
            return true;
        }
        return accepted({double(bad), 0, 0, 0});
    }

    void prepare(Setup const& base, bool distributed) {
        auto const& job = job_;
        auto const opacity = base.opacity(job.moving ? 1 : 0);
        auto const expected = job.hydro() ? Material::hydro : job.moving ? Material::exchange :
            job.walls() ? Material::linear : Material::none;
        if (base.material != expected || base.radial || !(base.length > 0 && std::isfinite(base.length)) ||
            (!job.pulse && !job.physicalGas() && base.timeUnit != 1) ||
            (job.hydro() && (getOptions().radiation.clightRsla != job.ratio || !(base.timeUnit > 0) ||
                !(job.end * base.timeUnit > 0) || !std::isfinite(job.end * base.timeUnit) || base.rhoFloor > 0)) ||
            (job.marshak && !opacity.marshak) ||
            (job.suOlson && (base.boundary(0, -1) != Boundary::reflect ||
                base.boundary(0, 1) != Boundary::reflect || !std::isfinite(base.sourceEnd))) ||
            (expected == Material::none && (opacity.kappa != 0 || opacity.scattering != opacity.chi)))
            throw std::invalid_argument("Unexpected Cartesian moment material");
        if (job.hydro()) {
            for (int axis = 0; axis < 3; ++axis)
                for (int side : {-1, 1}) {
                    auto bc = Boundary::periodic;
                    if (axis == 0 && job.physicalGas())
                        bc = side < 0 && job.flow != Flow::tube ? Boundary::reflect : Boundary::fixed;
                    if (base.boundary(axis, side) != bc)
                        throw std::invalid_argument("Unexpected Cartesian gas boundary");
                }
            job_.end *= base.timeUnit;
        }
        length_ = base.length;
        chi_ = opacity.chi;
        layout_ = layout(job, base);
        amr::ExchangePlanD<3> plan(layout_, job.width,
            amr::validateLayout(layout_, job.width, 1, job.topology()), false);
        if (distributed)
            part_.emplace(layout_, plan, d::partition(layout_, 1, d::sites(), false, AmrPartition::level));
        interfaces_ = std::move(plan.interfaces);
        for (auto const& e : interfaces_) {
            if (owns(e.left.patch) == owns(e.right.patch)) continue;
            ++stats_.remote;
            stats_.mixed += e.half >= 0;
        }
        int finest = 0;
        state_.resize(layout_.size());
        trial_.resize(layout_.size());
        for (int p = 0; p < patches(); ++p) {
            auto const& [level, box] = layout_[p];
            finest = std::max(finest, level);
            if (!owns(p)) {
                state_[p].resize(part_->interfaceCount(p));
                continue;
            }
            state_[p].resize(box.volume());
            trial_[p].resize(box.volume());
        }
        int const n = job.width << finest;
        cfl_ = Box({n, n, n}, {length_, length_, length_}).step();
        maxStep_ = cfl_ / (1 / job.ratio);
    }

public:
    explicit OwnerGrid(Job job, bool serial = false) : job_(job) {
        bool const distributed = !serial && d::sites() > 1;
        std::optional<Setup> base, fine;
        bool bad = false;
        double units = 0;
        try {
            job.check();
            if constexpr (order > 1) closure_.columns.resize(3 * job.width);
            base.emplace(job.name(), order, job.width);
            fine.emplace(job.name(), order, 2 * job.width);
            units = getUnits().code2cm();
            prepare(*base, distributed);
            if (job.walls())
                wall_.emplace(*base, *fine, layout_, [&](int p) { return owns(p); });
            if (job.physicalGas()) physical_ = std::make_unique<HydroFaces<U>>(*base, *fine);
            if (job.moving || job.hydro())
                gas_.emplace(std::move(*base), layout_, [&](int p) { return owns(p); },
                    [&](int p) { return part_->interfaceCount(p); });
        } catch (...) {
            if (!distributed) throw;
            bad = true;
        }
        if (distributed) {
            // Exact integer keys for shape and output cadence. Vote even
            // when local shape or opacity validation failed before partition.
            double const shape = 16384. * order + 128. * job.width + job.block;
            double const cadence = 1024. * job.interval + 256 * int(job.flow) +
                128 * job.acoustic + 64 * job.pulse +
                32 * job.suOlson + 16 * job.marshak +
                8 * job.moving + 4 * job.movie + 2 * job.tree + job.front;
            std::array<double, 4> const settings{shape, cadence, job.threshold, job.ratio};
            bad |= settings != d::maximum(settings);
            auto const agree = d::maximum({double(bad), job_.end, -job_.end, units});
            bad = agree[0] || agree[1] != -agree[2] || agree[3] != units;
            if (d::maximum({double(bad), 0, 0, 0})[0])
                throw std::invalid_argument("Inconsistent Cartesian moment setup");
        }
        auto const& coarse = gas_ ? gas_->setup : *base;
        initialize([&](int l, Index const& x) {
            auto const s = (l ? *fine : coarse).initial(x[0], x[1], x[2]);
            U u;
            std::copy_n(s.radiation.begin(), u.size(), u.begin());
            return u;
        }, [&](int l, Index const& x) {
            return fluid((l ? *fine : coarse).initial(x[0], x[1], x[2]));
        });
    }

    int patches() const { return int(layout_.size()); }
    bool owns(int p) const { return !part_ || part_->owns(p); }
    std::size_t owner(int p) const { return part_ ? part_->owner(p) : 0; }
    Layout const& mesh() const { return layout_; }
    Job const& job() const { return job_; }
    Traffic const& traffic() const { return stats_; }
    double time() const { return time_; }
    long long steps() const { return steps_; }
    double maxStep() const { return maxStep_; }

    U const& sample(int p, Index const& x) const {
        if (!owns(p)) throw std::logic_error("Cannot sample a nonlocal patch");
        return state_[p][layout_[p].box.flatten(x)];
    }

    Gas const& material(int p, Index const& x) const {
        if (!gas_ || !owns(p)) throw std::logic_error("No local Cartesian gas");
        return gas_->at(p, layout_[p].box.flatten(x));
    }

    double heat(int p, Index const& x) const {
        if (!wall_ || !owns(p)) throw std::logic_error("No local Cartesian heat");
        return wall_->sample(p, layout_[p].box.flatten(x));
    }

    bool planarTransfer() const { return physical_->planar(); }
    HydroTransfers transfers() const { return physical_->integrals(); }

    long double sourceEnergy() const { return wall_.value().injected(); }
    auto const& boundaryEnergy() const { return wall_.value().energy(); }

    static bool transverseState(U const& u) {
        if constexpr (order > 1) return Closure<U>::transverse(u);
        else return u[2] != 0 || u[3] != 0 || std::signbit(u[2]) || std::signbit(u[3]);
    }

    void visit(auto const& fn) const {
        for (int p = 0; p < patches(); ++p) {
            if (!owns(p)) continue;
            auto const& [level, box] = layout_[p];
            forEach(box, [&](Index const& x) { fn(p, level, x, state_[p][box.flatten(x)]); });
        }
    }

    // Used also to test all axes with nonplanar perturbations. Bad input
    // on one owner leaves every accepted field unchanged.
    template <class Init = std::nullptr_t>
    void initialize(auto const& profile, Init const& materialProfile = nullptr) {
        bool bad = steps_ != 0, transverse = false;
        if (wall_) wall_->begin();
        try {
            for (int p = 0; p < patches(); ++p) {
                if (!owns(p)) continue;
                auto const& [level, box] = layout_[p];
                forEach(box, [&](Index const& x) {
                    auto const u = profile(level, x);
                    bad |= !valid(u);
                    transverse |= transverseState(u);
                    if constexpr (order > 1) {
                        if (!bad) closure_.at(job_.width * level + x[0], u);
                    }
                    auto const i = box.flatten(x);
                    trial_[p][i] = u;
                    if (wall_) {
                        if constexpr (std::is_same_v<Init, std::nullptr_t>)
                            bad |= !wall_->initialize(p, i, wall_->sample(p, i));
                        else
                            bad |= !wall_->initialize(p, i, materialProfile(level, x)[4]);
                    }
                    if (gas_) {
                        if constexpr (std::is_same_v<Init, std::nullptr_t>)
                            bad |= !gas_->initialize(p, i, gas_->at(p, i));
                        else
                            bad |= !gas_->initialize(p, i, materialProfile(level, x));
                    }
                });
            }
        } catch (...) {
            bad = true;
        }
        if (!commitAllowed(bad, transverse))
            throw std::invalid_argument("Invalid Cartesian moment initial state");
        for (int p = 0; p < patches(); ++p)
            if (owns(p)) state_[p].swap(trial_[p]);
        if (gas_) gas_->commit();
        if (wall_) wall_->commit();
    }

    bool step(double dt, bool veto = false) {
        OCTOII_APEX_PHASE(volumeTime, "radiation.volume");
        if (!accepted({double(!(dt > 0 && dt <= maxStep_ && dt / job_.ratio > 0 &&
                time_ + dt > time_ && std::isfinite(time_ + dt)) ||
                steps_ == std::numeric_limits<long long>::max()), dt, -dt, 0}))
            throw std::invalid_argument("Invalid Cartesian moment step");

        bool const lateVeto = veto && (gas_ || wall_);
        if (lateVeto) veto = false;
        if (gas_) gas_->begin();
        if (physical_) physical_->begin();
        if (wall_) wall_->begin(time_, dt);
        double const h[] = {length_ / job_.width, 0.5 * length_ / job_.width};
        double const lambda[] = {dt / (job_.ratio * h[0]), dt / (job_.ratio * h[1])};
        auto const work = [&] {
            OCTOII_APEX_PHASE(interiorTime, "radiation.volume_interior");
            for (int p = 0; p < patches(); ++p)
                if (owns(p)) interior(p, lambda[layout_[p].level], dt);
        };
        if (part_) {
            // Gas interfaces can mark either adjacent strip, so defer
            // the flux sweep but overlap all local shock tests instead.
            auto const local = [&] {
                if (job_.hydro()) gas_->detectInterior(layout_, &*part_);
                else work();
            };
            d::InteriorWork const overlap(local);
            // Partition checks packet sizes after exchange. If unpacking
            // fails, join the same vote as peers with completed trial fields.
            try {
                std::size_t fields = compact_ ? planarFields<U>.size() : U{}.size();
                if (job_.hydro()) fields += compact_ ? 4 : Gas::kFields;
                part_->halos<d::HaloStencil::interfaces>(0, layout_, fields, 0,
                    [&](Cell c, bool, auto const& transfer) {
                        auto& u = state_[c.patch][c.index];
                        if (compact_) {
                            if (!owns(c.patch)) u = {};
                            for (int f : planarFields<U>) transfer(u[f]);
                        } else for (auto& value : u) transfer(value);
                        if (job_.hydro()) gas_->halo(c.patch, c.index, owns(c.patch), compact_, transfer);
                    }, &overlap);
                if (job_.hydro()) veto |= !gas_->validGhosts();
                for (int p = 0; p < patches(); ++p)
                    if (!owns(p))
                        for (auto const& u : state_[p]) veto |= !valid(u);
            } catch (std::exception const&) {
                veto = true;
            }
        }
        bool transverse = false;
        try {
            if (job_.hydro()) {
                if (!part_) gas_->detectInterior(layout_, nullptr);
                gas_->detectInterfaces(interfaces_, part_ ? &*part_ : nullptr, veto);
            }
            if (part_) {
                stats_.bytes = part_->bytes;
                stats_.packets = part_->packets;
            }
            if (!part_ || (job_.hydro() && !veto)) work();
            if (!veto) {
                OCTOII_APEX_PHASE(facesTime, "radiation.volume_faces");
                for (auto const& e : interfaces_) {
                    auto const [p, i] = e.left;
                    auto const [q, j] = e.right;
                    int const l = layout_[p].level, r = layout_[q].level;
                    double const spacing = 0.5 * (h[l] + h[r]);
                    double const tau = job_.hydro() ? gas_->face(p, i, q, j, e.axis,
                        owns(p) ? dt / h[l] * (l < r ? .25 : 1.) : 0.,
                        owns(q) ? dt / h[r] * (r < l ? .25 : 1.) : 0., spacing) : spacing * chi_;
                    if (e.half >= 0 && owns(p) != owns(q) && state_[p][i] != state_[q][j]) ++stats_.active;
                    bool const applied = glf(state_[p][i], state_[q][j], e.axis, tau,
                        lambda[l] * (l < r ? 0.25 : 1.), lambda[r] * (r < l ? 0.25 : 1.),
                        owns(p) ? &trial_[p][i] : nullptr, owns(q) ? &trial_[q][j] : nullptr,
                        closure_, job_.width * l + layout_[p].box.upperBound(0) - 1,
                        job_.width * r + layout_[q].box.lowerBound(0));
                    stats_.corrected += applied && owns(p);
                }
                OCTOII_APEX_NEXT(facesTime, "radiation.volume_source");
                std::optional<GrayStage> stage;
                std::optional<ExchangeStep<U>> fixed;
                if (gas_) {
                    auto const& setup = gas_->setup;
                    stage.emplace(setup.mu, setup.gamma, dt, job_.ratio);
                    if (job_.moving) fixed.emplace(1., setup.opacity(1.), *stage);
                }
                for (int p = 0; p < patches(); ++p) {
                    if (!owns(p)) continue;
                    if constexpr (order == 1) {
                        if (!gas_ && !wall_) {
                            for (auto& u : trial_[p]) {
                                plane::scatter(u, dt * chi_ / job_.ratio);
                                veto |= !valid(u);
                            }
                            continue;
                        }
                    }
                    auto const& [level, box] = layout_[p];
                    if (physical_)
                        physical_->apply(p, level, box, *gas_, state_[p], trial_[p], closure_, dt, lambda[level]);
                    if (wall_) {
                        wall_->faces(box, job_.width << level, state_[p], trial_[p], dt,
                            lambda[level], closure_, job_.width * level);
                        wall_->deposit(box, level, trial_[p], job_.ratio);
                    }
                    forEach(box, [&](Index const& x) {
                        auto const i = box.flatten(x);
                        auto& u = trial_[p][i];
                        int const key = job_.width * level + x[0];
                        if (gas_) gas_->apply(p, i, key, u, *stage, fixed);
                        else if (wall_) veto |= !wall_->exchange(p, i, u, dt, job_.ratio);
                        else plane::scatter(u, dt * chi_ / job_.ratio);
                        veto |= !valid(u);
                        transverse |= transverseState(u);
                        if constexpr (order > 1) {
                            if (!veto) closure_.at(key, u);
                        }
                    });
                }
            }
        } catch (std::exception const&) {
            // Either the discrete closure or the implicit material solve
            // can fail locally. Vote before publishing either field.
            veto = true;
        }
        if (!commitAllowed(veto || lateVeto, transverse)) {
            ++stats_.vetoes;
            return false;
        }
        for (int p = 0; p < patches(); ++p)
            if (owns(p)) state_[p].swap(trial_[p]);
        if (gas_) gas_->commit();
        if (wall_) wall_->commit();
        if (physical_) physical_->commit(dt);
        time_ += dt;
        ++steps_;
        return true;
    }
};

using Grid = OwnerGrid<M1>;
using M2Grid = OwnerGrid<M2>;
using M3Grid = OwnerGrid<M3>;

}    // namespace problems::volume::adaptive_m1
