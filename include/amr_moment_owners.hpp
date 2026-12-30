// Periodic 1D M1 transport on a fixed leaf layout. Use the named Gaussian
// pulse's modal DG and IMEX scattering operator with one synchronized clock.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <valarray>
#include <vector>

#include "amr_apex.hpp"
#include "amr_collectives.hpp"
#include "amr_exchange.hpp"
#include "amr_partition.hpp"
#include "dg/dg_m1.hpp"
#include "dg/dg_transforms.hpp"
#include "gaussian_pulse.hpp"
#include "opacities.hpp"
#include "problems.hpp"
#include "scattering.hpp"

namespace amr::moments {

struct Traffic {
    // Per owner. Count only numeric trace payloads and nonempty peer
    // buffers here. HPX collective participation is accounted separately.
    std::size_t bytes = 0, buffers = 0, mixed = 0, traces = 0;
    std::size_t exchanges = 0, reductions = 0, mixedSeam = 0;
};

class PulseLine {
public:
    enum class Placement { natural, reversed, serial };
    using State = RadiationState<double, 1>; // F_x, E
    using Layout = std::vector<PatchBox<1>>;
    static constexpr int kDimensionCount = 1;
    static constexpr int kModeCount = problems::kPulse.order;
    static constexpr int width = problems::kPulse.width;
    using RungeKutta = ImexTransport<kModeCount>;
    using Modes = std::array<double, kModeCount>;

private:
    friend class MovingPulse;
    friend class PulseCheckpoint;
    friend struct problems::Scattering<kModeCount, 1>;
    using Field = std::array<std::array<std::valarray<double>, kModeCount>, State::kFields>;
    static constexpr auto rule = Quadrature::gaussLobatto;
    static constexpr int nodes = kNodeSize<1, kModeCount, rule>;
    static constexpr double chi = kGaussianOpacities.chi;
    static_assert(kGaussianOpacities.kappa == 0 && kGaussianOpacities.scattering == chi);

    struct Patch {
        int first, count, lower, level;
        double dx;
        std::array<State, 2> edge;
    };
    struct Link {
        int left, right; // Local patch slots. A missing slot denotes a remote trace.
        std::size_t peer;
        double depth;
        bool mixed, seam;
    };
    struct Retry {};

    std::vector<Patch> patches_;
    std::vector<Link> links_;
    std::vector<std::size_t> sizes_;
    std::size_t sites_;
    int width_;
    double finest_;
    int count_ = 0;
    bool ready_ = false;
    Field accepted_, trial_;
    std::array<Field, RungeKutta::stageCount()> increments_;
    problems::Scattering<kModeCount, 1> scattering_;
    Traffic traffic_;

    auto vote(std::array<double, 4> local) {
        if (sites_ == 1) return local;
        ++traffic_.reductions;
        return distributed::maximum(local);
    }

    auto values(int i) const {
        std::array<std::array<double, nodes>, State::kFields> u;
        for (int f = 0; f < State::kFields; ++f) {
            for (int m = 0; m < kModeCount; ++m) u[f][m] = trial_[f][m][i];
            dgSynthesizeInPlace<double, 1, kModeCount, rule>(u[f]);
        }
        return u;
    }

    static State node(auto const& u, int q) {
        return State({u[0][q], u[1][q]});
    }

    // Follow HyperSubgrid::limitRadiation, including its near-beam fallback.
    // All owners take the same retry before any invalid trace can be sent.
    bool limit(bool bad = false, bool validateOnly = false) {
        for (int i = 0; i < count_; ++i) {
            auto const read = [&](int f, int m) { return trial_[f][m][i]; };
            bool valid = State({read(0, 0), read(1, 0)}).realizable();
            for (auto const& field : trial_)
                for (auto const& mode : field) valid &= std::isfinite(mode[i]);
            if (!valid) {
                bad = true;
                break;
            }
            auto const bound = dgM1MinimumTheta<double, 1, kModeCount>(read);
            if (bound.interior) continue;
            auto const scale = [&](double theta) {
                for (auto& field : trial_)
                    for (int m = 1; m < kModeCount; ++m) field[m][i] *= theta;
            };
            bool fallback = false;
            if (bound.theta != 1) {
                if (validateOnly) {
                    bad = true;
                    break;
                }
                scale(bound.theta);
                dg_detail::m1Controls<double, 1, kModeCount, Degree::total>(read,
                    [&](auto const& control) { fallback |= !control.realizable(); });
            }
            auto const u = values(i);
            for (int q = 0; q < nodes; ++q) fallback |= !node(u, q).realizable();
            if (fallback) {
                if (validateOnly) {
                    bad = true;
                    break;
                }
                scale(0);
            }
        }
        return !vote({double(bad), 0, 0, 0})[0];
    }

    // Both peers walk the same interface order. Each sends one (F,E)
    // endpoint and solves in the same +x orientation, with no indices or
    // return-flux packet. On a 1D refinement cut the face has unit area.
    void boundaryFluxes() {
        for (auto& p : patches_) {
            p.edge[0] = node(values(p.first), 0);
            p.edge[1] = node(values(p.first + p.count - 1), nodes - 1);
        }
        std::vector<std::vector<double>> received;
        std::vector<std::size_t> pos;
        if (sites_ > 1) {
            std::vector<std::vector<double>> send(sites_);
            for (std::size_t s = 0; s < sites_; ++s) send[s].reserve(sizes_[s]);
            for (auto const& edge : links_) {
                if (edge.left >= 0 && edge.right >= 0) continue;
                auto const& u = edge.left >= 0 ? patches_[edge.left].edge[1] :
                    patches_[edge.right].edge[0];
                auto& packet = send[edge.peer];
                packet.insert(packet.end(), u.begin(), u.end());
                traffic_.mixed += edge.mixed;
                traffic_.mixedSeam += edge.mixed && edge.seam;
                ++traffic_.traces;
            }
            for (auto const& packet : send) {
                traffic_.bytes += packet.size() * sizeof(double);
                traffic_.buffers += !packet.empty();
            }
            ++traffic_.exchanges;
            received = distributed::exchange(std::move(send));
            pos.resize(sites_);
        }
        for (auto const& edge : links_) {
            auto const load = [&](int p, int side) {
                if (p >= 0) return patches_[p].edge[side];
                auto const& data = received[edge.peer];
                auto& index = pos[edge.peer];
                State u;
                for (auto& v : u) v = data.at(index++);
                return u;
            };
            auto const flux = solveRiemannProblem(load(edge.left, 1), load(edge.right, 0), 0, edge.depth);
            if (edge.left >= 0) patches_[edge.left].edge[1] = flux;
            if (edge.right >= 0) patches_[edge.right].edge[0] = flux;
        }
    }

    void residual(Patch const& p, Field& delta, double dt) const {
        double const scale = 2 * dt / p.dx;
        auto low = p.edge[0];
        auto u = values(p.first);
        for (int i = p.first; i < p.first + p.count; ++i) {
            auto const right = node(u, nodes - 1);
            for (int q = 0; q < nodes; ++q) {
                auto const flux = node(u, q).flux(0);
                for (int f = 0; f < State::kFields; ++f) u[f][q] = flux[f];
            }
            auto high = p.edge[1];
            bool const interior = i + 1 < p.first + p.count;
            decltype(u) next;
            if (interior) {
                next = values(i + 1);
                high = solveRiemannProblem(right, node(next, 0), 0, chi * p.dx);
            }
            for (int f = 0; f < State::kFields; ++f) {
                auto const& volume = dgAnalyzeDerivativeInPlace<double, 1, kModeCount, rule>(0, u[f]);
                auto const plus = dgLift<double, 1, kModeCount>(1, {high[f]});
                auto const minus = dgLift<double, 1, kModeCount>(0, {low[f]});
                for (int m = 0; m < kModeCount; ++m) {
                    double const prior = m ? scale * volume[m - 1] : 0.;
                    delta[f][m][i] = prior - scale * (plus[m] - minus[m]);
                }
            }
            low = high;
            if (interior) u = next;
        }
    }

    // Scattering owns the implicit source stages. Only the transport part
    // of each increment is multiplied by the local inverse cell width.
    Field const& state() const { return accepted_; }
    double beginStep() const { return finest_ / (2 * kModeCount - 1); }

    double advanceRadiation(double time, double dt, auto const& attempt) {
        while (time + dt > time) {
            try {
                attempt(dt);
                return dt;
            } catch (Retry const&) {
                dt *= 0.5;
            }
        }
        throw std::runtime_error("M1 pulse step stalled");
    }

    Field& combine(int count, auto weight) {
        for (int f = 0; f < State::kFields; ++f)
            for (int m = 0; m < kModeCount; ++m) {
                auto& row = trial_[f][m];
                row = accepted_[f][m];
                for (int j = 0; j < count; ++j) row += weight(j) * increments_[j][f][m];
            }
        return trial_;
    }

    Field& prepareStage(int s) {
        return combine(s, [s](int j) { return RungeKutta::a(s, j); });
    }

    Field& stageDerivativeWithScaling(double dt, int s, auto const&, double) {
        // The M1 source is computed from the already limited stage. There
        // is no cached isotropic higher moment to rescale in this model.
        if (!limit()) throw Retry{};
        boundaryFluxes();
        for (auto const& p : patches_) residual(p, increments_[s], dt);
        return increments_[s];
    }

    template <bool>
    void subStep(double dt, int s, double depth) {
        prepareStage(s);
        stageDerivativeWithScaling(dt, s, nullptr, depth);
    }

    template <bool>
    void endStep() {
        combine(RungeKutta::stageCount(), [](int j) { return RungeKutta::b(j); });
        if (!limit()) throw Retry{};
        accepted_.swap(trial_);
    }

    static auto owners(Layout const& layout, int levels, std::size_t sites, Placement placement) {
        auto owner = distributed::partition(layout, levels, sites, false);
        if (placement == Placement::reversed)
            for (auto& rank : owner) rank = sites - 1 - rank;
        return owner;
    }

    void allocate(Field& u) const {
        for (auto& field : u)
            for (auto& mode : field) mode.resize(count_);
    }

    void workspace() {
        allocate(accepted_);
        for (auto& u : increments_) allocate(u);
    }

    // A candidate layout only needs the projected trial field until all
    // participants accept it. Retire the previous stages before resizing.
    PulseLine(Layout const& layout, Placement placement, bool staging, int baseWidth)
      : sites_(placement == Placement::serial ? 1 : distributed::sites()), width_(baseWidth), finest_(0.) {
        int levels = 0;
        for (auto const& p : layout) levels = std::max(levels, p.level);
        ExchangePlanD<1> plan(layout, width_, validateLayout(layout, width_), false);
        auto const owner = owners(layout, levels, sites_, placement);
        auto const me = sites_ == 1 ? 0 : distributed::rank();
        std::vector<int> slot(layout.size(), -1);
        sizes_.resize(sites_);
        auto const dx = [this](int level) { return 1. / (width_ * refinementPower(level)); };
        finest_ = dx(levels);
        for (std::size_t p = 0; p < layout.size(); ++p) {
            if (owner[p] != me) continue;
            auto const& [l, box] = layout[p];
            slot[p] = int(patches_.size());
            int const n = int(box.volume());
            patches_.push_back({count_, n, box.lowerBound(0), l, dx(l), {State(0.), State(0.)}});
            count_ += n;
        }
        for (auto const& face : plan.interfaces) {
            int const a = face.left.patch, b = face.right.patch;
            if (owner[a] != me && owner[b] != me) continue;
            auto const peer = owner[a] == me ? owner[b] : owner[a];
            int const l = layout[a].level, r = layout[b].level;
            // The same centre-to-centre optical depth as amr::Radiation.
            links_.push_back({slot[a], slot[b], peer, 0.5 * chi * (dx(l) + dx(r)),
                l != r, layout[b].box.lowerBound(0) == 0});
            if (peer != me) sizes_[peer] += State::kFields;
        }
        allocate(trial_);
        if (!staging) workspace();
    }

public:
    // The layout and placement must be identical on all participants.
    // Empty owners join every collective without allocating any cell modes.
    explicit PulseLine(Layout const& layout, Placement placement = Placement::natural,
        int baseWidth = width)
      : PulseLine(layout, placement, false, baseWidth) {}

    void initialize(auto const& profile) {
        bool failed = false;
        try {
            for (auto const& p : patches_) {
                for (int j = 0; j < p.count; ++j) {
                    double const x = (p.lower + j + 0.5) * p.dx;
                    std::array<Modes, State::kFields> samples;
                    for (int q = 0; q < kModeCount; ++q) {
                        auto const z = getQuadraturePoint<double, 1, kModeCount>(q);
                        auto const u = profile(x + z[0] * (0.5 * p.dx));
                        for (int f = 0; f < State::kFields; ++f) samples[f][q] = u[f];
                    }
                    for (int f = 0; f < State::kFields; ++f) {
                        auto const& modes = dgAnalyzeInPlace<double, 1, kModeCount>(samples[f]);
                        for (int m = 0; m < kModeCount; ++m) trial_[f][m][p.first + j] = modes[m];
                    }
                }
            }
        } catch (...) {
            failed = true;
        }
        if (vote({double(failed), 0, 0, 0})[0] || !limit())
            throw std::invalid_argument("Invalid M1 pulse initialization");
        accepted_.swap(trial_);
        ready_ = true;
        traffic_ = {};
    }

    void initialize() {
        initialize([](double x) { return State({0., problems::GaussianPulse::energy(x)}); });
    }

    double maxStep() const { return 0.6 * finest_ / (2 * kModeCount - 1); }

    void step(double dt, double lightRatio = getOptions().radiation.clightRsla) {
        OCTOII_APEX_PHASE(momentsTime, "radiation.moments");
        // A handoff may change the requested end time or reduced light speed.
        // Reject disagreements collectively before any stage is constructed.
        bool const valid = ready_ && dt > 0 && std::isfinite(dt) && lightRatio >= 1 &&
            std::isfinite(lightRatio) && dt / lightRatio > 0 && dt <= maxStep() * lightRatio;
        auto const bounds = vote({valid ? dt : 0., valid ? -dt : 0.,
            valid ? lightRatio : 0., valid ? -lightRatio : 0.});
        if (!(bounds[0] > 0 && bounds[0] == -bounds[1] && bounds[2] == -bounds[3]))
            throw std::invalid_argument("Invalid or inconsistent M1 pulse step");
        scattering_.advance(*this, dt, chi, chi / width_, lightRatio);
    }

    void visit(auto const& consume) const {
        if (!ready_) throw std::logic_error("Uninitialized M1 pulse");
        for (auto const& p : patches_)
            for (int j = 0; j < p.count; ++j) {
                std::array<Modes, State::kFields> u;
                for (int f = 0; f < State::kFields; ++f)
                    for (int m = 0; m < kModeCount; ++m) u[f][m] = accepted_[f][m][p.first + j];
                consume(p.level, p.lower + j, p.dx, u);
            }
    }

    int size() const { return count_; }
    Traffic const& traffic() const { return traffic_; }
};

}    // namespace amr::moments
