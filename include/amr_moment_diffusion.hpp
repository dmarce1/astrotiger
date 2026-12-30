// 3D periodic M1 diffusion. A patch covers a fixed 4^3
// footprint. Its owner stores either all eight children or just the parent
// for each base cell. Only the patch geometry is replicated.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <valarray>
#include <vector>

#include "amr_apex.hpp"
#include "amr_collectives.hpp"
#include "amr_exchange.hpp"
#include "amr_partition.hpp"
#include "amr_transfer.hpp"
#include "dg/dg_m1.hpp"
#include "dg/dg_transforms.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "scattering.hpp"

namespace amr::moments {

struct DiffusionTraffic {
    struct Payload {
        std::size_t bytes = 0, buffers = 0;
        void add(std::size_t values) {
            bytes += values * sizeof(double);
            buffers += values != 0;
        }
    };
    Payload traces, movement, checkpoint;
    std::size_t stages = 0, mixed = 0, active = 0, reductions = 0, peakRows = 0;
    std::size_t moves = 0, vetoes = 0, migrated = 0, refined = 0, restricted = 0;
};

class DiffusionCube {
public:
    static constexpr int kDimensionCount = 3, kModeCount = problems::kDiffusion.order;
    static constexpr int base = problems::kDiffusion.width, block = 4;
    static constexpr double tau = 1.e4, chi = base * tau;
    using RungeKutta = ImexTransport<kModeCount>;
    using State = RadiationState<double, 3>;
    static constexpr int fields = State::kFields;
    static constexpr int modes = kModeSize<3, kModeCount>;
    using Row = std::array<std::array<double, modes>, fields>;
    using Point = PointD<3>;

private:
    friend class DiffusionCheckpoint;
    friend struct problems::Scattering<kModeCount, 3>;
    using Field = std::array<std::array<std::valarray<double>, modes>, fields>;
    using Packets = std::vector<std::vector<double>>;
    using Layout = std::vector<PatchBox<3>>;
    static constexpr auto rule = Quadrature::gaussLobatto;
    static constexpr int faceModes = kModeSize<2, kModeCount>;
    using Trace = std::array<std::array<double, faceModes>, fields>;
    struct Link {
        int left, right, axis, half;
        int l, r;    // Refinement levels.
        std::size_t peer, offset;
    };
    struct Send {
        int index, face;
        std::size_t peer;
    };

    int width_, fine_;
    std::size_t sites_, me_;
    Layout mesh_;
    std::vector<std::size_t> owner_;
    std::vector<int> first_;
    std::vector<Link> links_;
    std::vector<Send> send_;
    std::vector<std::size_t> sizes_;
    int count_ = 0;
    Field accepted_, trial_;
    std::array<Field, RungeKutta::stageCount()> delta_;
    problems::Scattering<kModeCount, 3> scattering_;
    int cycle_ = 0;
    double time_ = 0;
    DiffusionTraffic traffic_;

    double dx(int level) const { return 1. / (width_ << level); }

    auto vote(std::array<double, 4> local) {
        if (sites_ == 1) return local;
        ++traffic_.reductions;
        return distributed::maximum(local);
    }

    static Row get(Field const& field, int i) {
        Row row;
        for (int f = 0; f < fields; ++f)
            for (int m = 0; m < modes; ++m) row[f][m] = field[f][m][i];
        return row;
    }

    void put(int i, Row const& row) {
        for (int f = 0; f < fields; ++f)
            for (int m = 0; m < modes; ++m) trial_[f][m][i] = row[f][m];
    }

    // The named cosine stays well inside the cone. Fail closed if any
    // stage or any remapped polynomial would need limiting.
    bool valid() const {
        for (int i = 0; i < count_; ++i) {
            auto const u = get(trial_, i);
            for (auto const& field : u)
                for (auto v : field)
                    if (!std::isfinite(v)) return false;
            auto const read = [&](int f, int m) { return u[f][m]; };
            if (!dg_detail::m1Mode<double, 3>(read, 0).realizable() ||
                !dgM1MinimumTheta<double, 3, kModeCount>(read).interior) return false;
        }
        return true;
    }

    void requireValid() {
        if (vote({double(!valid()), 0, 0, 0})[0])
            throw std::runtime_error("Noninterior M1 diffusion state");
    }

    void allocate(Field& field) const {
        for (auto& f : field)
            for (auto& m : f) m.resize(count_);
    }

    void acceptInitial() {
        accepted_.swap(trial_);
        allocate(trial_);
        for (auto& field : delta_) allocate(field);
    }

    // The order of matching traces follows the common exchange plan.
    // A coarse face supplies one modal trace to all four subfaces.
    void plan() {
        ExchangePlanD<3> plan(mesh_, width_, validateLayout(mesh_, width_, 1), false);
        std::map<std::array<int, 3>, std::size_t> coarse;
        std::vector<std::size_t> incoming(sites_);
        sizes_.resize(sites_);
        for (auto const& edge : plan.interfaces) {
            auto const a = edge.left, b = edge.right;
            bool const left = owner_[a.patch] == me_, right = owner_[b.patch] == me_;
            if (!left && !right) continue;
            auto const peer = owner_[left ? b.patch : a.patch];
            Link link{left ? first_[a.patch] + a.index : -1, right ? first_[b.patch] + b.index : -1,
                edge.axis, edge.half, mesh_[a.patch].level, mesh_[b.patch].level, peer, 0};
            if (peer != me_) {
                auto const slot = [&](Cell c, bool low, bool shared, std::size_t& size) {
                    if (shared) {
                        auto const [it, fresh] = coarse.try_emplace(
                            std::array{c.patch, c.index, 2 * edge.axis + int(low)}, size);
                        if (!fresh) return it->second;
                    }
                    auto const offset = size;
                    size += fields * faceModes;
                    return offset;
                };
                auto const before = sizes_[peer];
                slot(left ? a : b, !left, left ? link.l < link.r : link.r < link.l, sizes_[peer]);
                if (before != sizes_[peer])
                    send_.push_back({left ? link.left : link.right,
                        dg::toFace(edge.axis, left ? 1 : -1), peer});
                link.offset = slot(left ? b : a, left, left ? link.r < link.l : link.l < link.r,
                    incoming[peer]);
            }
            links_.push_back(link);
        }
    }

    DiffusionCube(int width, int fine, std::size_t sites, std::size_t me)
      : width_(width), fine_(fine), sites_(sites), me_(me) {
        if (refinementRatio() != 2 || getOptions().radiation.clightRsla != 1 ||
            width < 2 * block || width > 2 * base || width % block ||
            fine < -1 || fine >= int(Region<3>(width / block).volume()))
            throw std::invalid_argument("Invalid M1 diffusion grid");
        forEach(Region<3>(width / block), [&](Point const& x) {
            int const level = int(mesh_.size()) == fine;
            Point lo, hi;
            for (int d = 0; d < 3; ++d) {
                lo[d] = (block * x[d]) << level;
                hi[d] = lo[d] + (block << level);
            }
            mesh_.push_back({level, {lo, hi}});
        });
        owner_ = distributed::partition(mesh_, 1, sites_, false, AmrPartition::morton);
        for (std::size_t p = 0; p < mesh_.size(); ++p) {
            first_.push_back(owner_[p] == me_ ? count_ : -1);
            if (owner_[p] == me_) count_ += int(mesh_[p].box.volume());
        }
        plan();
        allocate(trial_);
    }

    void each(auto const& visit) const {
        for (std::size_t p = 0; p < mesh_.size(); ++p) {
            if (first_[p] < 0) continue;
            auto const& [level, box] = mesh_[p];
            forEach(box, [&](Point const& x) {
                visit(level, x, first_[p] + int(box.flatten(x)));
            });
        }
    }

    // Preserve the native base-grid mean even where the cube starts
    // refined. Sample the original base polynomial once and split it
    // conservatively, just as at later regrids.
public:
    void initialize(auto const& profile) {
        constexpr int qCount = kNodeSize<3, kModeCount>;
        auto const projectInitial = [&](int p, Point const& x) {
            std::array<std::array<double, qCount>, fields> samples;
            for (int q = 0; q < qCount; ++q) {
                auto z = getQuadraturePoint<double, 3, kModeCount>(q);
                for (int d = 0; d < 3; ++d) z[d] = (x[d] + 0.5) * dx(0) + z[d] * (0.5 * dx(0));
                auto const state = profile(z);
                for (int f = 0; f < fields; ++f) samples[f][q] = state[f];
            }
            Row u;
            for (int f = 0; f < fields; ++f) u[f] = dgAnalyze<double, 3, kModeCount>(samples[f]);
            deposit(p, x, u);
        };
        for (int p = 0; p < patches(); ++p) {
            if (first_[p] < 0) continue;
            auto const& [l, box] = mesh_[p];
            Point lo, hi;
            for (int d = 0; d < 3; ++d) {
                lo[d] = box.lowerBound(d) >> l;
                hi[d] = box.upperBound(d) >> l;
            }
            forEach(Region<3>(lo, hi), [&](Point const& x) { projectInitial(p, x); });
        }
    }

    static DiffusionCube start(int width, int fine, bool serial = false) {
        auto const sites = serial ? 1 : distributed::sites();
        if (sites > 1) {
            double const n = refinementRatio() == 2 && getOptions().radiation.clightRsla == 1 ? width : -1;
            auto const bounds = distributed::maximum({n, -n, double(fine), -double(fine)});
            if (bounds[0] <= 0 || bounds[0] != -bounds[1] || bounds[2] != -bounds[3])
                throw std::invalid_argument("Inconsistent M1 diffusion grids");
        }
        DiffusionCube run(width, fine, sites, serial ? 0 : distributed::rank());
        problems::diffusion::initialize(run, chi);
        run.requireValid();
        run.acceptInitial();
        return run;
    }

private:
    Trace trace(int cell, int face) const {
        Trace t;
        auto const row = get(trial_, cell);
        for (int f = 0; f < fields; ++f) t[f] = dgTrace<double, 3, kModeCount>(face, row[f]);
        return t;
    }

    static State node(auto const& data, int q) {
        return State({data[0][q], data[1][q], data[2][q], data[3][q]});
    }

    // Integrate the same positive-axis flux on both sides. On a mortar,
    // map the coarse trace to the fine face, then apply the mass adjoint
    // (including the area ratio) to its contribution on the coarse side.
    bool face(Field& out, double dt, Link const& e, Packets const& received) const {
        constexpr int nodes = kNodeSize<2, kModeCount, rule>;
        auto const evaluate = [&](int i, int sign, bool coarse) {
            Trace t;
            if (i >= 0) t = trace(i, dg::toFace(e.axis, sign));
            else {
                auto const& data = received[e.peer];
                auto k = e.offset;
                for (auto& field : t)
                    for (auto& value : field) value = data.at(k++);
            }
            std::array<std::array<double, nodes>, fields> u;
            for (int f = 0; f < fields; ++f) {
                if (coarse) t[f] = prolong<2, kModeCount>(t[f], e.half);
                u[f] = dgSynthesize<double, 2, kModeCount, rule>(t[f]);
            }
            return u;
        };
        auto a = evaluate(e.left, 1, e.l < e.r);
        auto const b = evaluate(e.right, -1, e.r < e.l);
        double const depth = 0.5 * chi * (dx(e.l) + dx(e.r));
        for (int q = 0; q < nodes; ++q) {
            auto const flux = solveRiemannProblem(node(a, q), node(b, q), e.axis, depth);
            for (int f = 0; f < fields; ++f) a[f][q] = flux[f];
        }
        bool active = false;
        for (int f = 0; f < fields; ++f) {
            auto const flux = dgAnalyze<double, 2, kModeCount, rule>(a[f]);
            if (f == 3) active = flux[0] != 0;
            auto const add = [&](int i, int sign, int level, bool coarse) {
                if (i < 0) return;
                auto const integral = coarse ? restrictChild<2, kModeCount>(flux, e.half) : flux;
                auto const lifted = dgLift<double, 3, kModeCount>(dg::toFace(e.axis, sign), integral);
                double const scale = 2 * sign * dt / dx(level);
                for (int m = 0; m < modes; ++m) out[f][m][i] -= scale * lifted[m];
            };
            add(e.left, 1, e.l, e.l < e.r);
            add(e.right, -1, e.r, e.r < e.l);
        }
        return active;
    }

    void interiors(Field& out, double dt) const {
        constexpr int nodes = kNodeSize<3, kModeCount, rule>;
        for (std::size_t p = 0; p < mesh_.size(); ++p) {
            if (first_[p] < 0) continue;
            auto const& [level, box] = mesh_[p];
            double const scale = 2 * dt / dx(level);
            for (int i = first_[p]; i < first_[p] + int(box.volume()); ++i) {
                auto const row = get(trial_, i);
                std::array<std::array<double, nodes>, fields> u, flux;
                for (int f = 0; f < fields; ++f)
                    u[f] = dgSynthesize<double, 3, kModeCount, rule>(row[f]);
                std::array<State::FluxTerms, nodes> terms;
                for (int q = 0; q < nodes; ++q) terms[q] = node(u, q).fluxTerms();
                Row increment{};
                for (int d = 0; d < 3; ++d) {
                    for (int q = 0; q < nodes; ++q) {
                        auto const value = node(u, q).fluxWithTerms(d, terms[q]);
                        for (int f = 0; f < fields; ++f) flux[f][q] = value[f];
                    }
                    for (int f = 0; f < fields; ++f) {
                        auto const grad = dgAnalyzeDerivative<double, 3, kModeCount, rule>(d, flux[f]);
                        for (std::size_t m = 0; m < grad.size(); ++m) {
                            int const high = DgModeTable<double, 3, kModeCount>::pairs[d][m].high;
                            increment[f][high] += scale * grad[m];
                        }
                    }
                }
                for (int f = 0; f < fields; ++f)
                    for (int m = 0; m < modes; ++m) out[f][m][i] = increment[f][m];
            }
            auto const stride = box.strides();
            forEach(box, [&](Point const& x) {
                int const i = first_[p] + int(box.flatten(x));
                for (int d = 0; d < 3; ++d)
                    if (x[d] + 1 < box.upperBound(d))
                        face(out, dt, {i, i + int(stride[d]), d, -1, level, level, me_, 0}, {});
            });
        }
    }

    Field const& state() const { return accepted_; }
    double beginStep() const { return maxStep(); }

    double advanceRadiation(double, double dt, auto const& attempt) {
        attempt(dt);
        return dt;
    }

    Field& combine(int count, auto weight) {
        for (int f = 0; f < fields; ++f)
            for (int m = 0; m < modes; ++m) {
                auto& a = trial_[f][m];
                a = accepted_[f][m];
                for (int j = 0; j < count; ++j) a += weight(j) * delta_[j][f][m];
            }
        return trial_;
    }

    Field& prepareStage(int s) {
        return combine(s, [s](int j) { return RungeKutta::a(s, j); });
    }

    Field& stageDerivativeWithScaling(double dt, int s, auto const&, double) {
        requireValid();
        auto& out = delta_[s];
        Packets received;
        if (sites_ > 1) {
            Packets send(sites_);
            for (std::size_t r = 0; r < sites_; ++r) send[r].reserve(sizes_[r]);
            for (auto const& route : send_) {
                auto& packet = send[route.peer];
                for (auto const& u : trace(route.index, route.face))
                    packet.insert(packet.end(), u.begin(), u.end());
            }
            for (auto const& packet : send) traffic_.traces.add(packet.size());
            auto const work = [&] { interiors(out, dt); };
            received = distributed::exchangeDuring(std::move(send), distributed::InteriorWork(work));
        } else interiors(out, dt);
        for (auto const& e : links_) {
            bool const active = face(out, dt, e, received);
            if (e.peer != me_ && e.half >= 0) {
                ++traffic_.mixed;
                traffic_.active += active;
            }
        }
        ++traffic_.stages;
        return out;
    }

    template <bool>
    void subStep(double dt, int s, double depth) {
        prepareStage(s);
        stageDerivativeWithScaling(dt, s, nullptr, depth);
    }

    template <bool>
    void endStep() {
        combine(RungeKutta::stageCount(), [](int j) { return RungeKutta::b(j); });
        requireValid();
        accepted_.swap(trial_);
    }

public:
    int width() const { return width_; }
    int focus() const { return fine_; }
    int patches() const { return int(mesh_.size()); }
    int cells() const { return count_; }
    int cycle() const { return cycle_; }
    double time() const { return time_; }
    auto const& traffic() const { return traffic_; }
    auto const& owners() const { return owner_; }
    double maxStep() const {
        return 0.8 / (std::numbers::sqrt3 * (width_ << (fine_ >= 0)) * (2 * kModeCount - 1));
    }

    void step(double dt, double ratio = getOptions().radiation.clightRsla) {
        OCTOII_APEX_PHASE(diffusionTime, "radiation.diffusion");
        auto const next = time_ + dt;
        bool const ok = ratio == 1 && refinementRatio() == 2 && next > time_ && dt <= maxStep() && std::isfinite(next) &&
            cycle_ < std::numeric_limits<int>::max() - 1;
        auto const bounds = vote({ok ? dt : 0., ok ? -dt : 0., 0., 0.});
        if (!bounds[0] || bounds[0] != -bounds[1])
            throw std::invalid_argument("Invalid or inconsistent diffusion step");
        scattering_.advance(*this, dt, chi, chi / width_, 1.);
        time_ = next;
        ++cycle_;
    }

    void visit(auto const& consume) const {
        each([&](int l, Point const& x, int i) { consume(l, x, get(accepted_, i)); });
    }

private:
    static void pack(std::vector<double>& packet, Row const& u) {
        for (auto const& field : u) packet.insert(packet.end(), field.begin(), field.end());
    }

    static Row unpack(std::vector<double> const& packet, std::size_t& offset) {
        Row row;
        for (auto& field : row)
            for (auto& x : field) x = packet.at(offset++);
        return row;
    }

    Row project(int p, Point const& x) const {
        auto const& [l, box] = mesh_[p];
        if (!l) return get(accepted_, first_[p] + int(box.flatten(x)));
        Row row{};
        for (int c = 0; c < 8; ++c) {
            auto const u = get(accepted_, first_[p] + int(box.flatten(childPoint(x, c))));
            for (int f = 0; f < fields; ++f) {
                auto const v = restrictChild<3, kModeCount>(u[f], c);
                for (int m = 0; m < modes; ++m) row[f][m] += v[m];
            }
        }
        return row;
    }

    void deposit(int p, Point const& x, Row const& row) {
        auto const& [l, box] = mesh_[p];
        if (!l) return put(first_[p] + int(box.flatten(x)), row);
        for (int c = 0; c < 8; ++c) {
            Row u;
            for (int f = 0; f < fields; ++f) u[f] = prolong<3, kModeCount>(row[f], c);
            put(first_[p] + int(box.flatten(childPoint(x, c))), u);
        }
    }

public:
    // One prescribed refined patch. Between distinct placements, a moved
    // patch is either coarse on both grids or changes level. Thus exactly
    // one parent row crosses the network for each moved base cell.
    bool move(int target, bool veto = false) {
        auto const bounds = vote({double(target), -double(target),
            double(refinementRatio() != 2 || getOptions().radiation.clightRsla != 1), 0});
        if (target < 0 || target >= patches() || bounds[2] || bounds[0] != -bounds[1])
            throw std::invalid_argument("Invalid or inconsistent diffusion regrid");
        if (target == fine_) return true;
        DiffusionCube next(width_, target, sites_, me_);
        Packets send(sites_);
        std::size_t moved = 0, up = 0, down = 0;
        bool exchange = false;
        for (int p = 0; p < patches(); ++p) {
            auto const peer = next.owner_[p];
            exchange |= owner_[p] != peer;
            if (owner_[p] != me_) continue;
            auto const& box = p == fine_ ? next.mesh_[p].box : mesh_[p].box;
            if (p == fine_) down += box.volume();
            else if (p == target) up += box.volume();
            else if (peer != me_) moved += box.volume();
            forEach(box, [&](Point const& x) {
                auto const u = project(p, x);
                if (peer == me_) next.deposit(p, x, u);
                else pack(send[peer], u);
            });
        }
        if (exchange) {
            for (auto const& packet : send) traffic_.movement.add(packet.size());
            auto const data = distributed::exchange(std::move(send));
            std::vector<std::size_t> offset(sites_);
            for (int p = 0; p < patches(); ++p) {
                auto const src = owner_[p];
                if (next.owner_[p] != me_ || src == me_) continue;
                auto const& box = p == fine_ ? next.mesh_[p].box : mesh_[p].box;
                forEach(box, [&](Point const& x) {
                    next.deposit(p, x, unpack(data[src], offset[src]));
                });
            }
        }
        if (vote({double(!next.valid() || veto), 0, 0, 0})[0]) {
            ++traffic_.vetoes;
            return false;
        }
        next.time_ = time_;
        next.cycle_ = cycle_;
        next.traffic_ = traffic_;
        *this = std::move(next);
        acceptInitial();
        ++traffic_.moves;
        traffic_.migrated += moved;
        traffic_.refined += up;
        traffic_.restricted += down;
        return true;
    }
};

}    // namespace amr::moments
