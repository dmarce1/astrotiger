// Periodic FV1 manufactured solutions on a fixed two-level hierarchy.
// Same solver/forcing and independent L2 rule as mms_run.cpp. Only the
// partition of the unit cube and the face areas change at a level jump.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_apex.hpp"
#include "amr_distribution.hpp"
#include "amr_mms.hpp"
#include "amr_mms_physics.hpp"
#include "amr_workers.hpp"
#include "mms_study.hpp"
#include "options.hpp"
#include "pending_output.hpp"
#include "problems.hpp"

namespace amr::manufactured {

namespace d = distributed;
using mms::Mode;
using Layout = std::vector<PatchBox<3>>;

struct Job {
    int width;
    double end;
    std::uint8_t mode;
    bool output;

    static constexpr std::size_t bytes = sizeof(width) + sizeof(end) + sizeof(mode) + sizeof(output);

    void serialize(auto &ar, unsigned) {
        ar & width & end & mode & output;
    }
};

// Refining the low octant puts three refinement cuts on periodic seams
// and three in the interior. Both layouts cover the same leaves. Patches
// coalesce equal-level runs in x, octree keeps cubic blocks.
Layout mesh(int n) {
    auto const &a = getOptions().amr;
    int const b = a.blockSize;
    bool const tree = a.layout == "octree";
    Layout result;
    for (int z = 0; z < n; z += b) {
        for (int y = 0; y < n; y += b) {
            bool const column = a.threshold <= 1 && y < n / 2 && z < n / 2;
            for (int x = 0; x < n;) {
                bool const fine = column && x < n / 2;
                int const end = tree ? x + b : fine ? n / 2 : n;
                if (fine) {
                    int const length = tree ? b : 2 * (end - x);
                    for (int k : {2 * z, 2 * z + b})
                        for (int j : {2 * y, 2 * y + b})
                            for (int i = 2 * x; i < 2 * end; i += length)
                                result.push_back({1, Region<3>({i, j, k}, {i + length, j + b, k + b})});
                } else {
                    result.push_back({0, Region<3>({x, y, z}, {end, y + b, z + b})});
                }
                x = end;
            }
        }
    }
    return result;
}

namespace {

enum Metric { firstDt, retries, ghosts, remote, periodic, mixed, active, metricCount };
enum Status { accepted, retry, failed };

template <Mode M>
class Grid {
    using Physics = mms_physics::Physics<M>;
    using State = typename Physics::State;
    using Speeds = typename Physics::Speeds;
    static constexpr int first = M == Mode::radiation ? 5 : 0;
    static constexpr int last = M == Mode::hydro ? 5 : 9;
    static constexpr int fields = last - first;
    static constexpr int header = metricCount + 2 * fields;
    static constexpr int count = int(State{}.size());

    Job job_;
    int finest_;
    std::array<Physics, 2> physics_;
    Layout layout_;
    std::optional<d::Partition<3>> part_;
    std::vector<Interface> faces_;
    std::vector<int> offsets_;
    std::vector<State> state_, trial_, halo_;
    std::array<double, metricCount> metrics_{};
    Speeds speeds_{};
    int steps_ = 0;
    double time_ = 0;

    int patches() const { return int(layout_.size()); }
    bool owns(int p) const { return !part_ || part_->owns(p); }
    std::size_t owner(int p) const { return part_ ? part_->owner(p) : 0; }

    int index(Cell c) const { return offsets_[c.patch] + c.index; }
    State &donor(Cell c) { return (owns(c.patch) ? state_ : halo_)[index(c)]; }

    static void include(Speeds &maximum, Speeds const &local) {
        for (std::size_t d = 0; d < maximum.size(); ++d)
            maximum[d] = std::max(maximum[d], local[d]);
    }

    // All ranks including empty owners enter the same votes. The first
    // maximum folds setup or step failure into the next directional CFL.
    static Status agree(Speeds &v, Status status, bool final = false) {
        if (d::sites() == 1) return status;
        auto const vote = d::maximum({v[0], v[1], v[2], double(status)});
        std::copy_n(vote.begin(), 3, v.begin());
        if constexpr (M == Mode::coupled) {
            if (!vote[3] && !final) {
                auto const rad = d::maximum({v[3], v[4], v[5], 0.});
                std::copy_n(rad.begin(), 3, v.begin() + 3);
            }
        }
        return Status(int(vote[3]));
    }

    void prepare() {
        ExchangePlanD<3> plan(layout_, job_.width, validateLayout(layout_, job_.width, 1), false);
        if (d::sites() > 1)
            part_.emplace(layout_, plan, d::partition(layout_, 1, d::sites(), false, AmrPartition::level));
        faces_ = std::move(plan.interfaces);
        // Count each remote subface on its left owner only.
        for (auto const &e : faces_) {
            if (!owns(e.left.patch) || owns(e.right.patch)) continue;
            auto const &[l, box] = layout_[e.left.patch];
            ++metrics_[remote];
            metrics_[periodic] += box.upperBound(e.axis) == (job_.width << l);
            metrics_[mixed] += e.half >= 0;
        }
        offsets_.resize(patches());
        int local = 0, extra = 0;
        for (int p = 0; p < patches(); ++p) {
            if (owns(p)) {
                offsets_[p] = local;
                local += int(layout_[p].box.volume());
            } else {
                offsets_[p] = extra;
                extra += part_->interfaceCount(p);
            }
        }
        state_.resize(local);
        trial_.resize(local);
        halo_.resize(extra);
        metrics_[ghosts] = extra;
        for (int p = 0; p < patches(); ++p) {
            if (!owns(p)) continue;
            auto const &[l, box] = layout_[p];
            int at = offsets_[p];
            forEach(box, [&](PointD<3> const &x) {
                auto &u = state_[at++];
                u = physics_[l].initial(x[0], x[1], x[2]);
                include(speeds_, physics_[l].speeds(u));
            });
        }
    }

    // Both owners use identical left/right orientation. Each subface
    // carries the fine flux over 1/4 of a coarse face (Berger & Colella,
    // JCP 82, 1989). A shared step needs no time interpolation or register.
    static void apply(State &delta, double scale, State const &flux) {
        for (int f = 0; f < count; ++f)
            delta[f] = std::fma(scale, flux[f], delta[f]);
    }

    void interior(double scale) {
        std::fill(trial_.begin(), trial_.end(), State{});
        for (int p = 0; p < patches(); ++p) {
            if (!owns(p)) continue;
            auto const &[l, box] = layout_[p];
            auto const stride = box.strides();
            double const step = scale * (1 << l);
            int at = offsets_[p];
            forEach(box, [&](PointD<3> const &x) {
                int const i = at++;
                for (int a = 0; a < 3; ++a) {
                    if (x[a] + 1 == box.upperBound(a)) continue;
                    int const j = i + int(stride[a]);
                    auto const flux = physics_[l].flux(state_[i], state_[j], a);
                    apply(trial_[i], -step, flux);
                    apply(trial_[j], step, flux);
                }
            });
        }
    }

    std::size_t transport(double dt, bool refresh) {
        double const scale = dt * job_.width;
        auto const local = [&] { interior(scale); };
        if (refresh && part_) {
            d::InteriorWork const overlap(local);
            part_->halos<d::HaloStencil::interfaces>(0, layout_, count, 0,
                [&](Cell c, bool, auto const &transfer) {
                    for (auto &value : donor(c)) transfer(value);
                }, &overlap);
        } else {
            local();
        }
        std::size_t used = 0;
        for (auto const &e : faces_) {
            int const p = e.left.patch, q = e.right.patch;
            int const l = layout_[p].level, r = layout_[q].level;
            auto const &a = donor(e.left);
            auto const &b = donor(e.right);
            auto const flux = physics_[std::max(l, r)].flux(a, b, e.axis);
            if (owns(p)) {
                apply(trial_[index(e.left)], -scale * (l < r ? .25 : (1 << l)), flux);
                if (l != r && !owns(q) && a != b) ++used;
            }
            if (owns(q))
                apply(trial_[index(e.right)], scale * (r < l ? .25 : (1 << r)), flux);
        }
        return used;
    }

    Status update(double dt, Speeds &next, bool final) {
        for (int p = 0; p < patches(); ++p) {
            if (!owns(p)) continue;
            auto const &[l, box] = layout_[p];
            auto const &physics = physics_[l];
            int at = offsets_[p];
            bool valid = true;
            forEach(box, [&](PointD<3> const &x) {
                int const i = at++;
                State u;
                if (!physics.update(u, state_[i], trial_[i], x[0], x[1], x[2], time_, dt)) {
                    valid = false;
                    return;
                }
                trial_[i] = u;
                if (!final) include(next, physics.speeds(u));
            });
            if (!valid) return retry;
        }
        return accepted;
    }

    void advance() {
        if (steps_ == std::numeric_limits<int>::max())
            throw std::overflow_error("MMS cycle limit");
        double const left = job_.end - time_;
        double dt = std::min(left, .8 * physics_[finest_].step(speeds_));
        // The accepted fields and their halo remain valid on a radiation
        // mean veto. Recompute flux increments and forcing at the new dt.
        for (bool refresh = true; time_ + dt > time_; refresh = false) {
            Speeds next{};
            Status status = failed;
            std::size_t used = 0;
            bool const final = dt == left;
            try {
                used = transport(dt, refresh);
                status = update(dt, next, final);
            } catch (...) {
                if (!part_) throw;
            }
            status = agree(next, status, final);
            if (status == failed)
                throw std::runtime_error("Distributed MMS trial failed");
            if (status == retry) {
                ++metrics_[retries];
                dt *= .5;
                continue;
            }
            state_.swap(trial_);
            speeds_ = next;
            metrics_[active] += double(used);
            if (!steps_) metrics_[firstDt] = dt;
            time_ = final ? job_.end : time_ + dt;
            ++steps_;
            return;
        }
        throw std::runtime_error("MMS time step stalled");
    }

    // Return norm partials with the action reply. Only explicit CSV output
    // requires remote fields. The console reads its own leaf vector in place.
    d::WorkerReply result() const {
        d::WorkerReply reply{};
        auto &r = reply.result;
        r.time = time_;
        r.cycles = steps_;
        r.fineSteps = finest_ ? steps_ : 0;
        r.updates = state_.size() * steps_;
        if (part_) {
            r.bytes = part_->bytes;
            r.packets = part_->packets;
        }
        auto &data = reply.values;
        bool const send = job_.output && d::rank();
        data.reserve(header + (send ? count * state_.size() : 0));
        data.resize(header);
        std::copy(metrics_.begin(), metrics_.end(), data.begin());
        std::array<long double, fields> err{}, ref{};
        for (int p = 0; p < patches(); ++p) {
            if (!owns(p)) continue;
            auto const &[l, box] = layout_[p];
            mms::Fields error{}, reference{};
            int at = offsets_[p];
            forEach(box, [&](PointD<3> const &x) {
                auto const &u = state_[at++];
                physics_[l].measure(u, x[0], x[1], x[2], time_, error, reference);
                if (send) data.insert(data.end(), u.begin(), u.end());
            });
            for (int f = first; f < last; ++f) {
                err[f - first] += error[f];
                ref[f - first] += reference[f];
            }
        }
        for (int f = 0; f < fields; ++f) {
            data[metricCount + f] = double(err[f]);
            data[metricCount + fields + f] = double(ref[f]);
        }
        return reply;
    }

    void write(std::string const &path, std::vector<d::WorkerReply> const &reports) const {
        output_detail::PendingOutput pending(path + ".tmp");
        std::ofstream out;
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.open(pending.path, std::ios::noreplace);
        pending.owned = true;
        out << std::setprecision(17) << "level,i,j,k";
        if constexpr (M != Mode::radiation) out << ",mx,my,mz,rho,Eg,tau";
        if constexpr (M != Mode::hydro) out << ",Fx,Fy,Fz,Er";
        out << '\n';
        std::vector<std::size_t> pos(reports.size(), header);
        for (int p = 0; p < patches(); ++p) {
            auto const &[l, box] = layout_[p];
            auto const site = owner(p);
            int at = offsets_[p];
            forEach(box, [&](PointD<3> const &x) {
                out << l << ',' << x[0] << ',' << x[1] << ',' << x[2];
                if (!site) {
                    for (auto value : state_[at++]) out << ',' << value;
                } else {
                    auto const &buffer = reports[site].values;
                    for (int f = 0; f < count; ++f) out << ',' << buffer[pos[site]++];
                }
                out << '\n';
            });
        }
        out.close();
        pending.publish(path);
    }

public:
    explicit Grid(Job const &job)
      : job_(job)
      , finest_(getOptions().amr.threshold <= 1)
      , physics_{Physics(job.width), Physics(2 * job.width)}
      , layout_(mesh(job.width)) {
        prepare();
    }

    static d::WorkerReply solve(Job const &job, std::optional<Grid> &grid) {
        try {
            grid.emplace(job);
        } catch (...) {
            if (d::sites() == 1) throw;
        }
        Speeds initial = grid ? grid->speeds_ : Speeds{};
        if (agree(initial, grid ? accepted : failed) != accepted)
            throw std::runtime_error("Distributed MMS initialization failed");
        grid->speeds_ = initial;
        while (grid->time_ < job.end) grid->advance();
        return grid->result();
    }

    void finish(std::string_view name, std::vector<d::WorkerReply> const &reports) const {
        std::vector<std::size_t> owned(reports.size());
        std::size_t cells = 0, fine = 0;
        for (int p = 0; p < patches(); ++p) {
            auto const &[l, box] = layout_[p];
            owned[owner(p)] += box.volume();
            cells += box.volume();
            if (l) fine += box.volume();
        }
        std::array<double, metricCount> totals{};
        std::array<long double, fields> err{}, ref{};
        std::size_t bytes = 0, buffers = 0, returned = 0;
        for (std::size_t site = 0; site < reports.size(); ++site) {
            auto const &[r, data] = reports[site];
            std::size_t const rows = site && job_.output ? owned[site] : 0;
            if (r.time != time_ || r.cycles != steps_ || r.updates != steps_ * owned[site] ||
                data.size() != header + count * rows || data[firstDt] != metrics_[firstDt] ||
                data[retries] != metrics_[retries])
                throw std::runtime_error("Inconsistent MMS owner report");
            if (site) returned += d::WorkerReply::headerBytes + sizeof(double) * data.size();
            bytes += r.bytes;
            buffers += r.packets;
            for (int i = ghosts; i < metricCount; ++i) totals[i] += data[i];
            for (int f = 0; f < fields; ++f) {
                err[f] += data[metricCount + f];
                ref[f] += data[metricCount + fields + f];
            }
        }
        double error = 0, reference = 0;
        for (int f = 0; f < fields; ++f) {
            error = std::hypot(error, std::sqrt(double(err[f])));
            reference = std::hypot(reference, std::sqrt(double(ref[f])));
        }
        if (!(reference > 0 && std::isfinite(error) && std::isfinite(reference)))
            throw std::runtime_error("Invalid MMS norms");
        if (job_.output) write(std::string(name) + ".csv", reports);

        std::size_t const peers = reports.size() - 1;
        std::size_t const other = cells - owned.front();
        std::printf("steps=%d relative_l2=%.17g time=%.17g dt_first=%.17g retries=%.0f\n",
            steps_, error / reference, time_, metrics_[firstDt], metrics_[retries]);
        std::printf("amr dimensions=3 layout=%s patches=%d cells=%zu fine_cells=%zu finest_level=%d "
                    "layout_changes=0 stepping=synchronized fine_steps=%d cell_updates=%zu\n",
            getOptions().amr.layout.c_str(), patches(), cells, fine, finest_, finest_ ? steps_ : 0,
            cells * steps_);
        std::printf("localities=%zu resident_cells=%zu ghost_cells=%.0f remote_cells=%zu "
                    "remote_updates=%zu remote_faces=%.0f remote_periodic=%.0f remote_mixed=%.0f "
                    "active_mixed=%.0f halo_bytes=%zu halo_buffers=%zu report_bytes=%zu "
                    "report_buffers=%zu transfer_bytes=%zu transfer_buffers=%zu\n",
            reports.size(), cells, totals[ghosts], other, other * steps_, totals[remote],
            totals[periodic], totals[mixed], totals[active], bytes, buffers, returned,
            peers, returned + peers * Job::bytes, 2 * peers);
    }
};

template <Mode M>
d::WorkerReply remoteSolve(Job const &job) {
    std::optional<Grid<M>> grid;
    return Grid<M>::solve(job, grid);
}

}    // namespace

d::WorkerReply worker(Job job) {
    OCTOII_APEX_SCOPE(timer, "action.amrMmsWorker_action");
    switch (Mode(job.mode)) {
    case Mode::hydro: return remoteSolve<Mode::hydro>(job);
    case Mode::radiation: return remoteSolve<Mode::radiation>(job);
    case Mode::coupled: return remoteSolve<Mode::coupled>(job);
    }
    throw std::invalid_argument("Unknown MMS worker mode");
}

}    // namespace amr::manufactured

HPX_PLAIN_ACTION(amr::manufactured::worker, amrMmsWorker_action);

namespace amr::manufactured {

template <Mode M>
void launch(problems::Run const &run) {
    Job const job{run.width, run.finalTime, std::uint8_t(M), run.output};
    std::optional<Grid<M>> grid;
    auto const local = [&](Job const &input) { return Grid<M>::solve(input, grid); };
    std::vector<d::WorkerReply> replies;
    if (d::sites() == 1)
        replies.push_back(local(job));
    else
        replies = d::execute<amrMmsWorker_action>(std::vector<Job>(d::sites(), job), local);
    grid->finish(run.name, replies);
}

}    // namespace amr::manufactured

namespace problems {

void amrMms(Run const &run) {
    namespace mm = amr::manufactured;
    auto const &a = getOptions().amr;
    if ((run.width != 8 && run.width != 16 && run.width != 32) || run.order != 1 ||
        run.integrator != "rk" || !(run.finalTime > 0 && std::isfinite(run.finalTime)) ||
        (a.blockSize != 2 && a.blockSize != 4) || (a.layout != "patch" && a.layout != "octree") ||
        a.levels != 1 || a.ratio != 2 || a.subcycle || a.regridInterval || a.regridByFineStep ||
        a.batchCycles || a.partition != AmrPartition::level || a.distributed != (amr::distributed::sites() > 1) ||
        run.outputEvery || !run.restart.empty() ||
        (run.checkpointInterval && run.checkpointInterval != Options::Checkpoint{}.interval))
        throw std::invalid_argument("Invalid fixed periodic MMS settings");
    if (run.name == "mms_hydro") mm::launch<mms::Mode::hydro>(run);
    else if (run.name == "mms_radiation") mm::launch<mms::Mode::radiation>(run);
    else if (run.name == "mms_coupled") mm::launch<mms::Mode::coupled>(run);
    else throw std::invalid_argument("Unknown adaptive MMS problem");
}

}    // namespace problems
