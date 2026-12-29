#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/string.hpp>

#include "amr_mhd_tube.hpp"
#include "amr_mhd_tube_step.hpp"
#include "amr_workers.hpp"

namespace amr::mhd_tube {

struct Job {
    std::string name;
    double end;
    int width;
    bool output;

    void serialize(auto& ar, unsigned) {
        ar & name & end & width & output;
    }
};

namespace {

using Waves = std::array<State, 8>;

struct Sums {
    Integral value{};
    double magnetic = 0, kinetic = 0, rhoError = 0;
    double rho = std::numeric_limits<double>::infinity(), pressure = rho;

    void add(Sums const& s) {
        for (int f = 0; f < 8; ++f) value[f] += s.value[f];
        magnetic += s.magnetic;
        kinetic += s.kinetic;
        rhoError += s.rhoError;
        rho = std::min(rho, s.rho);
        pressure = std::min(pressure, s.pressure);
    }
};

void writeGas(std::ofstream& csv, State const& u) {
    auto const q = u.primitive();
    csv << ',' << q.rho;
    for (double v : q.velocity) csv << ',' << v;
    csv << ',' << q.pressure;
    for (double b : q.magnetic) csv << ',' << b;
}

Sums measure(Line const& line, std::size_t p, Job const& job, Waves const& waves,
    auto const& read, std::ofstream* csv = nullptr) {
    Sums s;
    double const h = line.spacing(p);
    for (int i = 0; i < line.block; ++i) {
        auto const& u = read(i);
        int const j = line.tiles[p].box.lowerBound(0) + i;
        for (int f = 0; f < 8; ++f) s.value[f] += h * u[f];
        s.magnetic += .5 * h * u.magneticSquared();
        s.kinetic += .5 * h * u.momentumSquared() / u[3];
        s.rho = std::min(s.rho, u[3]);
        s.pressure = std::min(s.pressure, u.getPressure());
        if (csv) {
            *csv << job.end << ',' << (j + .5) * h << ',' << h;
            writeGas(*csv, u);
            *csv << ',' << u[4];
        }
        if (line.ryu) {
            auto const exact = ref::tubeMean(waves, j * h, (j + 1) * h, job.end);
            s.rhoError += h * std::abs(u[3] - exact[3]);
            if (csv) writeGas(*csv, exact);
        }
        if (csv) *csv << '\n';
    }
    return s;
}

// In output mode the incoming fields suffice for all diagnostics. Silent
// runs send one small record per tile to retain the same summation order.
void pack(std::vector<double>& row, Line const& line, Job const& job, Waves const& waves) {
    if (line.cells.empty() || !line.first) return;
    row.reserve((line.last - line.first) * (job.output ? fields.size() * line.block : 12) + 7);
    if (job.output) {
        for (auto const& u : line.cells)
            for (int f : fields) row.push_back(u[f]);
    } else {
        for (auto p = line.first; p < line.last; ++p) {
            auto const s = measure(line, p, job, waves, [&](int i) -> State const& {
                return line.cells[(p - line.first) * line.block + i];
            });
            for (int f : fields) row.push_back(s.value[f]);
            row.insert(row.end(), {s.magnetic, s.kinetic, s.rho, s.pressure});
            if (line.ryu) row.push_back(s.rhoError);
        }
    }
    if (line.last == line.tiles.size())
        for (int f : fields) row.push_back(line.right[f]);
}

void report(Line const& line, Job const& job, Waves const& waves, int steps, Packets const& rows) {
    std::ofstream csv;
    if (job.output) {
        csv.exceptions(std::ios::failbit | std::ios::badbit);
        csv.open(job.name + ".csv");
        csv << std::setprecision(17) << "time,x,h,rho,vx,vy,vz,p,Bx,By,Bz,E";
        if (line.ryu) csv << ",rho_ref,vx_ref,vy_ref,vz_ref,p_ref,Bx_ref,By_ref,Bz_ref";
        csv << '\n';
    }
    Sums totals;
    Integral right = line.right;
    std::size_t fine = 0, faces = 0, cf = 0, bytes = 0, pos = 0;
    for (std::size_t p = 0; p < line.tiles.size(); ++p) {
        if (line.tiles[p].level) fine += line.block;
        auto const owner = line.owners[p];
        auto const& row = rows[owner];
        if (p && owner != line.owners[p - 1]) {
            ++faces;
            cf += line.tiles[p].level != line.tiles[p - 1].level;
            bytes += row.size() * sizeof(double);
            pos = 0;
        }
        auto const pop = [&] { return row.at(pos++); };
        if (!owner || job.output) {
            State remote{};
            remote[5] = line.bx;
            totals.add(measure(line, p, job, waves, [&](int i) -> State const& {
                if (!owner) return line.cells[p * line.block + i];
                for (int f : fields) remote[f] = pop();
                return remote;
            }, job.output ? &csv : nullptr));
        } else {
            Sums s;
            for (int f : fields) s.value[f] = pop();
            for (int i = 0; i < line.block; ++i) s.value[5] += line.spacing(p) * line.bx;
            s.magnetic = pop();
            s.kinetic = pop();
            s.rho = pop();
            s.pressure = pop();
            if (line.ryu) s.rhoError = pop();
            totals.add(s);
        }
        if (owner && p + 1 == line.tiles.size())
            for (int f : fields) right[f] = pop();
        if ((p + 1 == line.tiles.size() || owner != line.owners[p + 1]) && pos != row.size())
            throw std::runtime_error("Wrong MHD tube packet length");
    }
    if (job.output) csv.close();
    auto const a = line.initial(0), b = line.initial(1);
    Integral error{};
    for (int f = 0; f < 8; ++f) {
        error[f] = totals.value[f] - .5 * (a[f] + b[f]) - (line.left[f] - right[f]);
        if (!(std::abs(error[f]) <= 1.e-10 * std::max(1., std::abs(totals.value[f]))))
            throw std::runtime_error("MHD tube flux budget");
    }
    auto const count = line.tiles.size() * line.block;
    auto const remote = count - line.cells.size();
    auto const buffers = 2 * faces * steps;
    std::printf("case=%s steps=%d t=%.17g nx=%d gamma=%.17g order=1 dimensions=1"
                " localities=%zu cells=%zu fine_cells=%zu updates=%zu remote_cells=%zu remote_updates=%zu"
                " remote_faces=%zu remote_cf=%zu halo_bytes=%zu halo_buffers=%zu"
                " setup_bytes=0 setup_buffers=0 report_bytes=%zu report_buffers=%zu retries=%d"
                " min_rho=%.17g min_p=%.17g divB_max=0 bx_error=0 psi_max=0"
                " magnetic_energy=%.17g kinetic_energy=%.17g thermal_energy=%.17g",
        job.name.c_str(), steps, job.end, line.width, State::adiabaticIndex(), rows.size(), count, fine,
        count * steps, remote, remote * steps, faces, cf, buffers * fields.size() * sizeof(double), buffers,
        bytes, faces, line.retries, totals.rho, totals.pressure, totals.magnetic, totals.kinetic,
        totals.value[4] - totals.magnetic - totals.kinetic);
    if (line.ryu) std::printf(" rho_l1=%.17g", totals.rhoError);
    char const* names[] = {"mx", "my", "mz", "mass", "energy", "Bx", "By", "Bz"};
    for (int f = 0; f < 8; ++f)
        std::printf(" %s=%.17g x0_%s=%.17g x1_%s=%.17g %s_error=%.17g",
            names[f], totals.value[f], names[f], line.left[f], names[f], right[f], names[f], error[f]);
    std::puts("");
}

}    // namespace

distributed::WorkerReply worker(Job job) {
    std::optional<Line> line;
    local([&] { line.emplace(job.name == "ryu_jones_2a", job.width, getOptions().amr.blockSize, 1); });
    double time = 0;
    int steps = 0;
    while (time < job.end) {
        if (steps == std::numeric_limits<int>::max()) throw std::overflow_error("MHD tube cycles");
        time = line->advance(time, job.end);
        ++steps;
    }
    std::vector<State>().swap(line->next);
    Packets out;
    Waves waves{};
    local([&] {
        if (line->ryu) waves = ref::plateaus();
        out.resize(distributed::sites());
        pack(out[0], *line, job, waves);
    });
    auto const rows = distributed::exchange(std::move(out));
    if (!distributed::rank()) report(*line, job, waves, steps, rows);
    distributed::WorkerReply reply{};
    reply.result.time = time;
    reply.result.cycles = steps;
    reply.result.updates = line->cells.size() * steps;
    return reply;
}

}    // namespace amr::mhd_tube

HPX_PLAIN_ACTION(amr::mhd_tube::worker, amrMhdTube_action);

namespace problems {

void runAmrMhdTube(Run const& run) {
    namespace d = amr::distributed;
    namespace tube = amr::mhd_tube;
    auto const& a = getOptions().amr;
    auto const& h = getOptions().hydro;
    bool const brio = run.name == "brio_wu";
    if ((!brio && run.name != "ryu_jones_2a") || !(run.finalTime > 0 && run.finalTime <= (brio ? .08 : .2)) ||
        (!brio && run.finalTime * mhd::literature::tubeSpeed.back() >= .5) || run.srhd || run.integrator != "rk" ||
        run.order != 1 || !run.restart.empty() || run.outputEvery || getOptions().grid.boxLength != 1 ||
        h.gamma != (brio ? 2. : 5. / 3.) || h.mhdCleaning != MhdCleaning::ct || h.mhdSolver != RiemannSolver::hlld ||
        h.reconstruction != "modal" || h.eos != "ideal" || h.integrator != "rk" || getOptions().reacting() ||
        a.layout != "octree" || a.levels != 1 || a.ratio != 2 || a.subcycle || a.regridInterval ||
        a.regridByFineStep || a.batchCycles || a.partition != AmrPartition::level || (d::sites() > 1 && !a.distributed))
        throw std::invalid_argument("Invalid synchronized 1D MHD tube run");
    tube::Job job{std::string(run.name), run.finalTime, run.width, run.output};
    if (d::sites() == 1) {
        tube::worker(std::move(job));
        return;
    }
    d::execute<amrMhdTube_action>(std::vector<tube::Job>(d::sites(), job), tube::worker);
}

}    // namespace problems
