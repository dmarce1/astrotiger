// Periodic sinusoidal concentration and initial slip from benchmark/dust_hydro.cpp.
// HPX owner pilot only. No public problem or global mesh is required.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_dust_checkpoint.hpp"
#include "dust.hpp"

namespace {

using Run = dust::AdaptiveRun;
using IO = dust::DustCheckpoint;
using Gas = amr::Hydro3D;
using Point = amr::PointD<3>;
using Links = dust::Links;
namespace d = amr::distributed;

constexpr int n = 6;
constexpr std::size_t steps = 32, checkpoint = 4;
constexpr double stop = .05;
// Select a tag between the upper band's transported peaks at steps 4
// and 8. Both bands refine first, then only the lower reaches level 2.
constexpr dust::DustParameters cfg{{n, 1, 2}, {n, 2, 2}, {.001, 2.}, .14326667, 4, .00046, 2};
constexpr char due[] = "slip_due.h5", applied[] = "slip_applied.h5", end[] = "slip_end.h5";

void require(bool success, char const *reason) {
    if (!success) throw std::runtime_error(reason);
}

double endpoint(std::size_t step) {
    return stop * step / steps;
}

void initialize(Gas &gas) {
    gas.initialize([](auto const &) {
        Gas::State u;
        u.setDensity(1.);
        u.setEnergy(.015);
        u.setTau(u.entropyTracer(.015));
        return u;
    });
}

dust::State initial(Point const &x) {
    double const rho = .1 + .05 * std::cos(2 * std::numbers::pi * (x[2] + .5) / n);
    return {rho, {0, 0, .025 * rho}};
}

auto fresh() {
    auto const uniform = amr::makeLayout<3>(n, {}, amr::LayoutMode::octree, 2);
    auto run = Run::start(cfg, uniform, uniform);
    initialize(run->gas());
    auto &mesh = run->leaves();
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        auto const &box = mesh.region(p).box;
        forEach(box, [&](Point const &x) { mesh.state(p)[box.flatten(x)] = initial(x); });
    }
    return run;
}

void same(double a, double b) {
    require(std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b),
        "Different slip coefficient or time");
}

void compareGas(Gas const &a, Gas const &b) {
    for (std::size_t p = 0; p < a.size(); ++p) {
        if (!a.owns(p)) continue;
        auto const &x = a.state(p);
        auto const &y = b.state(p);
        for (int f = 0; f < 6; ++f)
            for (std::size_t m = 0; m < x[f].size(); ++m)
                for (std::size_t i = 0; i < x[f][m].size(); ++i) same(x[f][m][i], y[f][m][i]);
    }
}

void compareDust(dust::State const &a, dust::State const &b) {
    same(a.rho, b.rho);
    for (int i = 0; i < 3; ++i) same(a.momentum[i], b.momentum[i]);
}

// The uniform prefix also has an independent serial gas and FV implementation.
void serialPrefix(Run const &run) {
    require(!run.gasChanges() && !run.changes(), "Nonuniform serial prefix");
    Gas gas(n, cfg.gas.levels, amr::LayoutMode::octree, 2);
    gas.reset(run.gas().layout());
    initialize(gas);
    dust::Mesh mesh(n);
    forEach(amr::Region<3>(n), [&](Point const &x) { mesh[mesh.index(x)] = initial(x); });
    dust::Hydro oracle(gas, mesh, cfg.grain);
    double time = 0;
    for (std::size_t i = 1; i <= checkpoint; ++i)
        time += oracle.advance(time, endpoint(i), amr::TimeStepping::synchronized);
    same(run.time(), time);
    compareGas(run.gas(), gas);
    auto const &leaves = run.leaves();
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const &box = leaves.region(p).box;
        forEach(box, [&](Point const &x) {
            compareDust(leaves.state(p)[box.flatten(x)], mesh[mesh.index(x)]);
        });
    }
}

void compare(Links const &links, Run const &run, char const *path) {
    std::unique_ptr<Run> expected;
    IO::restore(links, expected, path, run.parameters(), run.leaves().reversed());
    Links::checked([&] {
        auto const &other = std::as_const(*expected);
        same(run.time(), other.time());
        require(run.steps() == other.steps() && run.pending() == other.pending() &&
            run.changes() == other.changes() && run.gasChanges() == other.gasChanges(),
            "Different slip schedule");
        auto const layout = [](auto const &a, auto const &b) {
            require(a.size() == b.size(), "Different patch counts");
            for (std::size_t p = 0; p < a.size(); ++p)
                require(a.region(p).level == b.region(p).level &&
                    a.region(p).box == b.region(p).box && a.owner(p) == b.owner(p),
                    "Different slip mesh");
        };
        layout(run.gas(), other.gas());
        layout(run.leaves(), other.leaves());
        compareGas(run.gas(), other.gas());
        auto const &mesh = run.leaves();
        for (std::size_t p = 0; p < mesh.size(); ++p)
            for (std::size_t i = 0; i < mesh.state(p).size(); ++i)
                compareDust(mesh.state(p)[i], other.leaves().state(p)[i]);
    });
}

void veto(Links const &links, Run &run) {
    auto const g = run.gasStamp(), s = run.dustStamp();
    auto const *a = &run.gas();
    auto const *b = &run.leaves();
    bool proposed = false, rejected = false;
    try {
        run.regrid(links, [&](auto const &gas, auto const &mesh, auto const &move) {
            proposed = &gas != a && &mesh != b && move.gas.changed && move.dust.changed;
            if (links.me + 1 == links.sites) throw std::domain_error("Slip remap veto");
        });
    } catch (std::exception const &) {
        rejected = true;
    }
    Links::checked([&] {
        require(proposed && rejected && &run.gas() == a && &run.leaves() == b &&
            run.gasStamp() == g && run.dustStamp() == s && run.pending(),
            "Joint slip remap did not roll back");
    });
    compare(links, run, due);
}

// Accumulate only resident means. The pre-drag observer separates FV
// mixing from drag work. Regrids change dust kinetic energy independently.
struct Budget {
    long double gas = 0, dust = 0, energy = 0, kinetic = 0, gasKinetic = 0;
    std::array<long double, 3> pg{}, pd{};
};

template <bool trackHeat = false>
Budget totals(Run const &run) {
    Budget sum;
    auto const volume = [](int base, int level) {
        long double const width = base * amr::refinementPower(level);
        return 1 / (width * width * width);
    };
    auto const &gas = run.gas();
    for (std::size_t p = 0; p < gas.size(); ++p) {
        if (!gas.owns(p)) continue;
        auto const dv = volume(gas.baseWidth(), gas.region(p).level);
        auto const &a = gas.state(p);
        for (auto x : a[3][0]) sum.gas += dv * x;
        for (auto x : a[4][0]) sum.energy += dv * x;
        for (int j = 0; j < 3; ++j)
            for (auto x : a[j][0]) sum.pg[j] += dv * x;
        if constexpr (trackHeat) {
            for (std::size_t i = 0; i < a[3][0].size(); ++i) {
                long double m2 = 0;
                for (int j = 0; j < 3; ++j) {
                    long double const m = a[j][0][i];
                    m2 += m * m;
                }
                sum.gasKinetic += .5L * dv * m2 / a[3][0][i];
            }
        }
    }
    auto const &mesh = run.leaves();
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        auto const dv = volume(mesh.baseWidth(), mesh.region(p).level);
        for (auto const &u : mesh.state(p)) {
            sum.dust += dv * u.rho;
            for (int j = 0; j < 3; ++j) {
                long double const m = u.momentum[j];
                sum.pd[j] += dv * m;
                if (u.rho) sum.kinetic += .5L * dv * m * m / u.rho;
            }
        }
    }
    return sum;
}

struct Ledger {
    Budget start, current;
    long double transport = 0, remap = 0, drag = 0, heat = 0;
    std::size_t gasUpdates = 0, dustUpdates = 0, faces = 0, subfaces = 0;
    std::size_t gasFiner = 0, dustFiner = 0, gasMoved = 0, dustMoved = 0;
    std::size_t jointMoved = 0;
    dust::Traffic gas, dust, source, grid, file;
    std::size_t metadata = 0;

    static void add(dust::Traffic &a, dust::Traffic b) {
        a.bytes += b.bytes;
        a.packets += b.packets;
    }

    void record(dust::CheckpointTraffic const &t) {
        add(file, t);
        metadata += t.metadata;
        require(t.peakRows <= 64, "Exceeded checkpoint buffer bound");
    }

    template <bool trackHeat = false>
    double advance(Links const &links, Run &run, double next) {
        return advance<trackHeat>(links, run, next, [] {});
    }

    template <bool trackHeat>
    double advance(Links const &links, Run &run, double next, auto const &observe,
        dust::DragSampling sampling = dust::DragSampling::leaf, std::vector<double> *deltas = nullptr,
        Budget *transported = nullptr) {
        Budget advected;
        auto const r = run.advance(links, next, [&](auto const &) {
            advected = totals<trackHeat>(run);
            observe();
        }, sampling);

        if (transported) *transported = advected;
        require(r.gasUpdates == run.gas().cells(), "Wrong synchronized gas work");
        // The DG step already reports the full layout on each owner.
        if (!links.me) gasUpdates += r.gasUpdates;
        auto const &mesh = run.leaves();
        for (std::size_t p = 0; p < mesh.size(); ++p) dustUpdates += mesh.state(p).size();
        add(gas, r.gas);
        add(dust, r.dust);
        add(source, r.drag);
        faces += r.dust.remoteFaces;
        subfaces += r.dust.remoteSubfaces;
        gasFiner += r.drag.gasFiner;
        dustFiner += r.drag.dustFiner;

        transport += current.kinetic - advected.kinetic;
        current = totals<trackHeat>(run);
        if constexpr (trackHeat) {
            auto const gasDelta = current.gasKinetic - advected.gasKinetic;
            heat += (current.energy - advected.energy) - gasDelta;
            if (deltas) {
                deltas->push_back(double(gasDelta + (current.kinetic - advected.kinetic)));
                deltas->push_back(double(heat));
            }
        }
        drag += (current.energy - advected.energy) + (current.kinetic - advected.kinetic);
        return r.dt;
    }

    static dust::Traffic payload(dust::JointRegrid const &r) {
        dust::Traffic traffic;
        for (auto const t : {r.gas.halos, r.gas.marks, r.gas.transfer, r.gas.repair,
                 r.dust.marks, r.dust.transfer}) add(traffic, t);
        return traffic;
    }

    void record(Run const &run, dust::JointRegrid const &r) {
        add(grid, payload(r));
        gasMoved += r.gas.migrated;
        dustMoved += r.dust.migrated;
        if (run.steps() == checkpoint) jointMoved = r.dust.migrated;
        if (r.changed()) {
            auto const after = totals(run);
            remap += current.kinetic - after.kinetic;
            current = after;
        }
    }
};

// One diagnostic row per owner. Exclude comparison reads, failed attempts,
// HPX framing, agreement votes and this reduction from logical traffic.
void report(Links const &links, Run const &run, Ledger const &l, std::size_t first) {
    enum Column {
        Mg, Md, Px, Py, Pz, GasZ, DustZ, Energy, Total, DeltaE, FvLoss, CollapseLoss, DragResidual,
        GasSteps, DustSteps, GasMoved, DustMoved, Faces, Subfaces, GasFine, DustFine,
        GasBytes, GasPackets, DustBytes, DustPackets, DragBytes, DragPackets, GridBytes,
        GridPackets, IoBytes, IoPackets, Metadata, JointMoved, Count
    };
    auto const &u = l.current;
    auto const &v = l.start;
    std::vector<std::vector<double>> rows(links.sites);
    rows[0] = {double(u.gas), double(u.dust), double(u.pg[0] + u.pd[0]),
        double(u.pg[1] + u.pd[1]), double(u.pg[2] + u.pd[2]), double(u.pg[2]), double(u.pd[2]),
        double(u.energy), double(u.energy + u.kinetic), double(u.energy - v.energy + (u.kinetic - v.kinetic)),
        double(l.transport), double(l.remap), double(l.drag),
        double(l.gasUpdates), double(l.dustUpdates), double(l.gasMoved), double(l.dustMoved),
        double(l.faces), double(l.subfaces), double(l.gasFiner), double(l.dustFiner),
        double(l.gas.bytes), double(l.gas.packets), double(l.dust.bytes), double(l.dust.packets),
        double(l.source.bytes), double(l.source.packets), double(l.grid.bytes), double(l.grid.packets),
        double(l.file.bytes), double(l.file.packets), double(l.metadata), double(l.jointMoved)};
    auto const all = d::exchange(std::move(rows));
    if (links.me) return;
    std::array<double, Count> x{};
    for (auto const &row : all) {
        require(row.size() == Count && row[DustSteps] > 0, "Inactive slip owner");
        for (int i = 0; i < Count; ++i) x[i] += row[i];
    }
    double const slip = x[DustZ] / x[Md] - x[GasZ] / x[Mg];
    double const dp = std::hypot(x[Px], x[Py], x[Pz] - .0025);
    double const residual = x[DeltaE] + x[FvLoss] + x[CollapseLoss];
    std::printf("slip sites=%zu start=%zu steps=%zu time=%g regrids=%zu/%zu cells=%zu/%zu "
                "updates=%.0f/%.0f migrated=%.0f/%.0f first_dust=%.0f faces=%.0f subfaces=%.0f finer=%.0f/%.0f "
                "gas=%.0f/%.0f dust=%.0f/%.0f drag=%.0f/%.0f regrid=%.0f/%.0f "
                "checkpoint=%.0f/%.0f metadata=%.0f dm=%g/%g dp=%g dv=%.12g gas_gain=%g "
                "fv_loss=%g remap_loss=%g dE=%g drag_residual=%g\n",
        links.sites, first, run.steps(), run.time(), run.gasChanges(), run.changes(),
        run.gas().cells(), run.leaves().size() * run.leaves().region(0).box.volume(), x[GasSteps], x[DustSteps], x[GasMoved],
        x[DustMoved], x[JointMoved], x[Faces], x[Subfaces], x[GasFine], x[DustFine], x[GasBytes], x[GasPackets],
        x[DustBytes], x[DustPackets], x[DragBytes], x[DragPackets], x[GridBytes], x[GridPackets],
        x[IoBytes], x[IoPackets], x[Metadata], x[Mg] - 1, x[Md] - .1, dp, slip, x[Energy] - .015,
        x[FvLoss], x[CollapseLoss], residual, x[DragResidual]);
    require(std::abs(x[Mg] - 1) < 1.e-12 && std::abs(x[Md] - .1) < 1.e-12 &&
        dp < 1.e-12 && x[GasZ] > 0 && std::abs(slip) < .0025 && x[Energy] > .015,
        "Incorrect mass, momentum or drag direction");
    // The cosine sums to zero. In the unit box the total initial
    // energy is .015 + .5 * .1 * .025^2, including the grains.
    if (!first)
        require(std::abs(x[Total] + x[FvLoss] + x[CollapseLoss] - .01503125) < 1.e-13,
            "Incorrect slip energy relative to analytic start");
    require(std::abs(residual) < 1.e-13 && std::abs(x[DragResidual]) < 1.e-13 &&
        x[FvLoss] > 0 && x[CollapseLoss] >= -1.e-14, "Incorrect mixing or drag energy");
    require(run.steps() == steps && run.time() == stop && !run.pending() &&
        run.changes() >= 2 && run.gasChanges() >= 1, "Incomplete adaptive slip trajectory");
    if (links.sites > 1) {
        require(x[GasFine] > 0 && x[DustFine] > 0 && x[DustMoved] > 0 &&
            x[Subfaces] > 0, "Missing remote coarse-fine work or migration");
        if (links.sites == 2)
            require(x[JointMoved] > 0 && x[JointMoved] < x[DustMoved],
                "Expected two distinct dust migrations");
        for (int i = GasBytes; i <= Metadata; ++i)
            require(x[i] > 0, "Missing slip traffic");
    } else {
        for (int i = GasMoved; i < Count; ++i)
            require(x[i] == 0, "Unexpected serial traffic");
    }
}

// Check reassignment from the writer's natural two-owner cuts. No
// checkpoint stores the original owners or requires their continued presence.
void checkPlacement(Run const &run) {
    auto const check = [](auto const &mesh, bool gas) {
        auto const owners = d::partition(mesh.layout(), mesh.maxLevel(), 2, gas);
        for (std::size_t p = 0; p < mesh.size(); ++p)
            if (mesh.owner(p) != owners[p]) return;
        throw std::runtime_error("No owner change at slip restart");
    };
    check(run.gas(), true);
    check(run.leaves(), false);
}

void evolve(Links const &links, bool write, bool restart, bool reversed) {
    std::unique_ptr<Run> run;
    Ledger ledger;
    if (restart) {
        ledger.record(IO::restore(links, run, due, cfg, reversed));
        require(run->pending() && run->steps() == checkpoint, "Missing due slip checkpoint");
        checkPlacement(*run);
        veto(links, *run);
    } else {
        run = fresh();
    }
    ledger.start = ledger.current = totals(*run);
    auto const first = run->steps();
    while (true) {
        if (run->pending()) {
            bool const joint = run->steps() == checkpoint;
            if (joint && write) ledger.record(IO::save(links, *run, due));
            if (joint && !restart && !write) {
                compare(links, *run, due);
                serialPrefix(*run);
            }
            ledger.record(*run, run->regrid(links));
            if (joint) {
                require(run->gasChanges() == 1 && run->changes() == 1,
                    "Expected both slip grids to change together");
                if (write) ledger.record(IO::save(links, *run, applied));
                else compare(links, *run, applied);
            }
        }
        if (run->steps() == steps) break;
        auto const next = endpoint(run->steps() + 1);
        ledger.advance(links, *run, next);
        same(run->time(), next);
    }
    if (write) ledger.record(IO::save(links, *run, end));
    else compare(links, *run, end);
    report(links, *run, ledger, first);
}

void exercise(Links const &links, std::string const &mode) {
    if (mode == "Write" && links.sites == 2) {
        evolve(links, true, false, false);
        return;
    }
    require((mode == "One" && links.sites == 1) ||
        (mode == "Reversed" && links.sites == 2) ||
        (mode == "Three" && links.sites == 3), "Invalid slip case");
    if (links.sites == 1) evolve(links, false, false, false);
    evolve(links, false, true, mode == "Reversed");
    if (!links.me) std::printf("slip sites=%zu rollback=exact retry=exact endpoint=exact\n", links.sites);
}

#include "seam.ipp"
#include "wave.ipp"
#include "dispersion.ipp"
#include "stiff.ipp"
#include "multigrain.ipp"

}    // namespace

int slip(std::string mode) {
    try {
        globalOptions.amr.ratio = 2;
        Links links;
        if (mode.starts_with("Bins")) bins::check(links, mode);
        else if (mode.starts_with("Seam")) seam::exercise(links, mode);
        else if (mode.starts_with("Wave")) wave::exercise(links, mode);
        else if (mode.starts_with("Mean")) dispersion::common::check(links, mode);
        else if (mode.starts_with("Remap")) dispersion::remapCases(links, mode);
        else if (mode.starts_with("Split")) dispersion::splitCases(links, mode);
        else if (mode.starts_with("Dispersion")) dispersion::exercise(links, mode);
        else if (mode.starts_with("Stiff")) stiff::exercise(links, mode);
        else exercise(links, mode);
        return 0;
    } catch (std::exception const &e) {
        std::fprintf(stderr, "Slip on owner %zu: %s\n", d::rank(), e.what());
        return 1;
    }
}

HPX_PLAIN_ACTION(slip, slip_action);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        auto const peers = hpx::find_remote_localities();
        auto const *expected = std::getenv("OCTOII_TEST_SITES");
        auto const *mode = std::getenv("OCTOII_SLIP");
        if (!expected || !mode || std::to_string(1 + peers.size()) != expected) {
            std::fprintf(stderr, "Missing slip case or wrong number of HPX localities\n");
            hpx::finalize();
            return 1;
        }
        std::vector<hpx::future<int>> tasks;
        for (auto const &peer : peers)
            tasks.push_back(hpx::async<slip_action>(peer, std::string(mode)));
        int errors = slip(mode);
        for (auto &task : tasks) errors += task.get();
        hpx::finalize();
        return errors ? 1 : 0;
    }, argc, argv, params);
}
