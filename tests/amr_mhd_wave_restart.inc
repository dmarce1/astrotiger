// A fresh HPX job resumes the production v4 file. Only the
// test reads this separate stream of observations from the serial solver.
namespace wave {

using Grid = amr::MHD<3, 3>;
using Cut = std::vector<size_t>;
using Traffic = d::MagneticTraffic;
using Audit = Grid::CTChecks;
constexpr double dt = 0x1p-17;
constexpr auto sub = amr::TimeStepping::subcycle;

struct Record {
    bool writing;
    std::fstream file;
    std::streampos lastState{};
    // Grid owns the vector passed by inspectElectric. Keep a view only
    // through the failed read, before any valid restore or regrid.
    Grid::Potentials const *electric = nullptr;

    Record(std::string const &name, bool write) : writing(write) {
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(name, std::ios::binary | (write ? std::ios::out | std::ios::trunc : std::ios::in));
    }

    void values(double const *data, size_t count, char const *reason) {
        if (writing) {
            file.write(reinterpret_cast<char const *>(data), count * sizeof(double));
            return;
        }
        std::array<double, 144> buffer;
        while (count) {
            size_t const n = std::min(count, buffer.size());
            file.read(reinterpret_cast<char *>(buffer.data()), n * sizeof(double));
            require(!std::memcmp(data, buffer.data(), n * sizeof(double)), reason);
            count -= n;
            data += n;
        }
    }

    void state(Grid const &grid, Grid::Layout const &layout, double time, bool loaded = false) {
        if (!writing)
            lastState = file.tellg();
        size_t changed = 0;
        double largest = 0;
        require(grid.size() == layout.size() && grid.background() == mhd::alfvenBackground<3>,
            "wave geometry");
        values(&time, 1, "wave time");
        for (size_t p = 0; p < grid.size(); ++p) {
            auto const &[level, box] = layout[p];
            require(grid.region(p).level == level && grid.region(p).box == box,
                "wave patch order");
            for (int f = 0; f < 9; ++f) {
                auto const &field = grid.state(p)[f];
                for (size_t m = 0; m < field.size(); ++m) {
                    auto const &mode = field[m];
                    require(mode.size() == size_t(box.volume()), "wave field size");
                    if (loaded && f >= 5 && f < 8 && m) {
                        // A stage can update unresolved interior curls after
                        // caching B. Restore projects the saved A afresh.
                        int index = 0;
                        for (int power : dg_detail::gradedPowers<3, 3>[m])
                            index = 4 * index + power;
                        double const h = 1. / (grid.baseWidth() * amr::refinementPower(level));
                        for (size_t c = 0; c < mode.size(); ++c) {
                            double stored;
                            file.read(reinterpret_cast<char *>(&stored), sizeof(stored));
                            // Check the complete curl on the cycle 4 load and
                            // rollback. Equal cached modes could otherwise mask
                            // switching back from the regenerated representation.
                            bool const same = !std::memcmp(
                                &stored, std::begin(mode) + c, sizeof(stored));
                            if (same && time != 4 * dt)
                                continue;
                            auto const b = amr::PotentialBasis<3, 3>::curl(
                                grid.potential(p)[c], grid.background(), h);
                            double const delta = std::abs(stored - mode[c]);
                            require(!std::memcmp(std::begin(mode) + c, &b[f - 5][index],
                                        sizeof(stored)) &&
                                delta <= 32 * std::numeric_limits<double>::epsilon(),
                                "wave restored curl");
                            if (same)
                                continue;
                            ++changed;
                            largest = std::max(largest, delta);
                        }
                    } else {
                        values(std::begin(mode), mode.size(), "wave mode");
                    }
                }
            }
            require(grid.potential(p).size() == size_t(box.volume()), "wave potential size");
            for (auto const &cell : grid.potential(p))
                values(cell.data(), cell.size(), "wave potential");
        }
        if (loaded)
            std::printf("Wave restored changed=%zu max=%.9g\n", changed, largest);
    }

    void finish() {
        if (!writing)
            require(file.peek() == std::char_traits<char>::eof(), "unused wave observations");
        file.close();
    }
};

Grid::Layout nested() {
    auto layout = hierarchy<3>(true);
    auto const box = layout.back().box;
    auto const [left, right] = box.split(0, box.lowerBound(0) + box.span(0) / 2);
    layout.back().box = left;
    layout.push_back({2, right});
    return layout;
}

Cut cut(Grid::Layout const &layout, bool reverse, size_t sites) {
    Cut owners(layout.size());
    for (size_t p = 0; p < owners.size(); ++p)
        owners[p] = (p + reverse) % sites;
    return owners;
}

void verifyBounds(Grid const &grid, std::array<double, 8> const &before) {
    auto const totals = grid.totals();
    double drift = 0;
    for (size_t i = 0; i < totals.size(); ++i) {
        double const error = std::abs(totals[i] - before[i]);
        require(error < 2.e-12, "wave conservation");
        drift = std::max(drift, error);
    }
    double const div = grid.maxMagneticDivergence(), jump = grid.maxNormalJump();
    require(div < 2.e-12 && jump < 2.e-12, "wave CT");
    std::printf("Wave bounds drift=%.9g div=%.9g jump=%.9g\n", drift, div, jump);
}

enum class Fault { none, truncate, veto };
enum class Path { full, cold, solo, restored, retry };

// The owner still computes every reply. Truncation is a protocol error
// after delivery. Poisoning one request instead invokes the owner's veto.
struct Probe {
    Fault fault;
    bool fired = false;
    size_t bytes = 0, buffers = 0, lines = 0;
    Traffic failed{};

    std::array<size_t, 3> peerLines{};

    auto exchange(Audit const &audit, std::vector<d::ElectricJob> jobs, Traffic &traffic) {
        require(jobs.size() == d::sites() && jobs.size() <= peerLines.size() &&
            jobs[0].data.empty(), "wave peer");
        size_t const target = jobs.size() - 1;
        std::array<size_t, 3> count{};
        for (size_t i = 1; i <= target; ++i) {
            auto const &job = jobs[i];
            size_t const n = job.split.size();
            require(bool(n) == !job.data.empty(), "wave lines");
            if (n) {
                count[i] = n;
                peerLines[i] += n;
                bytes += sizeof(int) + n + job.data.size() * sizeof(double);
                buffers += 2;
                lines += n;
            }
        }

        // Delay the fault until both peers have real work. The response
        // from the earlier peer must still be complete and accounted for.
        bool const inject = fault != Fault::none && !fired && count[1] &&
            count[target] && audit.intermediate.count;
        if (inject && fault == Fault::veto)
            jobs[target].data.front() = std::numeric_limits<double>::quiet_NaN();
        auto replies = d::electricBatches(std::move(jobs), traffic);
        for (size_t i = 1; i <= target; ++i) {
            bool const refused = inject && fault == Fault::veto && i == target;
            auto const &reply = replies.at(i);
            require(reply.size() == (refused ? 0 : 3 * count[i]), "wave owner response");
            bytes += reply.size() * sizeof(double);
        }
        if (inject) {
            fired = true;
            failed = traffic;
            if (fault == Fault::truncate)
                replies[target].pop_back();
        }
        return replies;
    }

    void verify(Traffic const &t) const {
        require((fault != Fault::none) == fired, "missing late wave fault");
        for (size_t i = 1; i < d::sites(); ++i)
            require(peerLines[i], "idle electric peer");
        if (d::sites() == 3)
            std::printf("Wave lines peer1=%zu peer2=%zu\n", peerLines[1], peerLines[2]);
        require(bytes == t.edgeBytes && buffers == t.edgeBuffers && lines == t.boundaryEdges &&
            lines && t.crossMixedEdges && t.cells && t.faces && t.donors, "wave transfer audit");
    }
};

// Subtract the complete failed prefix from the physical-retry counters.
// Each owner must see its own exact number of active cell updates. A held
// ADER parent still contributes an interior on each finest tick.
double advance(Grid &grid, Grid::Layout const &layout, Cut const &owners, int cycle,
    bool ader, Path path, Record &record, Record *endpoint = nullptr) {
    double const time = (cycle - 1) * dt;
    int const ticks = cycle <= 3 ? 4 : 2;
    bool const peer = !record.writing && d::sites() > 1;
    globalOptions.amr.distributed = peer;
    auto const initial = grid.totals();
    bool const veto = path == Path::retry || (path == Path::cold && (cycle == 2 || cycle == 4));
    Probe probe{veto ? Fault::veto : Fault::none};
    Audit audit;
    if (peer) {
        audit.owners = owners;
        audit.exchange = [&](auto jobs, auto &t) {
            return probe.exchange(audit, std::move(jobs), t);
        };
    }
    size_t stages = 0, values = 0;
    double shared = 0;
    audit.inspectElectric = [&](auto const &emf) {
        if (veto && !probe.fired)
            return;
        if (cycle == 5)
            record.electric = &emf;
        ++stages;
        shared = std::max(shared, circulation(grid, layout, owners,
            [&](amr::Cell c) { return emf[c.patch][c.index]; }, [&](double x, double y) {
                std::array<double, 2> const pair{x, y};
                record.values(pair.data(), pair.size(), "wave stage EMF");
                values += pair.size();
            }, true));
    };
    double const actual = grid.advance(time, time + (veto ? 2 : 1) * dt, sub, &audit);
    require(actual == dt && grid.lastFineSteps() == ticks, "wave accepted clock");
    size_t updates = 0, remote = 0;
    for (size_t p = 0; p < layout.size(); ++p) {
        size_t const n = layout[p].box.volume(), r = amr::refinementPower(layout[p].level);
        updates += n * r;
        if (owners[p])
            remote += n * (ader ? ticks : 3 * r);
    }
    size_t const samples = ader ? ticks : (ticks == 4 ? 18 : 8);
    size_t const intermediate = ticks == 4 ? (ader ? 2 : 3) : 1;
    require(grid.lastCellUpdates() == updates && stages == samples &&
        audit.stages.count == stages && values && audit.intermediate.count == intermediate &&
        audit.closing.count == audit.intermediate.count, "wave substeps");
    for (auto const &part : {audit.stages, audit.intermediate, audit.closing}) {
        require(part.divergence < 2.e-12 && part.jump < 2.e-12, "wave stage CT");
        std::array<double, 3> const errors{part.divergence, part.jump, part.coarseFineJump};
        record.values(errors.data(), errors.size(), "wave CT extrema");
    }
    (endpoint ? *endpoint : record).state(grid, layout, time + dt);
    verifyBounds(grid, initial);
    auto const t = grid.lastTraffic();
    if (peer) {
        probe.verify(t);
        require(t.cells == remote + probe.failed.cells &&
            t.interiorEdges == interiors(grid, owners, ader, true) + probe.failed.interiorEdges,
            "wave owner work");
    } else {
        require(!t.cells && !t.bytes && !t.buffers, "serial wave traffic");
    }
    auto const run = path == Path::solo ? "solo" : path == Path::restored ? "restored" :
        path == Path::retry ? "retry" : path == Path::cold ? "cold" : peer ? "full" : "serial";
    std::printf("Wave %s %s cycle=%d stages=%zu coefficients=%zu shared=%.9g "
        "intermediate=%zu div=%.9g jump=%.9g cf=%.9g remote=%zu bytes=%zu buffers=%zu "
        "edgeBytes=%zu edgeBuffers=%zu crossMixed=%zu vetoBytes=%zu vetoBuffers=%zu\n",
        ader ? "ader" : "rk", run,
        cycle, stages, values, shared, audit.intermediate.count,
        audit.intermediate.divergence, audit.intermediate.jump, audit.intermediate.coarseFineJump,
        t.cells, t.bytes, t.buffers, t.edgeBytes, t.edgeBuffers, t.crossMixedEdges,
        probe.failed.bytes, probe.failed.buffers);
    return actual;
}

void reject(Grid &grid, Cut const &owners, double time) {
    Audit audit;
    audit.owners = owners;
    Probe probe{Fault::truncate};
    audit.exchange = [&](auto jobs, auto &t) {
        return probe.exchange(audit, std::move(jobs), t);
    };
    int const fine = grid.lastFineSteps();
    size_t const updates = grid.lastCellUpdates();
    bool caught = false;
    try {
        grid.advance(time, time + 2 * dt, sub, &audit);
    } catch (std::runtime_error const &error) {
        caught = !std::strcmp(error.what(), "Incorrect MHD electric reply size");
    }
    require(caught && probe.fired && grid.lastFineSteps() == fine &&
        grid.lastCellUpdates() == updates, "wave rollback counters");
    probe.verify(probe.failed);
    std::printf("Wave truncated stages=%zu intermediate=%zu bytes=%zu buffers=%zu\n",
        audit.stages.count, audit.intermediate.count, probe.failed.bytes, probe.failed.buffers);
}

// Integrate the normal component over the face. Only the constant
// tangential mode survives. P_m at the lower endpoint contributes (-1)^m.
auto faceMeans(Grid const &grid, size_t p, size_t c) {
    double const h = 1. / (grid.baseWidth() * amr::refinementPower(grid.region(p).level));
    auto const field = amr::PotentialBasis<3, 3>::curl(grid.potential(p)[c], grid.background(), h);
    std::array<double, 6> result{};
    for (int axis = 0; axis < 3; ++axis) {
        int const stride = 1 << (2 * (2 - axis));
        for (int m = 0; m < 4; ++m) {
            double const b = field[axis][m * stride];
            result[2 * axis] += m % 2 ? -b : b;
            result[2 * axis + 1] += b;
        }
    }
    return result;
}

// Walk the old leaves directly without the remapper's locator or its
// restriction matrices. Each exterior child face has a quarter of the
// parent area and each child has an eighth of the parent volume.
void restrictCore(Grid &grid, Grid::Layout const &layout) {
    struct Parent {
        std::array<double, 5> fluid{};
        std::array<double, 6> normal{};
        unsigned mask = 0;
    };
    auto const &core = layout.back().box;
    std::array<Parent, 8> parents{};
    require(core.volume() == int(parents.size()) && grid.cells() == 176, "wave core shape");
    for (size_t p = 0; p < grid.size(); ++p) {
        auto const &[level, box] = grid.region(p);
        if (level != 2)
            continue;
        forEach(box, [&](auto const &point) {
            auto x = point;
            int child = 0;
            for (int &i : x) {
                child = 2 * child + i % 2;
                i /= 2;
            }
            require(core.contains(x), "unexpected wave child");
            auto &parent = parents[core.flatten(x)];
            require(!(parent.mask & (1u << child)), "duplicate wave child");
            parent.mask |= 1u << child;
            size_t const c = box.flatten(point);
            for (int f = 0; f < 5; ++f)
                parent.fluid[f] += grid.state(p)[f][0][c] / 8;
            auto const faces = faceMeans(grid, p, c);
            for (int d = 0; d < 3; ++d) {
                int const side = 2 * d + point[d] % 2;
                parent.normal[side] += faces[side] / 4;
            }
        });
    }

    auto const totals = grid.totals();
    require(grid.regrid(layout) && grid.cells() == 120 && grid.coarseFineFaces(),
        "wave coarsening");
    verifyBounds(grid, totals);
    size_t const p = layout.size() - 1;
    double fluid = 0, flux = 0;
    for (size_t c = 0; c < parents.size(); ++c) {
        auto const &parent = parents[c];
        require(parent.mask == 255, "incomplete wave parent");
        for (int f = 0; f < 5; ++f) {
            double const error = std::abs(parent.fluid[f] - grid.state(p)[f][0][c]);
            require(error < 2.e-12, "coarsened wave mean");
            fluid = std::max(fluid, error);
        }
        auto const faces = faceMeans(grid, p, c);
        for (int i = 0; i < 6; ++i) {
            double const error = std::abs(parent.normal[i] - faces[i]);
            require(error < 2.e-12, "coarsened wave normal field");
            flux = std::max(flux, error);
        }
    }
    std::printf("Wave restricted children=64 parents=8 mean=%.9g normal=%.9g\n", fluid, flux);
}

// The singleton writes this private checkpoint. Only the dependent return
// job may open it afterwards. Change one coefficient in place so neither
// process has to stage a second checkpoint in memory or on disk.
void refuseOlder(Grid &grid, Grid::Layout const &layout, std::string const &path,
    Record &record, checkpoint::Step &step, bool retired = false) {
    bool const last = retired || d::sites() > 1;
    auto const replace = [&](double x) {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto data = file.openDataSet(last ? "ct_potential" : "ct_background");
        auto space = data.getSpace();
        require(space.getSimpleExtentNdims() == (last ? 2 : 1), "wave CT rank");
        hsize_t point[2]{};
        space.getSimpleExtentDims(point);
        if (retired)
            require(point[0] == 176 && point[1] == Grid::Potential{}.size(),
                "wave retired patch extent");
        for (int i = 0; i < (last ? 2 : 1); ++i) {
            require(point[i] > 0, "empty wave CT data");
            --point[i];
        }
        space.selectElements(H5S_SELECT_SET, 1, point);
        H5::DataSpace scalar(H5S_SCALAR);
        auto const &type = H5::PredType::NATIVE_DOUBLE;
        double previous;
        data.read(&previous, type, scalar, space);
        data.write(&x, type, scalar, space);
        return previous;
    };

    require(step.cycle == 5 && step.time == 5 * dt && grid.lastFineSteps() == 2 &&
        grid.lastCellUpdates() == 184, "wave live clock");
    // Stream one cell at a time. Compare the live electric workspace,
    // not merely the integral reconstructed from the accepted potential.
    auto const traffic = grid.lastTraffic();
    auto const totals = grid.totals();
    auto const div = grid.maxMagneticDivergence(), jump = grid.maxNormalJump();
    std::unique_ptr<std::FILE, decltype(&std::fclose)> snapshot(std::tmpfile(), std::fclose);
    require(snapshot && record.electric && record.electric->size() == grid.size(),
        "wave electric snapshot");
    for (auto const &patch : *record.electric)
        for (auto const &cell : patch)
            require(std::fwrite(cell.data(), sizeof(double), cell.size(), snapshot.get()) ==
                cell.size(), "wave electric write");
    require(std::fseek(snapshot.get(), 0, SEEK_SET) == 0, "wave electric seek");
    double const saved = replace(last ? std::numeric_limits<double>::quiet_NaN() :
        grid.background().back() + 0.25);
    require(std::isfinite(saved), "invalid wave original");
    bool caught = false;
    try {
        step = amr::readCheckpoint(grid, path, 5 * dt);
    } catch (std::runtime_error const &error) {
        std::string const expected = last ? "Nonfinite AMR CT data in " + path :
            "Inconsistent magnetic projection in AMR checkpoint";
        caught = error.what() == expected;
    }
    auto const damaged = replace(saved);
    require(caught && (last ? std::isnan(damaged) : damaged == saved + 0.25),
        "wave damage not refused");
    auto const after = grid.lastTraffic();
    require(step.cycle == 5 && step.time == 5 * dt && grid.lastFineSteps() == 2 &&
        grid.lastCellUpdates() == 184 && traffic.cells == after.cells &&
        traffic.bytes == after.bytes && traffic.buffers == after.buffers &&
        traffic.faces == after.faces && traffic.donors == after.donors &&
        traffic.plans == after.plans && traffic.edgeBytes == after.edgeBytes &&
        traffic.edgeBuffers == after.edgeBuffers && traffic.interiorEdges == after.interiorEdges &&
        traffic.boundaryEdges == after.boundaryEdges && traffic.mixedEdges == after.mixedEdges &&
        traffic.crossEdges == after.crossEdges && traffic.crossMixedEdges == after.crossMixedEdges,
        "wave refused restore counters");
    require(grid.totals() == totals && grid.maxMagneticDivergence() == div &&
        grid.maxNormalJump() == jump, "wave refused diagnostics");
    size_t electric = 0;
    require(record.electric->size() == grid.size(), "wave refused electric patches");
    for (size_t p = 0; p < grid.size(); ++p) {
        auto const &patch = (*record.electric)[p];
        require(patch.size() == grid.potential(p).size(), "wave refused electric extent");
        for (auto const &cell : patch) {
            Grid::Potential prior;
            require(std::fread(prior.data(), sizeof(double), prior.size(), snapshot.get()) ==
                prior.size() && !std::memcmp(prior.data(), cell.data(), cell.size() * sizeof(double)),
                "wave refused electric values");
            electric += cell.size();
        }
    }
    require(electric == 120 * Grid::Potential{}.size(), "wave refused electric count");
    record.file.seekg(record.lastState);
    record.state(grid, layout, step.time);
    if (retired)
        std::printf("Wave retired owner=2 row=175 electric=%zu\n", electric);
    std::printf("Wave refused %s cycle=%d updates=%zu\n", last ? "potential" : "background",
        step.cycle, grid.lastCellUpdates());
}

Grid::Layout reduced() {
    // Keep the surrounding level 0 and 1 patches. Replace the two level 2
    // patches by one block of eight level 1 parents.
    auto layout = nested();
    layout.resize(layout.size() - 2);
    layout.push_back({1, amr::Region<3>({3, 3, 3}, {5, 5, 5})});
    return layout;
}

size_t peerCells(Grid::Layout const &layout, Cut const &owners) {
    size_t cells = 0;
    for (size_t p = 0; p < owners.size(); ++p)
        if (owners[p])
            cells += layout[p].box.volume();
    return cells;
}

// Reuse the original serial diagnostic cut on one site, but never give
// those virtual owners to the solver. Its traffic must stay zero.
void shrink(Grid &grid, std::string const &name, bool ader, Path path, bool serial,
    checkpoint::Step step, size_t sites, bool repaired = false) {
    auto const old = nested();
    auto const previous = cut(old, true, sites);
    Record record(name + "_core.ref", serial);
    record.state(grid, old, step.time, path != Path::full);
    auto const layout = reduced();
    auto const owners = cut(layout, false, sites);
    if (path == Path::solo) {
        auto const cells = peerCells(old, previous);
        require(cells && cells < grid.cells() && (sites == 3 || cells == 88),
            "wave nested peer cells");
        if (sites == 3)
            require(previous.back() == 2 && previous[previous.size() - 2] == 1,
                "wave retired owners");
        std::printf("Wave sites=%zu->1 cells=%zu\n", sites, cells);
    } else {
        std::array<size_t, 3> moved{};
        for (size_t p = 0; p + 1 < layout.size(); ++p) {
            require(owners[p] != previous[p], "unchanged wave owner");
            moved[owners[p]] += layout[p].box.volume();
        }
        require(moved[0] && moved[1] && (sites == 2 ? moved[0] == 56 && moved[1] == 56 :
            moved[2] && moved[0] + moved[1] + moved[2] == 112), "wave retained cells");
    }
    restrictCore(grid, layout);
    record.state(grid, layout, step.time);
    if (path == Path::cold) {
        reject(grid, owners, step.time);
        record.file.seekg(record.lastState);
        record.state(grid, layout, step.time);
    }

    // Split immediately before the accepted cycle 4 state. The new job
    // starts there without reading or storing cycle 3 observations.
    Record tail(name + "_tail.ref", serial);
    step.time += advance(grid, layout, owners, 4, ader, path, record, &tail);
    ++step.cycle;
    record.finish();
    auto const file = name + "_solo.h5";
    if (path == Path::solo && (sites == 2 || repaired))
        amr::writeCheckpoint(grid, file, step.cycle, step.time);
    step.time += advance(grid, layout, owners, 5, ader, path, tail);
    ++step.cycle;
    if (path == Path::solo) {
        if (sites == 3 && !repaired)
            refuseOlder(grid, layout, name + "_core.h5", tail, step, true);
        else
            refuseOlder(grid, layout, file, tail, step);
    }
    tail.finish();
}

void resumeOwners(std::string const &name, bool ader, size_t sites) {
    Grid grid(4, 2);
    auto const file = name + "_solo.h5";
    auto const layout = reduced();
    auto owners = cut(layout, false, sites);
    auto const cells = peerCells(layout, owners);
    require(cells && cells < 120 && (sites == 3 || cells == 56), "wave reduced peer cells");
    std::printf("Wave sites=1->%zu cells=%zu\n", sites, cells);
    for (auto path : {Path::restored, Path::retry}) {
        Record tail(name + "_tail.ref", false);
        auto step = amr::readCheckpoint(grid, file, 5 * dt);
        require(step.cycle == 4 && step.time == 4 * dt, "wave relay clock");
        tail.state(grid, layout, step.time, true);
        if (path == Path::retry) {
            // Swap the remote workers, preserving the set of shared faces
            // and their traversal order in the serial observation stream.
            if (sites == 3) {
                std::array<size_t, 3> moved{};
                for (size_t p = 0; p < layout.size(); ++p)
                    if (owners[p]) {
                        owners[p] = 3 - owners[p];
                        moved[owners[p]] += layout[p].box.volume();
                    }
                require(moved[1] && moved[2] && moved[1] + moved[2] == cells,
                    "wave peer reassignment");
                std::printf("Wave switched to1=%zu to2=%zu\n", moved[1], moved[2]);
            }
            reject(grid, owners, step.time);
            tail.file.seekg(0);
            tail.state(grid, layout, step.time, true);
        }
        step.time += advance(grid, layout, owners, 5, ader, path, tail);
        ++step.cycle;
        if (path == Path::restored)
            refuseOlder(grid, layout, file, tail, step);
        tail.finish();
    }
}

void run(bool ader, std::string const &phase, size_t sites) {
    bool const solo = phase == "WaveSolo";
    bool const cold = phase == "WaveResume";
    bool const back = phase == "WaveReturn";
    bool const coarsen = phase == "WaveCoarsen";
    require(cold || coarsen || solo || back || phase == "WaveWrite", "unknown wave test");
    require(d::sites() == (solo ? 1 : sites), "unexpected wave localities");
    mhd_owners::options(true, ader, 2, false, false);
    for (size_t i = 1; i < d::sites(); ++i)
        hpx::async<mhdOwnerOptions_action>(
            d::workerTargets().at(i), true, ader, 2, false, false).get();
    globalOptions.amr.subcycle = true;
    globalOptions.amr.distributed = !solo;
    std::string const name = std::string(ader ? "wave_ader" : "wave_rk") + (sites == 3 ? "_3" : "");
    std::string const core = name + "_core.h5";
    if (back) {
        resumeOwners(name, ader, sites);
        return;
    }
    if (coarsen || solo) {
        Grid grid(4, 2);
        int const reads = solo && sites == 3 ? 2 : 1;
        for (int i = 0; i < reads; ++i) {
            auto const step = amr::readCheckpoint(grid, core, 5 * dt);
            require(step.cycle == 3 && step.time == 3 * dt, "wave coarsening clock");
            shrink(grid, name, ader, solo ? Path::solo : Path::cold, false, step, sites, i != 0);
        }
        return;
    }
    auto const old = hierarchy<3>(false), layout = nested();
    Cut const before{1, sites - 1, 0, 0}, after = cut(layout, true, sites);
    require(old.size() == before.size(), "wave prefix layout");
    std::array<size_t, 3> moved{};
    for (size_t p = 0; p < old.size(); ++p)
        for (size_t q = 0; q < layout.size(); ++q)
            if (old[p].level == layout[q].level && before[p] != after[q])
                moved[after[q]] += intersection(old[p].box, layout[q].box).volume();
    require(moved[0] && moved[1] + moved[2], "no bidirectional wave reassignment");
    std::printf("Wave %s toLocal=%zu toPeer=%zu\n", name.c_str(), moved[0], moved[1] + moved[2]);

    auto const solve = [&](bool serial) {
        Grid grid(4, 2);
        globalOptions.amr.distributed = !serial;
        std::string const file = name + ".h5";
        if (cold) {
            auto const step = amr::readCheckpoint(grid, file, 3 * dt);
            require(step.cycle == 1 && step.time == dt, "wave checkpoint clock");
        } else {
            grid.initialize([](auto const &x) { return mhd::alfvenWave3D(x); },
                [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<3>);
            require(grid.regrid(old), "initial wave refinement");
            Audit checks;
            if (!serial)
                checks.owners = before;
            require(grid.advance(0, dt, sub, &checks) == dt && grid.lastFineSteps() == 2,
                "wave prefix");
            if (!serial)
                require(grid.lastTraffic().cells && grid.lastTraffic().faces, "wave prefix work");
            auto const totals = grid.totals();
            require(grid.regrid(layout) && grid.coarseFineFaces(), "wave remap");
            verifyBounds(grid, totals);
            if (!serial)
                amr::writeCheckpoint(grid, file, 1, dt);
        }
        Record record(name + ".ref", serial);
        record.state(grid, layout, dt);
        if (cold) {
            reject(grid, after, dt);
            record.file.seekg(0);
            record.state(grid, layout, dt);
        }
        auto const path = cold ? Path::cold : Path::full;
        advance(grid, layout, after, 2, ader, path, record);
        advance(grid, layout, after, 3, ader, path, record);
        record.finish();
        if (!cold) {
            if (!serial)
                amr::writeCheckpoint(grid, core, 3, 3 * dt);
            shrink(grid, name, ader, Path::full, serial, {3, 3 * dt}, sites);
        }
    };
    if (!cold)
        solve(true);
    solve(false);
}

}    // namespace wave
