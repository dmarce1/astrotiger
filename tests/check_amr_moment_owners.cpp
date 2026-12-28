#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <H5Cpp.h>
#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_moment_checkpoint.hpp"
#include "check_amr_moment_owners_reference.hpp"
#include "hyper_subgrid.hpp"

namespace {

constexpr int savedStep = 704;
constexpr char checkpointPath[] = "moving_m1_two.h5";

bool restart(bool fromTwo) {
    // Regenerate the uninterrupted serial path without reading any modes
    // or time step data from the checkpoint.
    Moving serial(Line::Placement::serial);
    auto const advance = [&] {
        double const dt = std::min(0.2 - serial.time(), serial.line().maxStep());
        serial.step(dt);
        serial.adapt();
        return dt;
    };
    while (serial.cycle() < savedStep) advance();
    auto restored = Checkpoint::load(checkpointPath,
        fromTwo ? Line::Placement::natural : Line::Placement::reversed);
    bool ok = serial.gap() > 0;
    std::size_t checked = 0, changed = 0;
    for (;;) {
        ok &= restored.cycle() == serial.cycle() && restored.time() == serial.time() &&
            restored.gap() == serial.gap();
        auto const row = MovingReference::offsets(serial.gap());
        std::array<Cell, MovingReference::size> expected{};
        int count = 0;
        serial.line().visit([&](int, int, double, Cell const& u) { expected[count++] = u; });
        // In the reversed case rank 1 must own the left end at every step.
        int index = (fromTwo || dist::rank()) ? 0 : count - restored.line().size();
        restored.line().visit([&](int level, int i, double, Cell const& u) {
            int const base = i >> level;
            ok &= row[base + 1] - row[base] == (1 << level) &&
                index == row[base] + (level && (i & 1));
            ++checked;
            changed += !identical(u, expected.at(index++));
            ok &= cone(u);
        });
        if (serial.time() >= 0.2) break;
        restored.step(advance());
        ok &= restored.adapt();
    }
    ok &= ownerBudget(restored.line(), MovingReference::size);
    ok &= restored.traffic().moves > 0 && !changed && restored.cycle() == 854;
    std::printf("restart sites=%zu rank=%zu reversed=%d saved=%d cycle=%d moves=%zu "
        "checks=%zu changed=%zu ok=%d\n", dist::sites(), dist::rank(), int(!fromTwo), savedStep,
        restored.cycle(), restored.traffic().moves, checked, changed, int(ok));
    return ok;
}

// Damage only the last energy mean. One owner sees the invalid state,
// and both must reject it before attempting another collective.
bool corruptCheckpoint(char const* path, bool swapTags = false) {
    constexpr char bad[] = "moving_m1_bad.h5";
    bool failed = false;
    if (!dist::rank()) {
        try {
            std::filesystem::copy_file(path, bad);
            H5::H5File file(bad, H5F_ACC_RDWR);
            auto const& type = H5::PredType::NATIVE_DOUBLE;
            if (swapTags) {
                auto data = file.openDataSet("gaussian_pulse_m1_dg_tiles_v1");
                std::array<double, 14> header{};
                if (data.getSpace().getSimpleExtentNpoints() != 14) throw std::logic_error("Bad header");
                data.read(header.data(), type);
                auto mask = std::uint64_t(header[10]) | (std::uint64_t(header[11]) << 32);
                if (!mask || !~mask) throw std::logic_error("Expected mixed checkpoint");
                // Swap one fine and one coarse tile without changing the row count.
                auto const exchange = (std::uint64_t{1} << std::countr_zero(mask)) |
                    (std::uint64_t{1} << std::countr_one(mask));
                mask ^= exchange;
                header[10] = std::uint32_t(mask);
                header[11] = mask >> 32;
                data.write(header.data(), type);
            } else {
                auto data = file.openDataSet("modes");
                auto space = data.getSpace();
                hsize_t shape[2];
                if (space.getSimpleExtentNdims() != 2) throw std::logic_error("Bad shape");
                space.getSimpleExtentDims(shape);
                hsize_t const count[] = {1, 1}, offset[] = {shape[0] - 1, order};
                space.selectHyperslab(H5S_SELECT_SET, count, offset);
                double const invalid = -1.;
                data.write(&invalid, type, H5::DataSpace(2, count), space);
            }
        } catch (...) {
            failed = true;
        }
    }
    if (dist::maximum({double(failed), 0, 0, 0})[0]) return false;
    bool rejected = false;
    try {
        (void)Checkpoint::load(bad);
    } catch (std::runtime_error const&) {
        rejected = true;
    }
    if (!dist::rank()) std::filesystem::remove(bad);
    std::printf("rank=%zu corrupt_tags=%d rejected=%d\n", dist::rank(), int(swapTags), int(rejected));
    return rejected;
}

// Integrals per base footprint detect local errors that a symmetric
// total could hide. Bit comparisons separately cover all higher modes.
template <int n>
auto baseMeans(Moving const& serial) {
    std::array<std::array<double, 2>, n> means{};
    serial.line().visit([&](int l, int i, double, Cell const& u) {
        for (int f = 0; f < 2; ++f) means[i >> l][f] += (l ? 0.5 : 1.) * u[f][0];
    });
    return means;
}

bool moving() {
    Moving run, serial(Line::Placement::serial);
    MovingReference control;
    problems::Scattering<order, 1> source;
    Result result;
    double remapError = 0;
    bool ok = true, rejected = false;
    Budget budget;
    budget.cut = dist::rank() == 0 ? run.line().size() : MovingReference::size - run.line().size();
    result.sample(run.line(), serial.line(), control);
    while (serial.time() < 0.2) {
        double const dt = std::min(0.2 - serial.time(), 0.6 * MovingReference::dx / (2 * order - 1));
        run.step(dt);
        serial.step(dt);
        source.advance(control, dt, chi, chi * MovingReference::dx);
        ++result.steps;
        result.sample(run.line(), serial.line(), control);
        if (serial.cycle() % Moving::interval) continue;
        int const old = serial.gap();
        auto const before = baseMeans<n>(serial);
        ok &= serial.adapt();
        ok &= serial.gap() == control.target();
        bool const retry = serial.gap() != old && !rejected;
        if (retry) {
            std::vector<Cell> saved;
            run.line().visit([&](int, int, double, Cell const& u) { saved.push_back(u); });
            auto const clock = run.time();
            auto const step = run.cycle();
            // Only the receiver of the first migration vetoes.
            rejected = !run.adapt(dist::rank() + 1 == dist::sites());
            ok &= rejected && run.time() == clock && run.cycle() == step &&
                run.gap() == old && !run.traffic().moves && !run.traffic().migrated;
            std::size_t i = 0;
            run.line().visit([&](int, int, double, Cell const& u) { ok &= identical(u, saved.at(i++)); });
            ok &= i == saved.size();
            bool blocked = false;
            try {
                run.step(dt);
            } catch (std::logic_error const&) {
                blocked = true;
            }
            ok &= blocked;
        }
        ok &= run.adapt();
        ok &= run.gap() == serial.gap() && run.cycle() == serial.cycle() && run.time() == serial.time();
        if (dist::sites() == 2 && serial.cycle() == savedStep) Checkpoint::save(run, checkpointPath);
        if (serial.gap() == old) continue;
        auto const after = baseMeans<n>(serial);
        for (int i = 0; i < n; ++i)
            for (int f = 0; f < 2; ++f)
                remapError = std::max(remapError, std::abs(after[i][f] - before[i][f]));
        control.project(serial.gap());
        budget.observe(run, old, retry);
        result.sample(run.line(), serial.line(), control);
    }
    auto const& t = run.traffic();
    auto const& stage = run.line().traffic();
    auto const parallel = dist::sites() == 2;
    auto const exchanges = parallel ? t.moves + 1 : 0;
    auto const decisions = result.steps / Moving::interval + 1;
    ok &= ownerBudget(run.line(), MovingReference::size);
    std::size_t const stages = parallel ? result.steps * Line::RungeKutta::stageCount() : 0;
    ok &= stage.buffers == stages && stage.bytes == stages * 4 * sizeof(double) &&
        stage.exchanges == stages && stage.traces == 2 * stages &&
        stage.reductions == (parallel ? 2 * result.steps + stages : 0);
    ok &= rejected && t.vetoes == 1 && t.moves == 4 && run.gap() == 16 && remapError < 5e-16 &&
        serial.traffic().refined == 32 && serial.traffic().coarsened == 32 &&
        t.refined == budget.refined && t.coarsened == budget.coarsened &&
        t.migrated == budget.migrated && t.bytes == budget.bytes && t.buffers == budget.buffers &&
        t.exchanges == exchanges && t.reductions == (parallel ? 2 * decisions + exchanges : 0) &&
        (!parallel || (stage.mixed && (dist::rank() || t.migrated))) &&
        !result.changed && !result.violations && result.reference < 5e-12 &&
        result.parity < 5e-12 && result.energy < 5e-13 && result.netFlux < 5e-13 && result.angular < 5e-15;
    std::printf("rank=%zu remap_error=%.4g stage_bytes=%zu stage_buffers=%zu\n",
        dist::rank(), remapError, stage.bytes, stage.buffers);
    std::printf("moving sites=%zu rank=%zu steps=%zu gap=%d moves=%zu refined=%zu coarsened=%zu "
        "migrated=%zu veto=%zu bytes=%zu buffers=%zu exchanges=%zu reductions=%zu mixed=%zu "
        "checks=%zu changed=%zu bad=%zu reference=%.4g parity=%.4g energy=%.4g net_flux=%.4g "
        "closure=%.4g ok=%d\n", dist::sites(), dist::rank(), result.steps, run.gap(), t.moves,
        t.refined, t.coarsened, t.migrated, t.vetoes, t.bytes, t.buffers, t.exchanges, t.reductions,
        stage.mixed, result.checked, result.changed, result.violations, result.reference,
        result.parity, result.energy, result.netFlux, result.angular, int(ok));
    std::fflush(stdout);
    return ok;
}

// Three unequal peaks with one front crossing the periodic seam. Keep
// the Gaussian width, background, unit light speed and scattering law.
constexpr int wide = 304;
constexpr char widePath[] = "multiband_wide.h5";
constexpr int multiSaved = 384;
constexpr char multiPath[] = "multiband_m1_two.h5";
template <int width>
using Uniform = HyperSubgrid<double, 1, width, order, ImexTransport<order>, RadiationState>;
using Words = amr::moments::TagWords;
using IOTraffic = amr::moments::CheckpointTraffic;

State asymmetric(double x) {
    auto const pulse = [](double y) { return problems::GaussianPulse::energy(y) - 1.e-4; };
    return State({0., 1.e-4 + pulse(x + 0.445) + 0.65 * pulse(x + 0.09) + 0.35 * pulse(x - 0.23)});
}

// Test-only rescan, including the seam. Check the two neighbor jumps
// from each cell independently of the local/remote face traversal.
Words expectedTags(Moving const& serial, double threshold) {
    int const n = serial.baseWidth();
    struct Row { double energy; int level, tile; };
    std::vector<Row> data(2 * n);
    int size = 0;
    serial.line().visit([&](int l, int i, double, Cell const& u) {
        data[size++] = {u[1][0], l, (i >> l) / 4};
    });
    Words mask((n + 255) / 256);
    for (int j = 0; j < size; ++j) {
        auto const [e, level, tile] = data[j];
        double const left = data[(j + size - 1) % size].energy;
        double const right = data[(j + 1) % size].energy;
        if ((1 + level) * std::max(std::abs(e - left), std::abs(e - right)) >= threshold)
            for (int x = 4 * tile - 4; x < std::min(n, 4 * tile + 4) + 4; ++x) {
                int const t = ((x + n) % n) / 4;
                mask[t / 64] |= std::uint64_t{1} << (t % 64);
            }
    }
    return mask;
}

// Independent physical reference on twice the base width. Integrate both
// fine siblings against the parent basis for the coarse comparisons.
Line::Modes fineModes(auto const& grid, int f, int level, int i) {
    auto const& modes = grid.state()[f];
    if (level) return {modes[0][i], modes[1][i], modes[2][i]};
    Line::Modes value{};
    double const z = std::sqrt(3. / 5);
    for (int k = 0; k < 2; ++k) {
        int const j = 2 * i + k;
        for (double x : {-z, 0., z}) {
            double const t = 0.5 * (x + 2 * k - 1);
            double const y = modes[0][j] + modes[1][j] * x + modes[2][j] * 0.5 * (3 * x * x - 1);
            double const a = y * (x == 0 ? 8. : 5.) / 36;
            value[0] += a;
            value[1] += 3 * a * t;
            value[2] += 2.5 * a * (3 * t * t - 1);
        }
    }
    return value;
}

template <int n>
struct MultibandErrors {
    std::size_t checked = 0, changed = 0, invalid = 0;
    double energy = 0, flux = 0, remap = 0;
    Cell l1{};
    double mapped = 0;
    std::array<double, 2> base{}, adaptive{};

    void compare(Moving const& run, Moving const& serial, Uniform<2 * n> const& fine,
        Uniform<n> const& coarse, Mapped<2 * n, n> const& control) {
        std::array<Cell, 2 * n> reference{};
        int ordinal = 0;
        double total = 0, signedFlux = 0;
        Cell errors{};
        serial.line().visit([&](int l, int i, double h, Cell const& u) {
            reference[i << (1 - l)] = u;
            total += h * u[1][0];
            signedFlux += h * u[0][0];
            for (int f = 0; f < 2; ++f) {
                auto const projected = fineModes(fine, f, l, i);
                for (int m = 0; m < order; ++m) {
                    double const v = control.state()[f][m][ordinal];
                    invalid += !std::isfinite(projected[m]) || !std::isfinite(v);
                    mapped = std::max(mapped, std::abs(u[f][m] - v));
                    errors[f][m] += h * std::abs(u[f][m] - projected[m]);
                }
            }
            ++ordinal;
        });
        // Compare physical means on the same base footprints for all three grids.
        auto const averages = baseMeans<n>(serial);
        for (int f = 0; f < 2; ++f) {
            double fixed = 0, moving = 0;
            for (int j = 0; j < n; ++j) {
                auto const& row = fine.state()[f][0];
                double const mean = 0.5 * (row[2 * j] + row[2 * j + 1]);
                fixed += std::abs(coarse.state()[f][0][j] - mean);
                moving += std::abs(averages[j][f] - mean);
            }
            base[f] = std::max(base[f], fixed / n);
            adaptive[f] = std::max(adaptive[f], moving / n);
        }
        for (int f = 0; f < 2; ++f)
            for (int m = 0; m < order; ++m) l1[f][m] = std::max(l1[f][m], errors[f][m]);
        energy = std::max(energy, std::abs(total - (2 * initialEnergy - 1.e-4)));
        flux = std::max(flux, std::abs(signedFlux));
        run.line().visit([&](int l, int i, double, Cell const& u) {
            ++checked;
            invalid += !cone(u) || pressureError(State({u[0][0], u[1][0]})) > 5e-15;
            changed += !identical(u, reference[i << (1 - l)]);
        });
        invalid += run.cycle() != serial.cycle() || run.time() != serial.time() || run.tileWords() != serial.tileWords();
    }
};

// Test diagnostics exchange only the two observed ends of each owner
// interval. Predict payload sizes separately from the solver's routes.
struct Cuts {
    std::array<int, 4> end{};
    Words mask;
    int level(int i) const { return int((mask[i / 256] >> ((i / 4) % 64)) & 1); }
    int site(int i) const { return int(std::upper_bound(end.begin() + 1, end.end(), i) - end.begin() - 1); }

    bool read(Moving const& run) {
        int const n = run.baseWidth();
        mask = run.tileWords();
        int first = -1, next = -1;
        bool ok = run.line().size() > 0;
        run.line().visit([&](int l, int i, double, Cell const&) {
            int const fine = i << (1 - l);
            if (first < 0) first = next = fine;
            ok &= fine == next && l == level(i >> l);
            next += 2 >> l;
        });
        auto const spans = dist::exchange(std::vector<std::vector<double>>(dist::sites(),
            {double(first), double(next)}));
        for (std::size_t r = 0; r < spans.size(); ++r) {
            ok &= spans[r][0] == 2 * end[r] && spans[r][1] > spans[r][0];
            end[r + 1] = int(spans[r][1]) / 2;
        }
        for (std::size_t r = spans.size(); r < 3; ++r) end[r + 1] = n;
        return ok && end[spans.size()] == n;
    }
};

struct Transfers {
    std::size_t moved = 0, bytes = 0, buffers = 0;
    std::size_t exchanges = 0;
    bool receivedVeto = false;

    void record(Cuts const& a, Cuts const& b, bool retry) {
        exchanges += (1 + retry) * (a.end != b.end);
        unsigned peers = 0;
        auto const me = int(dist::rank());
        for (int i = 0; i < a.end.back(); ++i) {
            int const src = a.site(i), dst = b.site(i);
            if (src == dst) continue;
            if (retry && dst == me) receivedVeto = true;
            if (src != me) continue;
            peers |= 1u << dst;
            int const rows = 1 << std::min(a.level(i), b.level(i));
            bytes += (1 + retry) * rows * 6 * sizeof(double);
            if (a.level(i) == b.level(i)) moved += rows;
        }
        buffers += (1 + retry) * std::popcount(peers);
    }
};

template <int n>
bool multiband(char const* path, double threshold) {
    bool const resumed = dist::sites() == 3;
    bool const parallel = dist::sites() > 1;
    bool ok = true;
    if (parallel) {
        for (int disagree : {0, 1, 2}) {
            bool refused = false;
            try {
                (void)Moving::adaptive(asymmetric, disagree == 0 && dist::rank() ? threshold / 2 : threshold,
                    disagree == 1 && dist::rank() ? Line::Placement::reversed : Line::Placement::natural,
                    disagree == 2 && dist::rank() ? n + 1 : n);
            } catch (std::invalid_argument const&) {
                refused = true;
            }
            ok &= refused;
        }
    }
    IOTraffic io;
    Moving run = resumed ? Checkpoint::load(path, Line::Placement::natural, &io, n) :
        Moving::adaptive(asymmetric, threshold, Line::Placement::natural, n);
    auto serial = Moving::adaptive(asymmetric, threshold, Line::Placement::serial, n);
    Uniform<2 * n> fine(1.);
    Uniform<n> coarse(1.);
    Mapped<2 * n, n> control(asymmetric);
    auto const profile = [](auto const& x) { return asymmetric(x[0]); };
    fine.initialize(profile);
    coarse.initialize(profile);
    problems::Scattering<order, 1> source, fixedSource, mappedSource;
    MultibandErrors<n> errors;
    Cuts cuts;
    ok &= cuts.read(run);
    Transfers sent;
    int const start = resumed ? multiSaved : 0;
    int minSize = 2 * n, maxSize = 0, bands = 0;
    bool asymmetricMesh = false, seam = false, rejected = false, voted = false;
    std::size_t decisions = 0, seamTraces = 0;
    if (!resumed) errors.compare(run, serial, fine, coarse, control);
    while (serial.time() < 0.2) {
        double const dt = std::min(0.2 - serial.time(), 0.6 * (0.5 / n) / (2 * order - 1));
        serial.step(dt);
        source.advance(fine, dt, chi, chi / (2 * n));
        fixedSource.advance(coarse, dt, chi, chi / n);
        mappedSource.advance(control, dt, chi, chi / (2 * n));
        if (serial.cycle() > start) {
            if (parallel && (dist::rank() == 0 || dist::rank() + 1 == dist::sites()) &&
                cuts.level(0) != cuts.level(n - 1)) seamTraces += Line::RungeKutta::stageCount();
            run.step(dt);
            errors.compare(run, serial, fine, coarse, control);
        }
        if (serial.cycle() % Moving::interval) continue;
        auto const previous = serial.tileWords();
        auto const expected = expectedTags(serial, threshold);
        auto const before = baseMeans<n>(serial);
        ok &= serial.adapt();
        ok &= serial.tileWords() == expected;
        if (previous != expected) {
            typename Mapped<2 * n, n>::Starts next{};
            for (int i = 0; i < n; ++i)
                next[i + 1] = next[i] + 1 + int((expected[i / 256] >> ((i / 4) % 64)) & 1);
            control.project(next);
        }
        if (serial.cycle() <= start) {
            if (serial.cycle() == start) errors.compare(run, serial, fine, coarse, control);
            continue;
        }
        bool const changed = previous != expected;
        bool const retry = changed && !rejected && !resumed;
        if (retry) {
            auto const step = run.cycle();
            auto const clock = run.time();
            std::vector<Cell> saved;
            run.line().visit([&](int, int, double, Cell const& u) { saved.push_back(u); });
            rejected = !run.adaptUnless([&](bool received) noexcept {
                voted = !parallel || received;
                return voted;
            });
            ok &= rejected && run.time() == clock && run.cycle() == step &&
                run.tileWords() == previous && run.traffic().moves == 0;
            std::size_t j = 0;
            run.line().visit([&](int, int, double, Cell const& u) { ok &= identical(u, saved.at(j++)); });
            ok &= j == saved.size();
        }
        decisions += 1 + retry;
        ok &= run.adapt();
        ok &= run.tileWords() == expected;
        if (dist::sites() == 2 && run.cycle() == multiSaved) io = Checkpoint::save(run, path);
        if (!changed) continue;
        auto const prior = cuts;
        ok &= cuts.read(run);
        sent.record(prior, cuts, retry);
        auto const after = baseMeans<n>(serial);
        for (int i = 0; i < n; ++i) {
            asymmetricMesh |= cuts.level(i) != cuts.level(n - 1 - i);
            for (int f = 0; f < 2; ++f)
                errors.remap = std::max(errors.remap, std::abs(before[i][f] - after[i][f]));
        }
        seam |= cuts.level(0) || cuts.level(n - 1);
        int groups = 0;
        for (int i = 0; i < n; ++i) groups += cuts.level(i) && !cuts.level((i + n - 1) % n);
        bands = std::max(bands, groups);
        minSize = std::min(minSize, serial.line().size());
        maxSize = std::max(maxSize, serial.line().size());
        errors.compare(run, serial, fine, coarse, control);
    }
    auto const& t = run.traffic();
    auto const& step = run.line().traffic();
    int const cycles = (10 * n + 2) / 3;
    std::size_t const stages = parallel ? (cycles - start) * Line::RungeKutta::stageCount() : 0;
    auto const flags = dist::maximum({double(step.mixed), double(t.migrated),
        double(t.refined), double(t.coarsened)});
    auto const votes = parallel ? t.moves + t.vetoes : 0;
    auto const peers = dist::sites() - 1;
    ok &= run.cycle() == cycles && run.baseWidth() == n && t.moves >= 2 && flags[2] && flags[3] &&
        asymmetricMesh && bands >= 3 && minSize < maxSize &&
        (resumed || (seam && rejected && t.vetoes == 1 && voted == (!parallel || sent.receivedVeto))) &&
        step.mixedSeam == seamTraces &&
        t.tagBytes == (parallel ? decisions * ((n + 255) / 256) * sizeof(std::uint64_t) : 0) &&
        t.migrated == sent.moved && t.bytes == sent.bytes && t.buffers == sent.buffers &&
        t.exchanges == sent.exchanges && t.haloExchanges == (parallel ? decisions : 0) &&
        t.reductions == (parallel ? decisions + votes : 0) &&
        t.haloBytes == (parallel ? 2 * decisions * sizeof(double) : 0) &&
        t.haloBuffers == peers * decisions && step.traces == 2 * stages && step.buffers == peers * stages &&
        step.bytes == 4 * sizeof(double) * stages && (!parallel || (flags[0] && flags[1])) &&
        (!parallel || (io.batches > 4 && io.peakRows == 64)) &&
        !errors.invalid && !errors.changed && errors.energy < 5e-13 && errors.flux < 5e-13 &&
        errors.remap < 5e-16;
    for (int f = 0; f < 2; ++f) ok &= errors.adaptive[f] < errors.base[f];
    for (auto const& field : errors.l1)
        for (auto v : field) ok &= v < 1.e-5;
    ok &= errors.mapped < 5.e-12;
    std::printf("physical rank=%zu mapped=%.5g base_F_E=%.5g/%.5g adaptive_F_E=%.5g/%.5g\n",
        dist::rank(), errors.mapped, errors.base[0], errors.base[1], errors.adaptive[0], errors.adaptive[1]);
    std::printf("multiband width=%d sites=%zu rank=%zu start=%d steps=%d cells=%d..%d bands=%d seam=%d "
        "moves=%zu up=%zu down=%zu migrated=%zu veto=%zu received=%d mixed=%zu mixed_seam=%zu mask_bytes=%zu "
        "remap=%zu/%zu exchanges=%zu tags=%zu/%zu stages=%zu/%zu io=%zu/%zu batches=%zu peak=%zu ok=%d\n",
        n, dist::sites(), dist::rank(), start, run.cycle(), minSize, maxSize, bands, int(seam),
        t.moves, t.refined, t.coarsened, t.migrated, t.vetoes, int(sent.receivedVeto), step.mixed, step.mixedSeam, t.tagBytes,
        t.bytes, t.buffers, t.exchanges, t.haloBytes, t.haloBuffers, step.bytes, step.buffers, io.bytes, io.buffers,
        io.batches, io.peakRows, int(ok));
    auto const& e = errors.l1;
    std::printf("asymmetric rank=%zu checks=%zu changed=%zu bad=%zu energy=%.5g flux=%.5g "
        "remap=%.5g fine_F=%.5g/%.5g/%.5g fine_E=%.5g/%.5g/%.5g\n",
        dist::rank(), errors.checked, errors.changed, errors.invalid, errors.energy, errors.flux,
        errors.remap, e[0][0], e[0][1], e[0][2], e[1][0], e[1][1], e[1][2]);
    std::fflush(stdout);
    return ok;
}

// Cross each word boundary with a single tag, including every possible
// number of cells in the last tile. Check against physical cell offsets.
bool bufferChecks() {
    for (int width : {1, 2, 3, 4, 5, 249, 252, 253, 254, 255, 256, 257, 258, 259, 260,
             304, 508, 512, 513, 1025, 16384}) {
        int const tiles = (width + 3) / 4;
        for (int i = 0; i < tiles; ++i) {
            Words actual((tiles + 63) / 64), expected(actual.size());
            actual[i / 64] = std::uint64_t{1} << (i % 64);
            for (int x = 4 * i - 4; x < std::min(width, 4 * i + 4) + 4; ++x) {
                int const t = ((x % width + width) % width) / 4;
                expected[t / 64] |= std::uint64_t{1} << (t % 64);
            }
            amr::moments::bufferTags(actual, width);
            if (actual != expected) return false;
        }
    }
    return true;
}

// Exercise the mixed seam and then refine the one-cell tail itself.
bool partialTile(int width, bool refineTail) {
    auto const bump = [width, refineTail](double x) {
        double const center = refineTail ? width - 7. : 15.;
        double const z = std::remainder(width * x - center, double(width)) / 2;
        return State({0., 0.1 + 0.5 * std::exp(-0.5 * z * z)});
    };
    constexpr double jump = 0.004;
    auto run = Moving::adaptive(bump, jump, Line::Placement::natural, width);
    auto serial = Moving::adaptive(bump, jump, Line::Placement::serial, width);
    double const dt = 0.6 * (0.5 / width) / (2 * order - 1);
    for (int j = 0; j < Moving::interval; ++j) {
        run.step(dt);
        serial.step(dt);
    }
    auto const expected = expectedTags(serial, jump);
    bool ok = serial.adapt();
    ok &= run.adapt();
    Cuts cuts;
    ok &= cuts.read(run);
    ok &= run.tileWords() == expected && serial.tileWords() == expected &&
        cuts.level(0) == 1 && cuts.level(width - 1) == int(refineTail);
    std::vector<Cell> control(2 * width);
    for (int j = 0; j < 3; ++j) {
        serial.step(dt);
        run.step(dt);
        serial.line().visit([&](int l, int i, double, Cell const& u) { control[i << (1 - l)] = u; });
        run.line().visit([&](int l, int i, double, Cell const& u) {
            ok &= identical(control[i << (1 - l)], u) && cone(u);
        });
    }
    auto const actual = run.line().traffic().mixedSeam;
    bool const edge = !refineTail && dist::sites() > 1 && (!dist::rank() || dist::rank() + 1 == dist::sites());
    ok &= actual == (edge ? 3u * Line::RungeKutta::stageCount() : 0u);
    std::printf("tail width=%d rank=%zu words=%zu levels=%d/%d remote_mixed_seam=%zu ok=%d\n",
        width, dist::rank(), expected.size(), cuts.level(0), cuts.level(width - 1), actual, int(ok));
    return ok;
}

// Restore a valid end state that cannot take another step. Both the
// non-advancing timestamp and the last storable cycle must fail cleanly.
bool clockBoundary(bool lastCycle) {
    constexpr char path[] = "multiband_clock.h5";
    int const cycle = lastCycle ? std::numeric_limits<int>::max() - 1 : multiSaved;
    double const time = lastCycle ? 0.1 : 0x1p60;
    bool failed = false;
    if (!dist::rank()) {
        try {
            std::filesystem::copy_file(widePath, path);
            H5::H5File file(path, H5F_ACC_RDWR);
            auto data = file.openDataSet("gaussian_pulse_m1_dg_tiles_v2");
            auto const& type = H5::PredType::NATIVE_DOUBLE;
            std::array<double, 10> header;
            data.read(header.data(), type);
            header[1] = cycle;
            header[2] = time;
            data.write(header.data(), type);
        } catch (...) {
            failed = true;
        }
    }
    if (dist::maximum({double(failed), 0, 0, 0})[0]) return false;
    auto run = Checkpoint::load(path, Line::Placement::natural, nullptr, wide);
    auto const mask = run.tileWords();
    std::vector<Cell> saved;
    run.line().visit([&](int, int, double, Cell const& u) { saved.push_back(u); });
    bool rejected = false;
    try {
        run.step(run.line().maxStep());
    } catch (std::invalid_argument const&) {
        rejected = true;
    }
    bool ok = rejected && run.time() == time && run.cycle() == cycle &&
        run.tileWords() == mask && !run.line().traffic().traces;
    std::size_t i = 0;
    run.line().visit([&](int, int, double, Cell const& u) { ok &= identical(u, saved.at(i++)); });
    if (!dist::rank()) std::filesystem::remove(path);
    return ok && i == saved.size();
}

// Faults that leave the size of the tile dataset unchanged. Also
// update the complement so only the unused-bit check catches the tail.
bool badWidthOrPadding() {
    auto const refused = [](char const* path, int width) {
        try {
            (void)Checkpoint::load(path, Line::Placement::natural, nullptr, width);
        } catch (std::runtime_error const&) {
            return true;
        }
        return false;
    };
    bool ok = clockBoundary(true);
    ok &= clockBoundary(false);
    ok &= refused(widePath, wide - 1);
    ok &= refused(widePath, dist::rank() ? wide : wide + 4);
    constexpr char bad[] = "multiband_padding.h5";
    bool failed = false;
    if (!dist::rank()) {
        try {
            std::filesystem::copy_file(widePath, bad);
            H5::H5File file(bad, H5F_ACC_RDWR);
            auto data = file.openDataSet("refined_tiles");
            auto space = data.getSpace();
            hsize_t const count[] = {1, 2}, offset[] = {amr::moments::wordCount(wide) - 1, 0};
            space.selectHyperslab(H5S_SELECT_SET, count, offset);
            auto const& type = H5::PredType::NATIVE_UINT64;
            H5::DataSpace row(2, count);
            std::uint64_t pair[2];
            data.read(pair, type, row, space);
            pair[0] |= std::uint64_t{1} << 63;
            pair[1] = ~pair[0];
            data.write(pair, type, row, space);
        } catch (...) {
            failed = true;
        }
    }
    if (dist::maximum({double(failed), 0, 0, 0})[0]) return false;
    ok &= refused(bad, wide);
    if (!dist::rank()) std::filesystem::remove(bad);
    std::printf("width_and_padding rank=%zu ok=%d\n", dist::rank(), int(ok));
    return ok;
}

}    // namespace

bool checkMomentOwners() {
    bool ok = bufferChecks();
    for (int width : {257, 513})
        for (bool refine : {false, true}) ok &= partialTile(width, refine);
    if (dist::sites() == 3) {
        ok &= multiband<n>(multiPath, 0.008);
        ok &= multiband<wide>(widePath, 0.006);
        return ok;
    }
    bool const pressure = angular();
    bool const rejected = rejection();
    ok &= pressure && rejected;
    std::printf("rank=%zu angular=%d rejection=%d\n", dist::rank(), int(pressure), int(rejected));
    ok &= run<false>(false);
    ok &= run<true>(false);
    if (dist::sites() == 2) ok &= run<true>(true);
    ok &= moving();
    ok &= multiband<n>(multiPath, 0.008);
    ok &= multiband<wide>(widePath, 0.006);
    if (dist::sites() == 2) {
        bool mismatch = false;
        try {
            (void)Checkpoint::load(checkpointPath,
                dist::rank() ? Line::Placement::natural : Line::Placement::reversed);
        } catch (std::runtime_error const&) {
            mismatch = true;
        }
        ok &= mismatch;
        ok &= badWidthOrPadding();
        ok &= corruptCheckpoint(checkpointPath);
        ok &= corruptCheckpoint(multiPath);
        ok &= corruptCheckpoint(multiPath, true);
        ok &= restart(false);
    }
    return ok;
}

HPX_PLAIN_ACTION(checkMomentOwners, checkMomentOwnersAction);

int main(int argc, char** argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    hpx::program_options::options_description options("M1 Gaussian owner pilot");
    options.add_options()("sites", hpx::program_options::value<int>()->default_value(1),
        "Expected number of HPX localities");
    options.add_options()("from-two", "Reload the two-locality checkpoint on one locality");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map& vm) {
        auto const sites = dist::sites();
        bool ok = sites <= 3 && int(sites) == vm["sites"].as<int>();
        if (ok && vm.count("from-two")) {
            ok = sites == 1 && restart(true);
            if (ok) std::filesystem::remove(checkpointPath);
        } else if (ok) {
            std::vector<hpx::future<bool>> results;
            for (auto const& peer : hpx::find_remote_localities())
                results.push_back(hpx::async<checkMomentOwnersAction>(peer));
            ok = checkMomentOwners();
            for (auto& result : results) ok &= result.get();
        }
        hpx::finalize();
        return ok ? 0 : 1;
    }, argc, argv, params);
}
