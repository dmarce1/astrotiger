#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <H5Cpp.h>
#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_moment_checkpoint.hpp"
#include "hyper_subgrid.hpp"

namespace {

using Line = amr::moments::PulseLine;
using State = Line::State;
namespace dist = amr::distributed;
constexpr int n = Line::width, order = Line::kModeCount;
constexpr double chi = kGaussianOpacities.chi;
// The first omitted image is below a background ulp.
double const initialEnergy = 1.e-4 + 0.05 * std::sqrt(2 * std::numbers::pi);
static_assert(n % 4 == 0 && chi / n <= 1);

// A separate serial control. Map the central refined half to a uniform
// computational line of fine-width cells. The outer cells are twice as
// wide physically. Scale only their transport residual by the inverse
// Jacobian, before Scattering adds its local implicit increment. All HLL
// faces are optically thin here, so the flux itself needs no correction.
template <bool refined>
struct Reference : HyperSubgrid<double, 1, refined ? 3 * n / 2 : n, order,
                       ImexTransport<order>, RadiationState> {
    static constexpr int size = refined ? 3 * n / 2 : n;
    static constexpr double dx = refined ? 0.5 / n : 1. / n;
    using Base = HyperSubgrid<double, 1, size, order, ImexTransport<order>, RadiationState>;

    Reference() : Base(size * dx) {
        this->initialize([](auto const& x) {
            double y = x[0];
            if constexpr (refined) {
                if (y < 0.125) y *= 2;
                else if (y < 0.625) y += 0.125;
                else y = 1 - 2 * (0.75 - y);
            }
            return State({0., problems::GaussianPulse::energy(y)});
        });
    }

    auto& stageDerivativeWithScaling(double dt, int s, auto const& onScale, double depth) {
        auto& delta = Base::stageDerivativeWithScaling(dt, s, onScale, depth);
        if constexpr (refined) {
            for (auto& field : delta)
                for (auto& row : field)
                    for (int i = 0; i < n / 4; ++i) {
                        row[i] *= 0.5;
                        row[size - 1 - i] *= 0.5;
                    }
        }
        return delta;
    }

    static int index(int level, int cell) {
        if (!refined) return cell;
        if (level == 1) return cell - n / 4;
        return cell < n / 4 ? cell : cell + n / 2;
    }
};

Line::Layout layout(bool refined) {
    if (!refined) return {{0, {0, n / 2}}, {0, {n / 2, n}}};
    return {{0, {0, n / 4}}, {1, {n / 2, 3 * n / 2}}, {0, {3 * n / 4, n}}};
}

using Cell = std::array<Line::Modes, State::kFields>;

// In the slab Pxx/E=(3+4f^2)/(5+2 sqrt(4-3f^2)), f=F/E. Compare to
// this form independently of RadiationState::flux's boosted velocity.
double pressureError(State const& u) {
    double const f = u[0] / u[1];
    double const factor = (3 + 4 * f * f) / (5 + 2 * std::sqrt(4 - 3 * f * f));
    auto const flux = u.flux(0);
    if (!(flux[1] == u[0] && std::isfinite(flux[0]))) return 1.;
    return std::abs(flux[0] - factor * u[1]);
}

bool angular() {
    for (double f : {-1., -0.8, -0.2, 0., 0.2, 0.8, 1.}) {
        State const u({f, 1.}), v({0.35, 0.7});
        State const reflectedU({-f, 1.}), reflectedV({-0.35, 0.7});
        auto const a = solveRiemannProblem(u, v, 0);
        auto const b = solveRiemannProblem(reflectedV, reflectedU, 0);
        if (!(pressureError(u) < 2e-15 && std::abs(a[0] - b[0]) < 2e-15 &&
                std::abs(a[1] + b[1]) < 2e-15)) return false;
    }
    return true;
}

// The minima of these three quadratics test the full polynomial, without
// reusing the solver's Bernstein control test or its Lobatto samples.
bool cone(Cell const& u) {
    static_assert(order == 3);
    for (int sign : {-1, 0, 1}) {
        auto const mode = [&](int m) { return u[1][m] + sign * u[0][m]; };
        double const a = mode(0), b = mode(1), c = mode(2);
        double const x = c > 0 ? std::clamp(-b / (3 * c), -1., 1.) : (b > 0 ? -1. : 1.);
        double const y = a + b * x + 0.5 * c * (3 * x * x - 1);
        if (!std::isfinite(y) || !(sign ? y >= 0 : y > 0)) return false;
    }
    return true;
}

bool identical(Cell const& a, Cell const& b) {
    for (int f = 0; f < State::kFields; ++f)
        for (int m = 0; m < order; ++m)
            if (std::bit_cast<std::uint64_t>(a[f][m]) != std::bit_cast<std::uint64_t>(b[f][m]))
                return false;
    return true;
}

bool rejection() {
    Line line(layout(true));
    line.initialize();
    std::vector<Cell> saved;
    line.visit([&](int, int, double, Cell const& u) { saved.push_back(u); });
    bool badInitial = false, badStep = false;
    try {
        // Only the owner of the last patch sees the invalid samples.
        line.initialize([](double x) { return State({0., x > 0.875 ? -1. : 2.}); });
    } catch (std::invalid_argument const&) {
        badInitial = true;
    }
    try {
        line.step(dist::sites() == 1 ? 0. : line.maxStep() / (1 + dist::rank()));
    } catch (std::invalid_argument const&) {
        badStep = true;
    }
    bool ok = badInitial && badStep && !line.traffic().bytes;
    std::size_t i = 0;
    line.visit([&](int, int, double, Cell const& u) { ok &= identical(u, saved.at(i++)); });
    line.step(line.maxStep());
    return ok && i == saved.size();
}

struct Result {
    std::size_t steps = 0;
    double reference = 0, parity = 0, energy = 0, angular = 0, netFlux = 0;
    std::size_t violations = 0, changed = 0, checked = 0;

    template <class Ref>
    void sample(Line const& line, Line const& serial, Ref const& control) {
        std::array<Cell, Ref::size> cells;
        double total = 0, signedFlux = 0;
        serial.visit([&](int l, int i, double h, Cell const& u) {
            cells[control.index(l, i)] = u;
            total += h * u[1][0];
            signedFlux += h * u[0][0];
        });
        energy = std::max(energy, std::abs(total - initialEnergy));
        netFlux = std::max(netFlux, std::abs(signedFlux));
        line.visit([&](int l, int i, double, Cell const& u) {
            int const j = control.index(l, i);
            ++checked;
            changed += !identical(u, cells[j]);
            violations += !cone(u);
            angular = std::max(angular, pressureError(State({u[0][0], u[1][0]})));
            for (int f = 0; f < State::kFields; ++f) {
                for (int m = 0; m < order; ++m) {
                    double const v = u[f][m];
                    double const expected = control.state()[f][m][j];
                    violations += !std::isfinite(expected) || !std::isfinite(v);
                    reference = std::max(reference, std::abs(v - expected));
                    double const mirror = cells[Ref::size - 1 - j][f][m];
                    // Reflected odd Legendre modes change sign, as does F_x.
                    double const sign = (m % 2 == 0) == (f == 1) ? 1. : -1.;
                    parity = std::max(parity, std::abs(v - sign * mirror));
                }
            }
        });
    }
};

// Independently total the actual owner fields at the final time. These
// three scalars per worker are test diagnostics, outside the step counters.
bool ownerBudget(Line const& line, int expectedCells) {
    std::vector<std::vector<double>> send(dist::sites());
    send[0] = {double(line.size()), 0., 0.};
    line.visit([&](int, int, double dx, Cell const& u) {
        send[0][1] += dx * u[1][0];
        send[0][2] += dx * u[0][0];
    });
    auto const received = dist::exchange(std::move(send));
    if (dist::rank() != 0) return true;
    double count = 0, energy = 0, flux = 0;
    for (auto const& row : received) {
        count += row.at(0);
        energy += row.at(1);
        flux += row.at(2);
    }
    std::printf("owner_cells=%.0f energy_error=%.4g signed_flux=%.4g\n",
        count, energy - initialEnergy, flux);
    return count == expectedCells && std::abs(energy - initialEnergy) < 5e-13 &&
        std::abs(flux) < 5e-13;
}

template <bool refined>
bool run(bool reversed) {
    using Ref = Reference<refined>;
    auto const patches = layout(refined);
    Line line(patches, reversed ? Line::Placement::reversed : Line::Placement::natural);
    Line serial(patches, Line::Placement::serial);
    Ref control;
    problems::Scattering<order, 1> source;
    Result result;
    line.initialize();
    serial.initialize();
    result.sample(line, serial, control);
    double t = 0;
    constexpr double end = 0.2;
    while (t < end) {
        double const dt = std::min(end - t, 0.6 * Ref::dx / (2 * order - 1));
        line.step(dt);
        serial.step(dt);
        source.advance(control, dt, chi, chi * Ref::dx);
        t += dt;
        ++result.steps;
        result.sample(line, serial, control);
    }
    auto const& traffic = line.traffic();
    auto const stages = result.steps * Line::RungeKutta::stageCount();
    // Two cuts between owners: the periodic seam and one internal
    // interface. For the mixed mesh only the latter is coarse/fine.
    auto const packets = dist::sites() == 2 ? stages : 0;
    auto const reductions = dist::sites() == 2 ? 2 * result.steps + stages : 0;
    bool const ok = ownerBudget(line, Ref::size) && line.size() > 0 && result.checked == (result.steps + 1) * line.size() &&
        !result.changed && !result.violations && result.reference < 5e-12 &&
        result.parity < 5e-12 && result.energy < 5e-13 && result.netFlux < 5e-13 &&
        result.angular < 5e-15 && traffic.buffers == packets && traffic.traces == 2 * packets &&
        traffic.mixed == (refined ? packets : 0) && traffic.bytes == 4 * sizeof(double) * packets &&
        traffic.exchanges == packets && traffic.reductions == reductions;
    std::printf("sites=%zu rank=%zu refined=%d reversed=%d cells=%d steps=%zu checks=%zu "
        "changed=%zu bad=%zu control=%.4g parity=%.4g energy=%.4g net_flux=%.4g "
        "closure=%.4g traces=%zu remote_cf=%zu bytes=%zu buffers=%zu exchanges=%zu "
        "reductions=%zu ok=%d\n", dist::sites(), dist::rank(), int(refined), int(reversed),
        line.size(), result.steps, result.checked, result.changed, result.violations,
        result.reference, result.parity, result.energy, result.netFlux, result.angular,
        traffic.traces, traffic.mixed, traffic.bytes, traffic.buffers, traffic.exchanges,
        traffic.reductions, int(ok));
    std::fflush(stdout);
    return ok;
}

// A second physical transport calculation, independent of PulseLine's
// geometry, ownership, transfer matrices and stage residuals. The two
// bands always cover 64 base cells, so one HyperSubgrid suffices.
struct MovingReference : HyperSubgrid<double, 1, 5 * n / 4, order, ImexTransport<order>, RadiationState> {
    static constexpr int size = 5 * n / 4;
    static constexpr double dx = 0.5 / n;
    using Base = HyperSubgrid<double, 1, size, order, ImexTransport<order>, RadiationState>;
    using Starts = std::array<int, n + 1>;
    static Starts offsets(int gap) {
        Starts row{};
        for (int i = 0; i < n; ++i) {
            int const r = i < n / 2 ? n / 2 - 1 - i : i - n / 2;
            row[i + 1] = row[i] + 1 + (r >= gap && r < gap + n / 8);
        }
        return row;
    }
    Starts row = offsets(0);

    MovingReference() : Base(size * dx) {
        this->initialize([](auto const& x) {
            double const y = x[0];
            double const physical = y < 3. / 16 ? 2 * y :
                (y < 7. / 16 ? y + 3. / 16 : 1 - 2 * (5. / 8 - y));
            return Line::State({0., problems::GaussianPulse::energy(physical)});
        });
    }

    int index(int level, int i) const {
        int const base = i >> level;
        if (row[base + 1] - row[base] != (1 << level))
            throw std::logic_error("Wrong physical M1 leaf");
        return row[base] + (level && (i & 1));
    }

    auto& stageDerivativeWithScaling(double dt, int s, auto const& onScale, double depth) {
        auto& delta = Base::stageDerivativeWithScaling(dt, s, onScale, depth);
        for (int i = 0; i < n; ++i)
            if (row[i + 1] - row[i] == 1)
                for (auto& field : delta)
                    for (auto& mode : field) mode[row[i]] *= 0.5;
        return delta;
    }

    int target() const {
        int peak = 0;
        double largest = 0;
        for (int i = n / 2; i < n; ++i) {
            double sum = 0;
            for (int j = row[i]; j < row[i + 1]; ++j) sum += this->state()[0][0][j];
            double const value = std::abs(sum / (row[i + 1] - row[i]));
            if (value >= largest) {
                largest = value;
                peak = i;
            }
        }
        return std::clamp(int(std::round((peak - n / 2) / 4.)) * 4 - n / 16, 0, 3 * n / 8);
    }

    // Integrate each degree-four product on the physical intersection
    // with three Gauss points. Normalize by the receiving Legendre mass.
    void project(int gap) {
        auto const next = offsets(gap);
        auto const old = this->state();
        this->beginStep();
        auto& out = this->prepareStage(0);
        long double const z = std::sqrt(3.L / 5);
        auto const basis = [](long double x) { return std::array{1.L, x, (3 * x * x - 1) / 2}; };
        for (int i = 0; i < n; ++i) {
            int const a = row[i + 1] - row[i], b = next[i + 1] - next[i];
            for (int f = 0; f < Line::State::kFields; ++f) {
                for (int j = 0; j < b; ++j) {
                    if (a == b) {
                        for (int m = 0; m < order; ++m)
                            out[f][m][next[i] + j] = old[f][m][row[i] + j];
                        continue;
                    }
                    std::array<long double, order> integral{};
                    for (int k = 0; k < a; ++k) {
                        for (auto x : {-z, 0.L, z}) {
                            auto const src = basis(a == 1 ? (x + 2 * j - 1) / 2 : x);
                            auto const dst = basis(b == 1 ? (x + 2 * k - 1) / 2 : x);
                            long double u = 0;
                            for (int m = 0; m < order; ++m) u += src[m] * old[f][m][row[i] + k];
                            long double const weight = (x == 0 ? 8.L : 5.L) / (18 * a);
                            for (int m = 0; m < order; ++m) integral[m] += weight * u * dst[m];
                        }
                    }
                    for (int m = 0; m < order; ++m)
                        out[f][m][next[i] + j] = double((2 * m + 1) * integral[m]);
                }
            }
        }
        row = next;
    }
};

using Moving = amr::moments::MovingPulse;

// Rebuild the expected sender budgets from the observed cut positions,
// without walking solver patches. The initial natural cut moves through
// fine cells that remain fine. A reversed restart must not count as a move.
struct Budget {
    std::size_t refined = 0, coarsened = 0, migrated = 0, bytes = 0, buffers = 0;
    int cut = 0;
    bool reversed = false;

    void observe(Moving const& run, int before, bool retried) {
        bool const left = (dist::rank() == 0) != reversed;
        int const next = left ? run.line().size() : MovingReference::size - run.line().size();
        auto const a = MovingReference::offsets(before), b = MovingReference::offsets(run.gap());
        std::size_t rows = 0;
        for (int i = 0; i < n; ++i) {
            if ((a[i] < cut) != left) continue;
            int const from = a[i + 1] - a[i], to = b[i + 1] - b[i];
            refined += from < to;
            coarsened += from > to;
            if ((b[i] < next) != left) {
                rows += std::min(from, to);
                if (from == to) migrated += from;
            }
        }
        bytes += rows * 6 * sizeof(double) * (1 + retried);
        buffers += (rows > 0) * (1 + retried);
        cut = next;
    }
};

using Checkpoint = amr::moments::PulseCheckpoint;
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
bool corruptTail() {
    constexpr char bad[] = "moving_m1_bad.h5";
    bool failed = false;
    if (!dist::rank()) {
        try {
            std::filesystem::copy_file(checkpointPath, bad);
            H5::H5File file(bad, H5F_ACC_RDWR);
            auto data = file.openDataSet("modes");
            auto space = data.getSpace();
            hsize_t const count[] = {1, 1}, offset[] = {MovingReference::size - 1, order};
            space.selectHyperslab(H5S_SELECT_SET, count, offset);
            double const invalid = -1.;
            data.write(&invalid, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, count), space);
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
    std::printf("rank=%zu corrupt_tail_rejected=%d\n", dist::rank(), int(rejected));
    return rejected;
}

// Integrals per base footprint detect local errors that a symmetric
// total could hide. Bit comparisons separately cover all higher modes.
auto baseMeans(Moving const& serial) {
    std::array<std::array<double, 2>, n> means{};
    serial.line().visit([&](int l, int i, double h, Cell const& u) {
        for (int f = 0; f < 2; ++f) means[i >> l][f] += (n * h) * u[f][0];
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
        auto const before = baseMeans(serial);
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
        auto const after = baseMeans(serial);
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

}    // namespace

bool checkMomentOwners() {
    bool const pressure = angular();
    bool const rejected = rejection();
    bool ok = pressure && rejected;
    std::printf("rank=%zu angular=%d rejection=%d\n", dist::rank(), int(pressure), int(rejected));
    ok &= run<false>(false);
    ok &= run<true>(false);
    if (dist::sites() == 2) ok &= run<true>(true);
    ok &= moving();
    if (dist::sites() == 2) {
        bool mismatch = false;
        try {
            (void)Checkpoint::load(checkpointPath,
                dist::rank() ? Line::Placement::natural : Line::Placement::reversed);
        } catch (std::runtime_error const&) {
            mismatch = true;
        }
        ok &= mismatch;
        ok &= corruptTail();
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
        bool ok = sites <= 2 && int(sites) == vm["sites"].as<int>();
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
