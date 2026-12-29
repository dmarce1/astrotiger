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
#include <utility>
#include <vector>

#include <H5Cpp.h>
#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_moment_diffusion.hpp"
#include "amr_moment_diffusion_checkpoint.hpp"
#include "hyper_subgrid.hpp"

namespace {
using Cube = amr::moments::DiffusionCube;
using Row = Cube::Row;
using Point = Cube::Point;
namespace dist = amr::distributed;
constexpr double end = 0.05;
constexpr int n = Cube::base, order = Cube::kModeCount;
constexpr double wave = problems::diffusion::kWave;

// Compare to the original directional expression including the extreme
// magnitudes that need an exact power-of-two change of scale.
bool fluxCheck() {
    for (double e : {0x1p-1030, 0x1p-509, 0x1p-508, 1., 0x1p508, 0x1p509, 0x1p1014}) {
        for (auto const& u : {Cube::State({0., -0., 0., e}), Cube::State({e, 0., 0., e}),
                 Cube::State({-.25 * e, .5 * e, .125 * e, e})}) {
            auto const terms = u.fluxTerms();
            double const scale = Cube::State::squareScale(e);
            double norm = 0;
            for (int f = 0; f < 3; ++f) norm += sqr(scale * u[f]);
            double const s = std::sqrt(4 - 3 * (norm / sqr(scale * e)));
            for (int d = 0; d < 3; ++d) {
                auto const flux = u.fluxWithTerms(d, terms);
                double const beta = 3 * (scale * u[d]) / ((2 + s) * (scale * e));
                Cube::State reference({beta * u[0], beta * u[1], beta * u[2], u[d]});
                reference[d] += (s - 1) * e / 3;
                for (int f = 0; f < 4; ++f)
                    if (!std::isfinite(flux[f]) ||
                        std::bit_cast<std::uint64_t>(flux[f]) != std::bit_cast<std::uint64_t>(reference[f]))
                        return false;
            }
        }
    }
    return true;
}

bool baseline() {
    HyperSubgrid<double, 3, n, order, ImexTransport<order>, RadiationState> grid;
    problems::diffusion::initialize(grid, n * 1.e4);
    problems::Scattering<order, 3> scatter;
    auto run = Cube::start(n, -1);
    double error = 0;
    bool valid = true;
    constexpr double dtMax = 0.8 / (std::numbers::sqrt3 * n * (2 * order - 1));
    for (;;) {
        run.visit([&](int, Point const& x, Row const& row) {
            int const j = int(amr::Region<3>(n).flatten(x));
            for (int f = 0; f < 4; ++f)
                for (int m = 0; m < 10; ++m) {
                    auto const diff = std::abs(row[f][m] - grid.state()[f][m][j]);
                    valid &= std::isfinite(diff);
                    error = std::max(error, diff);
                }
        });
        if (run.time() >= end) break;
        double const dt = std::min(end - run.time(), dtMax);
        scatter.advance(grid, dt, n * 1.e4, 1.e4);
        run.step(dt);
    }
    std::printf("baseline steps=%d full=%.9g\n", run.cycle(), error);
    return valid && run.cycle() == 9 && error < 5.e-12;
}

// Cell-mean projection, matching the thick diffusion benchmark. Compare
// only between times on the same mesh to avoid counting the remap itself.
struct Wave {
    long double cosine = 0, energy = 0;
    std::array<long double, 3> sine{};

    explicit Wave(Cube const& run) {
        run.visit([&](int l, Point const& x, Row const& u) {
            long double const h = 1.L / (run.width() << l);
            long double const phi = wave * (x[0] + x[1] + x[2] + 1.5L) * h;
            energy += h * h * h * u[3][0];
            cosine += h * h * h * (u[3][0] - 1.) * std::cos(phi);
            for (int d = 0; d < 3; ++d) sine[d] += h * h * h * u[d][0] * std::sin(phi);
        });
    }

    double decay(Wave const& before, double dt) const {
        return double(-Cube::chi * std::log(cosine / before.cosine) / (wave * wave * dt));
    }

    double fluxError() const {
        double error = 0;
        for (auto f : sine)
            error = std::max(error, std::abs(double(3 * Cube::chi * f / (wave * cosine)) - 1));
        return error;
    }
};

// Independent tensor Gauss integration of the reconstructed field.
// Include the xy, xz and yz modes. Compare flux after multiplying by
// 3 chi / k so that the energy and flux errors have the same scale.
std::array<double, 4> fieldError(Cube const& run) {
    constexpr double x[] = {-0.9324695142031521, -0.6612093864662645, -0.2386191860831969,
        0.2386191860831969, 0.6612093864662645, 0.9324695142031521};
    constexpr double w[] = {0.1713244923791703, 0.3607615730481386, 0.4679139345726910,
        0.4679139345726910, 0.3607615730481386, 0.1713244923791703};
    std::array<long double, 4> sum{};
    double const amplitude = 0.1 * std::exp(-wave * wave * run.time() / Cube::chi);
    auto const p2 = [](double a) { return 0.5 * (3 * a * a - 1); };
    run.visit([&](int l, Point const& p, Row const& u) {
        double const h = 1. / (run.width() << l);
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j)
                for (int k = 0; k < 6; ++k) {
                    double const a = x[i], b = x[j], c = x[k];
                    double const phi = wave * h * (p[0] + p[1] + p[2] + 1.5 + 0.5 * (a + b + c));
                    double const weight = h * h * h * w[i] * w[j] * w[k] / 8;
                    double const basis[] = {1, c, b, a, p2(c), b * c, p2(b), a * c, a * b, p2(a)};
                    double const energy = 1 + amplitude * std::cos(phi), flux = amplitude * std::sin(phi);
                    for (int f = 0; f < 4; ++f) {
                        double value = 0;
                        for (int m = 0; m < 10; ++m) value += u[f][m] * basis[m];
                        double const diff = f == 3 ? value - energy : (3 * Cube::chi / wave) * value - flux;
                        sum[f] += weight * diff * diff;
                    }
                }
    });
    std::array<double, 4> errors;
    for (int f = 0; f < 4; ++f) errors[f] = double(std::sqrt(sum[f]));
    return errors;
}

bool study() {
    std::array<double, 4> previous;
    previous.fill(1.);
    bool ok = true;
    for (int width : {8, 12, 16}) {
        auto grid = Cube::start(width, -1);
        Wave const initial(grid);
        grid.step(grid.maxStep());
        Wave const first(grid);
        auto const startup = first.decay(initial, grid.time());
        double const from = grid.time();
        while (grid.time() < end) grid.step(std::min(grid.maxStep(), end - grid.time()));
        Wave const last(grid);
        double const relaxed = last.decay(first, end - from);
        auto const error = fieldError(grid);
        for (int f = 0; f < 4; ++f) ok &= error[f] < previous[f];
        previous = error;
        double const tolerance = width == n ? 0.0005 : 0.01;
        ok &= std::abs(startup - 1) < tolerance && std::abs(relaxed - 1) < tolerance &&
            last.fluxError() < tolerance && std::abs(last.energy - 1) < 5.e-13;
        std::printf("uniform n=%d steps=%d first=%.9g decay=%.9g flux_err=%.9g "
            "L2_E=%.9g scaled_F=%.9g/%.9g/%.9g ok=%d\n", width, grid.cycle(), startup,
            relaxed, last.fluxError(), error[3], error[0], error[1], error[2], int(ok));
    }
    return ok;
}

bool same(Row const& a, Row const& b) {
    for (int f = 0; f < 4; ++f)
        for (int m = 0; m < 10; ++m)
            if (std::bit_cast<std::uint64_t>(a[f][m]) != std::bit_cast<std::uint64_t>(b[f][m])) return false;
    return true;
}

auto snapshot(Cube const& run) {
    std::vector<Row> result;
    result.reserve(run.cells());
    run.visit([&](int, Point const&, Row const& u) { result.push_back(u); });
    return result;
}

bool unchanged(Cube const& run, std::vector<Row> const& expected) {
    std::size_t i = 0;
    bool ok = true;
    run.visit([&](int, Point const&, Row const& u) { ok &= same(u, expected.at(i++)); });
    return ok && i == expected.size();
}

// Compare against all serial coefficients on our physical interval(s).
bool compare(Cube const& run, Cube const& serial, std::size_t& checked) {
    auto const local = snapshot(run);
    std::size_t i = 0;
    bool ok = run.time() == serial.time() && run.cycle() == serial.cycle() && run.focus() == serial.focus();
    serial.visit([&](int l, Point x, Row const& u) {
        for (int& d : x) d /= Cube::block << l;
        auto const p = amr::Region<3>(n / Cube::block).flatten(x);
        if (run.owners()[p] == dist::rank()) ok &= same(local.at(i++), u);
    });
    checked += i;
    return ok && i == local.size();
}

auto means(Cube const& serial) {
    std::vector<std::array<double, 4>> values(n * n * n);
    serial.visit([&](int l, Point x, Row const& u) {
        if (l) for (int& d : x) d /= 2;
        auto& row = values[amr::Region<3>(n).flatten(x)];
        for (int f = 0; f < 4; ++f) row[f] += l ? u[f][0] / 8 : u[f][0];
    });
    return values;
}

// Independently count patch planes, moved parent footprints and peer batches.
struct Budget {
    std::size_t traces = 0, buffers = 0, mixed = 0, moved = 0, remap = 0, peers = 0;

    void step(Cube const& run) {
        auto const blocks = amr::Region<3>(n / 4);
        unsigned dest = 0;
        forEach(blocks, [&](Point const& x) {
            int const p = int(blocks.flatten(x));
            if (run.owners()[p] != dist::rank()) return;
            for (int axis = 0; axis < 3; ++axis)
                for (int sign : {-1, 1}) {
                    auto y = x;
                    y[axis] = (y[axis] + sign + n / 4) % (n / 4);
                    int const q = int(blocks.flatten(y));
                    auto const r = run.owners()[q];
                    if (r == dist::rank()) continue;
                    dest |= 1u << r;
                    traces += 4 * (p == run.focus() ? 64 : 16) * 6 * 4 * sizeof(double);
                    if (p == run.focus() || q == run.focus()) mixed += 4 * 64;
                }
        });
        buffers += 4 * std::popcount(dest);
    }

    void move(Cube const& run, int fine, std::vector<std::size_t> const& old, bool retry) {
        unsigned dest = 0;
        for (int p = 0; p < run.patches(); ++p) {
            if (old[p] != dist::rank() || run.owners()[p] == dist::rank()) continue;
            dest |= 1u << run.owners()[p];
            remap += (1 + retry) * 64 * 40 * sizeof(double);
            if (p != fine && p != run.focus()) moved += 64;
        }
        peers += (1 + retry) * std::popcount(dest);
    }
};

constexpr char path[] = "thick_m1.h5";
using Checkpoint = amr::moments::DiffusionCheckpoint;

bool rejections(Cube& run) {
    auto const old = snapshot(run);
    auto const time = run.time();
    auto const cycle = run.cycle();
    auto const stages = run.traffic().stages;
    bool ok = true;
    for (int i : {0, 1, 2, 3, 4}) {
        bool rejected = false;
        try {
            if (i == 0) run.step(2 * run.maxStep());
            if (i == 1) run.step(run.maxStep(), dist::rank() ? 1. : 2.);
            if (i == 2) run.step(dist::rank() ? run.maxStep() : 0.);
            if (i == 3) run.move(dist::rank() ? 1 : (dist::sites() > 1 ? 2 : -1));
            if (i == 4) run.step(dist::rank() ? 0.5 * run.maxStep() :
                (dist::sites() > 1 ? run.maxStep() : -1.));
        } catch (std::invalid_argument const&) {
            rejected = true;
        }
        ok &= rejected && unchanged(run, old) && run.time() == time && run.cycle() == cycle &&
            run.traffic().stages == stages;
    }
    return ok;
}

// On each owner independently reproduce the checkpoint batching from the
// patch sizes. Traffic counts only numeric rows sent between localities.
bool ioBudget(Cube const& run, bool writing) {
    std::size_t bytes = 0, buffers = 0;
    int batch = 0;
    unsigned dest = 0;
    for (int p = 0; p < run.patches(); ++p) {
        int const rows = p == run.focus() ? 512 : 64;
        if (rows + batch > 512) {
            buffers += std::popcount(dest);
            batch = 0;
            dest = 0;
        }
        batch += rows;
        auto const rank = run.owners()[p];
        if (!rank || dist::rank() != (writing ? rank : 0)) continue;
        dest |= 1u << (writing ? 0 : rank);
        bytes += rows * 40 * sizeof(double);
    }
    buffers += std::popcount(dest);
    auto const& t = run.traffic().checkpoint;
    return bytes == t.bytes && buffers == t.buffers;
}

bool checkpointChecks(Cube const& run) {
    auto const refused = [](char const* file, int width) {
        try {
            (void)Checkpoint::load(file, width);
        } catch (std::runtime_error const&) {
            return true;
        }
        return false;
    };
    bool ok = ioBudget(run, true);
    ok &= refused(path, n - 4);
    ok &= refused(path, dist::rank() ? n : n - 4);
    constexpr char copy[] = "thick_bad.h5";
    for (int fault : {0, 1}) {
        bool failed = false;
        if (!dist::rank()) {
            try {
                std::filesystem::copy_file(path, copy, std::filesystem::copy_options::overwrite_existing);
                H5::H5File file(copy, H5F_ACC_RDWR);
                auto const& type = H5::PredType::NATIVE_DOUBLE;
                if (!fault) {
                    // Same number of mode rows, different refined patch.
                    auto data = file.openDataSet("m1_diffusion_cube_v1");
                    std::array<double, 10> values;
                    data.read(values.data(), type);
                    values[1] = 0;
                    data.write(values.data(), type);
                } else {
                    // Negative energy on a remote owner in the final batch.
                    auto data = file.openDataSet("modes");
                    auto space = data.getSpace();
                    hsize_t const offset[] = {n * n * n + 447, 30}, size[] = {1, 1};
                    space.selectHyperslab(H5S_SELECT_SET, size, offset);
                    double const bad = -1.;
                    data.write(&bad, type, H5::DataSpace(2, size), space);
                }
            } catch (...) {
                failed = true;
            }
        }
        if (dist::maximum({double(failed), 0, 0, 0})[0]) return false;
        ok &= refused(copy, n);
    }
    if (!dist::rank()) std::filesystem::remove(copy);
    return ok;
}

// Product Gauss averages of exp(i k x) on the first quarter-period.
// The omitted uniform cells cancel analytically in the global mean.
// Direct sampling of only one refined corner changes the initial energy.
long double samplingBias() {
    auto const integral = [](int width) {
        long double const k = 2 * std::numbers::pi_v<long double>;
        long double const a = (4 + 5 * std::cos(k * std::sqrt(0.6L) / (2 * width))) / 9;
        long double real = 0, imag = 0;
        for (int i = 0; i < width / 4; ++i) {
            long double const angle = k * (i + 0.5L) / width;
            real += std::cos(angle) * a / width;
            imag += std::sin(angle) * a / width;
        }
        return real * (real * real - 3 * imag * imag);
    };
    return 0.1L * (integral(2 * n) - integral(n));
}

// Split every named mixed step in two, including the shortened last
// interval. Keep the two regrid times identical in physical units.
bool halfSteps(Cube const& full) {
    auto half = Cube::start(n, 0, true);
    double clock = 0;
    double const cap = 0.8 / (std::numbers::sqrt3 * (2 * n) * (2 * order - 1));
    for (int step = 1; step <= 18; ++step) {
        clock += std::min(end - clock, cap);
        half.step(0.5 * (clock - half.time()));
        half.step(clock - half.time());
        if (step == 6 || step == 12) {
            if (!half.move(step == 6 ? half.patches() - 1 : 0)) return false;
        }
    }
    auto const data = snapshot(full);
    std::size_t i = 0;
    double energy = 0, flux = 0;
    half.visit([&](int, Point const&, Row const& u) {
        auto const& old = data.at(i++);
        for (int m = 0; m < 10; ++m) {
            energy = std::max(energy, std::abs(u[3][m] - old[3][m]));
            for (int f = 0; f < 3; ++f)
                flux = std::max(flux, (3 * Cube::chi / wave) * std::abs(u[f][m] - old[f][m]));
        }
    });
    auto const errors = fieldError(half);
    bool ok = half.time() == end && i == data.size() && half.cycle() == 36 &&
        std::abs(Wave(half).energy - 1) < 5.e-13 && energy < 1.e-7 &&
        flux < 1.e-4 && errors[3] < 2.e-4;
    for (int d = 0; d < 3; ++d) ok &= errors[d] < .0015;
    std::printf("check split_steps=%d max_E=%.8g max_scaled_F=%.8g ok=%d\n",
        half.cycle(), energy, flux, int(ok));
    return ok;
}

bool moving() {
    bool const resume = dist::sites() == 3;
    constexpr int split = 9;
    auto serial = Cube::start(n, 0, true);
    auto run = resume ? Checkpoint::load(path, n) : Cube::start(n, 0);
    bool ok = rejections(run);
    std::size_t checked = 0;
    int const start = resume ? split : 0;
    Budget budget;
    double remap = 0, energy = 0, startup = 0, relaxed = 0, flux = 0;
    Wave before(serial);
    energy = double(std::abs(before.energy - 1));
    if (resume) ok &= ioBudget(run, false);
    if (dist::sites() == 1)
        std::printf("check sampling_bias=%.9Lg initial=%.9g\n", samplingBias(), energy);
    while (serial.time() < end) {
        if (serial.cycle() >= start) {
            ok &= compare(run, serial, checked);
            budget.step(run);
        }
        double const dt = std::min(serial.maxStep(), end - serial.time());
        serial.step(dt);
        int const cycle = serial.cycle();
        if (cycle > start) run.step(dt);
        Wave const now(serial);
        energy = std::max(energy, double(std::abs(now.energy - 1)));
        flux = std::max(flux, now.fluxError());
        double const decay = now.decay(before, dt);
        if (cycle == 1) startup = decay;
        else relaxed = std::max(relaxed, std::abs(decay - 1.));
        before = now;
        if (cycle == 6 || cycle == 12) {
            int const target = cycle == 6 ? serial.patches() - 1 : 0;
            auto const prior = means(serial);
            ok &= serial.move(target);
            auto const next = means(serial);
            for (std::size_t i = 0; i < prior.size(); ++i)
                for (int f = 0; f < 4; ++f)
                    remap = std::max(remap, std::abs(next[i][f] - prior[i][f]));
            before = Wave(serial);
            if (cycle <= start) continue;
            ok &= run.time() == serial.time();
            int const fine = run.focus();
            auto const old = run.owners();
            bool const retry = cycle == (resume ? 12 : 6);
            if (retry) {
                auto const saved = snapshot(run);
                bool const veto = dist::rank() == (resume ? dist::sites() - 1 : 0);
                ok &= !run.move(target, veto);
                ok &= unchanged(run, saved) && run.time() == serial.time() && run.cycle() == cycle &&
                    run.focus() == fine && run.owners() == old && !run.traffic().moves;
            }
            ok &= run.move(target);
            budget.move(run, fine, old, retry);
        }
        if (cycle == split && dist::sites() == 2) {
            Checkpoint::save(run, path);
            ok &= checkpointChecks(run);
        }
    }
    ok &= compare(run, serial, checked);
    auto const& t = run.traffic();
    auto const norm = fieldError(serial);
    if (dist::sites() == 1) ok &= halfSteps(serial);
    auto const remote = dist::maximum({double(t.mixed), double(t.migrated),
        double(t.checkpoint.bytes), double(t.movement.bytes)});
    ok &= run.time() == end && run.cycle() == 18 && t.moves == (resume ? 1u : 2u) &&
        t.vetoes == 1 && t.stages == 4u * (18 - start) && t.mixed == budget.mixed &&
        t.traces.bytes == budget.traces && t.traces.buffers == budget.buffers &&
        t.movement.bytes == budget.remap && t.movement.buffers == budget.peers &&
        t.migrated == budget.moved && (dist::sites() == 1 ||
            (remote[0] && remote[1] && remote[2] && remote[3] && t.peakRows == 512)) &&
        remap < 1.e-15 && energy < 5.e-13 && std::abs(startup - 1) < .0005 &&
        relaxed < .0005 && flux < .0005 && norm[3] < 2.e-4;
    for (int d = 0; d < 3; ++d) ok &= norm[d] < .0015;
    std::printf("thick sites=%zu rank=%zu steps=%d checks=%zu moves=%zu up=%zu down=%zu "
        "migrated=%zu veto=%zu mixed=%zu traces=%zu/%zu remap=%zu/%zu io=%zu/%zu peak=%zu ok=%d\n",
        dist::sites(), dist::rank(), run.cycle(), checked, t.moves, t.refined, t.restricted,
        t.migrated, t.vetoes, t.mixed, t.traces.bytes, t.traces.buffers, t.movement.bytes,
        t.movement.buffers, t.checkpoint.bytes, t.checkpoint.buffers, t.peakRows, int(ok));
    std::printf("physical sites=%zu rank=%zu first=%.9g max_decay_err=%.9g max_flux_err=%.9g "
        "energy=%.6g means=%.6g L2_E=%.9g scaled_F=%.9g/%.9g/%.9g\n", dist::sites(), dist::rank(),
        startup, relaxed, flux, energy, remap, norm[3], norm[0], norm[1], norm[2]);
    return ok;
}
}    // namespace

bool checkDiffusion() {
    bool ok = fluxCheck();
    if (dist::sites() == 1) ok &= study();
    if (dist::sites() <= 2) ok &= baseline();
    ok &= moving();
    return ok;
}

HPX_PLAIN_ACTION(checkDiffusion, checkDiffusionAction);

int main(int argc, char** argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    hpx::program_options::options_description options("DG M1 diffusion");
    options.add_options()("sites", hpx::program_options::value<int>()->default_value(1),
        "Expected number of HPX localities");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map& vm) {
        auto const sites = dist::sites();
        bool ok = sites <= 3 && int(sites) == vm["sites"].as<int>();
        if (ok) {
            std::vector<hpx::future<bool>> results;
            for (auto const& peer : hpx::find_remote_localities())
                results.push_back(hpx::async<checkDiffusionAction>(peer));
            ok = checkDiffusion();
            for (auto& result : results) ok &= result.get();
        }
        hpx::finalize();
        return ok ? 0 : 1;
    }, argc, argv, params);
}
