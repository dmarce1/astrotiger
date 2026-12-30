#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "grrad_fld.hpp"
#include "grrad_parallel.hpp"
#include "grrad_run.hpp"

namespace grrad {

void testSpectral(Parallel const &domain);

namespace {

void close(double a, double b, char const *name, double tol = 3.e-11) {
    if (!(std::abs(a - b) <= tol * std::max({1., std::abs(a), std::abs(b)}))) {
        throw std::runtime_error(std::string(name) + " mismatch " + std::to_string(a) +
            " vs " + std::to_string(b));
    }
}

std::size_t global(Parallel const &p, std::size_t i) {
    auto const nx = p.localShape()[0];
    return p.offset() + i % nx + i / nx * p.shape()[0];
}

template <class T>
std::vector<T> slice(Parallel const &p, std::vector<T> const &full, std::size_t width = 1) {
    std::vector<T> local(p.size() * width);
    for (std::size_t i = 0; i < p.size(); ++i) {
        std::copy_n(full.data() + width * global(p, i), width, local.data() + width * i);
    }
    return local;
}

void compare(Parallel const &p, std::span<double const> actual, std::vector<double> const &ref,
    char const *name) {
    auto expected = slice(p, ref, actual.size() / p.size());
    p.checked([&] {
        for (std::size_t i = 0; i < expected.size(); ++i) close(actual[i], expected[i], name);
    });
}

void channels(Parallel const &p) {
    auto const me = p.rank(), n = p.sites();
    auto const left = (me + n - 1) % n, right = (me + 1) % n;
    bool rejected = false;
    try {
        Parallel const emptySlab({n - 1, 1, 1}, true, false);
    } catch (std::invalid_argument const &) {
        rejected = true;
    }
    bool correct = true;
    for (std::size_t round = 0; round < 64; ++round) {
        if (round % 7 == 0 && me == round % n) {
            hpx::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        // Vary the length without any votes between exchanges.
        auto const width = round % 5 == 0 ? 0 : round % 3 == 0 ? 4096 : round;
        auto const value = [&](std::size_t rank, std::size_t index) {
            return double(10000 * (n * round + rank) + index);
        };
        std::vector<double> data(2 * width);
        for (std::size_t i = 0; i < data.size(); ++i) data[i] = value(me, i);
        auto const got = p.faces(std::move(data));
        correct &= got.size() == 2 * width;
        for (std::size_t i = 0; correct && i < width; ++i) {
            correct &= got[i] == value(left, width + i) && got[width + i] == value(right, i);
        }
    }
    bool failed = false;
    try {
        // A failed search still exchanges a placeholder before the product vote.
        p.faces({double(me), double(me)});
        p.checked([&] {
            if (me == 0) throw std::runtime_error("failed search");
        });
    } catch (std::runtime_error const &) {
        failed = true;
    }
    auto const retry = p.faces({1., 2., 3., 4.});
    p.checked([&] {
        if (!rejected || !correct || !failed || retry != std::vector<double>{3., 4., 1., 2.}) {
            throw std::runtime_error("GR halo order or recovery");
        }
        auto const cells = p.shape()[0];
        if (p.packetOwner(-.125) != p.owner(7 * cells / 8) ||
            p.packetOwner(1.25) != p.owner(cells / 4) || p.packetOwner(1.) != 0) {
            throw std::runtime_error("GR periodic packet owner");
        }
        try {
            p.packetOwner(std::numeric_limits<double>::quiet_NaN());
        } catch (std::invalid_argument const &) {
            return;
        }
        throw std::runtime_error("GR packet accepted NaN");
    });
}

void operators(bool gpu) {
    Shape const shape{5, 2, 2};
    Parallel const p(shape, true, gpu);
    channels(p);
    Vec const dx{0.2, 0.5, 0.5};
    std::array<radiation::FrequencyGroup, 2> const groups{{
        {1, 0, 0}, {std::numeric_limits<double>::infinity(), 0, 0}}};
    for (bool pn : {false, true}) {
        Transport tr(pn ? 3 : 2, pn, 8);
        Shape const orders{3, 2, 1};
        Nodal mesh(tr, shape, orders, dx);
        std::vector<fo_ccz4::State> g(mesh.size());
        auto const w = 2 * tr.fields();
        std::vector<double> u(mesh.size() * w), ref(u.size());
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            fo_ccz4::AdmData a;
            a.lapse = 1 + .1 * std::cos(double(i));
            a.dLapse[0] = .2;
            a.shift = {.1, -.2, .03};
            a.spatial = {1.3, .1, -.02, 1.1, .01, .9};
            g[i] = fo_ccz4::fromAdm(a);
            Frame f(g[i]);
            for (std::size_t b = 0; b < 2; ++b) {
                tr.isotropic(f, .04 + .001 * i + .05 * b,
                    std::span(u).subspan(i * w + b * tr.fields(), tr.fields()));
            }
        }
        auto const local = slice(p, u, 6 * w);
        auto const geom = slice(p, g, 6);
        std::vector<double> out(local.size());
        std::vector<Moments> stress(geom.size()), expected(mesh.size());
        double const dt = p.rhs(tr, orders, dx, geom, local, out, {}, groups, {}, stress);
        double const refDt = mesh.rhs(g, u, ref, {}, groups, {}, expected);
        compare(p, out, ref, "DG");
        p.checked([&] {
            close(dt, refDt, "DG CFL");
            for (std::size_t j = 0; j < stress.size(); ++j) {
                auto const &r = expected[global(p, j / 6) * 6 + j % 6];
                close(stress[j].pressure[1][1], r.pressure[1][1], "stress");
            }
        });
    }
    std::vector<fo_ccz4::State> g(20);
    std::vector<Material> m(20);
    std::vector<double> initial(20);
    for (int i = 0; i < 20; ++i) {
        fo_ccz4::AdmData a;
        a.lapse = .85 + .02 * i;
        a.spatial[0] = 1.1 + .01 * i;
        g[i] = fo_ccz4::fromAdm(a);
        m[i] = {{}, .05, 3 + .02 * i, .45};
        initial[i] = 1 + .01 * i;
    }
    auto const geom = slice(p, g);
    auto mat = slice(p, m);
    for (bool limited : {false, true}) {
        auto ref = initial, local = slice(p, initial);
        implicitDiffusion(shape, dx, .04, g, m, ref, limited);
        p.implicitDiffusion(dx, .04, geom, mat, local, limited);
        compare(p, local, ref, "FLD");
    }
    auto energy = slice(p, initial);
    if (!p.rank()) mat[0].velocity[0] = .5;
    bool failed = false;
    try {
        p.implicitDiffusion(dx, .04, geom, mat, energy);
    } catch (std::exception const &) {
        failed = true;
    }
    p.checked([&] {
        if (!failed || energy != slice(p, initial)) throw std::runtime_error("FLD failure vote");
    });
    Parallel const line({5, 1, 1}, true, gpu);
    std::vector<Frame> frames;
    for (int i = 0; i < 5; ++i) frames.emplace_back(g[i]);
    auto lineEnergy = slice(line, initial);
    std::vector<double> ref(initial.begin(), initial.begin() + 5);
    advanceStaticDiffusion(ref, frames, std::span(m).first(5), 0, .2, .04);
    line.implicitDiffusion(dx, .04, slice(line, g), slice(line, m), lineEnergy, false, 1.e-12, true);
    compare(line, lineEnergy, ref, "closed line");

    Transport tr(1, false);
    std::vector<Cell> current(20), result(20);
    std::vector<double> rad(80), updated(80);
    Opacity const opacity{.05, .5, 1., 1.4};
    for (std::size_t i = 0; i < current.size(); ++i) {
        current[i].geometry = g[i];
        current[i].gas = valencia::fromPrimitive(g[i], {1, {.1, 0, .03}, .2}, opacity.gamma);
        tr.isotropic(Frame(g[i]), initial[i] * .1, std::span(rad).subspan(4 * i, 4));
    }
    std::vector<Cell> next(p.size());
    std::vector<double> local(4 * p.size());
    advanceCoupled(tr, shape, dx, 1.e-5, current, rad, result, updated, opacity, false);
    p.advanceCoupled(tr, dx, 1.e-5, slice(p, current), slice(p, rad, 4), next, local, opacity, false);
    compare(p, local, updated, "dynamic M1");
    p.checked([&] {
        for (std::size_t i = 0; i < next.size(); ++i) {
            auto const &r = result[global(p, i)];
            for (std::size_t j = 0; j < 5; ++j) close(next[i].gas[j], r.gas[j], "gas");
            for (std::size_t j = 0; j < r.geometry.size(); ++j) {
                close(next[i].geometry[j], r.geometry[j], "geometry");
            }
        }
    });
    // Uniform periodic data leave only the full implicit exchange step.
    // Reuse the local buffers for the CPU path, including split x slabs.
    if (!gpu) {
        auto const check = [&](Opacity const &op, double dt, double pressure, State const &old,
                               double eRef, double fRef) {
            auto const metric = fo_ccz4::minkowski();
            auto const gas = valencia::fromPrimitive(metric, {1., {}, pressure}, op.gamma);
            auto const n = line.size();
            for (std::size_t i = 0; i < n; ++i) {
                current[i].geometry = metric;
                current[i].gas = gas;
                std::copy(old.begin(), old.end(), rad.data() + 4 * i);
            }
            line.advanceCoupled(tr, {2., 1., 1.}, dt, std::span(current).first(n),
                std::span(rad).first(4 * n), std::span(next).first(n), std::span(local).first(4 * n),
                op, true);
            line.checked([&] {
                Frame const frame(metric);
                double constexpr eps = std::numeric_limits<double>::epsilon();
                for (std::size_t i = 0; i < n; ++i) {
                    State u{};
                    std::copy_n(local.data() + 4 * i, 4, u.begin());
                    auto const &after = next[i].gas;
                    auto const v = valencia::Point(metric, after, op.gamma).primitive;
                    auto const source = frame.source(interaction(frame.m1(u), op.at(frame, v)));
                    close(u[0], eRef, "implicit energy", 128 * eps);
                    close(u[1], fRef, "implicit flux", 128 * eps);
                    close(after[valencia::mass], gas[valencia::mass], "baryon mass", 0.);
                    double const scale = std::max(old[0], gas[valencia::tau]);
                    double const tol = 128 * eps * (scale + dt * (op.absorption + op.scattering) * u[0]);
                    for (int k = 0; k < 4; ++k) {
                        int const j = k == 0 ? valencia::tau : k - 1;
                        close((u[k] - old[k]) + (after[j] - gas[j]), 0., "exchange balance", 2 * eps * scale);
                        close((u[k] - old[k]) - dt * source[k], 0., "exchange residual", tol);
                    }
                }
            });
        };
        check({0., 3000., 1., 1.4}, 0.1, 0.1, {0.01, 0.0095}, 0.0099348751956154505, 0.00012325453774396725);
        check({100., 0., 1.e4, 1.4}, 1., 0.001, {100.}, 99.21350527466844263, 0.);
    }
    testSpectral(Parallel({5, 2, 1}, true, gpu));
}

void profiles(bool distributed, bool cuda) {
    std::vector<std::string> modes{"packet", "mcfld", "fld"};
    for (std::string prefix : {"", "groups_"}) {
        for (int i = 0; i <= 4; ++i) modes.push_back(prefix + "m" + std::to_string(i));
        for (int i = 0; i <= 8; ++i) modes.push_back(prefix + "p" + std::to_string(i));
    }
    for (auto const &mode : modes) {
        double const stop = mode == "packet" ? 2. : mode == "mcfld" ? .25 : .05;
        std::ostringstream log, reference, actual, repeat;
        if (mode == "mcfld" && distributed) {
            runParallel(mode, 9, stop, log, &reference, true, false);
        } else {
            run(mode, 9, stop, log, &reference);
        }
        runParallel(mode, 9, stop, log, &actual, distributed, cuda);
        runParallel(mode, 9, stop, log, &repeat, distributed, cuda);
        if (actual.str() != repeat.str()) throw std::runtime_error("Replay failed for " + mode);
        std::istringstream a(actual.str()), b(reference.str());
        std::string left, right;
        std::size_t lines = 0;
        while (std::getline(b, right)) {
            if (!std::getline(a, left)) throw std::runtime_error("Missing row for " + mode);
            if (lines++ == 0) {
                if (left != right) throw std::runtime_error("Header mismatch for " + mode);
                continue;
            }
            std::istringstream x(left), y(right);
            std::string u, v;
            while (std::getline(y, v, ',')) {
                if (!std::getline(x, u, ',')) throw std::runtime_error("Missing column for " + mode);
                close(std::stod(u), std::stod(v), mode.c_str());
            }
            if (std::getline(x, u, ',')) throw std::runtime_error("Extra column for " + mode);
        }
        if (lines < 2 || std::getline(a, left)) throw std::runtime_error("Extra or empty rows for " + mode);
    }
    std::printf("PASS %zu profiles + byte-exact repeats\n", modes.size());
}

} // namespace

void verify(bool cuda) { operators(cuda); }

} // namespace grrad

HPX_PLAIN_ACTION(grrad::verify, verifyGrRadAction);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    return hpx::init([](int, char **) {
        int rc = 0;
        try {
            auto const *flag = std::getenv("OCTOII_CUDA");
            bool const cuda = flag && std::string_view(flag) == "1";
            auto const sites = hpx::find_all_localities();
            if (cuda && !grrad::gpu::available()) {
                rc = 77;
            } else {
                std::printf("GR radiation test localities=%zu CUDA=%d\n", sites.size(), int(cuda));
                std::vector<hpx::future<void>> jobs;
                for (auto const &id : sites) jobs.push_back(hpx::async<verifyGrRadAction>(id, cuda));
                hpx::wait_all(jobs);
                for (auto &f : jobs) f.get();
                std::puts("PASS FV, DG, coupled gravity and matter, FLD, spectral and failure votes");
                grrad::profiles(sites.size() > 1, cuda);
            }
        } catch (std::exception const &e) {
            std::fprintf(stderr, "GR radiation verification failed: %s\n", e.what());
            rc = 1;
        }
        hpx::finalize();
        return rc;
    }, argc, argv, params);
}
