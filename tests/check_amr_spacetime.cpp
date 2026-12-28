// A full local control is used only here. No remote state is gathered.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_spacetime.hpp"
#include "fo_ccz4_wave.hpp"

namespace {

namespace dist = amr::distributed;
using amr::spacetime::GaugeLine;
using amr::spacetime::Placement;
using namespace fo_ccz4;

constexpr double amplitude = 0.01;
constexpr double endTime = 0.25;

State wave(double x) {
    return gaugeWave({x, 0, 0}, 0., amplitude);
}

bool identical(State const &a, State const &b) {
    return std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
}

double square(double x) { return x * x; }

// For l=ln(alpha), zero shift and harmonic slicing, l_t=-alpha(K-2 Theta).
// The right-moving solution has l_x+l_t=0. Subtract the uniform residual
// at the same coarse nodes to isolate excess left-going contamination.
// This signal can include truncation and constraint errors.
double leftGoing(State const &u) {
    return 0.5 * (u[A] - std::exp(u[logAlpha]) * (u[K] - 2 * u[theta]));
}

struct Norms {
    double h{}, m{}, reduction{}, reflected{}, excess{}, phase{}, lapse{};
};

Norms measure(GaugeLine const &line, std::vector<State> const &uniform) {
    Norms sum{};
    double norm = 0, re = 0, im = 0, re0 = 0, im0 = 0;
    line.visit([&](int p, int i, int width, GaugeLine::Element const &cell) {
        double const w = 0.5 / width;
        Gradient du{};
        for (std::size_t f = 0; f < cell[0].size(); ++f) {
            du[0][f] = width * (cell[1][f] - cell[0][f]);
        }
        for (int j = 0; j < 2; ++j) {
            double const x = (i + j) / double(width);
            auto const &u = cell[j];
            auto const exact = gaugeWave({x, 0., 0.}, endTime, amplitude);
            auto const c = constraints(u, du);
            sum.h = std::fma(w, square(c.hamiltonian), sum.h);
            for (double a : c.momentum) sum.m = std::fma(w, square(a), sum.m);
            sum.reduction = std::fma(w, square(du[0][logAlpha] - u[A]), sum.reduction);
            sum.lapse = std::fma(w, square(u[logAlpha] - exact[logAlpha]), sum.lapse);
            if (p == 0) {
                double const reflected = leftGoing(u);
                double const baseline = leftGoing(uniform.at(2 * i + j));
                sum.reflected = std::fma(w, square(reflected), sum.reflected);
                sum.excess = std::fma(w, square(reflected - baseline), sum.excess);
                norm = std::fma(w, square(exact[A]), norm);
            }
            // Fundamental of alpha^2-1 relative to the exact mode sampled
            // with identical quadrature, so the grid itself adds no phase.
            double const angle = 2 * std::numbers::pi * x;
            double const cosine = w * std::cos(angle), sine = -w * std::sin(angle);
            double const h = std::expm1(2 * u[logAlpha]);
            double const h0 = std::expm1(2 * exact[logAlpha]);
            re = std::fma(h, cosine, re);
            im = std::fma(h, sine, im);
            re0 = std::fma(h0, cosine, re0);
            im0 = std::fma(h0, sine, im0);
        }
    });
    sum.h = std::sqrt(sum.h);
    sum.m = std::sqrt(sum.m);
    sum.reduction = std::sqrt(sum.reduction);
    sum.lapse = std::sqrt(sum.lapse);
    sum.reflected = std::sqrt(sum.reflected / norm);
    sum.excess = std::sqrt(sum.excess / norm);
    sum.phase = std::atan2(im * re0 - re * im0, re * re0 + im * im0);
    return sum;
}

struct Check {
    bool pass = true;
    std::vector<std::size_t> counts;
    std::array<Norms, 2> previous{};

    void require(bool ok, char const *what) {
        if (!ok) {
            std::fprintf(stderr, "site=%zu failed %s\n", dist::rank(), what);
            pass = false;
        }
    }

    void compare(GaugeLine const &trial, GaugeLine const &reference, int steps, bool refined) {
        std::size_t const active = dist::sites() > 1 && dist::rank() < 2;
        std::size_t const packets = active * steps;
        // Both outgoing endpoints are packed into one peer buffer per step.
        require(trial.bytes() == packets * 2 * 2 * 58 * sizeof(double), "trace bytes");
        require(trial.packets() == packets, "trace packets");
        require(trial.remoteMixed() == (active && refined ? 2 : 0), "remote mixed faces");
        require(trial.steps() == std::size_t(steps), "synchronized step count");
        counts.insert(counts.end(), {trial.bytes(), trial.packets()});
        for (int p : {0, 1}) {
            auto const local = trial.patch(p);
            if (!trial.owns(p)) {
                require(local.empty(), "remote volume allocated");
                continue;
            }
            auto const exact = reference.patch(p);
            require(!local.empty() && local.size() == exact.size(), "resident extent");
            bool equal = true;
            for (std::size_t i = 0; i < std::min(local.size(), exact.size()); ++i) {
                for (int j : {0, 1}) equal &= identical(local[i][j], exact[i][j]);
            }
            require(equal, "owner/serial bit comparison");
        }
    }

    void run(int width, int ratio) {
        globalOptions.amr.ratio = ratio;
        int const steps = 2 * width * ratio;
        double const dt = endTime / steps;
        std::vector<State> uniform;
        if (!dist::rank()) {
            Dg<1, 2> control(width);
            control.initialize([](auto const &x) { return wave(x[0]); });
            for (int i = 0; i < steps; ++i) control.step(dt);
            uniform.reserve(2 * width);
            control.forEachNode([&](auto const &, State const &u, double) { uniform.push_back(u); });
        }
        for (bool refined : {false, true}) {
            GaugeLine reference(width, refined, Placement::local);
            reference.initialize(wave);
            for (int i = 0; i < steps; ++i) reference.step(dt);
            require(!reference.packets() && !reference.bytes(), "one-owner traffic");
            if (!dist::rank()) {
                if (!refined) {
                    bool same = true;
                    reference.visit([&](int, int i, int, auto const &cell) {
                        for (int j : {0, 1}) same &= identical(cell[j], uniform[2 * i + j]);
                    });
                    require(same, "uniform Dg<1,2> bit comparison");
                }
                auto const n = measure(reference, uniform);
                std::printf("base=%d ratio=%d refined=%d steps=%d H=%.12g M=%.12g "
                            "A=%.12g left=%.12g excess=%.12g phase=%.12g lapse=%.12g\n",
                    width, ratio, int(refined), steps, n.h, n.m, n.reduction,
                    n.reflected, n.excess, n.phase, n.lapse);
                require(std::isfinite(n.h + n.m + n.reduction + n.reflected + n.excess
                                + n.phase + n.lapse), "finite diagnostics");
                require(refined ? n.excess > 0 : n.excess == 0, "reflection control");
                auto &old = previous[refined];
                if (width > 8) {
                    require(n.h < old.h && n.m < old.m && n.reduction < old.reduction,
                        "constraint refinement");
                    require(n.lapse < old.lapse && std::abs(n.phase) < std::abs(old.phase)
                            && n.reflected < old.reflected && (!refined || n.excess < old.excess),
                        "signal refinement");
                }
                if (refined) {
                    auto const &base = previous[0];
                    require(n.h < base.h && n.m < base.m && n.reduction < base.reduction
                            && std::abs(n.phase) < std::abs(base.phase),
                        "refinement relative to uniform");
                }
                old = n;
            }
            for (auto placement : {Placement::split, Placement::reversed}) {
                GaugeLine trial(width, refined, placement);
                if (dist::sites() > 1) {
                    std::size_t const first = placement == Placement::reversed ? 1 : 0;
                    require(trial.owns(0) == (dist::rank() == first)
                            && trial.owns(1) == (dist::rank() == 1 - first), "ownership");
                }
                trial.initialize(wave);
                for (int i = 0; i < steps; ++i) trial.step(dt);
                compare(trial, reference, steps, refined);
            }
        }
    }

    void rejection() {
        globalOptions.amr.ratio = 2;
        GaugeLine trial(4, true, Placement::split);
        trial.initialize(wave);
        double const dt = dist::sites() == 1 ? 0. : (dist::rank() == 0 ? 0.001 : 0.002);
        bool rejected = false;
        try {
            trial.step(dt);
        } catch (std::invalid_argument const &) {
            rejected = true;
        }
        require(rejected && !trial.steps() && !trial.bytes(), "inconsistent timestep");
        rejected = false;
        try {
            trial.initialize([](double x) {
                auto u = minkowski();
                if (x == 0) u[K] = std::numeric_limits<double>::quiet_NaN();
                return u;
            });
        } catch (std::exception const &) {
            rejected = true;
        }
        require(rejected && !trial.steps(), "propagated invalid state");
        trial.initialize([](double) { return minkowski(); });
        trial.step(0.001);
        trial.visit([&](int, int, int, auto const &cell) {
            for (auto const &u : cell) require(u == minkowski(), "constant state");
        });
    }
};

} // namespace

std::vector<std::size_t> checkSpacetime() {
    Check check;
    check.rejection();
    for (int ratio : {2, 3}) {
        for (int width : {8, 16, 32}) check.run(width, ratio);
    }
    check.counts.push_back(check.pass ? 0 : 1);
    return check.counts;
}

HPX_PLAIN_ACTION(checkSpacetime, checkSpacetimeAction);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    hpx::program_options::options_description options("Spacetime validation");
    options.add_options()("sites", hpx::program_options::value<int>()->default_value(1),
        "Required number of HPX localities");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map &vm) {
        std::vector<hpx::future<std::vector<std::size_t>>> pending;
        for (auto const &peer : hpx::find_remote_localities())
            pending.push_back(hpx::async<checkSpacetimeAction>(peer));
        auto total = checkSpacetime();
        for (auto &result : pending) {
            auto const counts = result.get();
            for (std::size_t i = 0; i < counts.size(); ++i) total.at(i) += counts[i];
        }
        bool const ok = !total.back() && vm["sites"].as<int>() == int(dist::sites());
        std::size_t i = 0;
        for (int r : {2, 3}) {
            for (int n : {8, 16, 32}) {
                for (bool refined : {false, true}) {
                    for (bool reversed : {false, true}) {
                        std::printf("sites=%zu base=%d ratio=%d refined=%d reversed=%d "
                                    "trace_bytes=%zu packets=%zu\n",
                            dist::sites(), n, r, int(refined), int(reversed), total[i], total[i + 1]);
                        i += 2;
                    }
                }
            }
        }
        std::printf("spacetime sites=%zu pass=%d\n", dist::sites(), int(ok));
        hpx::finalize();
        return ok ? 0 : 1;
    }, argc, argv, params);
}
