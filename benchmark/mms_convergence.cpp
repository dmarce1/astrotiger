// Grid refinement study for the time-dependent manufactured solution.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>

#include <hpx/hpx_init.hpp>

#include "mms_study.hpp"
#include "options.hpp"

namespace {

using mms::Mode;

struct Physics {
    Mode mode;
    char const* name;
    size_t first, end;
};

constexpr std::array kFields{"mx", "my", "mz", "rho", "Eg", "Fx", "Fy", "Fz", "Er"};
constexpr Physics kModes[] = {
    {Mode::hydro, "hydro", 0, 5},
    {Mode::radiation, "radiation", 5, 9},
    {Mode::coupled, "coupled", 0, 9},
};
constexpr std::array kRuns{&mms::run<1>, &mms::run<2>, &mms::run<3>, &mms::run<4>};
using Errors = std::array<double, 3>;

// Treat the active fields as one vector when computing the aggregate norms.
Errors relative(mms::Norms const& norms, size_t const first, size_t const end) {
    Errors error{}, reference{};
    for (size_t f = first; f < end; ++f) {
        if (!std::isfinite(norms.linf[f]) || !std::isfinite(norms.referenceLinf[f])) {
            throw std::runtime_error("Nonfinite MMS maximum norm");
        }
        error[0] += norms.l1[f];
        error[1] = std::hypot(error[1], norms.l2[f]);
        error[2] = std::max(error[2], norms.linf[f]);
        reference[0] += norms.referenceL1[f];
        reference[1] = std::hypot(reference[1], norms.referenceL2[f]);
        reference[2] = std::max(reference[2], norms.referenceLinf[f]);
    }
    for (size_t i = 0; i < error.size(); ++i) {
        if (!std::isfinite(reference[i]) || reference[i] <= 0) {
            throw std::runtime_error("Invalid MMS reference norm");
        }
        error[i] /= reference[i];
        if (!std::isfinite(error[i])) {
            throw std::runtime_error("Nonfinite relative MMS error");
        }
    }
    return error;
}

void study(hpx::program_options::variables_map const& options) {
    int const order = options["order"].as<int>();
    globalOptions.hydro.reconstruction = options["reconstruction"].as<std::string>();
    globalOptions.hydro.checkReconstruction();
    auto const& method = options["integrator"].as<std::string>();
    if (method != "rk" && method != "ader") {
        throw std::invalid_argument("Expected --integrator=rk or --integrator=ader");
    }
    auto const integrator = method == "ader" ? mms::Integrator::ader : mms::Integrator::rk;
    auto mode = options["mode"].as<std::string>();
    if (integrator == mms::Integrator::ader) {
        if (options["mode"].defaulted()) {
            mode = "hydro";
        } else if (mode != "hydro") {
            throw std::invalid_argument("ADER supports only --mode=hydro");
        }
    }
    int const minWidth = options["min-width"].as<int>();
    double const cfl = options["cfl"].as<double>();
    int const maxWidth = options["max-width"].as<int>();
    double const time = options["final-time"].as<double>();
    bool const fields = options.count("fields") != 0;
    bool const check = options.count("check") != 0;
    auto const validWidth = [](int n) { return n == 8 || n == 16 || n == 32 || n == 64; };
    if (order < 0 || order > 4 || !validWidth(minWidth) || !validWidth(maxWidth) ||
        minWidth > maxWidth || !std::isfinite(time) || time <= 0 || !(cfl > 0 && cfl <= 1)) {
        throw std::invalid_argument(
            "Expected order 0-4, widths 8, 16, 32 or 64 in ascending order, "
            "positive final-time and 0 < cfl <= 1");
    }
    if (check && minWidth == maxWidth) {
        throw std::invalid_argument(
            "--check requires at least two grid widths (--min-width < --max-width)");
    }
    if (mode != "all" && mode != "hydro" && mode != "radiation" && mode != "coupled") {
        throw std::invalid_argument("Expected mode all, hydro, radiation or coupled");
    }

    auto const& filter = options["filter"].as<std::string>();
    if (filter != "original" && filter != "wide") {
        throw std::invalid_argument("Expected --filter=original or --filter=wide");
    }
    mms::Profile const profile(filter == "wide" ? mms::Filter::wide : mms::Filter::original);
    std::puts("mode,order,width,time,steps,field,relative_l1,relative_l2,relative_linf,"
              "rate_l1,rate_l2,rate_linf");
    for (auto const& [physics, name, first, end] : kModes) {
        if (mode != "all" && mode != name) {
            continue;
        }
        for (int p = 1; p <= 4; ++p) {
            if (order && order != p) {
                continue;
            }
            std::array<Errors, kFields.size() + 1> previous{};
            for (int width = minWidth; width <= maxWidth; width *= 2) {
                auto const result = kRuns[p - 1](profile, physics, width, time, integrator, cfl);
                if (options.count("timing")) {
                    std::fprintf(stderr, "%s,%s,%d,%d,%.17g,%.17g,%d,%.9f\n", name, method.c_str(),
                        p, width, time, cfl, result.steps, result.evolutionSeconds);
                }
                auto const report = [&](size_t const row, char const* label, Errors const error) {
                    std::printf("%s,%d,%d,%.17g,%d,%s,%.17g,%.17g,%.17g", name, p, width, time,
                        result.steps, label, error[0], error[1], error[2]);
                    for (size_t i = 0; i < error.size(); ++i) {
                        std::putchar(',');
                        if (previous[row][i] > 0 && error[i] > 0) {
                            double const rate = std::log2(previous[row][i]) - std::log2(error[i]);
                            std::printf("%.8g", rate);
                        }
                    }
                    std::putchar('\n');
                    previous[row] = error;
                };
                auto const error = relative(result.norms, first, end);
                if (check && width > minWidth && error[1] * std::exp2(p - 0.5) > previous.back()[1]) {
                    throw std::runtime_error(std::string(name) + " L2 rate below " +
                        std::to_string(p - 0.5) + " at width " + std::to_string(width));
                }
                report(kFields.size(), "all", error);
                if (fields) {
                    for (size_t f = first; f < end; ++f) {
                        report(f, kFields[f], relative(result.norms, f, f + 1));
                    }
                }
                std::fflush(stdout);
            }
        }
    }
}

int run(hpx::program_options::variables_map& options) {
    try {
        study(options);
    } catch (std::exception const& e) {
        std::fprintf(stderr, "mms_convergence: %s\n", e.what());
        hpx::local::finalize();
        return 1;
    }
    return hpx::local::finalize();
}

}    // namespace

int main(int argc, char* argv[]) {
    using namespace hpx::program_options;
    options_description options("MMS convergence");
    options.add_options()
        ("order", value<int>()->default_value(0), "Spatial order 1-4, or 0 for all")
        ("reconstruction", value<std::string>()->default_value("modal"), "modal or weno")
        ("integrator", value<std::string>()->default_value("rk"), "rk or ader (hydro only)")
        ("filter", value<std::string>()->default_value("original"), "Spatial cosine filter (original or wide)")
        ("mode", value<std::string>()->default_value("all"), "all, hydro, radiation or coupled")
        ("min-width", value<int>()->default_value(8), "Coarsest grid width (8, 16, 32 or 64)")
        ("max-width", value<int>()->default_value(32), "Finest grid width (8, 16, 32 or 64)")
        ("cfl", value<double>()->default_value(0.8), "Fraction of the integrator step bound")
        ("timing", "Write mode,integrator,order,width,time,cfl,steps,evolution_seconds to stderr")
        ("final-time", value<double>()->default_value(0.05), "End time")
        ("check", "Require an aggregate L2 convergence rate of at least order minus 0.5")
        ("fields", "Also print one row per active conserved field");
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    return hpx::init(run, argc, argv, params);
}
