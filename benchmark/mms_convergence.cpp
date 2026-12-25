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
    auto const& mode = options["mode"].as<std::string>();
    int const maxWidth = options["max-width"].as<int>();
    double const time = options["final-time"].as<double>();
    bool const fields = options.count("fields") != 0;
    bool const check = options.count("check") != 0;
    if (order < 0 || order > 4 || (maxWidth != 8 && maxWidth != 16 && maxWidth != 32) ||
        !std::isfinite(time) || time <= 0) {
        throw std::invalid_argument(
            "Expected order 0-4, max-width 8, 16 or 32, and positive final-time");
    }
    if (check && maxWidth == 8) {
        throw std::invalid_argument("--check needs two grid widths or more, use --max-width=16 or 32");
    }
    if (mode != "all" && mode != "hydro" && mode != "radiation" && mode != "coupled") {
        throw std::invalid_argument("Expected mode all, hydro, radiation or coupled");
    }

    mms::Profile const profile;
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
            for (int width = 8; width <= maxWidth; width *= 2) {
                auto const result = kRuns[p - 1](profile, physics, width, time);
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
                if (check && width > 8 && error[1] * std::exp2(p - 0.5) > previous.back()[1]) {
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
        ("order", value<int>()->default_value(0), "DG order 1-4, or 0 for all")
        ("mode", value<std::string>()->default_value("all"), "all, hydro, radiation or coupled")
        ("max-width", value<int>()->default_value(32), "Finest grid width (8, 16 or 32)")
        ("final-time", value<double>()->default_value(0.05), "End time")
        ("check", "Require an aggregate L2 convergence rate of at least order minus 0.5")
        ("fields", "Also print one row per active conserved field");
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    return hpx::init(run, argc, argv, params);
}
