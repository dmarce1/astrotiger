#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <fftw3-hpx-runtime.hpp>
#include <hpx/hpx_init.hpp>

#include "dg.hpp"
#include "options.hpp"
#include "spectral.hpp"

namespace manufactured::dg {
namespace {

using Names = std::vector<std::string>;

Names cases(std::string const& choice) {
    Names singles{"hydro", "radiation", "mhd", "gravity", "gr"};
    Names combined{"hydro+radiation", "hydro+gravity", "mhd+gravity", "hydro+gr", "mhd+gr",
        "hydro+gravity+radiation"};
#ifdef ASTROTIGER_REACTIVE_HYDRO
    singles.emplace_back("nuclear");
    combined.emplace_back("hydro+nuclear");
#endif
#ifdef ASTROTIGER_NUCLEAR
    combined.emplace_back("hydro+gr+nuclear");
#endif
    if (choice == "single")
        return singles;
    if (choice == "coupled")
        return combined;
    singles.insert(singles.end(), combined.begin(), combined.end());
    if (choice == "all" || choice == "matrix")
        return singles;

    auto components = [](std::string_view name) {
        std::vector<std::string_view> parts;
        while (true) {
            auto const end = name.find('+');
            parts.push_back(name.substr(0, end));
            if (end == name.npos)
                break;
            name.remove_prefix(end + 1);
        }
        std::ranges::sort(parts);
        return parts;
    };
    auto const request = components(choice);
    std::string available;
    for (auto const& candidate : singles) {
        if (components(candidate) == request)
            return {candidate};
        available += " " + candidate;
    }
    throw std::invalid_argument("Unsupported 3D DG selection '" + choice +
        "'. Available in this build:" + available);
}

bool spacetime(std::string const& physics) {
    return physics == "gr" || physics.ends_with("+gr") || physics == "hydro+gr+nuclear";
}

bool study(hpx::program_options::variables_map const& options) {
    auto const selections = cases(options["physics"].as<std::string>());
    int const order = options["order"].as<int>();
    int const first = options["min-width"].as<int>(), last = options["max-width"].as<int>();
    double const time = options["final-time"].as<double>(), cfl = options["cfl"].as<double>();
    bool const check = options.count("check");
    if (order < 0 || order > 4 || !(time > 0 && std::isfinite(time) && cfl > 0 && cfl <= 1))
        throw std::invalid_argument("Expected order 0–4, finite positive time and 0 < CFL <= 1");
    if (first < 2 || first > last || last > 32 || !std::has_single_bit(unsigned(first)) ||
        !std::has_single_bit(unsigned(last)) || (first == last && check))
        throw std::invalid_argument("Use ascending powers of two up to 32, at least two for --check");
    if (first < 4) {
        for (auto const& selection : selections) {
            if (selection != "nuclear" && !spacetime(selection))
                throw std::invalid_argument("Newtonian DG and M1 widths start at 4");
        }
    }

    if (last > 16 && std::ranges::find(selections, "hydro+nuclear") != selections.end())
        throw std::invalid_argument("Reacting hydro accepts widths 4, 8 and 16");

    globalOptions.hydro.mhdCleaning = MhdCleaning::glm;
    globalOptions.hydro.mhdSolver = RiemannSolver::hll;
    globalOptions.hydro.gamma = mms::kGamma;
    checkDerivative();
    mms::Profile const profile;
    bool passed = true;
    std::puts("physics,order,width,steps,block,rel_l1,rel_l2,rel_linf,order_l2,time,cfl");
    for (auto const& physics : selections) {
        for (int p = 1; p <= 4; ++p) {
            if (order && p != order)
                continue;
            Result previous;
            for (int n = first; n <= last; n *= 2) {
                auto const advance = [&]() -> Result {
#ifdef ASTROTIGER_REACTIVE_HYDRO
                    if (physics == "nuclear")
                        return burning(p, n);
                    if (physics == "hydro+nuclear") {
                        constexpr std::array runs{reactingHydro<1>, reactingHydro<2>,
                            reactingHydro<3>, reactingHydro<4>};
                        return runs[p - 1](n, time, cfl);
                    }
#endif
                    if (spacetime(physics))
                        return relativity(physics, p, n, time, cfl);
                    return newtonian(profile, physics, p, n, time, cfl);
                };
                auto current = advance();
                if (current.blocks.empty() ||
                    (n > first && current.blocks.size() != previous.blocks.size()))
                    throw std::logic_error("Missing 3D DG error block");
                for (std::size_t i = 0; i < current.blocks.size(); ++i) {
                    auto const& block = current.blocks[i];
                    auto const error = block.relative();
                    for (double value : error)
                        if (!(value >= 0 && std::isfinite(value)))
                            throw std::runtime_error("Invalid 3D DG error in " + block.name);
                    std::printf("%s,%d,%d,%d,%s,%.12e,%.12e,%.12e,", physics.c_str(), p, n,
                        current.steps, block.name.c_str(), error[0], error[1], error[2]);
                    if (n > first) {
                        if (previous.blocks[i].name != block.name)
                            throw std::logic_error("Inconsistent 3D DG error block");
                        double const rate = std::log2(previous.blocks[i].relative()[1] / error[1]);
                        std::printf("%.8f", rate);
                        if (check && !(std::isfinite(rate) && rate >= p - 0.5)) {
                            std::fprintf(stderr, "%s %s DG%d at %d: L2 rate %.6g below %.1f\n",
                                physics.c_str(), block.name.c_str(), p, n, rate, p - 0.5);
                            passed = false;
                        }
                    }
                    if (physics == "nuclear")
                        std::puts(",,");
                    else
                        std::printf(",%.12g,%.12g\n", time, cfl);
                }
                std::fflush(stdout);
                previous = std::move(current);
            }
        }
    }
    return passed;
}

int run(hpx::program_options::variables_map& options) {
    bool ok = false;
    try {
        ok = study(options);
    } catch (std::exception const& e) {
        std::fprintf(stderr, "mms_dg: %s\n", e.what());
    }
    int const status = hpx::finalize();
    return ok ? status : 1;
}

}    // namespace
}    // namespace manufactured::dg

int main(int argc, char* argv[]) {
    using namespace hpx::program_options;
    options_description options("Three-dimensional DG manufactured solutions");
    // clang-format off
    options.add_options()
        ("physics", value<std::string>()->default_value("single"), "single, coupled, all, or a supported combination such as hydro+gravity")
        ("order", value<int>()->default_value(0), "Accuracy order 1–4, or 0 for all")
        ("min-width", value<int>()->default_value(4), "First number of cells per axis")
        ("max-width", value<int>()->default_value(8), "Last number of cells per axis")
        ("final-time", value<double>()->default_value(0.05), "End time for hyperbolic tests")
        ("cfl", value<double>()->default_value(0.5), "Fraction of solver step limit")
        ("check", "Require each L2 rate to reach order minus 0.5");
    // clang-format on
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=4194304"};
    params.desc_cmdline = options;
    fftw_hpx::configure_runtime(params);
    return hpx::init(manufactured::dg::run, argc, argv, params);
}
