// Compare hpxfft with the ordinary FFTW generator, including signed EB growth.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <vector>

#include <fftw3-hpx-runtime.hpp>
#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "lpt.hpp"

namespace test_lpt {

constexpr double length = 100.;
constexpr double a = 0.02;

bool verifyPartition() {
    cosmology::LptParameters params;
    params.closePack = true;
    params.sigma8 = 0.;
    auto const rank = hpx::get_locality_id();
    auto const sites = hpx::get_initial_num_localities();
    constexpr unsigned n = 5;
    auto const slab = dark_matter::generate2LptSlab(params, a, length, 2 * n * n * n, 1.);
    auto const begin = (n / sites) * rank + std::min(n % sites, rank);
    auto const rows = n / sites + unsigned(rank < n % sites);
    if (slab.firstId != begin * 2 * n * n || slab.particles.size() != rows * 2 * n * n)
        return false;
    for (std::size_t i = 0; i < slab.particles.size(); ++i) {
        auto const id = slab.firstId + i;
        auto const cell = id / 2;
        double const shift = 0.25 + 0.5 * (id % 2);
        dark_matter::Vector const q{(cell / (n * n) + shift) * length / n,
            (cell / n % n + shift) * length / n, (cell % n + shift) * length / n};
        auto const& p = slab.particles[i];
        if (p.position != q || p.momentum != dark_matter::Vector{} || !(p.mass > 0.))
            return false;
    }
    return true;
}

bool rejectMismatch() {
    cosmology::LptParameters params;
    params.sigma8 = 0.;
    params.seed += hpx::get_locality_id();
    try {
        dark_matter::generate2LptSlab(params, a, length, 64, 1.);
    } catch (std::invalid_argument const&) {
        return true;
    }
    return false;
}

}    // namespace test_lpt

HPX_PLAIN_ACTION(test_lpt::verifyPartition, checkLptPartition_action);
HPX_PLAIN_ACTION(test_lpt::rejectMismatch, checkLptMismatch_action);

namespace test_lpt {

template <class Action>
void checkAll() {
    std::vector<hpx::future<bool>> checks;
    for (auto const& site : hpx::find_all_localities())
        checks.push_back(hpx::async<Action>(site));
    bool ok = true;
    for (auto& check : checks)
        ok &= check.get();
    if (!ok)
        throw std::runtime_error("Incorrect 2LPT slab or inconsistent argument handling");
}

void checkFields(int sites) {
    // Odd N splits unevenly across two localities. Close packing checks
    // both Fourier phases. Use a seed with nonzero high bits on the wire.
    cosmology::LptParameters params;
    params.closePack = true;
    params.seed = 0x123456789abcdef0ULL;
    params.background.hubble = 0.71;
    params.background.omegaB = 0.051;
    params.sigma8 = 0.78;
    params.spectralIndex = 0.973;
    constexpr std::size_t count = 2 * 7 * 7 * 7;
    auto const actual = sites == 1 ?
        dark_matter::generate2LptSlab(params, a, length, count, 1.).particles :
        dark_matter::generate2LptDistributed(params, a, length, count, 1., 113);
    auto const reference = dark_matter::generate2Lpt(params, a, length, count, 1.);
    if (actual.size() != count || reference.size() != count)
        throw std::runtime_error("Unexpected 2LPT particle count");
    dark_matter::validate(actual, length);
    double maxDx = 0., maxDp = 0., peak = 0.;
    long double total = 0.;
    std::array<long double, 3> momentum{};
    for (std::size_t i = 0; i < count; ++i) {
        auto const& p = actual[i];
        auto const& q = reference[i];
        if (p.mass != q.mass)
            throw std::runtime_error("Distributed 2LPT particle mass changed");
        total += p.mass;
        for (int d = 0; d < 3; ++d) {
            maxDx = std::max(maxDx, std::abs(std::remainder(p.position[d] - q.position[d], length)));
            maxDp = std::max(maxDp, std::abs(p.momentum[d] - q.momentum[d]));
            peak = std::max(peak, std::abs(p.momentum[d]));
            momentum[d] += p.momentum[d] * p.mass;
        }
    }
    double const h0 = params.background.expansion(a).hubbleConstant;
    double const expected = 3. * h0 * h0 * (params.background.omegaB + params.background.omegaC) *
        length * length * length / (8. * std::acos(-1.));
    long double const drift = std::max({std::abs(momentum[0]), std::abs(momentum[1]),
        std::abs(momentum[2])}) / total;
    std::printf("2LPT sites=%d particles=%zu max_dx=%.12g max_dp=%.12g mass=%.16Lg "
                "max_mean_p=%.12Lg peak_p=%.12g\n", sites, count, maxDx, maxDp, total, drift, peak);
    if (!(peak > 0. && maxDx < 2.e-12 && maxDp < 1.e-11 * peak &&
            std::abs(total / expected - 1.) < 1.e-13 && drift < 1.e-12 * peak))
        throw std::runtime_error("2LPT field, total mass or momentum mismatch");
}

int run(hpx::program_options::variables_map& options) {
    int result = 0;
    try {
        int const sites = options["sites"].as<int>();
        if (sites != int(hpx::get_initial_num_localities()))
            throw std::runtime_error("Expected a different HPX locality count");
        checkAll<checkLptPartition_action>();
        if (sites > 1)
            checkAll<checkLptMismatch_action>();
        checkFields(sites);
    } catch (std::exception const& error) {
        std::fprintf(stderr, "%s\n", error.what());
        result = 1;
    }
    hpx::finalize();
    return result;
}

}    // namespace test_lpt

int main(int argc, char** argv) {
    namespace po = hpx::program_options;
    po::options_description options;
    options.add_options()("sites", po::value<int>()->default_value(1), "Expected HPX localities");
    hpx::init_params params;
    params.desc_cmdline = options;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    fftw_hpx::configure_runtime(params);
    return hpx::init(test_lpt::run, argc, argv, params);
}
