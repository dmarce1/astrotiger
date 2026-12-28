#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <memory>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#include "amr_radiation_launch.hpp"
#include "amr_profile.hpp"
#include "amr_workers.hpp"
#include "options.hpp"
#include "radiation_problems.hpp"

namespace amr::distributed {

// M1 through M4 are identified by their field count. P1 has the same
// payload as slab M1, so give it a distinct tag in the existing header.
constexpr int slabP1 = 1;

struct RadiationJob {
    RadiationInterval interval;
    int width, model;
    static constexpr size_t headerBytes = 3 * sizeof(int) + 2 * sizeof(bool) + 2 * sizeof(double);
    // Levels and both cell bounds fit in 16 bits (finest width <= 32768).
    // Each site reconstructs the same weighted Morton map from these bounds.
    std::vector<std::uint16_t> topology;
    std::vector<double> values;

    void serialize(auto& ar, unsigned) {
        ar & interval & width & model & topology & values;
    }
};

namespace {

void packRadiation(std::vector<double>& output, auto const& cells) {
    for (auto const& cell : cells) {
        output.insert(output.end(), cell.begin(), cell.end());
    }
}

void unpackRadiation(std::span<double const>& input, auto& cells) {
    for (auto& cell : cells) {
        if (input.size() < cell.size()) {
            throw std::runtime_error("Truncated radiation patch");
        }
        std::copy_n(input.begin(), cell.size(), cell.begin());
        input = input.subspan(cell.size());
    }
}

template <class State, int D = 3>
WorkerReply runRadiation(RadiationJob job) {
    using Mesh = Radiation<State, D>;
    size_t const size = job.values.size();
    profile::Worker timing{rank()};
    std::unique_ptr<Mesh> grid;
    std::exception_ptr failure;
    try {
        auto const &options = getOptions().amr;
        auto layout = unpackLayout<D>(std::move(job.topology), options.levels);
        grid = std::make_unique<Mesh>(job.width, options.levels, std::move(layout),
            job.interval.planar, options.subcycle);
        std::span<double const> input(job.values);
        for (size_t p = 0; p < grid->size(); ++p) {
            if (grid->owns(p)) {
                unpackRadiation(input, grid->state(p));
            }
        }
        if (!input.empty()) {
            throw std::runtime_error("Excess radiation data");
        }
        std::vector<double>().swap(job.values);
    } catch (...) {
        failure = std::current_exception();
    }
    timing.initialized = profile::now();
    if (maximum({failure ? 1. : 0., 0, 0, 0})[0]) {
        if (failure) {
            std::rethrow_exception(failure);
        }
        throw std::runtime_error("A peer failed to initialize distributed radiation");
    }
    WorkerReply reply{evolveRadiation(*grid, job.interval), {}};
    timing.finished = profile::now();
    reply.values.reserve(size);
    for (size_t p = 0; p < grid->size(); ++p) {
        if (grid->owns(p)) {
            packRadiation(reply.values, grid->state(p));
        }
    }
    return reply;
}

}    // namespace

WorkerReply radiationWorker(RadiationJob job) {
    switch (job.model) {
    case slabP1: return runRadiation<problems::P1State<double, 1>, 1>(std::move(job));
    case 2: return runRadiation<RadiationState<double, 1>, 1>(std::move(job));
    case 4: return runRadiation<RadiationState<double, 3>>(std::move(job));
    case 9: return runRadiation<radiation::M2>(std::move(job));
    case 16: return runRadiation<radiation::M3>(std::move(job));
    case 25: return runRadiation<radiation::M4>(std::move(job));
    default: throw std::invalid_argument("Unknown radiation moment model");
    }
}

}    // namespace amr::distributed

HPX_PLAIN_ACTION(amr::distributed::radiationWorker, amrRadiationWorker_action);

namespace amr::distributed {

template <class State, int D>
Result launchRadiation(Radiation<State, D>& mesh, int width, RadiationInterval const& interval) {
    size_t const count = sites();
    if (rank() || !mesh.size() || interval.maxCycles <= 0 || !(interval.end > interval.time)) {
        throw std::invalid_argument("Invalid distributed radiation interval");
    }
    if (count == 1 || mesh.size() == 1) {
        return evolveRadiation(mesh, interval);
    }
    auto const &options = getOptions().amr;
    size_t const fields = State{}.size();
    int const model = std::is_same_v<State, problems::P1State<double, 1>> ? slabP1 : int(fields);
    RadiationJob common{interval, width, model, {}, {}};
    return distribute<amrRadiationWorker_action>(mesh.layout(), options.levels, options.subcycle,
        fields, std::move(common), radiationWorker,
        [&](auto &out, size_t p) { packRadiation(out, mesh.state(p)); },
        [&](auto &in, size_t p) { unpackRadiation(in, mesh.state(p)); });
}

template Result launchRadiation(Radiation<problems::P1State<double, 1>, 1>&, int, RadiationInterval const&);
template Result launchRadiation(Radiation<RadiationState<double, 1>, 1>&, int, RadiationInterval const&);
template Result launchRadiation(Radiation<RadiationState<double, 3>>&, int, RadiationInterval const&);
template Result launchRadiation(Radiation<radiation::M2>&, int, RadiationInterval const&);
template Result launchRadiation(Radiation<radiation::M3>&, int, RadiationInterval const&);
template Result launchRadiation(Radiation<radiation::M4>&, int, RadiationInterval const&);

}    // namespace amr::distributed
