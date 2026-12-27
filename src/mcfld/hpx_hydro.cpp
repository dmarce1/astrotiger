#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "hydro_faces.hpp"

namespace mcfld::hydro_detail {

struct Job {
    double gamma;
    bool evolveGas;
    std::vector<std::uint64_t> faces;
    std::vector<double> states;

    void serialize(auto& ar, unsigned) {
        ar & gamma & evolveGas & faces & states;
    }

    // Pressures and the pressure-root entropy are both needed after temporal
    // interpolation. Prescribed motion requires only velocity and E0.
    void append(HydroPrimitive const& p) {
        for (auto v : p.velocity) {
            states.push_back(v.value());
        }
        states.push_back(p.radiation.value());
        if (evolveGas) {
            states.push_back(p.density.value());
            states.push_back(p.pressure.value());
            states.push_back(p.pressureRoot.value());
        }
    }

    HydroPrimitive unpack(std::uint32_t index) const {
        std::size_t const stride = evolveGas ? 7 : 4;
        if (index >= states.size() / stride) {
            throw std::runtime_error("Invalid distributed MCFLD primitive index");
        }
        auto const* p = states.data() + stride * index;
        HydroPrimitive state;
        for (int d = 0; d < 3; ++d) {
            state.velocity[d] = make<Velocity>(p[d]);
        }
        state.radiation = make<EnergyDensity>(p[3]);
        if (evolveGas) {
            state.density = make<Density>(p[4]);
            state.pressure = make<Pressure>(p[5]);
            state.pressureRoot = make<EnergyDensity>(p[6]);
        }
        return state;
    }
};

Reply hydroWorker(Job job) {
    if (!(job.gamma > 1. && std::isfinite(job.gamma)) ||
        job.states.size() % (job.evolveGas ? 7 : 4) != 0) {
        throw std::runtime_error("Invalid distributed MCFLD gas input");
    }
    Reply result;
    std::size_t const radiating = std::count_if(job.faces.begin(), job.faces.end(),
        [](auto code) { return Face::decode(code).radiation(); });
    result.values.reserve((job.evolveGas ? 6 * job.faces.size() : 0) + radiating);
    if (job.evolveGas) {
        result.shocks.reserve(job.faces.size());
    }
    for (auto code : job.faces) {
        auto const face = Face::decode(code);
        if (face.axis() >= 3) {
            throw std::runtime_error("Invalid distributed MCFLD face axis");
        }
        auto const [flux, shock] = solveLeafFace(
            face, job.unpack(face.cell), job.unpack(face.other), job.gamma, job.evolveGas);
        if (job.evolveGas) {
            result.values.push_back(flux.gas.density.value());
            for (auto v : flux.gas.momentum) {
                result.values.push_back(v.value());
            }
            result.values.push_back(flux.gas.energy.value());
            result.values.push_back(flux.entropy.value());
            result.shocks.push_back(shock);
        }
        if (face.radiation()) {
            result.values.push_back(flux.radiation.value());
        }
    }
    return result;
}

}    // namespace mcfld::hydro_detail

HPX_PLAIN_ACTION(mcfld::hydro_detail::hydroWorker, mcfldHydroWorker_action);

namespace mcfld {

void distributeHydro(HydroBatch& batch, std::vector<hpx::id_type> const& sites) {
    using namespace hydro_detail;
    batch.local = std::find(sites.begin(), sites.end(), hpx::find_here()) - sites.begin();
    if (sites.size() != batch.owners.size() || batch.local == sites.size()) {
        throw std::logic_error("Invalid MCFLD gas locality map");
    }

    std::vector<hpx::future<Reply>> pending(sites.size());
    std::exception_ptr failure;
    try {
        // Build one compact index per destination, reusing the same scratch
        // table. A ghost shared by several subfaces contributes one state.
        constexpr auto unset = std::numeric_limits<std::uint32_t>::max();
        std::vector<std::uint32_t> slots, unique;
        std::vector<std::uint64_t>().swap(batch.owners[batch.local].faces);
        for (std::size_t site = 0; site < sites.size(); ++site) {
            auto& owner = batch.owners[site];
            if (owner.faces.empty()) {
                continue;
            }
            if (slots.empty()) {
                slots.assign(batch.cells, unset);
            }
            Job job{batch.gamma, batch.evolveGas, std::move(owner.faces), {}};
            unique.clear();
            auto index = [&](std::uint32_t cell) {
                auto& slot = slots.at(cell);
                if (slot == unset) {
                    slot = static_cast<std::uint32_t>(unique.size());
                    unique.push_back(cell);
                }
                return slot;
            };
            for (auto& code : job.faces) {
                Face face = Face::decode(code);
                face.cell = index(face.cell);
                face.other = index(face.other);
                code = face.encode();
            }
            job.states.reserve(unique.size() * (job.evolveGas ? 7 : 4));
            for (auto cell : unique) {
                job.append(batch.state(cell));
                slots[cell] = unset;
            }
            pending[site] = hpx::async<mcfldHydroWorker_action>(sites[site], std::move(job));
        }
    } catch (...) {
        failure = std::current_exception();
    }
    // A rejected stage cannot overlap outstanding work on its retry.
    for (std::size_t site = 0; site < pending.size(); ++site) {
        if (pending[site].valid()) {
            try {
                batch.owners[site].reply = pending[site].get();
            } catch (...) {
                if (!failure) {
                    failure = std::current_exception();
                }
            }
        }
    }
    if (failure) {
        std::rethrow_exception(failure);
    }
}

}    // namespace mcfld
