// HPX collective initialization and handoff to the single-array DM driver.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <fftw3-hpx.h>
#include <hpx/collectives/all_gather.hpp>
#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/collectives/gather.hpp>
#include <hpx/hpx.hpp>
#include <hpx/runtime_local/get_os_thread_count.hpp>
#include <hpx/serialization/vector.hpp>

#include "lattice.hpp"
#include "lpt.hpp"

namespace dark_matter::lpt {
namespace {
    namespace c = hpx::collectives;

    // Each call has its own name so a fast site cannot race the previous
    // communicator's destruction. The sequence is collective like planning.
    std::string nextName() {
        static std::size_t invocation = 0;
        return "/octoII/2lpt/" + std::to_string(++invocation) + "/";
    }

    class HpxGroup final : public Group {
        c::communicator comm;
        std::size_t step = 0;

    public:
        HpxGroup() {
            rank = int(hpx::get_locality_id());
            sites = int(hpx::get_initial_num_localities());
            if (sites > 1)
                comm = c::create_communicator(nextName().c_str(),
                    c::num_sites_arg{std::size_t(sites)}, c::this_site_arg{std::size_t(rank)});
        }

        std::vector<Samples> gather(Samples samples) override {
            return c::all_gather(comm, std::move(samples), c::this_site_arg{std::size_t(rank)},
                c::generation_arg{++step}).get();
        }

        std::vector<Samples> collect(Samples samples) {
            c::this_site_arg const here{std::size_t(rank)};
            c::generation_arg const generation{++step};
            if (rank == 0)
                return c::gather_here(comm, std::move(samples), here, generation).get();
            c::gather_there(comm, std::move(samples), here, generation).get();
            return {};
        }

        void require(bool success, char const* message) override {
            int failed = !success;
            if (sites > 1) {
                failed = c::all_reduce(comm, int(failed), std::bit_or<int>{},
                    c::this_site_arg{std::size_t(rank)}, c::generation_arg{++step}).get();
            }
            if (failed)
                throw std::runtime_error(message);
        }

        void agree(cosmology::LptParameters const& p, double a, double length,
            std::size_t count, double gravity) {
            if (sites == 1)
                return;
            // Compare exact integer halves even when the seed exceeds 2^53.
            auto const& bg = p.background;
            Samples const input{a, length, gravity, double(std::uint32_t(count)),
                double(std::uint64_t(count) >> 32), double(std::uint32_t(p.seed)),
                double(p.seed >> 32), double(p.closePack), p.sigma8, p.spectralIndex,
                bg.hubble, bg.omegaC, bg.omegaB, bg.nEff, bg.heliumMassFraction, bg.cmbTemperature};
            for (auto const& other : gather(input)) {
                if (other != input)
                    throw std::invalid_argument("Inconsistent 2LPT arguments across HPX localities");
            }
        }
    };

    struct Session {
        bool active = false;

        ~Session() {
            if (active)
                fftw_cleanup_threads();
        }
    };
}    // namespace

struct Job {
    cosmology::LptParameters parameters;
    double a;
    double length;
    std::size_t count;
    double gravity;
    std::size_t batch;

    void serialize(auto& ar, unsigned) {
        auto& bg = parameters.background;
        ar & bg.hubble & bg.omegaB & bg.omegaC & bg.nEff & bg.heliumMassFraction & bg.cmbTemperature;
        ar & parameters.sigma8 & parameters.spectralIndex & parameters.seed & parameters.closePack;
        ar & a & length & count & gravity & batch;
    }
};

// The standalone solver needs exactly one ordered array. Bound temporary
// storage and parcel sizes even if a slab exceeds the transport's message
// limit. Mass and IDs are implicit. No particle is broadcast to other sites.
template <typename Rows>
Rows assemble(Job const& job) {
    auto const generate = [] {
        if constexpr (std::is_same_v<Rows, ParticleBlock>)
            return generate2LptSlabBlock;
        else
            return generate2LptSlab;
    }();
    auto slab = generate(job.parameters, job.a, job.length, job.count, job.gravity);
    HpxGroup group;
    std::size_t const n = side(job.count, job.parameters.closePack);
    std::size_t const sites = group.sites;
    std::size_t const plane = job.count / n;
    auto const start = [&](std::size_t rank) {
        return (rank * (n / sites) + std::min(rank, n % sites)) * plane;
    };
    auto& rows = slab.particles;
    bool ready = slab.firstId == start(group.rank) &&
        rows.size() == start(group.rank + 1) - slab.firstId;
    if (!group.rank && ready) {
        try {
            rows.resize(job.count);
        } catch (...) {
            ready = false;
        }
    }
    group.require(ready, "Cannot assemble ordered 2LPT particle rows");

    // Remainder planes go to low IDs, hence site one has the largest
    // remote slab. Empty sites still join every round.
    bool complete = true;
    for (std::size_t offset = 0; offset < start(2) - start(1); offset += job.batch) {
        std::vector<double> send;
        if (group.rank && offset < rows.size()) {
            std::size_t const count = std::min(job.batch, rows.size() - offset);
            try {
                send.resize(6 * count);
                for (std::size_t j = 0; j < count; ++j) {
                    auto const& p = rows[offset + j];
                    std::copy_n(p.position.data(), 3, send.data() + 6 * j);
                    std::copy_n(p.momentum.data(), 3, send.data() + 6 * j + 3);
                }
            } catch (...) {
                // The console checks every length after each gather. Finish
                // the sequence even if one participant could not pack a block.
                send.clear();
            }
        }
        auto const received = group.collect(std::move(send));
        if (group.rank)
            continue;
        for (std::size_t peer = 1; peer < sites; ++peer) {
            std::size_t const first = start(peer) + offset;
            std::size_t const last = start(peer + 1);
            std::size_t const count = first < last ? std::min(job.batch, last - first) : 0;
            auto const& data = received[peer];
            if (data.size() != 6 * count) {
                complete = false;
                continue;
            }
            for (std::size_t j = 0; j < count; ++j) {
                auto&& p = rows[first + j];
                std::copy_n(data.data() + 6 * j, 3, p.position.data());
                std::copy_n(data.data() + 6 * j + 3, 3, p.momentum.data());
                if constexpr (!std::is_same_v<Rows, ParticleBlock>)
                    p.mass = rows.front().mass;
            }
        }
    }
    if (!complete)
        throw std::runtime_error("Incomplete distributed 2LPT batch");
    if (group.rank)
        return {};
    return std::move(rows);
}

void worker(Job job) {
    assemble<ParticleBlock>(job);
}

}    // namespace dark_matter::lpt

HPX_PLAIN_ACTION(dark_matter::lpt::worker, generateLptSlab_action);

namespace dark_matter {

template <typename Slab>
Slab makeSlab(cosmology::LptParameters const& parameters, double a,
    double length, std::size_t count, double gravityConstant) {
    if (!hpx::threads::get_self_ptr())
        throw std::logic_error("Distributed 2LPT requires an HPX task");
    lpt::HpxGroup group;
    group.agree(parameters, a, length, count, gravityConstant);
    int const n = lpt::side(count, parameters.closePack);
    std::ptrdiff_t nx = 0, x0 = 0, ny = 0, y0 = 0;
    auto const capacity =
        fftw_hpx_local_size_3d_transposed(n, n, n / 2 + 1, &nx, &x0, &ny, &y0);
    // The two distributed axes have equal extent on a cubic mesh.
    group.require(nx >= 0 && x0 >= 0 && x0 + nx <= n && nx == ny && x0 == y0 &&
        capacity == nx * n * (n / 2 + 1), "Unexpected hpxfft layout for 2LPT");
    lpt::Grid const grid{n, int(x0), int(nx), &group};
    lpt::Session session;
    if (parameters.sigma8 != 0.) {
        session.active = fftw_init_threads() != 0;
        group.require(session.active, "Cannot initialize hpxfft threads");
        fftw_plan_with_nthreads(int(hpx::get_os_thread_count()));
    }
    using Rows = decltype(Slab::particles);
    auto local = lpt::generate<Rows>(grid, parameters, a, length, count, gravityConstant);
    return {std::size_t(x0) * (count / n), std::move(local)};
}

LptSlab generate2LptSlab(cosmology::LptParameters const& parameters, double a,
    double length, std::size_t count, double gravityConstant) {
    return makeSlab<LptSlab>(parameters, a, length, count, gravityConstant);
}

LptBlock generate2LptSlabBlock(cosmology::LptParameters const& parameters, double a,
    double length, std::size_t count, double gravityConstant) {
    return makeSlab<LptBlock>(parameters, a, length, count, gravityConstant);
}

template <typename Rows>
Rows makeDistributed(cosmology::LptParameters const& parameters,
    double a, double length, std::size_t count, double gravityConstant, std::size_t batchParticles) {
    if (!batchParticles || batchParticles > 1048576)
        throw std::invalid_argument("2LPT batch must contain 1 to 1048576 particles");
    if (!hpx::threads::get_self_ptr() || hpx::get_locality_id() != 0)
        throw std::logic_error("Launch distributed 2LPT from the HPX console");
    if (hpx::get_initial_num_localities() == 1) {
        if constexpr (std::is_same_v<Rows, ParticleBlock>)
            return generate2LptBlock(parameters, a, length, count, gravityConstant);
        else
            return generate2Lpt(parameters, a, length, count, gravityConstant);
    }

    auto const sites = hpx::find_all_localities();
    std::vector<hpx::future<void>> jobs(sites.size());
    lpt::Job const job{parameters, a, length, count, gravityConstant, batchParticles};
    for (auto const& site : sites) {
        auto const rank = hpx::naming::get_locality_id_from_id(site);
        if (rank)
            jobs.at(rank) = hpx::async<generateLptSlab_action>(site, job);
    }
    Rows result;
    std::exception_ptr failure;
    try {
        result = lpt::assemble<Rows>(job);
    } catch (...) {
        failure = std::current_exception();
    }
    for (std::size_t i = 1; i < jobs.size(); ++i) {
        try {
            jobs[i].get();
        } catch (...) {
            if (!failure)
                failure = std::current_exception();
        }
    }
    if (failure)
        std::rethrow_exception(failure);
    if (result.size() != count)
        throw std::runtime_error("Missing 2LPT particles");
    return result;
}

std::vector<Particle> generate2LptDistributed(cosmology::LptParameters const& parameters,
    double a, double length, std::size_t count, double gravityConstant, std::size_t batchParticles) {
    return makeDistributed<std::vector<Particle>>(
        parameters, a, length, count, gravityConstant, batchParticles);
}

ParticleBlock generate2LptDistributedBlock(cosmology::LptParameters const& parameters,
    double a, double length, std::size_t count, double gravityConstant, std::size_t batchParticles) {
    return makeDistributed<ParticleBlock>(parameters, a, length, count, gravityConstant, batchParticles);
}

}    // namespace dark_matter
