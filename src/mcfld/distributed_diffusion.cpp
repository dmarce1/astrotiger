// Owner-local Jacobi PCG on the volume-weighted MCFLD diffusion operator.
// The console distributes rows once per solve and reduces two scalars per
// update. Owners fetch unique ghost values directly from their neighbors.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/naming_base/unmanaged.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "diffusion_matrix.hpp"

namespace mcfld::pcg {

using Vector = std::vector<double>;
using Dots = std::array<double, 2>;

// No action waits on a peer entering the same operation. Even if launching
// or processing one request fails, drain the outstanding ones before dropping
// the solve's component IDs. Never suspend an HPX thread in a catch block.
void round(std::size_t count, auto launch, auto consume, auto local) {
    using Future = decltype(launch(std::size_t{}));
    std::vector<Future> pending;
    pending.reserve(count);
    std::exception_ptr failure;
    try {
        for (std::size_t i = 0; i < count; ++i) {
            pending.push_back(launch(i));
        }
        local();
    } catch (...) {
        failure = std::current_exception();
    }
    for (std::size_t i = 0; i < pending.size(); ++i) {
        try {
            auto value = pending[i].get();
            if (!failure) {
                consume(i, std::move(value));
            }
        } catch (...) {
            if (!failure) {
                failure = std::current_exception();
            }
        }
    }
    if (failure) {
        std::rethrow_exception(failure);
    }
}

struct Input {
    DiffusionMatrix rows;
    Vector diagonal, rhs;
    // One slot per receiving neighbor. Each index is local to this owner.
    std::vector<std::vector<int>> exports;
    // One request per supplying neighbor. The ghost region follows the
    // owned entries in request order. Only the slot is sent on each read.
    std::vector<unsigned> slots;
    int ghosts = 0;

    void serialize(auto& ar, unsigned) {
        ar & rows.offset & rows.column & rows.weight & diagonal & rhs & exports & slots & ghosts;
    }
};

struct Solution {
    Vector x;
    bool cuda = false;

    void serialize(auto& ar, unsigned) {
        ar & x & cuda;
    }
};

enum class Phase { restart, multiply, update };

class Owner : public hpx::components::component_base<Owner> {
    Input data_;
    std::vector<hpx::id_type> sources_;
    Vector x_, residual_, direction_, product_, input_;
#ifdef OCTOII_MCFLD_CUDA
    std::optional<CudaOwner> gpu_;
#endif

    double direction(std::size_t i, double beta) const {
        return std::fma(beta, direction_[i], residual_[i] / data_.diagonal[i]);
    }

public:
    Owner(Input data, bool cuda)
      : data_(std::move(data))
      , x_(cuda ? 0 : data_.rhs.size())
      , residual_(x_.size())
      , direction_(x_.size())
      , product_(x_.size())
      , input_(x_.size() + data_.ghosts) {
        if (cuda) {
#ifdef OCTOII_MCFLD_CUDA
            if (!data_.rhs.empty()) {
                gpu_.emplace(data_.rows, data_.diagonal, data_.rhs, data_.exports, data_.ghosts);
                // Retain only the HPX routing metadata and host ghost buffer.
                Input routing;
                routing.slots = std::move(data_.slots);
                data_ = std::move(routing);
            }
            return;
#else
            throw std::runtime_error("MCFLD CUDA diffusion requested without CUDA support");
#endif
        }
        for (std::size_t i = 0; i < x_.size(); ++i) {
            x_[i] = data_.rhs[i] / data_.diagonal[i];
        }
    }

    // The fields read here are immutable until every multiply action has
    // returned. At restart the only published field is x, so the residual
    // may be replaced locally without a second synchronization.
    Vector read(unsigned slot, bool restart, double beta) const {
#ifdef OCTOII_MCFLD_CUDA
        if (gpu_)
            return gpu_->read(slot, restart, beta);
#endif
        auto const& indices = data_.exports.at(slot);
        Vector values(indices.size());
        for (std::size_t k = 0; k < indices.size(); ++k) {
            int const i = indices[k];
            values[k] = restart ? x_[i] : direction(i, beta);
        }
        return values;
    }

    Dots advance(Phase phase, double scalar, std::vector<hpx::id_type> sources);

    Solution solution() {
#ifdef OCTOII_MCFLD_CUDA
        if (gpu_) {
            auto x = gpu_->solution();
            gpu_.reset();
            return {std::move(x), true};
        }
#endif
        return {std::move(x_), false};
    }

    HPX_DEFINE_COMPONENT_ACTION(Owner, read)
    HPX_DEFINE_COMPONENT_ACTION(Owner, advance)
    HPX_DEFINE_COMPONENT_ACTION(Owner, solution)
};

}    // namespace mcfld::pcg

using McfldDiffusionOwner = hpx::components::component<mcfld::pcg::Owner>;
HPX_REGISTER_COMPONENT(McfldDiffusionOwner, mcfld_diffusion_owner)
HPX_REGISTER_ACTION(mcfld::pcg::Owner::read_action, mcfld_diffusion_read)
HPX_REGISTER_ACTION(mcfld::pcg::Owner::advance_action, mcfld_diffusion_advance)
HPX_REGISTER_ACTION(mcfld::pcg::Owner::solution_action, mcfld_diffusion_solution)

namespace mcfld::pcg {

Dots Owner::advance(Phase phase, double scalar, std::vector<hpx::id_type> sources) {
    if (!sources.empty()) {
        sources_ = std::move(sources);
    }
    Dots dots{};
    if (phase == Phase::update) {
#ifdef OCTOII_MCFLD_CUDA
        if (gpu_)
            return gpu_->update(scalar);
#endif
        for (std::size_t i = 0; i < x_.size(); ++i) {
            direction_[i] = input_[i];
            x_[i] = std::fma(scalar, direction_[i], x_[i]);
            double const r = residual_[i] -= scalar * product_[i];
            dots[0] += r * (r / data_.diagonal[i]);
            dots[1] += r * r;
        }
        return dots;
    }

    bool const restart = phase == Phase::restart;
    std::size_t cursor = x_.size();
    round(
        sources_.size(),
        [&](std::size_t i) {
            return hpx::async<read_action>(sources_[i], data_.slots[i], restart, scalar);
        },
        [&](std::size_t, Vector values) {
            if (values.size() > input_.size() - cursor) {
                throw std::runtime_error("Excess MCFLD diffusion ghost values");
            }
            std::copy(values.begin(), values.end(), input_.begin() + cursor);
            cursor += values.size();
        },
        [&] {
            // Prepare owned entries while the ghost requests are in flight.
            for (std::size_t i = 0; i < x_.size(); ++i) {
                input_[i] = restart ? x_[i] : direction(i, scalar);
            }
        });
    if (cursor != input_.size()) {
        throw std::runtime_error("Missing MCFLD diffusion ghost values");
    }

#ifdef OCTOII_MCFLD_CUDA
    if (gpu_)
        return gpu_->apply(restart, scalar, input_);
#endif
    auto const& rows = data_.rows;
    for (std::size_t i = 0; i < x_.size(); ++i) {
        double ax = data_.diagonal[i] * input_[i];
        for (int k = rows.offset[i]; k < rows.offset[i + 1]; ++k) {
            ax -= rows.weight[k] * input_[rows.column[k]];
        }
        if (restart) {
            double const r = data_.rhs[i] - ax;
            residual_[i] = r;
            dots[0] += r * (r / data_.diagonal[i]);
            dots[1] += r * r;
        } else {
            product_[i] = ax;
            dots[0] += input_[i] * ax;
        }
    }
    return dots;
}

namespace {

    using Routes = std::vector<std::vector<unsigned>>;

    // Allocate a local index for each global row in single-scan owner order.
    // This also fixes the order for scattering the final solution without ever
    // transmitting global indices. Keep each row's original arithmetic order.
    std::vector<Input> partition(DiffusionMatrix const& rows, Vector const& diagonal,
        Vector const& rhs, std::vector<unsigned> const& owners, Routes& routes) {
        auto const n = rhs.size();
        auto const sites = routes.size();
        constexpr auto maxIndex = std::numeric_limits<int>::max();
        if (n > maxIndex || diagonal.size() != n || owners.size() != n ||
            rows.offset.size() != n + 1 || rows.offset.front() != 0 ||
            rows.column.size() != rows.weight.size() || rows.column.size() > maxIndex ||
            rows.offset.back() != static_cast<int>(rows.column.size())) {
            throw std::invalid_argument("Invalid MCFLD diffusion matrix dimensions");
        }
        std::vector<Input> jobs(sites);
        std::vector<int> local(n), counts(sites), nonzeros(sites);
        for (std::size_t i = 0; i < n; ++i) {
            unsigned const site = owners[i];
            if (site >= sites || rows.offset[i] > rows.offset[i + 1] ||
                !(diagonal[i] > 0. && std::isfinite(diagonal[i]) && std::isfinite(rhs[i]))) {
                throw std::invalid_argument("Invalid MCFLD diffusion row");
            }
            local[i] = counts[site]++;
            nonzeros[site] += rows.offset[i + 1] - rows.offset[i];
        }
        for (std::size_t site = 0; site < sites; ++site) {
            auto& job = jobs[site];
            job.diagonal.reserve(counts[site]);
            job.rhs.reserve(counts[site]);
            job.rows.offset.reserve(std::size_t(counts[site]) + 1);
            job.rows.offset.push_back(0);
            job.rows.column.reserve(nonzeros[site]);
            job.rows.weight.reserve(nonzeros[site]);
        }
        for (std::size_t i = 0; i < n; ++i) {
            auto& job = jobs[owners[i]];
            job.diagonal.push_back(diagonal[i]);
            job.rhs.push_back(rhs[i]);
            for (int k = rows.offset[i]; k < rows.offset[i + 1]; ++k) {
                int const j = rows.column[k];
                if (j < 0 || std::size_t(j) >= n || !std::isfinite(rows.weight[k])) {
                    throw std::invalid_argument("Invalid MCFLD diffusion matrix entry");
                }
                job.rows.column.push_back(j);
                job.rows.weight.push_back(rows.weight[k]);
            }
            job.rows.offset.push_back(static_cast<int>(job.rows.column.size()));
        }

        std::vector<int> ghosts, index(n);
        for (unsigned site = 0; site < sites; ++site) {
            auto& job = jobs[site];
            ghosts.clear();
            for (int j : job.rows.column) {
                if (owners[j] != site) {
                    ghosts.push_back(j);
                }
            }
            std::sort(ghosts.begin(), ghosts.end(), [&](int a, int b) {
                return owners[a] != owners[b] ? owners[a] < owners[b] : a < b;
            });
            ghosts.erase(std::unique(ghosts.begin(), ghosts.end()), ghosts.end());
            for (int j : ghosts) {
                unsigned const from = owners[j];
                auto& exports = jobs[from].exports;
                if (routes[site].empty() || routes[site].back() != from) {
                    routes[site].push_back(from);
                    job.slots.push_back(static_cast<unsigned>(exports.size()));
                    exports.emplace_back();
                }
                exports.back().push_back(local[j]);
                index[j] = counts[site] + job.ghosts++;
            }
            for (int& j : job.rows.column) {
                j = owners[j] == site ? local[j] : index[j];
            }
        }
        return jobs;
    }

}    // namespace
}    // namespace mcfld::pcg

namespace mcfld {

CgResult solveDiffusionHpx(DiffusionMatrix const& rows, std::vector<double> const& diagonal,
    std::vector<double>& values, double target, int maxIterations,
    std::vector<unsigned> const& owners, unsigned sites, bool cuda) {
    using namespace pcg;
    auto const localities = hpx::find_all_localities();
    if (!sites || sites != localities.size() || !(target >= 0. && std::isfinite(target)) ||
        maxIterations < 0) {
        throw std::invalid_argument("Invalid MCFLD HPX diffusion parameters");
    }
    // The console is the sole lifetime owner. Peer links never retain each
    // other, and the last action in every phase is drained before unwinding.
    std::vector<hpx::id_type> workers(sites);
    Routes routes(sites);
    std::uint64_t valuesPerApply = 0, readsPerApply = 0, applications = 0;
    {
        auto jobs = partition(rows, diagonal, values, owners, routes);
        for (auto const& job : jobs) {
            valuesPerApply += job.ghosts;
            readsPerApply += job.slots.size();
        }
        pcg::round(
            sites,
            [&](std::size_t i) {
                return hpx::new_<Owner>(localities[i], std::move(jobs[i]), cuda);
            },
            [&](std::size_t i, hpx::id_type id) { workers[i] = std::move(id); }, [] {});
    }

    // Send each list of neighbor IDs only with the first residual. Subsequent
    // rounds carry a command and a scalar and reduce in stable locality order.
    auto reduce = [&](Phase phase, double scalar) {
        Dots sum{};
        pcg::round(
            sites,
            [&](std::size_t i) {
                std::vector<hpx::id_type> neighbors;
                if (!routes.empty()) {
                    neighbors.reserve(routes[i].size());
                    for (unsigned peer : routes[i]) {
                        neighbors.push_back(hpx::unmanaged(workers[peer]));
                    }
                }
                return hpx::async<Owner::advance_action>(
                    workers[i], phase, scalar, std::move(neighbors));
            },
            [&](std::size_t, Dots const& partial) {
                sum[0] += partial[0];
                sum[1] += partial[1];
            },
            [] {});
        if (phase != Phase::update)
            ++applications;
        routes.clear();
        if (!std::isfinite(sum[0]) || !std::isfinite(sum[1]) ||
            (!(sum[0] > 0.) && (phase == Phase::multiply || std::sqrt(sum[1]) > target))) {
            throw std::runtime_error("MCFLD HPX PCG lost positive definiteness");
        }
        return sum;
    };

    auto residual = reduce(Phase::restart, 0.);
    double const initial = std::sqrt(residual[1]);
    double recursive = initial;
    double beta = 0.;
    int iterations = 0;
    while (std::sqrt(residual[1]) > target && iterations < maxIterations) {
        double const denom = reduce(Phase::multiply, beta)[0];
        double const rz = residual[0];
        residual = reduce(Phase::update, rz / denom);
        ++iterations;
        recursive = std::sqrt(residual[1]);
        if (recursive <= target && iterations < maxIterations) {
            // Recompute b - Ax and restart only if the recursive norm was
            // optimistic. The caller performs its own final dimensional check.
            residual = reduce(Phase::restart, 0.);
            beta = 0.;
        } else {
            beta = residual[0] / rz;
        }
    }

    unsigned cudaSites = 0;
    std::vector<Vector> result(sites);
    pcg::round(
        sites, [&](std::size_t i) { return hpx::async<Owner::solution_action>(workers[i]); },
        [&](std::size_t i, Solution part) {
            cudaSites += part.cuda;
            result[i] = std::move(part.x);
        },
        [] {});
    std::vector<std::size_t> cursor(sites);
    for (std::size_t i = 0; i < values.size(); ++i) {
        unsigned const site = owners[i];
        values[i] = result[site][cursor[site]++];
    }
    return {iterations, initial, recursive, cudaSites, applications * valuesPerApply,
        applications * readsPerApply};
}

}    // namespace mcfld
