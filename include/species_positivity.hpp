// The owner traversal and HPX collectives stay on the calling task. The
// positivity decisions and every transfer of partial density run on CUDA.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <exception>
#include <iterator>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <valarray>
#include <vector>

#include "cuda_species_positivity.hpp"
#include "species.hpp"

namespace astro_cuda::species_device {

template <int D, int P, Degree G>
bool limit(::species::Field& field, int count, auto const& gas,
    ::species::Field const* reference = nullptr) {
    constexpr int modes = kModeSize<D, P, G>;
    constexpr int controls = kSquareSize<D, P>;
    if (!field.cells || !count)
        return false;
    if (count == 1) {
        std::copy_n(std::begin(gas[0]), field.cells, field.density.data());
        for (int m = 1; m < modes; ++m)
            std::copy_n(std::begin(gas[m]), field.cells, field.higher.data() + (m - 1) * field.cells);
        return false;
    }
    // Generate columns once from the same transform as Field::limit.
    static positivity::Basis const table = [] {
        positivity::Basis result{modes, controls, {}};
        result.coefficients.resize(modes * controls);
        for (int m = 0; m < modes; ++m) {
            std::array<double, modes> unit{};
            unit[m] = 1.;
            auto const net = dgLegendre2Bernstein<double, D, P, G>(unit);
            for (int q = 0; q < controls; ++q)
                result.coefficients[q * modes + m] = net[q];
        }
        return result;
    }();
    std::array<double const*, modes> rows;
    for (int m = 0; m < modes; ++m)
        rows[m] = std::begin(gas[m]);
    return positivity::limit(table, field.cells, count, rows.data(), field.density.data(),
        field.higher.data(), reference ? reference->density.data() : nullptr);
}

namespace positivity {

struct Patch {
    ::species::Block* block;
    std::size_t start;
};

// Preserve the serial order of contributions, even when both sides of a
// boundary refer to the same cell. No device atomic adds are needed. Only
// a donor sweep or an unusually small gas remainder needs this topology.
inline std::vector<Patch> connect(Transport& work, std::vector<Patch> const& owners,
    std::size_t cells, int count, auto const& faces, bool donor, bool correct) {
    using ::species::Block;
    using ::species::Transfer;
    std::unordered_map<Block*, std::size_t> offsets;
    for (auto const& patch : owners)
        offsets.emplace(patch.block, patch.start);
    std::vector<Patch> ghosts;
    std::size_t all = cells, n = 0;
    std::vector<std::size_t> ends(cells);
    auto const add = [&](Block& b, std::size_t i) {
        auto const [it, inserted] = offsets.try_emplace(&b, all);
        if (inserted) {
            if (!b.remote)
                throw std::logic_error("Unknown CUDA species face owner");
            ghosts.push_back({&b, all});
            all += b.cells;
        }
        if (!b.remote)
            ++ends[it->second + i];
    };
    faces([&](Block& l, std::size_t i, double, Block& r, std::size_t j, double, Transfer = {}) {
        add(l, i);
        add(r, j);
        ++n;
    });
    work.reserve(all, n, donor, correct);
    std::size_t size = 0;
    for (auto& end : ends)
        end = std::exchange(size, size + end);
    std::vector<std::size_t> entries(size);
    // Avoid a second full copy of all the per-species face transfers.
    std::size_t const width = correct ? count : 0;
    auto const capacity = std::min(n, std::max<std::size_t>(1, (1u << 18) / (6 + width)));
    std::vector<Edge> list;
    list.reserve(capacity);
    std::vector<double> values(capacity * width);
    std::size_t first = 0;
    auto const flush = [&] {
        work.edges(first, list.size(), list.data(), correct ? values.data() : nullptr);
        first += list.size();
        list.clear();
    };
    faces([&](Block& l, std::size_t i, double fl, Block& r, std::size_t j, double fr,
              Transfer t = {}) {
        auto const left = offsets.at(&l) + i, right = offsets.at(&r) + j;
        auto const side = 2 * (first + list.size());
        if (left < cells)
            entries[ends[left]++] = side;
        if (right < cells)
            entries[ends[right]++] = side + 1;
        if (correct) {
            if (!t.values)
                throw std::logic_error("Missing CUDA species face transfer");
            for (int s = 0; s < count; ++s)
                values[list.size() * width + s] = t[s];
        }
        list.push_back({left, right, fl, fr, t.left, t.right});
        if (list.size() == capacity)
            flush();
    });
    if (!list.empty())
        flush();
    work.connect(ends.data(), entries.data(), entries.size());
    return ghosts;
}

}    // namespace positivity

template <class Coordinate = ::species::Local, class Validate = std::nullptr_t,
    class Finalize = std::nullptr_t>
void advect(int count, auto const& blocks, auto const& faces, bool retainFluxes = false,
    Coordinate const& coordinate = {}, Validate const& validate = {}, Finalize const& finalize = {}) {
    using ::species::Block;
    using ::species::Phase;
    if (!count)
        return;
    if (count == 1) {
        blocks([](Block& b, auto const& rho) {
            std::copy_n(std::begin(rho), b.cells, b.density.begin());
        });
        return;
    }
    // A local CUDA failure must not strand a peer in the next collective.
    // Carry it to the next max (2) or donor min (-2), outside the ordinary
    // flag and step ranges. Even a failed halo producer joins that exchange;
    // the subsequent reduction then prevents every owner from committing.
    std::exception_ptr failure;
    auto const run = [&](auto const& local) {
        if (!failure) {
            try {
                local();
            } catch (...) {
                failure = std::current_exception();
            }
        }
    };
    auto const check = [&](double status) {
        if (failure)
            std::rethrow_exception(failure);
        if (status > 1.)
            throw std::runtime_error("CUDA species transport failed on another owner");
    };
    std::vector<positivity::Patch> owners;
    std::optional<positivity::Transport> work;
    std::size_t cells = 0;
    bool dg = true, trouble = false, old = false;
    run([&] {
        blocks([&](Block& b, auto const&) {
            owners.push_back({&b, cells});
            cells += b.cells;
            dg = b.started;
            trouble |= b.started && b.limited;
        });
        work.emplace(cells, count);
        old = !dg || trouble;
        std::size_t start = 0;
        blocks([&](Block& b, auto const& rho) {
            if (!dg)
                b.trial.density.resize(b.density.size());
            work->load(start, b.cells, old ? b.density.data() : b.trial.density.data(),
                std::begin(rho));
            start += b.cells;
        });
        if (!old)
            trouble = work->negative();
    });
    // An idle owner must enter the same collectives in the same order.
    double const global = coordinate(Phase::trouble, failure ? 2. : trouble);
    check(global);
    trouble = global != 0;
    if (!dg || trouble) {
        std::vector<positivity::Patch> ghosts;
        run([&] {
            if (!old)
                for (auto const& [b, offset] : owners)
                    work->load(offset, b->cells, b->density.data());
            ghosts = positivity::connect(*work, owners, cells, count, faces, true, trouble);
        });
        auto const publish = [&] {
            if (!ghosts.empty())
                for (auto const& [b, offset] : owners)
                    work->send(offset, b->cells, b->increments[0].density.data());
        };
        double remaining = 1.;
        while (remaining > 0) {
            double step = -2.;
            run([&] { step = work->step(remaining); });
            bool ready = false;
            // HPX calls prepare after reducing the step but before packing
            // the donor halo. Reuse the dead first stage as host staging.
            auto const prepare = [&](double value) {
                run([&] {
                    work->fractions(value);
                    publish();
                    ready = true;
                });
            };
            if constexpr (std::is_invocable_v<Coordinate const&, Phase, double, decltype(prepare)>) {
                step = coordinate(Phase::donor, step, prepare);
            } else {
                if constexpr (!std::is_same_v<Coordinate, ::species::Local>) {
                    // Two-argument callbacks use the original owner means
                    // and totals to pack the existing donor protocol.
                    run([&] {
                        for (auto const& [b, offset] : owners)
                            work->save(offset, b->cells, b->trial.density.data(), b->total());
                    });
                }
                step = coordinate(Phase::donor, failure ? -2. : step);
            }
            if (step < 0) {
                check(-step);
                throw std::domain_error("Species donor has no mass");
            }
            if (!(remaining - step < remaining))
                throw std::runtime_error("Species transport stalled");
            run([&] {
                if (!ready)
                    work->fractions(step);
                for (auto const& [b, offset] : ghosts)
                    work->receive(offset, b->cells, b->density.data());
                work->sweep();
            });
            remaining -= step;
        }
        if (trouble) {
            run([&] {
                work->budgets();
                publish();
            });
            coordinate(Phase::budget, 0.);
            run([&] {
                for (auto const& [b, offset] : ghosts)
                    work->receive(offset, b->cells, b->increments[0].density.data());
                work->correct();
            });
        }
    }
    bool invalid = false;
    run([&] {
        invalid = work->invalid();
        if (invalid && dg && !trouble) {
            // Near evacuation, repeat the check with the incident mass bound.
            // Reload the original means so roundoff is only assigned once.
            positivity::connect(*work, owners, cells, count, faces, false, false);
            for (auto const& [b, offset] : owners)
                work->load(offset, b->cells, b->trial.density.data());
            invalid = work->invalid();
        }
        if (!invalid) {
            for (auto const& [b, offset] : owners)
                work->save(offset, b->cells, b->trial.density.data());
            // A failed modal projection must reach the existing balance
            // reduction before any owner swaps in the new composition.
            if constexpr (!std::is_same_v<Finalize, std::nullptr_t>)
                finalize();
        }
    });
    double const status = coordinate(Phase::balance, failure ? 2. : invalid);
    check(status);
    if (status)
        throw std::runtime_error("Species transfer differs from the gas mass balance");
    if constexpr (!std::is_same_v<Validate, std::nullptr_t>)
        validate();
    for (auto const& patch : owners) {
        auto* b = patch.block;
        b->density.swap(b->trial.density);
        if (dg)
            b->higher.swap(b->trial.higher);
        b->started = false;
        if (!retainFluxes)
            b->storage.clear();
    }
}

}    // namespace astro_cuda::species_device
