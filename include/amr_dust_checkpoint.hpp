// Coupled periodic RK gas and FV dust, single-file private checkpoint.
// Only the console opens HDF5. All sites participate in the votes, even
// if their only local state is the replicated octree geometry.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <H5Cpp.h>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_dust_run.hpp"
#include "checkpoint_dataset.hpp"
#include "pending_output.hpp"

namespace dust {

struct CheckpointTraffic : Traffic {
    // Outgoing logical field payload only. Geometry and clock are sent
    // separately. No local copies, votes or HPX framing.
    std::size_t metadata = 0, batches = 0, peakRows = 0;
};

class DustCheckpoint {
    using Run = AdaptiveRun;
    using Block = remap_detail::Mark;
    using Layout = remap_detail::Layout;
    using Gas = amr::Hydro3D;
    static constexpr int modes = kModeSize<3, Gas::order>;
    static constexpr int fields = Gas::State::fieldCount();
    static constexpr std::size_t batch = 64;

    static void require(bool ok) {
        if (!ok) throw std::runtime_error("Invalid coupled gas-dust checkpoint");
    }

    struct Header {
        decltype(std::declval<DustParameters>().signature()) parameters;
        std::array<double, 4> clock;    // steps, time, pending, dust changes
        std::array<double, 3> adaptation{};   // gas threshold, interval, gas changes
        std::vector<Block> gas, dust;

        void serialize(auto &ar, unsigned) {
            ar & parameters & clock & adaptation & gas & dust;
        }

        void check(DustParameters const &input) const {
            require(parameters == input.signature() && adaptation[0] == input.gasThreshold &&
                adaptation[1] == input.gasInterval);
            auto const [steps, time, pending, changes] = clock;
            require(steps > 0 && steps <= Run::lastStep &&
                steps == std::floor(steps) && time > 0 && std::isfinite(time) &&
                (pending == 0 || pending == 1));
            auto const n = std::size_t(steps);
            bool const gas = input.gasDue(n), dust = input.dustDue(n);
            require(!pending || gas || dust);
            auto const valid = [&](double count, int interval, bool due) {
                return count >= 0 && count == std::floor(count) &&
                    count + (pending && due) <= (interval ? n / interval : 0);
            };
            require(valid(changes, input.interval, dust));
            require(valid(adaptation[2], input.gasInterval, gas));
        }

        std::size_t bytes() const {
            return parameters.size() * sizeof(double) + sizeof(clock) + sizeof(adaptation) +
                 (gas.size() + dust.size()) * sizeof(Block);
        }
    };

    // Store only the level and lower corner. The fixed block sizes and
    // finest-width bound make all four coordinates exactly representable.
    static auto blocks(Layout const &layout, Octree grid) {
        std::vector<Block> out;
        out.reserve(layout.size());
        for (auto const &[level, box] : layout) {
            require(level >= 0 && level <= grid.levels);
            Block block{std::uint16_t(level)};
            for (int d = 0; d < 3; ++d) {
                int const i = box.lowerBound(d);
                require(i >= 0 && i < 32768 && i % grid.block == 0 && box.span(d) == grid.block);
                block[d + 1] = std::uint16_t(i);
            }
            out.push_back(block);
        }
        return out;
    }

    static Layout layout(std::vector<Block> const &blocks, Octree grid) {
        Layout result;
        result.reserve(blocks.size());
        for (auto const &[level, x, y, z] : blocks) {
            require(level <= grid.levels);
            amr::PointD<3> const corner{x, y, z};
            int const width = grid.width * amr::refinementPower(level);
            for (int i : corner) require(i % grid.block == 0 && i <= width - grid.block);
            result.push_back({level, amr::Region<3>(grid.block).shift(corner)});
        }
        // The two mesh constructors validate coverage and balance
        // before the first field transfer.
        return result;
    }

    template <bool writing>
    static auto dataset(H5::H5File &file, char const *key, H5::PredType const &type,
        H5::DataSpace const &space) {
        if constexpr (writing) return file.createDataSet(key, type, space);
        auto data = file.openDataSet(key);
        checkpoint::requireDataset(data, space, type, key, file.getFileName());
        return data;
    }

    using Swap = std::pair<std::size_t, std::size_t>;

    // Only the console sees the file order. Normalize the grain slots
    // before the existing strict header check and broadcast, so owners
    // still have to request the same order. Never rewrite other physics.
    static std::vector<Swap> matchGrains(DustParameters const &config,
        std::vector<double> &parameters, std::size_t fixed) {
        // Both formats keep the first pair before the two legacy regrid entries.
        auto const offset = [fixed](std::size_t k) {
            return k ? fixed + 2 * (k - 1) : fixed - 4;
        };
        auto const saved = [&](std::size_t k) {
            auto const i = offset(k);
            return std::pair{parameters[i], parameters[i + 1]};
        };
        auto const wanted = [&](std::size_t k) {
            auto const &g = k ? config.additionalGrains[k - 1] : config.grain;
            return std::pair{g.radius, g.materialDensity};
        };
        auto const n = config.bins();
        bool same = true;
        for (std::size_t k = 0; same && k < n; ++k) same = saved(k) == wanted(k);
        if (same) return {};

        // Break ties by occurrence. Two equal definitions have no
        // further identity in v3 or v4, but their populations can differ.
        auto const sorted = [&](auto const &key) {
            std::vector<std::size_t> order(n);
            std::iota(order.begin(), order.end(), std::size_t{0});
            for (auto k : order) {
                auto const [radius, density] = key(k);
                require(radius > 0 && density > 0 && std::isfinite(radius) && std::isfinite(density));
            }
            std::sort(order.begin(), order.end(), [&](auto a, auto b) {
                return std::pair{key(a), a} < std::pair{key(b), b};
            });
            return order;
        };
        std::vector<std::size_t> destination(n);
        {
            auto const from = sorted(saved), to = sorted(wanted);
            for (std::size_t i = 0; i < n; ++i) {
                require(saved(from[i]) == wanted(to[i]));
                destination[from[i]] = to[i];
            }
        }

        // Resolve each cycle once. Reuse these transpositions for all
        // cell rows in the existing HDF5 receive buffers.
        std::vector<Swap> swaps;
        for (std::size_t i = 0; i < n; ++i) {
            while (destination[i] != i) {
                auto const j = destination[i];
                std::swap(destination[i], destination[j]);
                std::swap(parameters[offset(i)], parameters[offset(j)]);
                std::swap(parameters[offset(i) + 1], parameters[offset(j) + 1]);
                swaps.emplace_back(i, j);
            }
        }
        return swaps;
    }

    template <bool writing>
    static std::vector<Swap> header(H5::H5File &file, DustParameters const &config,
        Header &h, bool thermal) {
        auto const values = [&](char const *name, auto &row) {
            auto const &type = H5::PredType::NATIVE_DOUBLE;
            hsize_t const n = row.size();
            auto data = dataset<writing>(file, name, type, H5::DataSpace(1, &n));
            if constexpr (writing) data.write(row.data(), type);
            else data.read(row.data(), type);
        };
        // Keep cold v1-v3 files intact. In v4 each bin adds its thermal
        // energy immediately after its momenta in dust_conserved.
        bool const adaptive = config.gasInterval != 0;
        bool const multiple = config.bins() > 1;
        auto const key = thermal ? "gas_dust_rk_v4" : multiple ? "gas_dust_rk_v3" :
            adaptive ? "gas_dust_rk_v2" : "gas_dust_rk_v1";
        std::vector<Swap> swaps;
        if constexpr (writing) values(key, h.parameters);
        else {
            require(file.nameExists("gas_dust_rk_v1") == (!thermal && !multiple && !adaptive));
            require(file.nameExists("gas_dust_rk_v2") == (!thermal && !multiple && adaptive));
            require(file.nameExists("gas_dust_rk_v3") == (!thermal && multiple));
            require(file.nameExists("gas_adaptation") == adaptive);
            auto const fixed = config.fixedSignature().size();
            h.parameters.resize(fixed + 2 * config.additionalGrains.size());
            values(key, h.parameters);
            if (multiple) swaps = matchGrains(config, h.parameters, fixed);
        }
        if (adaptive) values("gas_adaptation", h.adaptation);
        values("clock", h.clock);
        h.check(config);
        auto const geometry = [&](char const *name, Octree grid, std::vector<Block> &list) {
            static_assert(sizeof(Block) == 4 * sizeof(std::uint16_t));
            auto const &type = H5::PredType::NATIVE_UINT16;
            hsize_t shape[] = {list.size(), 4};
            if constexpr (!writing) {
                auto space = file.openDataSet(name).getSpace();
                require(space.getSimpleExtentNdims() == 2);
                space.getSimpleExtentDims(shape);
                hsize_t const side = grid.width * amr::refinementPower(grid.levels) / grid.block;
                require(shape[0] > 0 && shape[0] <= side * side * side &&
                    shape[0] <= std::numeric_limits<int>::max() && shape[1] == 4);
            }
            auto data = dataset<writing>(file, name, type, H5::DataSpace(2, shape));
            if constexpr (writing) data.write(list.data(), type);
            else {
                list.resize(shape[0]);
                data.read(list.data(), type);
            }
        };
        geometry("gas_blocks", config.gas, h.gas);
        geometry("dust_blocks", config.dust, h.dust);
        return swaps;
    }

    template <bool writing, bool gas>
    static void row(auto &mesh, std::size_t patch, std::size_t cell, auto data) {
        auto const transfer = [&](auto &value) {
            if constexpr (writing) data.front() = value;
            else value = data.front();
            require(std::isfinite(value));
            data = data.subspan(1);
        };
        if constexpr (gas) {
            Gas::State mean;
            auto &u = mesh.state(patch);
            for (int f = 0; f < fields; ++f) {
                for (int m = 0; m < modes; ++m) transfer(u[f][m][cell]);
                mean[f] = u[f][0][cell];
            }
            require(mean.sanityCheck());
            double const e = mean.recoverInternalEnergy(mean.energyResidual(1 / mean[3]));
            require(e > 0 && std::isfinite(e));
        } else {
            bool const thermal = data.size() == 5 * mesh.bins();
            for (auto &u : mesh.cell(patch, cell)) {
                transfer(u.rho);
                for (auto &m : u.momentum) transfer(m);
                if (thermal) transfer(u.thermal);
                validate(u);
            }
        }
    }

    static void reorder(std::span<double> rows, std::size_t columns, std::size_t stride,
        std::span<Swap const> swaps) {
        if (swaps.empty()) return;
        while (!rows.empty()) {
            for (auto const &[x, y] : swaps) {
                auto const first = rows.subspan(x * stride, stride);
                std::swap_ranges(first.begin(), first.end(), rows.begin() + y * stride);
            }
            rows = rows.subspan(columns);
        }
    }

    // Physical patch order is independent of owner labels. Combine all
    // pieces for a remote owner into one packet per window, without IDs.
    template <bool writing, bool gas>
    static void stream(Links const &links, H5::H5File *file, auto &mesh, CheckpointTraffic &stats,
        bool thermal = false, std::span<Swap const> swaps = {}) {
        // Each dust row is a whole cell, keeping packet count independent
        // of the number of grain sizes.
        std::size_t columns = fields * modes;
        std::size_t const stride = 4 + thermal;
        if constexpr (!gas) columns = stride * mesh.bins();
        auto const cells = std::size_t(mesh.region(0).box.volume());
        auto const count = cells * mesh.size();
        auto const &type = H5::PredType::NATIVE_DOUBLE;
        std::optional<H5::DataSet> data;
        Links::checked([&] {
            if (links.me) return;
            hsize_t const shape[] = {count, columns};
            data.emplace(dataset<writing>(*file, gas ? "gas_modes" : "dust_conserved",
                type, H5::DataSpace(2, shape)));
        });
        std::vector<Links::Peer> peers(links.sites);
        for (std::size_t start = 0; start < count; start += batch) {
            auto const end = std::min(count, start + batch);
            ++stats.batches;
            stats.peakRows = std::max(stats.peakRows, end - start);
            // A peer can disappear from subsequent windows. Retaining
            // its previous receive buffer would cost a window per site.
            for (auto &peer : peers) peer = {};
            // Each locality only needs the runs touching it. The console
            // reads or writes contiguous ranges directly in the peer buffers.
            auto const visit = [&](auto const &piece) {
                for (auto i = start; i < end;) {
                    auto const owner = mesh.owner(i / cells);
                    auto j = std::min(end, (i / cells + 1) * cells);
                    while (j < end && mesh.owner(j / cells) == owner)
                        j = std::min(end, j + cells);
                    piece(owner, i, j);
                    i = j;
                }
            };
            visit([&](std::size_t owner, auto a, auto b) {
                if (links.me && owner != links.me) return;
                peers[links.me ? 0 : owner].expected += columns * (b - a);
            });
            for (std::size_t p = 0; p < peers.size(); ++p) {
                auto &peer = peers[p];
                if (!peer.expected) continue;
                bool const local = !p && !links.me;
                bool const sender = writing ? links.me != 0 : links.me == 0;
                if (local || sender) {
                    peer.data.reserve(peer.expected);
                    peer.expected = 0;
                }
            }
            auto const local = [&](std::size_t owner, auto a, auto b) {
                if (owner != links.me) return;
                for (auto i = a; i < b; ++i) {
                    if constexpr (writing)
                        row<true, gas>(mesh, i / cells, i % cells, peers[0].append(columns));
                    else
                        row<false, gas>(mesh, i / cells, i % cells, peers[0].take(columns));
                }
            };
            auto const disk = [&] {
                if (links.me) return;
                auto space = data->getSpace();
                visit([&](std::size_t owner, auto a, auto b) {
                    hsize_t const offset[] = {a, 0}, shape[] = {b - a, columns};
                    space.selectHyperslab(H5S_SELECT_SET, shape, offset);
                    H5::DataSpace slab(2, shape);
                    auto &peer = peers[owner];
                    auto const size = (b - a) * columns;
                    if constexpr (writing) data->write(peer.take(size).data(), type, slab, space);
                    else {
                        auto rows = peer.append(size);
                        data->read(rows.data(), type, slab, space);
                        if constexpr (!gas) reorder(rows, columns, stride, swaps);
                    }
                });
            };
            Links::checked([&] {
                if constexpr (writing) visit(local);
                else disk();
            });
            // Keep the console's local segment out of the channel.
            std::vector<double> own;
            if (!links.me) own.swap(peers[0].data);
            Links::checked([&] {
                links.exchange(peers, 4, stats);
                if (!links.me) own.swap(peers[0].data);
                if constexpr (writing) disk();
                else visit(local);
            });
        }
        Links::checked([&] {
            if (data) data->close();
        });
    }

public:
    static CheckpointTraffic save(Links const &links, Run const &run, std::string const &path) {
        output_detail::PendingOutput temp(path + ".tmp");
        std::unique_ptr<H5::H5File> file;
        Header h{run.signature_, {double(run.steps()), run.time(), double(run.pending()),
            double(run.changes())}, {run.parameters_.gasThreshold,
                double(run.parameters_.gasInterval), double(run.gasChanges())}, {}, {}};
        CheckpointTraffic stats;
        auto const hasThermal = [&] {
            auto const &dust = run.leaves();
            for (std::size_t p = 0; p < dust.size(); ++p)
                for (auto const &u : dust.state(p))
                    if (u.thermal) return true;
            return false;
        };
        bool thermal;
        if (links.sites > 1) {
            // Agree on the entire physical signature and accepted clock,
            // including the phase, before opening a file or routing fields.
            std::vector<Header> out;
            if (!links.me) {
                stats.metadata = h.bytes() * (links.sites - 1);
                out.push_back(h);
            }
            auto const rows = links.gatherTiles(std::move(out));
            // Signal remote thermal fields in the existing header vote.
            thermal = Links::checkedAny([&] {
                auto const &root = rows.front().front();
                require(h.clock == root.clock && h.parameters == root.parameters &&
                    h.adaptation == root.adaptation);
                return hasThermal();
            });
        } else thermal = hasThermal();
        Links::checked([&] {
            h.check(run.parameters_);
            run.gas_->checkOwnedRestart(true);
            if (links.me) return;
            h.gas = blocks(run.gas().layout(), run.parameters_.gas);
            h.dust = blocks(run.leaves().layout(), run.parameters_.dust);
            file = std::make_unique<H5::H5File>(temp.path, H5F_ACC_EXCL);
            temp.owned = true;
            header<true>(*file, run.parameters_, h, thermal);
            std::vector<Block>().swap(h.gas);
            std::vector<Block>().swap(h.dust);
        });
        stream<true, true>(links, file.get(), run.gas(), stats);
        stream<true, false>(links, file.get(), run.leaves(), stats, thermal);
        Links::checked([&] {
            if (links.me) return;
            file->close();
            temp.publish(path);
        });
        return stats;
    }

    // The last owner callback is a local veto only. Both meshes, their
    // plans and the phase become visible through one no-throw pointer swap.
    static CheckpointTraffic restore(Links const &links, std::unique_ptr<Run> &live,
        std::string const &path, DustParameters const &config, bool reversed, auto const &check) {
        std::unique_ptr<H5::H5File> file;
        std::vector<Header> out;
        std::vector<Swap> swaps;
        bool const thermal = Links::checkedAny([&] {
            if (links.me) return false;
            file = std::make_unique<H5::H5File>(path, H5F_ACC_RDONLY);
            bool const v4 = file->nameExists("gas_dust_rk_v4");
            swaps = header<false>(*file, config, out.emplace_back(), v4);
            return v4;
        });
        CheckpointTraffic stats;
        std::unique_ptr<Run> next;
        {
            // This is the sole replicated message. It contains geometry
            // and scalars only, and all incoming peer lists but one are empty.
            if (links.sites > 1) {
                if (!links.me) stats.metadata = out.front().bytes() * (links.sites - 1);
                auto all = links.gatherTiles(std::move(out));
                out = std::move(all.front());
            }
            auto const &h = out.at(0);
            Layout gas, dust;
            Links::checked([&] {
                h.check(config);
                gas = layout(h.gas, config.gas);
                dust = layout(h.dust, config.dust);
            });
            auto const [steps, time, pending, changes] = h.clock;
            next = Run::open(config, gas, std::move(dust), reversed, time,
                std::size_t(steps), bool(pending), std::size_t(changes), std::size_t(h.adaptation[2]));
        }
        stream<false, true>(links, file.get(), next->gas(), stats);
        stream<false, false>(links, file.get(), next->leaves(), stats, thermal, swaps);
        Links::checked([&] {
            if (file) file->close();
            // Finite coefficients and admissible averages alone do not
            // guarantee admissible density and energy at every DG node.
            next->gas().checkOwnedRestart(true);
        });
        if constexpr (!std::is_same_v<std::remove_cvref_t<decltype(check)>, std::nullptr_t>)
            Links::checked([&] { check(std::as_const(*next), std::as_const(stats)); });
        live.swap(next);
        return stats;
    }

    static CheckpointTraffic restore(Links const &links, std::unique_ptr<Run> &live,
        std::string const &path, DustParameters const &config, bool reversed = false) {
        return restore(links, live, path, config, reversed, nullptr);
    }
};

}    // namespace dust
