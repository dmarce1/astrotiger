// Versioned, completed-step HDF5 restart for the mapped modal Euler disk.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <H5Cpp.h>
#include <boost/crc.hpp>

#include "checkpoint_dataset.hpp"
#include "coord/amr_checkpoint_disk.hpp"
#include "pending_output.hpp"

namespace coord::adaptivity {

class DiskCheckpoint {
    using Run = DiskEuler;
    using Op = Run::Op;
    using Count = Run::Count;
    using Parameters = Run::Parameters;
    using Ledger = Run::Ledger;
    static constexpr Count version = 1;
    static constexpr std::size_t columns = Op::fields * Op::Cell::count;
    static_assert(std::endian::native == std::endian::little && sizeof(double) == 8 &&
        std::numeric_limits<double>::is_iec559);
    static_assert(std::is_trivially_copyable_v<Op::Modes> &&
        std::is_standard_layout_v<Op::Modes> && sizeof(Op::Modes) == columns * sizeof(double));

    static void require(bool ok, char const *what) {
        if (!ok) throw std::runtime_error(std::string("Invalid disk checkpoint: ") + what);
    }

    // Only contiguous, fully allocated, fixed-type arrays belong to v1.
    // Check both large datasets before allocating the first leaf.
    template <bool Write>
    struct Archive {
        H5::H5File &file;
        boost::crc_32_type crc{};

        H5::DataSet table(char const *name, hsize_t rows, hsize_t width,
            H5::PredType const &type) const {
            hsize_t const dims[]{rows, width};
            H5::DataSpace const space(2, dims);
            if constexpr (Write) return file.createDataSet(name, type, space);
            // A dataset's raw storage properties do not describe links to
            // another file. Check each root-level name before following it.
            require(file.getLinkInfo(name).type == H5L_TYPE_HARD, "indirect dataset link");
            auto data = file.openDataSet(name);
            ::checkpoint::requireDataset(data, space, type, name, file.getFileName());
            auto const properties = data.getCreatePlist();
            auto const offset = data.getOffset();
            auto const size = file.getFileSize();
            auto const bytes = rows * width * type.getSize();
            require(properties.getLayout() == H5D_CONTIGUOUS &&
                !properties.getExternalCount() && data.getStorageSize() == bytes &&
                offset <= size && bytes <= size - offset, name);
            return data;
        }

        template <class T, std::size_t N>
        void row(char const *name, std::array<T, N> &values, bool checksum = true) {
            static_assert(std::is_same_v<T, Count> || std::is_same_v<T, double>);
            auto const &type = std::is_same_v<T, Count> ? H5::PredType::NATIVE_UINT64
                                                       : H5::PredType::NATIVE_DOUBLE;
            auto data = table(name, 1, N, type);
            if constexpr (Write) data.write(values.data(), type);
            else data.read(values.data(), type);
            if (checksum) crc.process_bytes(values.data(), N * sizeof(T));
            data.close();
        }

        void expected(char const *name, auto const &signature) {
            auto values = signature;
            row(name, values);
            if constexpr (!Write) require(values == signature, name);
        }

        void finish() {
            std::array<Count, 1> word{crc.checksum()};
            row("crc32", word, false);
            require(word[0] == crc.checksum(), "checksum");
        }
    };

    template <bool Write>
    static void controls(Archive<Write> &io, Parameters const &p, double pressureSwitch) {
        // The dataset name fixes the equation set, boundary data, Riemann
        // solver, RK and tagging protocol. The version fixes mode/field order.
        io.expected("octoII_disk_contact_modal_euler_llf_ssprk3",
            std::array<Count, 9>{version, Root<2>::version, 2, 2, Op::fields, Op::Cell::count,
                5, 3, Parameters::events});
        io.expected("parameters", std::array{double(p.level), p.cfl, p.finish, p.refineRadius,
            p.wedgeRadius, p.center[0], p.center[1], p.velocity[0], p.velocity[1], p.pressure,
            p.amplitude, p.decay, pressureSwitch});
        io.expected("disk", std::array{p.core, p.radius});
        // Store every face, including physical faces. Validate against the
        // canonical disk before using its reciprocal links to build mortars.
        auto const mesh = forest::coreWedges<2>();
        std::array<Count, 10> roots{};
        std::array<double, 20 * 8> links{};
        for (Index r = 0; r < 5; ++r) {
            roots[2 * r] = r;
            roots[2 * r + 1] = Count(Root<2>::disk(r, p.core, p.radius).kind());
            for (int f = 0; f < 4; ++f) {
                auto const &link = mesh.link({r, f});
                auto const row = std::array{double(r), double(f), double(link.kind),
                    double(link.peer.root), double(link.peer.face), double(link.orientation.axis[0]),
                    link.shift[0], link.shift[1]};
                std::copy(row.begin(), row.end(), links.begin() + 8 * (4 * r + f));
            }
        }
        io.expected("roots", roots);
        io.expected("connections", links);
    }

    static void clock(Parameters const &p, Ledger const &h, Count count) {
        auto const base = Count{5} << (2 * p.level);
        auto const maximum = base * 16;
        require(h.event <= Parameters::events && h.steps >= h.event &&
            h.steps <= std::numeric_limits<std::uint32_t>::max() && h.retries <= 12 * h.steps &&
            std::isfinite(h.time) && h.time >= p.eventTime(h.event) &&
            (h.event == Parameters::events ? h.time == p.finish : h.time < p.eventTime(h.event + 1)) &&
            h.lastDt >= 0 && h.lastDt <= h.time && h.minTheta >= 0 && h.minTheta <= 1 &&
            (h.steps == 0) == (h.time == 0) && (h.steps == 0) == (h.lastDt == 0),
            "clock or event phase");
        require(count <= maximum && count <= std::numeric_limits<Index>::max() &&
            h.splits <= maximum * (h.event + 2) && h.merges <= h.splits &&
            h.limited <= 4 * h.splits + h.merges && count == base + 3 * (h.splits - h.merges),
            "generation counts");
    }

    template <bool Write>
    static void history(Archive<Write> &io, Parameters const &p, Ledger &h, Count &count) {
        std::array counts{count, h.steps, h.event, h.splits, h.merges, h.limited, h.retries};
        io.row("counts", counts);
        std::array times{h.time, h.lastDt, h.minTheta};
        io.row("clock", times);
        if constexpr (!Write) {
            count = counts[0];
            h.steps = counts[1];
            h.event = counts[2];
            h.splits = counts[3];
            h.merges = counts[4];
            h.limited = counts[5];
            h.retries = counts[6];
            h.time = times[0];
            h.lastDt = times[1];
            h.minTheta = times[2];
        }
        clock(p, h, count);

        // Keep extended-precision accumulators exactly, without storing ABI
        // padding. A value that cannot round-trip through two doubles fails.
        auto const amount = [&](char const *name, Run::Amount &values) {
            std::array<double, 2 * Op::fields> parts{};
            if constexpr (Write) {
                for (int f = 0; f < Op::fields; ++f) {
                    parts[2 * f] = double(values[f]);
                    parts[2 * f + 1] = double(values[f] - parts[2 * f]);
                }
            }
            io.row(name, parts);
            for (int f = 0; f < Op::fields; ++f) {
                auto const hi = parts[2 * f], lo = parts[2 * f + 1];
                auto const x = static_cast<long double>(hi) + lo;
                require(std::isfinite(x) && double(x) == hi && x - hi == lo, name);
                if constexpr (Write) require(x == values[f], name);
                else values[f] = x;
            }
        };
        amount("initial", h.initial);
        amount("boundary", h.boundary);
        amount("source", h.source);
        amount("remap", h.remap);
        amount("limiter", h.limiter);
    }

    template <bool Write>
    static void leaves(Archive<Write> &io, H5::DataSet &data, Count count, auto &layout, int base) {
        // Fixed-size batches avoid a second leaf array on write and do not
        // rely on the in-memory representation of Leaf.
        constexpr Count batch = 128;
        std::array<std::array<Index, 4>, batch> rows;
        auto const &type = H5::PredType::NATIVE_UINT32;
        auto fileSpace = data.getSpace();
        for (Count i = 0; i < count; i += batch) {
            auto const n = std::min(batch, count - i);
            hsize_t const start[]{i, 0}, shape[]{n, 4};
            H5::DataSpace const memory(2, shape);
            fileSpace.selectHyperslab(H5S_SELECT_SET, shape, start);
            if constexpr (Write) {
                for (Count j = 0; j < n; ++j) {
                    auto const &v = layout.leaf(i + j);
                    rows[j] = {v.root, Index(v.level), Index(v.lower[0]), Index(v.lower[1])};
                }
                data.write(rows.data(), type, memory, fileSpace);
            } else {
                data.read(rows.data(), type, memory, fileSpace);
                for (Count j = 0; j < n; ++j) {
                    auto const [r, l, x, y] = rows[j];
                    require(r < 5 && l >= Index(base) && l <= Index(base + 2) &&
                        x < (1u << l) && y < (1u << l), "leaf identity");
                    layout.push_back({r, int(l), {int(x), int(y)}});
                }
            }
            io.crc.process_bytes(rows.data(), n * sizeof(rows[0]));
        }
        data.close();
    }

    static void validate(Run const &run) {
        require(run.field_.size() == run.op_.size(), "field size");
        Run::Amount total{};
        for (Index i = 0; i < run.op_.size(); ++i) {
            auto const &cell = run.op_.cell(i);
            auto trial = run.field_[i];
            for (auto const &mode : trial)
                for (double v : mode) require(std::isfinite(v), "nonfinite mode");
            require(modal::Euler<2>{}.limit(cell, trial) == 1., "inadmissible modes");
            auto const q = cell.integral(trial);
            for (int f = 0; f < Op::fields; ++f) total[f] += q[f];
        }
        auto const &h = run.ledger_;
        constexpr auto eps = std::numeric_limits<double>::epsilon();
        for (int f = 0; f < Op::fields; ++f) {
            auto const scale = 1 + std::abs(h.initial[f]) + std::abs(h.boundary[f]);
            auto const deficit = total[f] - h.initial[f] + h.boundary[f] - h.remap[f];
            require(std::isfinite(scale) && h.source[f] == 0 &&
                std::abs(h.remap[f]) <= 128 * eps * scale &&
                std::abs(h.limiter[f]) <= 128 * eps * scale &&
                std::abs(deficit) <= (128. + 8. * h.steps) * eps * scale,
                "physical ledger");
        }
    }

    static Run read(H5::H5File &file, Parameters const &p) {
        Archive<false> io{file};
        controls(io, p, getOptions().hydro.dualEnergy.pressureSwitch);
        Count count = 0;
        Ledger h;
        history(io, p, h, count);
        auto layout = io.table("leaves", count, 4, H5::PredType::NATIVE_UINT32);
        auto fields = io.table("modes", count, columns, H5::PredType::NATIVE_DOUBLE);
        std::vector<Leaf<2>> cells;
        cells.reserve(count);
        leaves(io, layout, count, cells, p.level);
        // The operator validates Morton coverage, 2:1 balance and geometry
        // before any coefficients are admitted.
        Run trial(p, h, std::move(cells));
        fields.read(trial.field_.data(), H5::PredType::NATIVE_DOUBLE);
        fields.close();
        io.crc.process_bytes(trial.field_.data(), count * sizeof(Op::Modes));
        validate(trial);
        io.finish();
        return trial;
    }

public:
    static void save(std::string const &path, Run const &run) {
        require(run.pressureSwitch_ == getOptions().hydro.dualEnergy.pressureSwitch &&
            std::isfinite(run.pressureSwitch_), "dual energy setting");
        validate(run);
        output_detail::PendingOutput pending(path + ".tmp");
        try {
            H5::H5File file(pending.prepare(), H5F_ACC_EXCL);
            pending.claim();
            Archive<true> io{file};
            controls(io, run.params_, run.pressureSwitch_);
            Count count = run.op_.size();
            auto h = run.ledger_;
            history(io, run.params_, h, count);
            auto layout = io.table("leaves", count, 4, H5::PredType::NATIVE_UINT32);
            leaves(io, layout, count, run.op_, run.params_.level);
            auto fields = io.table("modes", count, columns, H5::PredType::NATIVE_DOUBLE);
            fields.write(run.field_.data(), H5::PredType::NATIVE_DOUBLE);
            fields.close();
            io.crc.process_bytes(run.field_.data(), count * sizeof(Op::Modes));
            io.finish();
            file.close();
        } catch (H5::Exception const &error) {
            throw std::runtime_error("Disk checkpoint write failed: " + error.getDetailMsg());
        }
        pending.publish(path);
    }

    static Run load(std::string const &path, Parameters const &expected) {
        Run::checked(expected);
        try {
            H5::H5File file(path, H5F_ACC_RDONLY);
            auto result = read(file, expected);
            file.close();
            return result;
        } catch (H5::Exception const &error) {
            throw std::runtime_error("Disk checkpoint read failed: " + error.getDetailMsg());
        }
    }

    static void restore(std::string const &path, Run &live) {
        static_assert(std::is_nothrow_move_assignable_v<Run>);
        require(live.pressureSwitch_ == getOptions().hydro.dualEnergy.pressureSwitch,
            "dual energy setting");
        live = load(path, live.parameters());
    }
};

}    // namespace coord::adaptivity
