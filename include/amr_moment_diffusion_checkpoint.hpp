// Checkpoint the accepted 3D mode rows in physical patch order. Owner
// assignment is reconstructed on read. The console stages at most 512 rows.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <H5Cpp.h>

#include "amr_moment_diffusion.hpp"
#include "checkpoint_dataset.hpp"
#include "pending_output.hpp"

namespace amr::moments {

class DiffusionCheckpoint {
    using Cube = DiffusionCube;
    using Packets = Cube::Packets;
    static constexpr char name[] = "m1_diffusion_cube_v1";
    static constexpr int columns = Cube::fields * Cube::modes;
    static constexpr int batch = 8 * Cube::block * Cube::block * Cube::block;

    static void require(bool ok) {
        if (!ok) throw std::runtime_error("Invalid DG diffusion checkpoint");
    }

    static auto console(auto const& fn) {
        std::array<double, 4> status{};
        if (distributed::rank() == 0) {
            try {
                fn(status);
            } catch (...) {
                status[0] = 1;
            }
        }
        status = distributed::maximum(status);
        require(!status[0]);
        return status;
    }

    static auto header(int width, int fine, double time, int cycle) {
        return std::array{double(width), double(fine), time, double(cycle), -double(fine),
            double(Cube::block), double(Cube::kModeCount), Cube::chi, 2., 1.};
    }

    // Concatenate consecutive whole patches up to the size of one fine
    // patch. No active row is split across two exchanges.
    template <bool writing>
    static void transfer(Cube& run, H5::H5File* file, std::string const& path) {
        int const n = run.width();
        int const rows = n * n * n + (run.focus() >= 0 ? 7 * batch / 8 : 0);
        auto const& type = H5::PredType::NATIVE_DOUBLE;
        H5::DataSet data;
        console([&](auto&) {
            hsize_t const shape[] = {hsize_t(rows), columns};
            H5::DataSpace space(2, shape);
            if constexpr (writing) data = file->createDataSet("modes", type, space);
            else {
                data = file->openDataSet("modes");
                checkpoint::requireDataset(data, space, type, "modes", path);
            }
        });
        int first = 0;
        for (int p = 0; p < run.patches();) {
            int end = p, count = 0;
            bool remote = false;
            while (end < run.patches()) {
                int const size = int(run.mesh_[end].box.volume());
                if (count + size > batch) break;
                count += size;
                remote |= run.owner_[end++] != 0;
            }
            auto& stats = run.traffic_;
            stats.peakRows = std::max(stats.peakRows, std::size_t(count));
            Packets packets(run.sites_);
            auto const exchange = [&] {
                if (!remote) return;
                for (std::size_t r = 0; r < run.sites_; ++r)
                    if (r != run.me_) stats.checkpoint.add(packets[r].size());
                packets = distributed::exchange(std::move(packets));
            };
            if constexpr (writing) {
                for (int q = p; q < end; ++q) {
                    if (run.first_[q] < 0) continue;
                    for (int i = 0; i < int(run.mesh_[q].box.volume()); ++i)
                        Cube::pack(packets[0], Cube::get(run.accepted_, run.first_[q] + i));
                }
                exchange();
            }
            console([&](auto&) {
                auto space = data.getSpace();
                int at = first;
                std::vector<std::size_t> cursor(run.sites_);
                for (int q = p; q < end; ++q) {
                    auto const r = run.owner_[q];
                    auto& buffer = packets[r];
                    int const cells = int(run.mesh_[q].box.volume());
                    hsize_t const offset[] = {hsize_t(at), 0}, size[] = {hsize_t(cells), columns};
                    space.selectHyperslab(H5S_SELECT_SET, size, offset);
                    H5::DataSpace slice(2, size);
                    auto const next = cursor[r] + cells * columns;
                    if constexpr (writing) {
                        require(next <= buffer.size());
                        data.write(buffer.data() + cursor[r], type, slice, space);
                    } else {
                        buffer.resize(next);
                        data.read(buffer.data() + cursor[r], type, slice, space);
                    }
                    cursor[r] = next;
                    at += cells;
                }
            });
            if constexpr (!writing) {
                exchange();
                std::size_t cursor = 0;
                for (int q = p; q < end; ++q) {
                    if (run.first_[q] < 0) continue;
                    for (int i = 0; i < int(run.mesh_[q].box.volume()); ++i)
                        run.put(run.first_[q] + i, Cube::unpack(packets[0], cursor));
                }
            }
            p = end;
            first += count;
        }
        require(first == rows);
    }

public:
    static void save(Cube& run, std::string const& path) {
        bool const valid = run.sites_ == distributed::sites() && refinementRatio() == 2 &&
            getOptions().radiation.clightRsla == 1;
        double const w = valid ? run.width() : 0;
        auto const mesh = distributed::maximum({w, -w, double(run.focus()), -double(run.focus())});
        require(mesh[0] > 0 && mesh[0] == -mesh[1] && mesh[2] == -mesh[3]);
        auto const bounds = distributed::maximum({run.time(), -run.time(),
            double(run.cycle()), -double(run.cycle())});
        require(bounds[0] > 0 && bounds[0] == -bounds[1] && bounds[2] > 0 &&
            bounds[2] == -bounds[3]);
        output_detail::PendingOutput temp(path + ".tmp");
        std::unique_ptr<H5::H5File> file;
        console([&](auto&) {
            file = std::make_unique<H5::H5File>(temp.prepare(), H5F_ACC_EXCL);
            temp.claim();
            auto const h = header(run.width(), run.focus(), run.time(), run.cycle());
            auto const& type = H5::PredType::NATIVE_DOUBLE;
            hsize_t const size = h.size();
            file->createDataSet(name, type, H5::DataSpace(1, &size)).write(h.data(), type);
        });
        transfer<true>(run, file.get(), path);
        console([&](auto&) {
            file->close();
            temp.publish(path);
        });
    }

    static Cube load(std::string const& path, int width) {
        auto const w = refinementRatio() == 2 && getOptions().radiation.clightRsla == 1 ? double(width) : 0.;
        auto const bounds = distributed::maximum({w, -w, 0, 0});
        require(w > 0 && bounds[0] == -bounds[1]);
        std::unique_ptr<H5::H5File> file;
        auto const state = console([&](auto& status) {
            file = std::make_unique<H5::H5File>(path, H5F_ACC_RDONLY);
            auto data = file->openDataSet(name);
            auto h = header(width, 0, 0, 0);
            auto const& type = H5::PredType::NATIVE_DOUBLE;
            hsize_t const size = h.size();
            checkpoint::requireDataset(data, H5::DataSpace(1, &size), type, name, path);
            data.read(h.data(), type);
            require(h[1] >= -1 && h[1] < std::numeric_limits<int>::max() &&
                h[2] > 0 && std::isfinite(h[2]) && h[3] > 0 && h[3] < std::numeric_limits<int>::max());
            require(h == header(width, int(h[1]), h[2], int(h[3])));
            status = {0., h[1] + 1, h[2], h[3]};
        });
        // Send focus + 1 since the non-console ranks contribute zero.
        Cube run(width, int(state[1]) - 1, distributed::sites(), distributed::rank());
        run.time_ = state[2];
        run.cycle_ = int(state[3]);
        transfer<false>(run, file.get(), path);
        run.requireValid();
        run.acceptInitial();
        return run;
    }
};

}    // namespace amr::moments
