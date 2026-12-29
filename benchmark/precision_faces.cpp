// Measure the schedule only after the mesh and the two HPX workers are live.
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <vector>

#include <hpx/hpx_init.hpp>
#include <malloc.h>

#include "amr_faces.hpp"
#include "options.hpp"

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(argv[1], std::ios::binary);
    char name[] = "precision_faces";
    char mask[] = "--hpx:use-process-mask";
    char *args[] = {name, mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=2", "hpx.stacks.small_size=1048576"};
    auto const run = [&](int, char **) {
        if (amr::patchWorkers() != 2) throw std::runtime_error("Expected two workers");
        globalOptions.amr.parallel = true;
        globalOptions.amr.ratio = 2;
        globalOptions.amr.levels = 1;
        auto const blocks = amr::makeLayout<3>(64, {{{32, 32, 32}}}, amr::LayoutMode::octree, 8);
        amr::ExchangePlanD<3> const plan(blocks, 64);
        auto const &faces = plan.interfaces;
        std::vector<std::size_t> slots(faces.size(), faces.size());
        amr::forPatches(slots.size(), [&](std::size_t i) { slots[i] = faces.size(); });
        auto const used = [] {
            auto const m = mallinfo2();
            return static_cast<long long>(m.uordblks + m.hblkhd);
        };
        auto const start = used();
        amr::FaceSchedule schedule;
        schedule.forFaces(blocks, faces, [&](amr::Interface const &face, std::size_t mixed) {
            slots[&face - faces.data()] = mixed;
        });
        std::printf("faces %zu heap_delta %lld\n", slots.size(), used() - start);
        std::size_t mixed = 0;
        for (std::size_t i = 0; i < faces.size(); ++i) {
            if (slots[i] != mixed) throw std::runtime_error("Changed face assignment");
            mixed += faces[i].half >= 0;
        }
        out.write(reinterpret_cast<char const *>(slots.data()), slots.size() * sizeof(slots[0]));
        out.close();
        return hpx::finalize();
    };
    return hpx::init(run, 2, args, params);
}
