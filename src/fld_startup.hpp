#pragma once

#include <charconv>
#include <cstdlib>
#include <string_view>
#include <system_error>
#include <thread>

namespace fld::gpu {

void prepareContext() noexcept;

// A hint before HPX starts, never a backend selection. Require explicit
// arguments on this process. INI-only and ambiguous launches stay lazy.
inline bool distributedRequest(std::string_view mode, int argc, char const * const *argv) noexcept {
    if (mode != "1" && mode != "auto")
        return false;
    std::string_view problem, distributed, width;
    for (int i = 1; i < argc; ++i) {
        std::string_view const arg = argv[i];
        if (arg == "--help" || arg == "-h" || arg == "--run.catalog" ||
            arg == "--run.listProblems" || arg.starts_with("--hpx:help") || arg == "--")
            return false;
        if (!arg.starts_with("--"))
            continue;
        auto const split = arg.find('=');
        auto const key = arg.substr(0, split);
        auto *out = key == "--run.problem" ? &problem :
            key == "--amr.distributed" ? &distributed :
            key == "--grid.cellsPerAxis" ? &width : nullptr;
        if (!out)
            continue;
        if (!out->empty() || (split == arg.npos && i + 1 == argc))
            return false;
        *out = split == arg.npos ? std::string_view(argv[++i]) : arg.substr(split + 1);
        if (out == &problem && problem != "fld" && problem != "radiation_fld")
            return false;
    }
    if (problem.empty() || (distributed != "true" && distributed != "1"))
        return false;
    if (mode == "1")
        return true;
    if (width.empty())
        return false;
    // The automatic backend needs at least 4096 base cells.
    int n;
    auto const end = width.data() + width.size();
    auto const result = std::from_chars(width.data(), end, n);
    return result.ec == std::errc{} && result.ptr == end && n >= 16;
}

inline std::jthread startContext(int argc, char const * const *argv) {
    auto const *request = std::getenv("OCTOII_CUDA");
    if (request && distributedRequest(request, argc, argv)) {
        try {
            return std::jthread(prepareContext);
        } catch (std::system_error const &) {
            // No spare thread. The usual checked setup still runs in FLD.
        }
    }
    return {};
}

}    // namespace fld::gpu
