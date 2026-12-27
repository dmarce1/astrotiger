#pragma once

#include <exception>
#include <stdexcept>

#include "amr_collectives.hpp"

namespace amr::gravity_work {

// Include idle workers in every vote. No peer can start the next HPX
// exchange while another is unwinding from a CUDA error.
inline int ownerPhase(auto const &run) {
    std::exception_ptr failure;
    int flags = 0;
    try {
        flags = run();
    } catch (...) {
        failure = std::current_exception();
    }
    auto const global = distributed::maximum(
        {double(flags & 1), double(flags & 2), double(flags & 4), double(bool(failure))});
    if (global[3]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("A peer failed in CUDA gravity");
    }
    if (global[1]) throw std::domain_error("Nonfinite gravitational work");
    return int(global[0] + global[2]);
}

}    // namespace amr::gravity_work
