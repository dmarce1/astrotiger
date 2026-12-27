#pragma once

#include <array>
#include <exception>
#include <stdexcept>

namespace amr::hydro_detail {

// Up to three CFL rates. The last component is ordered for the same maximum
// so a CPU fallback can never hide a failed phase on another locality.
using Vote = std::array<double, 4>;
inline constexpr double ready = 0, cpuOnly = 1, retry = 2, fatal = 3;

inline double deviceVote(bool ownsCells, bool useGpu) {
    // Both owners evaluate shared fluxes. Idle sites have no arithmetic to match.
    return ownsCells && !useGpu ? cpuOnly : ready;
}

template <typename InvalidMean>
Vote checkedMaximum(auto const &work, auto const &maximum) {
    std::exception_ptr error;
    Vote local;
    try {
        local = work();
    } catch (InvalidMean const &) {
        local = {0, 0, 0, retry};
    } catch (...) {
        local = {0, 0, 0, fatal};
        error = std::current_exception();
    }
    auto const global = maximum(local);
    if (global.back() == fatal) {
        if (error) {
            std::rethrow_exception(error);
        }
        throw std::runtime_error("Another AMR locality failed");
    }
    if (global.back() == retry) {
        throw InvalidMean();
    }
    return global;
}

}    // namespace amr::hydro_detail
