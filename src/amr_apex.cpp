#include <chrono>
#include <string>

#include <hpx/modules/threading_base.hpp>
#include <apex_api.hpp>

#include "amr_apex.hpp"

namespace amr::profiling {

Phase::Phase(Label label) {
    // AMR is also used by standalone utilities outside the HPX lifetime.
    if (hpx::threads::get_self_ptr() && !apex::apex_options::disable() &&
        !apex::apex_options::suspend()) {
        label_ = label;
        start_ = Clock::now();
    }
}

void Phase::publish() const noexcept {
    std::chrono::duration<double, std::micro> const elapsed = Clock::now() - start_;
    try {
        apex::sample_value(label_(), elapsed.count());
    } catch (...) {
        // A failed measurement must not interrupt a collective or mask a retry.
    }
}

void Phase::next(Label label) {
    if (label_) {
        publish();
        label_ = label;
        start_ = Clock::now();
    }
}

}    // namespace amr::profiling
