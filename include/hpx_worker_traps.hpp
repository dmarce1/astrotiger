#pragma once

#include <cfenv>
#include <cstddef>
#include <stdexcept>
#include <string_view>

#include <hpx/runtime_local/thread_hooks.hpp>

#include "util.hpp"

namespace octoII {

// Register before hpx::init on each locality. A locality startup function
// runs only once, whereas each worker OS thread has its own exception mask.
inline void registerWorkerTraps() {
    hpx::register_thread_on_start_func(
        [previous = hpx::get_thread_on_start_func()](std::size_t local, std::size_t global,
            char const *pool, char const *context) {
            if (previous)
                previous(local, global, pool, context);
            if (std::string_view(context) == "worker-thread")
                enableFPE();
        });
}

// Numeric conversion of invalid input can overflow. Restore the environment
// before any HPX wait, since the task can resume on a different worker.
class OptionParsingEnvironment {
    std::fenv_t saved;

public:
    OptionParsingEnvironment() {
        if (std::feholdexcept(&saved))
            throw std::runtime_error("Cannot mask floating-point traps while parsing options");
    }
    ~OptionParsingEnvironment() {
        std::fesetenv(&saved);
    }
    OptionParsingEnvironment(OptionParsingEnvironment const &) = delete;
    OptionParsingEnvironment &operator=(OptionParsingEnvironment const &) = delete;
};

}    // namespace octoII
