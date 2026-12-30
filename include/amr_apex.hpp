#pragma once

#ifdef OCTOII_WITH_APEX
#include <chrono>
#include <string>

namespace amr::profiling {

// The HPX driver can suspend and resume on a different worker. Keep the
// timestamp on its stack and report elapsed time as an APEX counter.
// In particular, never leave an OS-thread timer open across a future.get().
class Phase {
    using Clock = std::chrono::steady_clock;
    using Label = std::string const &(*)();
    Label label_ = nullptr;
    Clock::time_point start_;

    void publish() const noexcept;

public:
    explicit Phase(Label label);
    Phase(Phase const &) = delete;
    Phase &operator=(Phase const &) = delete;

    void next(Label label);
    ~Phase() {
        if (label_) publish();
    }
};

}    // namespace amr::profiling

// Defer even the first string allocation to the guarded sample submission.
#define OCTOII_APEX_LABEL(name) []() -> std::string const & { \
    static std::string const label{"octoII.amr." name ".us"}; \
    return label; \
}
#define OCTOII_APEX_PHASE(timer, name) ::amr::profiling::Phase timer{OCTOII_APEX_LABEL(name)}
#define OCTOII_APEX_NEXT(timer, name) timer.next(OCTOII_APEX_LABEL(name))
#else
#define OCTOII_APEX_PHASE(timer, name)
#define OCTOII_APEX_NEXT(timer, name)
#endif
