#include <cfenv>
#include <cstdio>
#include <cstdlib>

#include <apex.h>
#include <signal.h>
#include <sys/resource.h>

namespace {
constexpr int traps = FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW;

void failOnSignal(int sig) {
    std::_Exit(128 + sig);
}
} // namespace

int main() {
    // Preserve the signal as a failing exit status without leaving core dumps.
    rlimit const noCore{0, 0};
    if (setrlimit(RLIMIT_CORE, &noCore) || apex_init("octoII CSV check", 0, 1) != APEX_NOERROR ||
        signal(SIGFPE, failOnSignal) == SIG_ERR) {
        return 1;
    }
    if (feenableexcept(traps) == -1) {
        return 2;
    }

    apex_sample_value("octoII.csv.samples", 2.0);
    apex_sample_value("octoII.csv.samples", 6.0);
    auto const timer = apex_start(APEX_NAME_STRING, "octoII.csv.yielded");
    if (!timer) {
        return 3;
    }
    apex_yield(timer);
    auto const *profile = apex_get_profile(APEX_NAME_STRING, "octoII.csv.yielded");
    if (!profile || profile->calls != 0 || profile->stops != 1 || profile->accumulated <= 0) {
        return 4;
    }
    std::fprintf(stderr, "yielded calls=%g stops=%g total=%.0f threads=%zu\n",
        profile->calls, profile->stops, profile->accumulated, profile->num_threads);

    apex_sample_value("octoII.csv.reset", 7.0);
    apex_reset(APEX_NAME_STRING, "octoII.csv.reset");
    auto const *reset = apex_get_profile(APEX_NAME_STRING, "octoII.csv.reset");
    if (!reset || reset->calls != 0 || reset->stops != 0) {
        return 7;
    }
    if ((fegetexcept() & traps) != traps) {
        return 5;
    }
    apex_finalize();
    apex_cleanup();
    return (fegetexcept() & traps) == traps ? 0 : 6;
}
