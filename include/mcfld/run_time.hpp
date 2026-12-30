#pragma once

#include <cstddef>
#include <limits>

#include "mcfld/units.hpp"

namespace mcfld {

struct RunStep {
    Time dt;
    Time next;
};

// Anchor fixed steps at the initial time, or at a fractional restart.
// Repeated addition eventually leaves a gap large enough to trigger another
// emission and transport pass. Keep full-step durations unchanged.
struct RunTime {
    Time start{};
    std::size_t first = 0;

    // Old checkpoints accumulated the clock by addition. Recognize a
    // regular boundary within roundoff of the two clock values, including
    // a checkpoint written just before the former spurious final step.
    static RunTime resume(Time &time, std::size_t steps, Time end, Time limit, bool hydro) {
        if (hydro || !steps || time == end) {
            return {};
        }
        Time const nominal = static_cast<double>(steps) * limit;
        constexpr double eps = 8 * std::numeric_limits<double>::epsilon();
        if (units::abs(time - nominal) > eps * time + eps * nominal) {
            return {time, steps};
        }
        // A previously requested endpoint can differ from the internal
        // full-step clock by one ulp. Use the same origin on extension.
        time = end - nominal <= eps * end ? end : nominal;
        return {};
    }

    RunStep step(Time time, std::size_t steps, Time end, Time limit, bool hydro) const {
        Time const tolerance = 8 * std::numeric_limits<double>::epsilon() * end;
        if (hydro) {
            if (end - time - limit <= tolerance) {
                return {end - time, end};
            }
            return {limit, time + limit};
        }
        Time const next = start + static_cast<double>(steps - first + 1) * limit;
        if (end - next > tolerance) {
            return {limit, next};
        }
        if (next - end <= tolerance) {
            return {limit, end};
        }
        return {end - time, end};
    }
};

}    // namespace mcfld
