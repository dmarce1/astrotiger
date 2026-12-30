#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

#include "mcfld/units.hpp"

namespace mcfld {

struct RunStep {
    Time dt;
    Time next;
};

// Reproduce a legacy positive binary64 sum without work proportional to
// the saved step count. Within one exponent the spacing is constant. After
// one addition at that spacing even a halfway tie has settled to even, so
// all remaining additions up to the next exponent use the same bit stride.
inline Time legacyRunTime(std::size_t steps, Time limit) {
    using Word = std::uint64_t;
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == sizeof(Word));
    constexpr Word fraction = (Word{1} << (std::numeric_limits<double>::digits - 1)) - 1;
    double sum = 0.;
    while (steps) {
        Word const previous = std::bit_cast<Word>(sum);
        sum += limit.value();
        --steps;
        Word const current = std::bit_cast<Word>(sum);
        if ((previous ^ current) > fraction) {
            continue;
        }
        Word const stride = std::bit_cast<Word>(sum + limit.value()) - current;
        if (!stride) {
            break;
        }
        Word const skip = std::min<Word>(steps, (fraction - (current & fraction)) / stride);
        sum = std::bit_cast<double>(current + skip * stride);
        steps -= skip;
    }
    return make<Time>(sum);
}

struct RunTime {
    bool fractional = false;

    // Old checkpoints accumulated the clock by addition. Recognize a
    // regular boundary within roundoff of the two clock values, including
    // a checkpoint written just before the former spurious final step.
    static RunTime resume(Time &time, std::size_t steps, Time end, Time limit, bool hydro) {
        if (hydro || !steps || time == end) {
            return {};
        }
        Time const nominal = static_cast<double>(steps) * limit;
        constexpr double eps = 8 * std::numeric_limits<double>::epsilon();
        Time const difference = units::abs(time - nominal);
        if (difference > eps * time + eps * nominal) {
            // Only consider legacy drift inside a conservative summation
            // error bound. Require an exact match, even for a small offset.
            if (difference > (steps * std::numeric_limits<double>::epsilon()) * nominal ||
                time != legacyRunTime(steps, limit)) {
                return {true};
            }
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
        Time next = static_cast<double>(steps + 1) * limit;
        if (fractional) {
            // Advance by the spacing between the adjacent full-step times.
            // Reconstruct it from the saved time on every step, so splitting
            // a run cannot change rounding or accumulate a new phase error.
            double const whole = std::floor(static_cast<double>(time / limit));
            Time const before = whole * limit;
            Time const after = (whole + 1.) * limit;
            next = time + (after - before);
        }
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
