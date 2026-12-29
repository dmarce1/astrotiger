#pragma once

namespace rockstar {

// Both lengths are in units of L / cbrt(N). The default support is 1.5
// times CosmicTiger's effective radius for the degree-four kernel.
struct Settings {
    bool enabled = false;
    double linkingLength = 0.28;
    double softening = 1.5 * 0.01876988456953534;
};

}    // namespace rockstar
