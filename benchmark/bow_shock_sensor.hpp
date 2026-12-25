// Both sphere drivers also build against pinned pre-acoustic detector headers.
#pragma once

#include <cstddef>

template <typename Sensor>
void detectBowShocks(Sensor &sensor, size_t width, size_t count, auto const &pressure,
    auto velocity, auto sound) {
    if constexpr (requires { sensor.detect(width, count, pressure, velocity, sound); }) {
        sensor.detect(width, count, pressure, velocity, sound);
    } else {
        sensor.detect(width, count, pressure, velocity);
    }
}
