#pragma once

#include "mms_norms.hpp"

namespace mms {

enum class Mode { hydro, radiation, coupled };

struct Result {
    Norms norms;
    int steps;
};

template <int order>
Result run(Profile const& profile, Mode mode, int width, double finalTime);

}    // namespace mms
