#pragma once

#include <optional>
#include <string>

#include "relativistic_amr.hpp"

namespace amr::relativistic {

struct Run {
    Mesh mesh;
    double end, cfl, perturb;
    int interval;
    std::string problem;
    std::optional<double> omega;
};

template <int N>
void execute(Run const &run);

} // namespace amr::relativistic
