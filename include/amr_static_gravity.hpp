// Entry point shared by the isolated sphere and the three literature sources.
#pragma once

#include <string>

struct Options;

namespace problems::static_gravity {

void runAdaptive(Options const &options, std::string const &label, int width, double G);

}    // namespace problems::static_gravity
