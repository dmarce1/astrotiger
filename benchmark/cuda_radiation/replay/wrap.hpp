#pragma once

#include <cstddef>

enum class Fault { none, create, node, instantiate, launch };
struct Audit {
    Fault fault{};
    int direct{}, graphs{}, nodes{}, instances{}, launches{}, destroys{}, releases{};
    std::size_t before{}, during{};
};

extern Audit audit;
