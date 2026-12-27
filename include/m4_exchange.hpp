#pragma once

#include "gray_exchange.hpp"

namespace problems {
template <int order, int dimensions>
using M4Exchange = GrayExchange<order, dimensions, 4>;
}    // namespace problems
