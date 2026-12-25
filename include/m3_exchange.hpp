#pragma once

#include "gray_exchange.hpp"

namespace problems {
template <int order, int dimensions>
using M3Exchange = GrayExchange<order, dimensions, 3>;
}    // namespace problems
