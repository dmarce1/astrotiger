#pragma once

#include "gray_exchange.hpp"

namespace problems {
template <int order, int dimensions>
using M2Exchange = GrayExchange<order, dimensions, 2>;
}    // namespace problems
