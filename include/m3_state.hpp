#pragma once

#include "gray_state.hpp"

template <typename T, int dimensions>
using M3State = GrayState<T, dimensions, 3>;

template <typename T, int dimensions>
using AxialM3State = GrayState<T, dimensions, 3, true>;
