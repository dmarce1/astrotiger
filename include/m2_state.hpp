#pragma once

#include "gray_state.hpp"

template <typename T, int dimensions>
using M2State = GrayState<T, dimensions, 2>;

template <typename T, int dimensions>
using AxialM2State = GrayState<T, dimensions, 2, true>;
