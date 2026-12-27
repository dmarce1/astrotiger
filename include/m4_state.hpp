#pragma once

#include "gray_state.hpp"

template <typename T, int dimensions>
using M4State = GrayState<T, dimensions, 4>;

template <typename T, int dimensions>
using AxialM4State = GrayState<T, dimensions, 4, true>;
