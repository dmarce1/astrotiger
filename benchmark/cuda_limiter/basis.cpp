#include "amr_hydro.hpp"
#include "cuda_hydro.hpp"

namespace hydro = astro_cuda::hydro;

hydro::Basis<2> const *basis2() {
    return &hydro::basis<2>();
}

hydro::Basis<3> const *basis3() {
    return &hydro::basis<3>();
}
