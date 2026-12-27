#include <array>
#include <cstdlib>
#include <stdexcept>

#include "cuda_mhd_basis.hpp"
#include "dg/dg_sweep.hpp"

void checkCases();
void runSteps(int repeats);

template <int D, int N>
void measureStage(astro_cuda::mhd::Basis<D, N> const &table, int calls, bool ct, int stride);

template <int D, int N>
void measure(int calls) {
    auto const basis = astro_cuda::mhd::makeBasis<D, N>([](auto modes, int half) {
        if (half != -1)
            throw std::logic_error("Unexpected subface basis request");
        constexpr int q = N + 1;
        using Mat = dg_detail::QuadratureMatrices<q, q, Quadrature::gaussLobatto>;
        dg_detail::tensorMap<D, Mat::synthesis>(modes.data(), modes.data());
        return modes;
    });
    for (bool ct : {true, false}) {
        measureStage(basis, calls, ct, 0);
        if (ct && D == 3) {
            measureStage(basis, calls, ct, 16);
            measureStage(basis, calls, ct, 1);
        }
    }
}

int main(int argc, char **argv) {
    int const calls = argc > 1 ? std::atoi(argv[1]) : 0;
    if (calls >= 0) {
        measure<2, 2>(calls);
        measure<2, 3>(calls);
        measure<3, 3>(calls);
    }
    if (calls <= 0) {
        checkCases();
    }
    if (calls >= 0)
        runSteps(calls > 0 ? 3 : 1);
}
