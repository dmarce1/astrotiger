#include <cmath>
#include <cstddef>
#include <cstdio>
#include <initializer_list>
#include <stdexcept>

#include "nuclear.hpp"

namespace {

// Evolve the uniform shear's initial thermal state to t = 0.2 code units.
// Vary only the number of calls. The returned temperature carries the
// released heat into each following call at the same density.
nuclear::Fractions partition(nuclear::Network const& network, nuclear::Fractions x, int calls) {
    constexpr double density = 1.e7;
    double const dt = 4.e-8 / calls;
    double temperature = 1.e9;
    for (int i = 0; i < calls; ++i)
        temperature = network.burn(density, temperature, dt, x).temperature;
    if (!(std::isfinite(temperature) && temperature > 1.e9))
        throw std::runtime_error("Expected a self-heating burn");
    return x;
}

}    // namespace

int main() {
    nuclear::Network const network;
    auto const initial = nuclear::fuel(chemistry::Composition::parse("{{0.98,He-4},{0.02,C-12}}"));
    auto const reference = partition(network, initial, 1);
    double norm2 = 0;
    for (double const x : reference)
        norm2 = std::fma(x, x, norm2);

    std::printf("calls,rel_l2_to_one");
    for (auto const id : nuclear::isotopes())
        std::printf(",X_Z%u_A%u", unsigned(id.Z), unsigned(id.A));
    std::putchar('\n');

    // Two source calls per accepted step. DG3 took 13, 24 and 47 steps,
    // DG4 took 4, 7 and 13. Use equal durations to isolate partitioning.
    for (int const calls : {1, 8, 14, 26, 48, 94}) {
        auto const x = calls == 1 ? reference : partition(network, initial, calls);
        double error2 = 0;
        for (std::size_t i = 0; i < x.size(); ++i) {
            double const d = x[i] - reference[i];
            error2 = std::fma(d, d, error2);
        }
        std::printf("%d,%.12e", calls, std::sqrt(error2 / norm2));
        for (double const value : x)
            std::printf(",%.17g", value);
        std::putchar('\n');
    }
}
