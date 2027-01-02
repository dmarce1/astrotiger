#include <cstddef>
#include <stdexcept>

#include "backend.hpp"
#include "gpu90.cuh"

namespace nuclear {

gpu90::Data const& gpu90::hostData() {
    static constexpr Data source =
#include "gpu90_tables.inc"
        ;
    return source;
}

Isotopes const& isotopes() {
    static_assert(count == gpu90::iso - 2);
    static auto const nuclei = [] {
        auto const& data = gpu90::hostData();
        Isotopes result{};
        for (std::size_t i = 0; i < count; ++i) {
            result[i] = {static_cast<unsigned>(data.z[i + 2]),
                static_cast<unsigned>(data.a[i + 2])};
        }
        return result;
    }();
    return nuclei;
}

double detail::integrate(double rho, double t, double dt, Fractions& x) {
    static auto const table = eos().tableView();
    gpu90::Scratch work;
    double heat;
    switch (gpu90::integrate(table, gpu90::hostData(), work, rho, t, dt, x.data(), heat)) {
    case gpu90::BurnStatus::success:
        return heat;
    case gpu90::BurnStatus::initialOutOfRange:
        throw std::out_of_range("net90 requires T in [1e7,1e11) and rho Ye in [1e6,1e11]");
    case gpu90::BurnStatus::exhausted:
        throw std::runtime_error("net90 timestep exhausted");
    case gpu90::BurnStatus::trialOutOfRange:
        throw std::runtime_error("net90 trial left the rate table");
    case gpu90::BurnStatus::eosFailure:
        break;
    }
    throw std::runtime_error("net90 Helmholtz evaluation failed");
}

}    // namespace nuclear
