// Included in nuclear::gpu after the per-device Timmes cache.
#pragma once

namespace {
    std::atomic<std::size_t> closures{};

    __global__ void hydroClosure(helmholtz::TableView table, double *fields, int n,
        double densityUnit, double velocityUnit) {
        int const i = blockIdx.x * blockDim.x + threadIdx.x;
        if (i >= n) return;
        double const rho = fields[i], e = fields[n + i];
        helmholtz::Composition const plasma{fields[2 * n + i], fields[3 * n + i]};
        double const v2 = velocityUnit * velocityUnit;
        double temperature;
        helmholtz::Result result;
        double pressure = 0, sound = 0;
        if (rho > 0 && e > 0 && plasma.abar > 0 && plasma.zbar > 0 &&
            stellar_eos::solve(table, rho * densityUnit, e * v2, helmholtz::Variable::energy,
                temperature, result, plasma) &&
            helmholtz::validate(result, helmholtz::Component::total) == helmholtz::Status::success) {
            double const p = result.total.pressure.value / (densityUnit * v2);
            double const c = result.response.newtonian_sound_speed / velocityUnit;
            double const energy = result.total.energy.value / v2;
            if (p > 0 && c > 0 && energy > 0 && isfinite(p) && isfinite(c) && isfinite(energy)) {
                pressure = p;
                sound = c;
            }
        }
        fields[i] = pressure;
        fields[n + i] = sound;
    }
}    // namespace

void closeHydro(std::span<double> data, double densityUnit, double velocityUnit) {
    if (data.empty() || data.size() % 4 || data.size() > std::numeric_limits<int>::max())
        throw std::invalid_argument("Invalid Helmholtz CUDA patch");
    auto &c = cache();
    int const n = int(data.size() / 4);
    // Burn and flux phases never need this scratch at the same time.
    std::lock_guard lock(c.mutex);
    c.points.upload(data.data(), data.size());
    hydroClosure<<<(n + blockSize - 1) / blockSize, blockSize>>>(
        c.table, c.points.data(), n, densityUnit, velocityUnit);
    astro_cuda::check(cudaGetLastError(), "Helmholtz CUDA flux closure");
    c.points.download(data.data(), 2 * n);
    closures.fetch_add(n, std::memory_order_relaxed);
}

std::size_t closedNodes() noexcept {
    return closures.load(std::memory_order_relaxed);
}
