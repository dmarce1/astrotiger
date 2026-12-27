#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <mutex>
#include <stdexcept>

#include <cuda_runtime.h>
#include <helmholtz/device.hpp>

#include "backend.hpp"
#include "cuda_common.cuh"
#include "nuclear_gpu.hpp"
#ifdef ASTROTIGER_GPU_NET90
#include "gpu90.cuh"
#else
#include "gpu_micro.cuh"
#endif

// One cell or DG node per CUDA thread. Only kernel scratch is mutated until
// the host has checked every point. Errors travel back in the T plane.
namespace nuclear::gpu {

struct Inventory {
    unsigned char a[count], z[count];
};

__device__ inline bool mixture(Inventory const& ids, double const* x,
    helmholtz::Composition& composition) {
    double sum = 0, ions = 0, electrons = 0;
    for (int s = 0; s < count; ++s) {
        if (!(x[s] >= 0. && x[s] <= 1.))
            return false;
        sum += x[s];
        double const y = x[s] / ids.a[s];
        ions += y;
        electrons += y * ids.z[s];
    }
    if (!(fabs(sum - 1.) <= 1.e-12 && electrons > 0.))
        return false;
    composition = {1. / ions, electrons / ions};
    return true;
}

__device__ int advance(helmholtz::TableView const& table, Inventory const& ids, Extra const& data,
    Work& work, double* point, int stride, double seconds, Input input, Units units) {
    bool const conserved = input == Input::conserved;
    double const rho = point[0];
    double const thermal = point[stride];
    double const density = conserved ? rho * units.density : rho;
    if (!(rho > 0 && thermal > 0 && isfinite(density) && isfinite(thermal)))
        return 3;

    double x[count];
    int largest = 0;
    double sum = 0;
    for (int s = 0; s < count; ++s) {
        double const value = point[(s + 2) * stride];
        if (conserved) {
            // DG synthesis may leave roundoff in an empty isotope.
            if (!(value >= -1.e-12 * rho))
                return 3;
            x[s] = fmax(0., value) * units.density;
            sum += x[s];
            if (x[s] > x[largest])
                largest = s;
        } else {
            x[s] = value;
        }
    }
    if (conserved) {
        if (!(fabs(sum - density) <= 1.e-12 * density))
            return 3;
        x[largest] += density - sum;
        for (double& value : x)
            value /= density;
    }
    helmholtz::Composition mix;
    if (!mixture(ids, x, mix))
        return 3;

    using helmholtz::Component;
    using helmholtz::Status;
    using helmholtz::Variable;
    double temperature = thermal;
    double e = thermal;
    if (input == Input::temperature) {
        helmholtz::Result result;
        if (helmholtz::evaluate(table, {temperature, density, mix.abar, mix.zbar}, result)
            != Status::success)
            return 1;
        e = result.total.energy.value;
    } else {
        if (conserved)
            e = thermal * (units.density * units.velocitySquared) / density;
        if (helmholtz::temperature(table, density, e, mix, Variable::energy, Component::total,
                temperature) != Status::success)
            return 1;
    }
    if (!(temperature > helmholtz::minimum_temperature && temperature < 1.e11))
        return 1;

    double heat = 0;
    if (int const status = integrate(table, data, work, density, temperature, seconds, x, heat))
        return status;
    if (!mixture(ids, x, mix) || !(e + heat > 0 && isfinite(e + heat)))
        return 2;
    double const delta = conserved ? rho * (heat / units.velocitySquared) : heat;
    if (conserved && units.maxHeatFraction > 0 && fabs(delta) > units.maxHeatFraction * thermal)
        return 4;
    double next;
    if (helmholtz::temperature(table, density, e + heat, mix, Variable::energy, Component::total,
            next, {}, temperature) != Status::success ||
        !(next > helmholtz::minimum_temperature && next < 1.e11))
        return 2;

    point[0] = next;
    point[stride] = delta;
    for (int s = 0; s < count; ++s)
        point[(s + 2) * stride] = conserved ? (density * x[s]) / units.density : x[s];
    return 0;
}

__global__ void burn(helmholtz::TableView table, Inventory ids, Extra data, Work* work,
    double* points, int n, double seconds, Input input, Units units) {
    int const lane = threadIdx.x + blockIdx.x * blockDim.x;
    for (int i = lane; i < n; i += blockDim.x * gridDim.x) {
        int const status = advance(table, ids, data, work[lane], points + i, n, seconds, input, units);
        if (status)
            points[i] = -status;
    }
}

}    // namespace nuclear::gpu


namespace nuclear::gpu {
namespace {

    std::atomic<std::size_t> successful{};

    // A single immutable copy of the Timmes table per device. The d and t
    // arrays are one-based, whereas the rectangular fields have no padding.
    helmholtz::TableView copyTable(astro_cuda::Buffer<double>& storage) {
        auto view = detail::eos().tableView();
        constexpr auto nd = helmholtz::density_points;
        constexpr auto nt = helmholtz::temperature_points;
        auto fields = {&view.f, &view.fd, &view.ft, &view.fdd, &view.ftt, &view.fdt, &view.fddt,
            &view.fdtt, &view.fddtt, &view.dpdf, &view.dpdfd, &view.dpdft, &view.dpdfdt,
            &view.ef, &view.efd, &view.eft, &view.efdt, &view.xf, &view.xfd, &view.xft, &view.xfdt};
        auto density = {&view.d, &view.dd_sav, &view.dd2_sav, &view.ddi_sav};
        auto temperature = {&view.t, &view.dt_sav, &view.dt2_sav, &view.dti_sav, &view.dt2i_sav};
        storage.reserve(fields.size() * nd * nt + density.size() * (nd + 1) +
            temperature.size() * (nt + 1));
        auto dst = storage.data();
        auto const copy = [&](double const*& src, std::size_t n) {
            auto const bytes = n * sizeof(double);
            astro_cuda::check(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice),
                "Nuclear EOS upload");
            astro_cuda::recordTransfer(cudaMemcpyHostToDevice, bytes);
            src = dst;
            dst += n;
        };
        for (auto field : fields)
            copy(field->values, nd * nt);
        for (auto ptr : density)
            copy(*ptr, nd + 1);
        for (auto ptr : temperature)
            copy(*ptr, nt + 1);
        return view;
    }

    struct Cache {
        std::mutex mutex;
        astro_cuda::Buffer<double> storage, points;
        astro_cuda::Buffer<Work> scratch;
        Inventory ids{};
        helmholtz::TableView table;
        Extra data;

        Cache() : table(copyTable(storage)), data(upload(table)) {
            auto const& nuclei = isotopes();
            for (std::size_t i = 0; i < count; ++i) {
                ids.a[i] = static_cast<unsigned char>(nuclei[i].A);
                ids.z[i] = static_cast<unsigned char>(nuclei[i].Z);
            }
        }
        ~Cache() {
            release(data);
        }
    };

    Cache& cache() {
        static std::mutex gate;
        static std::map<int, Cache> devices;
        std::lock_guard lock(gate);
        return devices[astro_cuda::deviceIndex()];
    }

}    // namespace

std::size_t completed() noexcept {
    return successful.load(std::memory_order_relaxed);
}

void solve(std::span<double> buffer, std::size_t points, double seconds, Input input, Units units) {
    if (!points || points > batchSize || buffer.size() != points * (count + 2))
        throw std::invalid_argument("Invalid nuclear GPU batch size");
    if (!(seconds > 0 && std::isfinite(seconds)))
        throw std::out_of_range("Burn duration outside floating point range");

    // Serialize reuse of the buffers on this device. The kernel walks a
    // grid-stride loop so even a full tile needs at most 64 MiB of explicit
    // solver workspace (including the banded net90 matrix).
    auto& c = cache();
    constexpr int maxBlocks = (64u << 20) / (blockSize * sizeof(Work));
    static_assert(maxBlocks > 0);
    int const blocks = std::min(maxBlocks, (int(points) + blockSize - 1) / blockSize);
    {
        std::lock_guard lock(c.mutex);
        c.scratch.reserve(blocks * blockSize);
        c.points.upload(buffer.data(), buffer.size());
        burn<<<blocks, blockSize>>>(c.table, c.ids, c.data, c.scratch.data(), c.points.data(),
            int(points), seconds, input, units);
        astro_cuda::check(cudaGetLastError(), "Nuclear CUDA burn");
        c.points.download(buffer.data(), buffer.size());
    }

    for (double t : buffer.first(points)) {
        if (t == -1.)
            throw std::out_of_range("GPU burn outside the network or EOS table");
        if (t == -3.)
            throw Rejected("Inadmissible GPU burn state");
        if (t == -4.)
            throw Rejected("Nuclear heat exceeds burn.maxEnergyFraction");
        if (!(t > helmholtz::minimum_temperature && t < 1.e11))
            throw Rejected("GPU burn integration failed");
    }
    successful.fetch_add(points, std::memory_order_relaxed);
}

}    // namespace nuclear::gpu
