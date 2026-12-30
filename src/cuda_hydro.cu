// The host supplies the exact order-three DG operators. A block handles a
// volume or a face, or two local planar faces. Lanes sample Lobatto nodes.
// Faces are projected just once and gathered by their two owners, avoiding
// atomics on conserved quantities, including at periodic patch boundaries.
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_hydro.hpp"
#include "cuda_hydro_limiter.cuh"
#include "cuda_hydro_moments.cuh"
#include "cuda_hydro_resident.cuh"

namespace astro_cuda::hydro {
namespace {

thread_local std::size_t completed = 0, completedFaces = 0;
thread_local std::size_t limitsCompleted = 0;

#include "cuda_hydro_flux.cuh"

#include "cuda_hydro_predictor.cuh"

#include "cuda_hydro_mortars.cuh"
#include "cuda_hydro_shocks.cuh"

namespace euler_step {

// Each block covers the same 64 Lobatto points as the volume flux.
__global__ void rates(B const *basis, C const *cells, M const *state,
    Parameters params, int coarsest, Rate *partial) {
    int const i = blockIdx.x, q = threadIdx.x;
    __shared__ M u;
    __shared__ Rate high;
    load(u, state[i]);
    __syncthreads();
    auto const point = evaluate(*basis, u, q);
    auto const gas = recover(point, params, nullptr);
    double const sound = sqrt(params.gamma * gas.pressure * gas.inverse);
    Rate r;
    for (int d = 0; d < 3; ++d) {
        double const speed = fabs(point.u[d] * gas.inverse) + sound;
        r.axis[d] = warpMax(isfinite(speed) ? speed : INFINITY);
        if (q == 32) high.axis[d] = r.axis[d];
    }
    __syncthreads();
    if (!q) {
        // A finite wave speed can hide an infinite density or an unused energy tracer.
        for (int f = 3; f < M::fields; ++f) {
            double const mean = u.value[f][0];
            if (!(mean > 0 && isfinite(mean))) {
                partial[i] = {{INFINITY, INFINITY, INFINITY}};
                return;
            }
        }
        auto const &cell = cells[i];
        int const substeps = coarsest < 0 ? 1 : 1 << (cell.rotationSlot - coarsest);
        for (int d = 0; d < 3; ++d)
            partial[i].axis[d] = fmax(r.axis[d], high.axis[d]) / (substeps * cell.metric->h);
    }
}

#include "cuda_hydro_endpoint.cuh"

}    // namespace euler_step

template <int D, bool sr>
class BatchDevice final : public Device<D, sr> {
    using M = Modes<D, sr>;
    static constexpr int threads = D == 3 ? 64 : 32;
    static_assert(M::fields * Basis<D>::modes <= threads);
    int count_;
    Window step_;
    bool const grouped_, patchShocks_;
    bool paired_ = false;    // Subcycled entropy, CFL and local ADER faces.
    bool pairedSyncEntropy_ = false;
    Buffer<MortarBasis<D>> mortarBasis_;
    Buffer<Mortar> mortars_;
    Buffer<MortarRow> rows_;
    Buffer<Face<D, sr>> corrections_;
    Buffer<M> second_;
    Parameters params_;
    Buffer<Basis<D>> basis_;
    Buffer<Cell<D>> cells_;
    Buffer<CellMetric> metrics_;
    int metricCount_;
    Buffer<amr::RkRotation> stageRates_;
    Buffer<amr::RotationProfile<3>> profiles_;
    Buffer<M> input_, output_, ghosts_;
    Buffer<Donors<D>> sources_;
    Buffer<Face<D, sr>> projected_;
    Buffer<double> mass_;
    std::size_t massStride_ = 0, massBytes_ = 0;
    Buffer<int> error_, exportIndices_;
    Buffer<M> base_, partial_, cycleSum_;
    Buffer<SpaceTime<D>> spaceTime_;
    Buffer<Predictor<D>> polynomials_, exported_;
    std::unique_ptr<euler_step::Storage<M>> euler_;
    int stage_ = -1;
    std::size_t pendingTicks_ = 0, pendingFaces_ = 0;

    // Group the measured 2D Euler batches up to 128 KiB of extra
    // face scratch. Preserve the original traversal for imports, mass
    // registers and SRHD recovery (first failure matters).
    Mixture mixture_;
    Buffer<double> mixtureData_;
    double *mixtureMass_ = nullptr, *lastStage_ = nullptr;

    double *partial(Partial field) const {
        switch (field) {
        case Partial::initial: return mixture_.initial;
        case Partial::state: return mixture_.state;
        case Partial::first: return mixture_.k0;
        case Partial::second: return mixture_.k1;
        case Partial::result: return lastStage_;
        case Partial::transfers: return mixture_.transfers;
        }
        throw std::logic_error("Invalid species batch field");
    }

public:
    void setMixture(int n, int cells, int edges, bool ader, bool local) override {
        auto &m = mixture_;
        m = {};
        mixtureMass_ = lastStage_ = nullptr;
        if (n < 2) {
            mixtureData_ = {};
            return;
        }
        using B = Basis<D>;
        using A = SpaceTime<D>;
        m.count = n;
        m.cells = cells;
        // Keep stage and flux storage disjoint from the hydro scratch regions.
        // In particular a waiting parent's third increment must survive until
        // the second fine tick has applied reflux.
        std::size_t const width = std::size_t(cells) * n;
        constexpr auto limit = std::numeric_limits<std::size_t>::max() / sizeof(double);
        if ((std::size_t(cells) + edges) * n > limit / 96)
            throw std::length_error("CUDA species batch size overflow");
        auto const modes = width * B::modes;
        auto const predictors = width * (ader ? A::modes : B::modes);
        auto const sides = std::max<std::size_t>(cells, std::size_t(edges) * (local && !ader ? 2 : 1));
        auto const registers = local && !ader ? std::size_t(edges) * n * B::surface : 0;
        auto const transfers = massStride_ ? (D * massStride_ + edges) * n : 0;
        auto const projected = sides * n * B::surface;
        auto const massModes = sides * (ader ? B::modes : B::surface);
        auto const rho = ader ? std::size_t(cells) * B::modes : 0;
        auto const slopes = local && !ader ? 2 * std::size_t(edges) : 0;
        mixtureData_.reserve(modes * (ader ? 2 : 4) + predictors + registers +
            transfers + projected + massModes + rho + slopes);
        auto *p = mixtureData_.data();
        auto const take = [&](std::size_t amount) {
            auto *start = p;
            p += amount;
            return amount ? start : nullptr;
        };
        m.initial = take(modes);
        m.state = take(predictors);
        if (!ader) {
            m.k0 = take(modes);
            m.k1 = take(modes);
        }
        lastStage_ = m.out = take(modes);
        m.correction = take(registers);
        m.flux = take(projected);
        mixtureMass_ = take(massModes);
        m.baseRho = take(rho);
        m.scale = take(slopes);
        m.transfers = take(transfers);
        if (transfers)
            check(cudaMemset(m.transfers, 0, sizeof(double) * transfers), "CUDA species transfers");
    }

    void uploadPartial(Partial field, std::size_t offset, double const *src, std::size_t n) override {
        if (!n) return;
        check(cudaMemcpy(partial(field) + offset, src, n * sizeof(double), cudaMemcpyHostToDevice),
            "CUDA species upload");
        recordTransfer(cudaMemcpyHostToDevice, n * sizeof(double));
    }

    void downloadPartial(Partial field, double *dst, std::size_t n) override {
        if (!n) return;
        check(cudaMemcpy(dst, partial(field), n * sizeof(double), cudaMemcpyDeviceToHost),
            "CUDA species download");
        recordTransfer(cudaMemcpyDeviceToHost, n * sizeof(double));
    }

    void prepareMixture(int stage) override {
        if (!mixture_.count) return;
        mixture_.out = stage == 0 ? mixture_.k0 : stage == 1 ? mixture_.k1 : lastStage_;
        if (count_)
            mixturePrepare(mixture_, input_.data(), count_, stage);
    }

private:

    // Only subcycling supplies a time history and coarse/fine donors.
    void launchEntropy(bool paired, int count, GhostTime<D, false> const &time,
        int const *offsets, int const *donors, double updateSwitch, double const *analyze) {
        if constexpr (D == 2) {
            if (paired) {
                euler_step::planarEntropy<<<(count - 1) / 2 + 1, threads>>>(basis_.data(),
                    cells_.data(), input_.data(), params_, time, offsets, donors, updateSwitch,
                    analyze, error_.data(), count);
                return;
            }
        }
        euler_step::entropy<<<count, threads>>>(basis_.data(), cells_.data(), input_.data(),
            params_, time, offsets, donors, updateSwitch, analyze, error_.data());
    }

    int directions() const {
        return grouped_ && !step_.owned && !massStride_ && !mixture_.count ? D : 1;
    }

    void liftFaces(int d, int axes, M *out) {
        if (axes > 1)
            lift<D><<<count_, threads>>>(basis_.data(), cells_.data(), d, projected_.data(), out);
        else
            lift<<<count_, threads>>>(basis_.data(), cells_.data(), d, projected_.data(), out);
        check(cudaGetLastError(), "AMR hydro lift");
    }

    double *massPlane(int d) {
        return massStride_ ? mass_.data() + d * massStride_ : nullptr;
    }

    void clearMassFluxes() {
        if (massBytes_)
            check(cudaMemset(mass_.data(), 0, massBytes_), "CUDA hydro mass flux reset");
    }

    // Schedules are compact on the host, indexed by absolute level on
    // the device. A fine-only tick leaves all earlier slots untouched.
    template <class T>
    void uploadRates(Buffer<T> &buffer, T const *rates, int n) {
        int const first = step_.start > 0 ? step_.start : 0;
        buffer.reserve(first + n);
        auto const bytes = std::size_t(n) * sizeof(T);
        check(cudaMemcpy(buffer.data() + first, rates, bytes, cudaMemcpyHostToDevice),
            "CUDA hydro level schedule");
        recordTransfer(cudaMemcpyHostToDevice, bytes);
    }

    History<D, sr> history() {
        return {base_.data(), partial_.data(), second_.data(), corrections_.data(),
            cycleSum_.data() != nullptr};
    }

    template <bool ader>
    void gather(M *out, int stage, int const *error = nullptr) {
        if (!step_.rows) return;
        liftMortars<ader><<<step_.rows, threads>>>(basis_.data(), mortarBasis_.data(),
            cells_.data(), mortars_.data(), rows_.data(), step_, projected_.data(), out,
            history(), stage, error);
        check(cudaGetLastError(), "CUDA hydro mortar lift");
    }

    // Topology updates and host corrections finish before the first
    // face projection. The same allocation can stage both transfers.
    template <typename T>
    T const *stageData(T const *data, int n) {
        auto const size = std::size_t(n) * sizeof(T);
        if (size > std::size_t(count_) * sizeof(Face<D, sr>))
            throw std::length_error("CUDA hydro staging capacity exceeded");
        check(cudaMemcpy(projected_.data(), data, size, cudaMemcpyHostToDevice),
            "CUDA hydro correction upload");
        recordTransfer(cudaMemcpyHostToDevice, size);
        return reinterpret_cast<T const *>(projected_.data());
    }

public:
    BatchDevice(Basis<D> const& basis, Cell<D> *cells, int count,
        CellMetrics const &metrics, Parameters params, bool patchShocks)
      : count_(count)
      , step_{count, count, 0, -1, 0}
      , grouped_(D == 2 && !sr && count <= int((128 * 1024) / sizeof(Face<D, sr>)))
      , patchShocks_(patchShocks)
      , params_(params)
      , input_(count)
      , projected_(grouped_ ? D * count : count) {
        if constexpr (!sr && D == 2) {
            int major, minor;
            int const device = deviceIndex();
            check(cudaDeviceGetAttribute(&major, cudaDevAttrComputeCapabilityMajor, device), "CUDA major version");
            check(cudaDeviceGetAttribute(&minor, cudaDevAttrComputeCapabilityMinor, device), "CUDA minor version");
            bool const sm61 = major == 6 && minor == 1;
            paired_ = sm61 || (major == 8 && minor == 0);
            pairedSyncEntropy_ = sm61 || (major == 8 && minor == 6);
        }
        basis_.upload(&basis, 1);
        metricCount_ = metrics.count;
        metrics_.upload(metrics.rows, metricCount_);
        // Relocate the disposable staging records in place before upload.
        for (int i = 0; i < count; ++i)
            cells[i].metric = metrics_.data() + (cells[i].metric - metrics.rows);
        cells_.upload(cells, count);
    }

    EulerView eulerView(int count, int faces, int rows) override {
        if constexpr (D == 3 && !sr) {
            return {count, faces, rows, cells_.data(), input_.data(), mass_.data(),
                mortars_.data(), rows_.data(), basis_.data()};
        }
        throw std::logic_error("Resident gravity requires 3D Euler");
    }

    void eulerStencil(int const *offsets, int count, int const *donors, int entries,
        double const *project) override {
        euler_ = std::make_unique<euler_step::Storage<M>>();
        euler_->count = count;
        if (entries) {
            euler_->offsets.upload(offsets, std::size_t(count) + 1);
            euler_->donors.upload(donors, entries);
        }
        euler_->analyze.upload(project, Basis<D>::nodes * Basis<D>::modes);
        euler_->blocks.reserve((count - 1) / euler_step::threads + 1);
    }

    double eulerRate(int count, int coarsest) override {
        if constexpr (!sr) {
            // Face projections are idle during the pre-kick CFL estimate.
            static_assert(sizeof(euler_step::Rate) <= sizeof(Face<D, sr>));
            projected_.reserve(count);    // A failed growth may have released the old scratch.
            auto *rates = reinterpret_cast<euler_step::Rate *>(projected_.data());
            if constexpr (D == 3)
                euler_step::rates<<<count, threads>>>(basis_.data(), cells_.data(),
                    input_.data(), params_, coarsest, rates);
            else if (paired_)
                euler_step::planarRates<true><<<(count - 1) / 2 + 1, threads>>>(basis_.data(), cells_.data(),
                    input_.data(), params_, coarsest, rates, count);
            else
                euler_step::planarRates<<<count, threads>>>(basis_.data(), cells_.data(),
                    input_.data(), params_, coarsest, rates);
            check(cudaGetLastError(), "CUDA Euler nodal speeds");
            euler_step::maxRate<<<1, euler_step::threads>>>(rates, count);
            check(cudaGetLastError(), "CUDA Euler CFL reduction");
            double rate;
            check(cudaMemcpy(&rate, rates, sizeof(rate), cudaMemcpyDeviceToHost),
                "CUDA Euler CFL result");
            recordTransfer(cudaMemcpyDeviceToHost, sizeof(rate));
            if (!(std::isfinite(rate) && rate > 0))
                throw std::domain_error("Invalid CUDA Euler wave speed or mean");
            return rate;
        }
        throw std::logic_error("Resident gravity requires 3D Euler");
    }

    void eulerSave(int count) override {
        if (!euler_ || euler_->count != count)
            throw std::logic_error("Missing CUDA Euler entropy stencil");
        euler_->rollback.reserve(count);
        check(cudaMemcpyAsync(euler_->rollback.data(), input_.data(), sizeof(M) * std::size_t(count),
            cudaMemcpyDeviceToDevice), "CUDA Euler pre-kick snapshot");
    }

    void eulerRestore(int count) override {
        check(cudaMemcpyAsync(input_.data(), euler_->rollback.data(), sizeof(M) * std::size_t(count),
            cudaMemcpyDeviceToDevice), "CUDA Euler rollback");
    }

    void eulerRead(M *dest, int count) override {
        input_.download(dest, count);
    }

    bool eulerTick(Tick tick, SpaceTime<D> const *table, double updateSwitch) override {
        if constexpr (!sr) {
            constexpr int block = euler_step::threads;
            auto *sums = euler_->blocks.data();
            int const n = std::max(step_.active, step_.finishing);
            int const blocks = (n - 1) / block + 1;
            bool const final = step_.finishing == euler_->count;
            if (tick.first) {
                if (tick.drift) {
                    euler_step::startDrift<<<blocks, block>>>(cells_.data(), input_.data(),
                        step_, sums);
                    check(cudaGetLastError(), "CUDA Euler initial moment drift");
                } else {
                    check(cudaMemset(sums, 0, blocks * sizeof(*sums)), "CUDA Euler moment reset");
                }
            }
            // Read parent energy and ADER momentum directly from the
            // waiting histories. Only RK needs the intermediate means.
            tick.firstWaiting = tick.boundary;
            bool const drift = tick.drift;
            if (table) tick.drift = false;
            subcycle(nullptr, tick, table, nullptr, nullptr, 0);
            auto *result = reinterpret_cast<M *>(projected_.data());
            auto *loss = reinterpret_cast<LimiterLoss<D> *>(result + step_.finishing);
            auto const *means = tick.drift ?
                reinterpret_cast<double const *>(loss + step_.finishing) : nullptr;
            auto const *predictor = table ? polynomials_.data() : nullptr;
            if (final) {
                euler_step::collect<true><<<blocks, block>>>(cells_.data(), input_.data(),
                    base_.data(), step_, predictor, drift, loss, means, sums);
                check(cudaGetLastError(), "CUDA Euler final moment sums");
                euler_step::project<<<1, block>>>(sums, blocks, error_.data());
                check(cudaGetLastError(), "CUDA Euler moment projection");
                euler_step::restore<<<blocks, block>>>(basis_.data(), input_.data(), loss,
                    step_.finishing, sums);
                check(cudaGetLastError(), "CUDA Euler moment restoration");
            } else {
                euler_step::collect<false><<<blocks, block>>>(cells_.data(), input_.data(),
                    base_.data(), step_, predictor, drift, loss, means, sums);
                check(cudaGetLastError(), "CUDA Euler partial moment sums");
            }
            auto endpoint = step_;
            endpoint.active = endpoint.finishing;
            GhostTime<D, false> const time{cells_.data(), history(), spaceTime_.data(),
                predictor, endpoint, 0};
            launchEntropy(paired_, endpoint.active, time, euler_->offsets.data(),
                euler_->donors.data(), updateSwitch, euler_->analyze.data());
            check(cudaGetLastError(), "CUDA Euler entropy synchronization");
            if (!final) return true;
            int error;
            error_.download(&error, 1);
            if (error) {
                if (table) {
                    completed -= pendingTicks_;
                    completedFaces -= pendingFaces_;
                }
                return false;
            }
            limitsCompleted += (table ? 1 : 4) * pendingTicks_;
            if (!table) {
                completed += 3 * pendingTicks_;
                completedFaces += 3 * pendingFaces_;
            }
            return true;
        }
        throw std::logic_error("Resident gravity requires 3D Euler");
    }

    void configureGhosts(Donors<D> const *sources, int n) override {
        sources_.upload(sources, n);
        ghosts_.reserve(n);
    }

    void configureMortars(MortarBasis<D> const &basis, Mortar const *faces, int n,
        MortarRow const *rows, int nr) override {
        mortarBasis_.upload(&basis, 1);
        mortars_.upload(faces, n);
        rows_.upload(rows, nr);
        step_.rows = nr;
        step_.faces = n;
        projected_.reserve(n);
    }

    void select(Window step) override {
        count_ = step.active;
        step_ = step;
    }

    void beginMassFluxes(std::size_t cells, int mortars) override {
        // The stride covers the full hierarchy, even when select() switches
        // to a smaller active prefix. Mortars follow the D positive planes.
        auto const size = D * cells + mortars;
        if (size)
            mass_.reserve(size);
        else
            mass_ = {};
        massStride_ = cells;
        massBytes_ = size * sizeof(double);
        clearMassFluxes();
    }

    void exportMassFluxes(void *dest) override {
        if (!massBytes_)
            throw std::logic_error("CUDA hydro mass flux recording is disabled");
        check(cudaMemcpy(dest, mass_.data(), massBytes_, cudaMemcpyDeviceToHost),
            "CUDA hydro mass flux download");
        recordTransfer(cudaMemcpyDeviceToHost, massBytes_);
    }

    void configureExports(int const *indices, int n) override {
        exportIndices_.upload(indices, n);
    }

    void exportStates(M *states, int n) override {
        // The active derivative prefix is unused until the second exchange.
        exportModes<<<n, threads>>>(input_.data(), exportIndices_.data(), output_.data());
        check(cudaGetLastError(), "CUDA hydro export gather");
        output_.download(states, n);
    }

    template <typename T>
    static void uploadStrip(T *dst, T const *src, int n) {
        auto const bytes = std::size_t(n) * sizeof(T);
        check(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice), "CUDA hydro import");
        recordTransfer(cudaMemcpyHostToDevice, bytes);
    }

    void importStates(M const *states) override {
        uploadStrip(input_.data() + step_.owned, states, step_.imports);
    }

    void importIncrement(M const *states, int offset, int n, int stage) override {
        auto &buffer = stage == 0 ? base_ : stage == 1 ? partial_ : second_;
        uploadStrip(buffer.data() + offset, states, n);
    }

    void saveBoundary(M const *base, int n, int capacity) override {
        base_.reserve(capacity);
        base_.upload(base, n);
        partial_.reserve(capacity);
        second_.reserve(capacity);
        corrections_.reserve(step_.faces);
        // At stage one a provisional flux accompanies each first-half
        // fine flux. The regular face scratch is idle during this solve.
        projected_.reserve(std::size_t(2) * step_.faces);
    }

    void setRate(double x, double y, double z) override {
        params_.omega[0] = x;
        params_.omega[1] = y;
        params_.omega[2] = z;
        params_.moving = x != 0 || y != 0 || z != 0;
    }

    void refresh(double dt, unsigned char const *flags) override {
        if (step_.start >= 0) {
            retimeLevels<<<1, 32>>>(metrics_.data(), metricCount_, dt, step_.start);
            check(cudaGetLastError(), "CUDA hydro dyadic step metadata");
            return;
        }
        auto const *bits = flags ? stageData(flags, count_) : nullptr;
        retime<<<(count_ - 1) / 128 + 1, 128>>>(cells_.data(), count_, metrics_.data(),
            metricCount_, dt, bits);
        check(cudaGetLastError(), "CUDA hydro step metadata");
    }

    void sync(M const *all, Change<D> const *changes, int n, std::size_t bytes, int stage) override {
        stage_ = stage;
        if (all) {
            input_.upload(all, count_);
        } else if (n) {
            // The RK increment or ADER polynomial is dead until the
            // volume launch. Stage the packet there, including large edits.
            void *storage = output_.data();
            if (!storage)
                storage = polynomials_.data();
            if (!storage || bytes > std::size_t(count_) * sizeof(M))
                throw std::length_error("CUDA hydro correction capacity exceeded");
            check(cudaMemcpy(storage, changes, bytes, cudaMemcpyHostToDevice),
                "CUDA hydro coefficient upload");
            recordTransfer(cudaMemcpyHostToDevice, bytes);
            auto const *patch = static_cast<Change<D> const *>(storage);
            scatterChanges<<<(n - 1) / 128 + 1, 128>>>(input_.data(), patch, n);
            check(cudaGetLastError(), "CUDA hydro correction scatter");
        }
    }

#include "cuda_hydro_advance.cuh"

    void saveBase() override {
        output_.reserve(count_);
        base_.reserve(count_);
        partial_.reserve(count_);
        check(cudaMemcpyAsync(base_.data(), input_.data(), std::size_t(count_) * sizeof(M),
            cudaMemcpyDeviceToDevice), "CUDA hydro RK base");
    }

    void shockNormals(unsigned char const *flags) override {
        if constexpr (!sr)
            uploadNormals(cells_.data(), step_, projected_.data(), flags);
    }

    void detectShocks(int stage, bool havePressure = false) {
        if constexpr (!sr) {
            if (!patchShocks_ || !count_) return;
            GhostTime<D, false> const time{cells_.data(), history(), spaceTime_.data(),
                stage < 0 ? polynomials_.data() : nullptr, step_, stage};
            detectPatchShocks(cells_.data(), input_.data(), params_, mortars_.data(),
                rows_.data(), time, projected_.data(), havePressure);
        }
    }

    void spatial(StageRotation rates, bool havePressure = false) {
        detectShocks(rates.stage, havePressure);
        mixture_.error = (sr || step_.start >= 0) ? error_.data() : nullptr;
        if (count_) {
            volume<<<count_, threads>>>(basis_.data(), cells_.data(), params_, input_.data(),
                output_.data(), error_.data(), rates);
            check(cudaGetLastError(), "AMR hydro volume");
            if (mixture_.count)
                mixtureVolume(mixture_, basis_.data(), cells_.data(), params_,
                    input_.data(), rates, count_);
        }
        int const axes = directions();
        for (int d = 0; count_ && d < D; d += axes) {
            faces<<<dim3(count_ + step_.imports, axes), threads>>>(basis_.data(), cells_.data(), params_, d,
                input_.data(), projected_.data(), error_.data(), rates, step_, massPlane(d), mixtureMass_);
            check(cudaGetLastError(), "AMR hydro faces");
            if (mixture_.count)
                mixtureFaces<D, sr, false>(mixture_, basis_.data(), spaceTime_.data(),
                    cells_.data(), step_, d, rates.stage, mixtureMass_);
            liftFaces(d, axes, output_.data());
        }
        if (step_.faces) {
            rkMortars<<<step_.faces, threads>>>(basis_.data(), mortarBasis_.data(),
                cells_.data(), mortars_.data(), params_, step_, input_.data(), projected_.data(),
                history(), rates, error_.data(), massPlane(D), mixtureMass_, mixture_.scale);
            check(cudaGetLastError(), "CUDA hydro mortar flux");
            if (mixture_.count)
                mixtureMortars<D, sr, false>(mixture_, basis_.data(), spaceTime_.data(),
                    cells_.data(), step_, rates.stage, mixtureMass_, mortarBasis_.data(),
                    mortars_.data(), rows_.data());
            gather<false>(output_.data(), rates.stage,
                (sr || step_.start >= 0) ? error_.data() : nullptr);
        }
    }

    void combine(int stage, bool residentTick = false) {
        auto const n = stage == 2 && step_.start >= 0 ? step_.finishing : count_;
        auto const size = std::size_t(n) * M::fields * Basis<D>::modes;
        // A gravity batch can switch between synchronized and subcycled
        // intervals. Reuse the same full accumulator on either schedule
        // and keep partial_ compact for the waiting boundary histories.
        auto *sum = residentTick || step_.start >= 0 ? cycleSum_.data() : partial_.data();
        nextStage<<<(size + 127) / 128, 128>>>(input_.data(), output_.data(),
            base_.data(), sum, stage, size);
        check(cudaGetLastError(), "CUDA hydro SSPRK combination");
    }

    void limitPrefix(Window window, int ghostCount, int stage, M *dest, bool patch,
        LimiterLoss<D> *loss, double *pressure) {
        if (ghostCount) {
            GhostTime<D, sr> const time{window.start < 0 ? nullptr : cells_.data(), history(),
                spaceTime_.data(), polynomials_.data(), window, stage < 0 ? 0 : stage};
            transferGhosts<<<ghostCount, threads>>>(basis_.data(), sources_.data(),
                input_.data(), ghosts_.data(), time);
            check(cudaGetLastError(), "CUDA hydro limiter ghosts");
        }
        limiter::limitModes<<<window.active, threads>>>(basis_.data(), cells_.data(), params_,
            input_.data(), ghosts_.data(), dest, patch, loss, pressure, error_.data());
        check(cudaGetLastError(), "CUDA hydro spatial limiter");
    }

    void summarize(Tick tick, double *tail, bool ader, int stage) {
        if constexpr (!sr) {
            double *means = tick.drift ? tail + std::size_t(stage) * count_ * D : nullptr;
            double *energy = tick.firstWaiting < tick.boundary && (ader || stage == 1) ?
                tail + tick.means(count_, D, ader) : nullptr;
            if (!means && !energy) return;
            tickFields<<<(count_ - 1) / 128 + 1, 128>>>(cells_.data(), count_, tick.firstWaiting,
                input_.data(), history(), spaceTime_.data(), polynomials_.data(), means, energy);
            check(cudaGetLastError(), "CUDA hydro drift and entropy means");
        }
    }

    bool subcycle(M *packed, Tick tick, SpaceTime<D> const *table,
        amr::RkRotation const *rk, amr::RotationProfile<3> const *ader, int levels) override {
        bool const predictStep = table != nullptr;
        auto const bytes = tick.bytes<D, sr>(step_, predictStep);
        auto const prefix = limitedBytes<D, sr>(step_.finishing, !sr) - sizeof(int);
        auto const extra = bytes - prefix - sizeof(int);

        // Stage means normally fit directly in the tail of the endpoint
        // packet, beyond the face scratch used by the next RK stage.
        // A small finishing level may require relocating that tail once.
        constexpr auto faceBytes = sizeof(Face<D, sr>);
        bool const reflux = !predictStep && step_.start >= 0;
        auto const scratch = std::max(std::size_t(count_) * directions(), std::size_t(step_.faces) *
            (reflux ? 2 : 1)) * faceBytes;
        auto const offset = !predictStep && scratch > prefix ?
            std::max(scratch, prefix + extra) : prefix;
        auto const capacity = std::max({scratch, bytes, offset + extra});
        projected_.reserve((capacity + faceBytes - 1) / faceBytes);
        auto *packet = reinterpret_cast<unsigned char *>(projected_.data());
        auto *tail = reinterpret_cast<double *>(packet + offset);
        error_.reserve(1);
        if ((!sr && packed) || tick.first) {
            // With no host consumer between resident ticks, latch failure
            // until the final packet and commit the counters together.
            pendingTicks_ = pendingFaces_ = 0;
            check(cudaMemset(error_.data(), 0, sizeof(int)), "CUDA hydro subcycle status");
        }
        if (predictStep) {
            // The corrector accumulates in input_, including contributions
            // to a parent still waiting in its inactive suffix.
            predict(nullptr, *table, nullptr, 0, ader, levels, nullptr);
            summarize(tick, tail, true, 0);
        } else {
            auto const activeBytes = std::size_t(count_) * sizeof(M);
            base_.reserve(count_);
            cycleSum_.reserve(count_);
            output_.reserve(count_);
            if (reflux) {
                partial_.reserve(tick.boundary);
                second_.reserve(tick.boundary);
                corrections_.reserve(step_.faces);
            }
            check(cudaMemcpyAsync(base_.data(), input_.data(), activeBytes,
                cudaMemcpyDeviceToDevice), "CUDA hydro subcycle base");
            if (levels) uploadRates(stageRates_, rk, levels);
            for (int s = 0; s < 3; ++s) {
                // Preserve the suffix of output_: its pending K2 is
                // corrected by the second fine half-step's mortar lift.
                limitPrefix(step_, tick.ghosts, s, output_.data(), true, nullptr,
                    patchShocks_ ? reinterpret_cast<double *>(projected_.data()) : nullptr);
                if (tick.first)
                    std::swap(input_, output_);
                else
                    check(cudaMemcpyAsync(input_.data(), output_.data(), activeBytes,
                        cudaMemcpyDeviceToDevice), "CUDA hydro limited stage");
                spatial({levels ? stageRates_.data() : nullptr, s}, true);
                combine(s, true);
                if (s < 2) summarize(tick, tail, false, s);
            }
        }

        Window endpoint = step_;
        endpoint.active = step_.finishing;
        auto *result = reinterpret_cast<M *>(packet);
        auto *loss = sr ? nullptr : reinterpret_cast<LimiterLoss<D> *>(result + endpoint.active);
        limitPrefix(endpoint, tick.endpointGhosts, 0, result, true, loss, nullptr);
        if (offset != prefix && extra)
            check(cudaMemcpyAsync(packet + prefix, tail, extra, cudaMemcpyDeviceToDevice),
                "CUDA hydro subcycle means");
        check(cudaMemcpyAsync(input_.data(), result, std::size_t(endpoint.active) * sizeof(M),
            cudaMemcpyDeviceToDevice), "CUDA hydro retained endpoint");
        if (!packed) {
            ++pendingTicks_;
            pendingFaces_ += step_.faces;
            return true;
        }
        check(cudaMemcpyAsync(packet + bytes - sizeof(int), error_.data(), sizeof(int),
            cudaMemcpyDeviceToDevice), "CUDA hydro subcycle result");
        check(cudaMemcpy(packed, packet, bytes, cudaMemcpyDeviceToHost), "CUDA hydro endpoint");
        recordTransfer(cudaMemcpyDeviceToHost, bytes);
        int error;
        std::memcpy(&error, reinterpret_cast<unsigned char const *>(packed) + bytes - sizeof(int),
            sizeof(error));
        if (error) return false;
        limitsCompleted += predictStep ? 1 : 4 * (1 + pendingTicks_);
        if (!predictStep) {
            completed += 3 * (1 + pendingTicks_);
            completedFaces += 3 * (step_.faces + pendingFaces_);
        }
        return true;
    }

    bool limited(M *packed, bool patch, bool collect, int ghostCount,
        int stage, bool advance, amr::RkRotation const *rotation, int levels,
        bool keepEndpoint = false) override {
        // Even with no active volume the subsequent flux call must run:
        // a waiting parent can border a fine patch on another rank.
        if (!count_) return true;
        if (advance) {
            if (!keepEndpoint) saveBase();
            if (levels)
                stageRates_.upload(rotation, levels);
        }
        error_.reserve(1);
        check(cudaMemset(error_.data(), 0, sizeof(int)), "CUDA hydro limiter status");
        auto const bytes = limitedBytes<D, sr>(count_, collect);
        constexpr int block = 128;
        int const blocks = (count_ - 1) / block + 1;
        for (int s = advance ? 0 : 3; s <= 3; ++s) {
            // Limit into the inactive state, preserving all stencil reads.
            // The final pass appends the compact projection data and status.
            bool const final = s == 3;
            // A waiting parent's RK increment and ADER update occupy the
            // suffixes of output_ and input_. Only write the active prefix.
            bool const localEndpoint = (step_.start >= 0 || step_.owned) && packed;
            auto const size = final && (packed || keepEndpoint) ? (bytes + sizeof(M) - 1) / sizeof(M) : count_;
            if (localEndpoint)
                projected_.reserve((bytes + sizeof(Face<D, sr>) - 1) / sizeof(Face<D, sr>));
            else
                output_.reserve(size);
            M *dest = localEndpoint ? reinterpret_cast<M *>(projected_.data()) : output_.data();
            auto *loss = final && collect ?
                reinterpret_cast<LimiterLoss<D> *>(dest + count_) : nullptr;
            // Transverse control also needs the means of untroubled cells.
            auto *pressure = !final && !sr && (!patch || patchShocks_) ?
                reinterpret_cast<double *>(projected_.data()) : nullptr;
            limitPrefix(step_, ghostCount, stage, dest, patch, loss, pressure);
            if (step_.start < 0 && !step_.owned) {
                std::swap(input_, output_);
            } else if (!packed) {
                // Only the derivative consumes this prefix. A local endpoint
                // is followed by a new selection and a fresh host upload.
                check(cudaMemcpyAsync(input_.data(), dest, sizeof(M) * std::size_t(count_),
                    cudaMemcpyDeviceToDevice), "CUDA limited prefix");
            }
            if (!packed && !keepEndpoint) {
                int error;
                error_.download(&error, 1);
                if (!error) ++limitsCompleted;
                return !error;
            }
            if (final)
                break;
            if constexpr (!sr) {
                if (pressure && !patchShocks_) {
                    auto *flags = reinterpret_cast<unsigned char *>(pressure + count_);
                    limiter::mark<<<blocks, block>>>(cells_.data(), input_.data(),
                        pressure, flags, params_.gamma, count_);
                    check(cudaGetLastError(), "CUDA hydro shock sensor");
                    limiter::transverse<<<blocks, block>>>(cells_.data(), flags, count_);
                    check(cudaGetLastError(), "CUDA hydro transverse faces");
                }
            }
            if (mixture_.count) prepareMixture(s);
            spatial({levels ? stageRates_.data() : nullptr, s}, true);
            if (mixture_.count && s == 2)
                mixtureFinish<D>(mixture_, count_);
            combine(s);
        }
        if (keepEndpoint) return true;
        auto *result = step_.start >= 0 || step_.owned ?
            reinterpret_cast<M *>(projected_.data()) : input_.data();
        auto *status = reinterpret_cast<unsigned char *>(result) + bytes - sizeof(int);
        check(cudaMemcpyAsync(status, error_.data(), sizeof(int), cudaMemcpyDeviceToDevice),
            "CUDA hydro limiter result");
        check(cudaMemcpy(packed, result, bytes, cudaMemcpyDeviceToHost),
            "CUDA hydro limited modes");
        recordTransfer(cudaMemcpyDeviceToHost, bytes);
        int error;
        std::memcpy(&error, reinterpret_cast<unsigned char const *>(packed) + bytes - sizeof(int),
            sizeof(error));
        if (error) {
            // A failed fused advance is repeated stage by stage. Its
            // provisional integrals must not survive that retry.
            if (advance) clearMassFluxes();
            if (!advance && step_.start < 0 && !step_.owned) {
                // A closed ADER corrector stayed resident for this pass.
                // Restore it intact for host limiting and step rejection.
                std::swap(input_, output_);
                input_.download(packed, count_);
            }
            return false;
        }
        limitsCompleted += advance ? 4 : 1;
        completed += advance ? 3 : 0;
        if (advance) completedFaces += 3 * std::size_t(step_.faces);
        return true;
    }

    bool apply(M* packed, amr::RkRotation const* rotation, int levels, int stage) override {
        // All three SSPRK stages share this tick's compact level table.
        if (levels && stage == 0) {
            uploadRates(stageRates_, rotation, levels);
        }
        StageRotation const rates{levels ? stageRates_.data() : nullptr, stage};
        // Only RK reads neighboring input modes after computing the volume.
        output_.reserve(count_);
        bool const checkState = sr || (step_.start >= 0 && step_.faces);
        if (checkState) {
            error_.reserve(1);
            check(cudaMemset(error_.data(), 0, sizeof(int)), "CUDA hydro stage status");
        }
        spatial(rates);
        if (checkState) {
            int error;
            error_.download(&error, 1);
            if (error == 3) return false;    // retry the hierarchy at half dt
            if (error == 1) throw std::domain_error("Inadmissible SRHD conserved state");
            if (error == 2) throw std::runtime_error("SRHD pressure recovery failed to converge");
        }
        if (mixture_.count && stage == 2 && step_.finishing)
            mixtureFinish<D>(mixture_, step_.finishing);
        if (stage_ < 0) {
            output_.download(packed, stage == 2 ? step_.finishing : count_);
        } else {
            combine(stage_);
            input_.download(packed, count_);
        }
        ++completed;
        completedFaces += step_.faces;
        return true;
    }

    void predict(M* packed, SpaceTime<D> const& a, Predictor<D>* traces, int mortars,
        amr::RotationProfile<3> const* rotation, int levels, double *momentum) override {
        if constexpr (!sr) {
            if (!spaceTime_.data())
                spaceTime_.upload(&a, 1);
            polynomials_.reserve(step_.owned ? step_.owned + step_.imports : count_);
            detectShocks(-1);
            exported_.reserve(mortars);
            if (levels) uploadRates(profiles_, rotation, levels);
            auto const *active = levels ? profiles_.data() : nullptr;
            // This storage is idle until the face projection starts.
            auto *means = momentum ? reinterpret_cast<double *>(projected_.data()) : nullptr;
            if (count_) {
                predictVolume<<<count_, SpaceTime<D>::nodes>>>(basis_.data(), spaceTime_.data(),
                    cells_.data(), params_, input_.data(), polynomials_.data(),
                    mortars ? exported_.data() : nullptr,
                    active, means, mixture_.baseRho);
                check(cudaGetLastError(), "AMR ADER predictor and volume");
                if (mixture_.count)
                    mixturePredict(mixture_, basis_.data(), spaceTime_.data(), cells_.data(), params_,
                        input_.data(), polynomials_.data(), active, count_);
            }
            if (momentum && count_) {
                auto const bytes = std::size_t(count_) * D * sizeof(double);
                check(cudaMemcpy(momentum, means, bytes, cudaMemcpyDeviceToHost), "ADER momentum");
                recordTransfer(cudaMemcpyDeviceToHost, bytes);
            }
            exported_.download(traces, mortars);
            if (!step_.owned) correct(packed, nullptr, levels != 0);
        } else {
            throw std::logic_error("ADER requires Euler hydrodynamics");
        }
    }

    void correct(M *packed, Predictor<D> const *imports, bool rotating) override {
        if constexpr (!sr) {
            if (step_.imports)
                uploadStrip(polynomials_.data() + step_.owned, imports, step_.imports);
            auto const *active = rotating ? profiles_.data() : nullptr;
            int const axes = directions();
            for (int d = 0; count_ && d < D; d += axes) {
                // The paired launch only writes local fluxes. Imported faces and
                // auxiliary mass projections retain their one-face indexing.
                if (paired_ && !step_.owned && !step_.imports && !massStride_ && !mixture_.count) {
                    if constexpr (D == 2)
                        predictPlanarFaces<<<dim3((count_ - 1) / 2 + 1, axes), 32>>>(basis_.data(),
                            spaceTime_.data(), cells_.data(), params_, d, polynomials_.data(),
                            projected_.data(), step_.active);
                } else {
                    predictFaces<<<dim3(count_ + step_.imports, axes), 2 * threads>>>(basis_.data(),
                        spaceTime_.data(), cells_.data(), params_, d, polynomials_.data(), projected_.data(), active,
                        step_, massPlane(d), mixtureMass_);
                }
                check(cudaGetLastError(), "AMR ADER face projection");
                if (mixture_.count)
                    mixtureFaces<D, sr, true>(mixture_, basis_.data(), spaceTime_.data(),
                        cells_.data(), step_, d, -1, mixtureMass_);
                liftFaces(d, axes, input_.data());
            }
            if (step_.faces) {
                aderMortars<<<step_.faces, 2 * threads>>>(basis_.data(), mortarBasis_.data(),
                    spaceTime_.data(), cells_.data(), mortars_.data(), params_, step_,
                    polynomials_.data(), projected_.data(), active, massPlane(D), mixtureMass_);
                check(cudaGetLastError(), "CUDA ADER space-time mortar flux");
                if (mixture_.count)
                    mixtureMortars<D, sr, true>(mixture_, basis_.data(), spaceTime_.data(),
                        cells_.data(), step_, -1, mixtureMass_, mortarBasis_.data(),
                        mortars_.data(), rows_.data());
                gather<true>(input_.data(), -1);
            }
            if (packed)
                input_.download(packed, step_.finishing);
            ++completed;
            completedFaces += step_.faces;
        } else {
            throw std::logic_error("ADER requires Euler hydrodynamics");
        }
    }
};

}    // namespace

std::size_t completedBatches() noexcept {
    return completed;
}

std::size_t completedLimits() noexcept {
    return limitsCompleted;
}

std::size_t completedMortars() noexcept {
    return completedFaces;
}

template <int D, bool sr>
std::unique_ptr<Device<D, sr>> Device<D, sr>::create(
    Basis<D> const& basis, Cell<D> *cells, int count, CellMetrics const &metrics,
    Parameters parameters, bool patchShocks) {
    return std::make_unique<BatchDevice<D, sr>>(basis, cells, count, metrics, parameters, patchShocks);
}

template struct Device<2, false>;
template struct Device<3, false>;
template struct Device<2, true>;

}    // namespace astro_cuda::hydro
