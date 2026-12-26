#pragma once

#include <cstddef>
#include <memory>

namespace astro_cuda::mhd {

template <int D, int N>
struct Basis {
    static constexpr int nodes = D == 3 ? 64 : (N + 1) * (N + 1);
    static constexpr int modes = D == 3 ? 10 : N * (N + 1) / 2;
    static constexpr int plane = nodes / (N + 1);
    static constexpr int surface = D == 2 ? N : N * (N + 1) / 2;
    static constexpr int pairs = D * (D - 1) / 2;
    static constexpr int block = (N + 1) * (N + 1) * (D == 3 ? N : 1);
    static constexpr int dofs = pairs * block;
    static constexpr int lower = N == 2 ? 1 : D + 1;
    double synthesis[modes][nodes];
    double derivative[D][lower][nodes];
    int target[D][lower];
    double project[surface][D - 1][N + 1];
    int trace[D][modes];
    double lift[D][2][modes];
    double edge[N][N + 1];
    // Each A_ij contributes only to B_i and B_j.
    double curl[pairs][2][block][nodes];
    double electric[pairs][block][nodes];
};

struct Parameters {
    double gamma, ch, damping;
    double background[3];
    bool ct, hlld;
};

// Relative offsets remain valid when a substep selects a contiguous
// interval of levels in a batch. A zero offset denotes a host interface.
template <int D>
struct Geometry {
    double inverseH;
    int next[D];
    int previous[D];
};

template <int D, int N>
struct Input {
    using B = Basis<D, N>;
    double modal[9][B::modes];
    double potential[B::dofs];
    double inverseH;
    int neighbor[D];
};

template <int D, int N>
struct Result {
    using B = Basis<D, N>;
    double residual[9][B::modes];
    double electric[B::dofs];
    double flux[D][9][B::plane];
};

template <int D, int N>
struct Device {
    using Table = Basis<D, N>;
    // CT evolves the fluid and transverse components followed by A.
    // GLM evolves all nine modal fields and has no potential.
    static constexpr int ctSize = (8 - D) * Table::modes + Table::dofs;
    static constexpr int glmSize = 9 * Table::modes;
    virtual ~Device() = default;
    static std::unique_ptr<Device> create(Basis<D, N> const &basis, int batch);
    // A non-null speed requests only the CFL reduction. A rejected batch
    // must be re-evaluated with the host's original basis arithmetic.
    virtual bool apply(Input<D, N> const *cells, int count, Parameters params,
        Result<D, N> *result, double *speed) = 0;

    // One immutable geometry upload per batch of a solver layout.
    virtual void addBatch(Geometry<D> const *geometry, int count, bool ct) = 0;
    virtual bool retained(std::size_t batch) const = 0;
    virtual void invalidate() noexcept = 0;
    // A null state explicitly consumes the full batch retained by the
    // preceding CFL evaluation. All other calls upload fresh modal data.
    // The output uses the same packing as the input plus one status double.
    virtual bool applyPacked(std::size_t batch, int first, int count, double const *state,
        Parameters params, double *result, double *speed) = 0;
};

}    // namespace astro_cuda::mhd
