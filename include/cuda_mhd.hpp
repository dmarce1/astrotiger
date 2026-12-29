#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace astro_cuda::mhd {

// Accepted full RK or ADER steps, including all ticks on every level.
std::size_t completedSteps() noexcept;

// Count cells in accepted streaming batches, excluding CFL reductions.
struct WenoWork {
    std::size_t rkCells = 0, predictorCells = 0;
};
WenoWork wenoWork() noexcept;

enum class PackedOutput { modal, means, predictor, localPredictor };

template <int D>
struct InteriorProjection {};

// RT2 has 24 unresolved interior potential moments. Each correction
// sees one slice of each of the three potential components, at most
// three source indices along either continuous axis.
template <>
struct InteriorProjection<3> {
    static constexpr int rows = 24, columns = 3 * 3 * 3;
    int count;
    unsigned char target[rows], length[rows], source[columns][rows];
    double coefficient[columns][rows];
};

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
    double analysis[modes][nodes];
    double inverse[D][lower];
    double derivative[D][lower][nodes];
    int target[D][lower];
    double project[surface][D - 1][N + 1];
    int trace[D][modes];
    double lift[D][2][modes];
    double edge[N][N + 1];
    // Each A_ij contributes only to B_i and B_j.
    double curl[pairs][2][block][nodes];
    // The positivity anchor needs the mean curl. On limited P1 grids
    // the energy correction also uses the two linear magnetic modes.
    static constexpr int anchor = N == 2 ? modes : 1;
    static constexpr int depth = D == 3 ? N : 1;
    double magnetic[pairs][2][block][anchor];
    InteriorProjection<D> interior;
    double tangential[2][N + 1][N + 1], axial[2][depth][depth];
    double electric[pairs][block][nodes];
};

template <int D, int N>
struct FacePlan;

// Absolute potential offsets in the packed array. One member per incident
// edge segment, in the same quadrant order as the host exchange plan.
struct StagePlan {
    // Sorted packed offsets of each present level and one past the end.
    std::vector<int> levels;
    struct Member {
        int slot, half;
    };
    struct Group {
        int begin, end, source;
    };
    struct Copy {
        int from, to;
    };
    struct Hanging {
        int from, to, stride, tangential, axial;
    };
    struct Stencil {
        int donor[2][2];
    };
    struct Fine {
        int cells[4];
    };
    std::vector<Member> members;
    std::vector<Group> groups;
    std::vector<Copy> copies;
    std::vector<Hanging> hanging;
    std::vector<int> hangingEnds;
    std::vector<Stencil> stencils;
    std::vector<Fine> fine;
};

struct SubcyclePlan {
    // Mark shared potential moments by line. The axial modes of a line
    // always have the same owner. Two words cover all 48 lines in 3D.
    struct Donor {
        int cell;
        unsigned shared[2];
    };
    struct Band {
        int coarse, count, fine, neighbors;
        int coarseBegin, fineBegin, end;
        bool overlapsParent;
    };
    std::vector<StagePlan::Copy> rim;
    std::vector<Band> bands;
    std::vector<Donor> coarse;
    std::vector<int> fine;
    std::vector<unsigned char> mask;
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
    int next[D];
    int previous[D];
    // CUDA MHD accepts only dyadic meshes. fitsHierarchy bounds both
    // factors by 32768. Multiplication by a power of two commutes with
    // the two rounded reciprocals in 1/h(p) over this normal range.
    std::uint16_t scale = 1, period = 1;

#ifdef __CUDACC__
    __host__ __device__
#endif
    constexpr double inverseH(double inverseRoot) const {
        return inverseRoot * scale;
    }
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
    static constexpr int predictorSize = 9 * (Table::lower + (N == 3));
    static constexpr int rateSize(bool ct, bool meansOnly) {
        return (ct ? 8 - D : 9) * (meansOnly ? 1 : Table::modes) + (ct ? Table::dofs : 0);
    }
    virtual ~Device() = default;
    static std::unique_ptr<Device> create(Basis<D, N> const &basis, int batch);
    static bool fits(std::size_t count, std::size_t interfaces, bool ct, bool mixed = false);
    // A non-null speed requests only the CFL reduction. A rejected batch
    // must be re-evaluated with the host's original basis arithmetic.
    virtual bool apply(Input<D, N> const *cells, int count, Parameters params,
        Result<D, N> *result, double *speed) = 0;

    // One immutable geometry upload per batch of a solver layout.
    virtual void addBatch(Geometry<D> const *geometry, int count, bool ct, double inverseRoot) = 0;
    virtual bool retained(std::size_t batch) const = 0;
    virtual void invalidate() noexcept = 0;
    // A null state explicitly consumes the full batch retained by the
    // preceding CFL evaluation. All other calls upload fresh modal data.
    // Rates omit higher fluid modes for WENO but retain every CT moment.
    // A predictor returns all nine fields in field-major order per cell.
    // All three layouts append a single status double to the batch.
    virtual bool applyPacked(std::size_t batch, int first, int count, double const *state,
        Parameters params, double *result, double *speed,
        PackedOutput output = PackedOutput::modal, double fineDt = 0.) = 0;
    virtual void prepare(StagePlan const &plan, FacePlan<D, N> const &faces) = 0;
    virtual void prepareLocal(SubcyclePlan const &plan) = 0;
    // Consume the unchanged CFL input. On rejection the caller's original
    // fields still contain the complete state for the normal retry path.
    virtual bool advance(Parameters params, double dt, bool limited, double *state,
        bool local = false, bool ader = false) = 0;
};

}    // namespace astro_cuda::mhd
