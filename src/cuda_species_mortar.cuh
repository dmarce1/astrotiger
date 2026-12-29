// Included after the gas mortar operators in cuda_hydro.cu. Each face
// block splits the same projected mass that the gas corrector uses. The
// selected donor trace is reused across both passes when the face fits
// in a bounded shared-memory buffer. Larger mixtures stream one species
// at a time, without limiting the runtime species count.
#pragma once

struct FaceBlend {
    double high = 0, low = 0, weight = 1;

    __device__ void include(double value, double reference) {
        high += value;
        low += reference;
        if (value < 0) weight = fmin(weight, reference / (reference - value));
    }

    __device__ double fraction(double value, double reference) const {
        double const sum = stageLerp(low, high, weight);
        return high > 0 && sum > 0 ? fmax(0., stageLerp(reference, value, weight)) / sum :
            reference / low;
    }
};

// The degree-two graded basis orders equal powers lexicographically.
// Inserting a leading coordinate with power zero skips just its linear
// mode before the tangential quadratics. ADER already has time first.
template <int D, bool ader>
__device__ double mixtureMass(Basis<D> const &b, double const *mass, int t) {
    double value = mass[0];
#pragma unroll
    for (int m = 1; m < (ader ? Basis<D>::modes : Basis<D>::surface); ++m)
        value += mass[m] * b.evaluate[ader ? m : m + int(m >= D)][t];
    return value;
}

// The 64-node 3D ADER faces can use up to 48 KiB per block (96 species).
// Keep the 12 KiB cap for smaller faces. Divide before multiplying by
// the species count so very large compositions safely fall back to streaming.
__host__ __device__ constexpr bool cacheMixture(int nodes, int count) {
    int const kib = nodes == Basis<3>::nodes ? 48 : 12;
    return count <= kib * 1024 / int(sizeof(double)) / nodes;
}

constexpr std::size_t mixtureScratch(int nodes, int count) {
    return sizeof(double) * nodes * (cacheMixture(nodes, count) ? count : 1);
}

template <int D, bool ader, bool mortar>
__global__ void splitMixture(Mixture mix, Basis<D> const *basis, SpaceTime<D> const *st,
    Cell<D> const *cells, Window step, int d, int stage, double const *mass,
    MortarBasis<D> const *table, Mortar const *edges) {
    if (mix.error && *mix.error) return;
    using B = Basis<D>;
    constexpr int L = B::surface, M = B::modes;
    constexpr int K = ader ? SpaceTime<D>::modes : M;
    constexpr int N = ader ? B::nodes : B::faceNodes;
    extern __shared__ double mixtureStorage[];
    auto *samples = reinterpret_cast<double (*)[N]>(mixtureStorage);
    bool const cache = cacheMixture(N, mix.count);
    auto const &b = *basis;
    int const index = blockIdx.x, t = threadIdx.x;
    int const i = mortar || index < step.active ? index : step.owned + (index - step.active);
    Mortar edge{};
    int left, right;
    double dtOverH;
    if constexpr (mortar) {
        edge = edges[i];
        d = edge.axis;
        left = edge.coarseSide ? edge.coarse : edge.fine;
        right = edge.coarseSide ? edge.fine : edge.coarse;
        // Only owned cells have a current scale. For an imported fine
        // cell use h_f = h_c/2 and, during subcycling, dt_f = dt_c/2.
        bool const remote = step.owned && edge.fine >= step.owned;
        dtOverH = cells[remote ? edge.coarse : edge.fine].metric->scale *
            (remote && step.start < 0 ? 1. : 0.5);
    } else {
        left = i;
        right = cells[i].high[d];
        if (right < 0) return;
        dtOverH = 0.5 * cells[i < step.active ? i : right].metric->scale;
    }
    bool const local = mortar && step.start >= 0;
    bool const first = mortar && advances(step, edge.coarse);
    bool const two = !ader && local && first && stage == 1;
    double const weight = ader ? 1. : rkWeight(stage);
    std::size_t const slot = std::size_t(mortar ? D : d) * mix.cells + i;
    int const j = t % B::faceNodes, time = t / B::faceNodes;
    for (int pass = 0; pass <= int(two); ++pass) {
        bool const provisional = pass != 0;
        std::size_t const face = i + std::size_t(pass) * step.faces;
        double const f = mixtureMass<D, ader>(b, mass + face * (ader ? M : L), t);
        bool const fromLeft = f > 0;
        bool const parent = mortar && fromLeft == bool(edge.coarseSide);
        int const donor = fromLeft ? left : right;
        std::size_t const base = std::size_t(donor) * mix.count;

        // Restrict only the parent trace, at the same subface and
        // half-step coordinates used by the gas Riemann solver.
        double phi[K];
#pragma unroll
        for (int k = 0; k < K; ++k) {
            int m = k;
            double temporal = 1;
            if constexpr (ader) {
                auto const map = st->map[k];
                m = map.spatial;
                temporal = parent && local ? table->time[!first][map.power][time] :
                    st->time[map.power][time];
            }
            phi[k] = temporal * (parent ? childValue(b, *table, edge, m, j) :
                b.evaluate[m][b.endpoint[d][fromLeft][j]]);
        }
        // The second solve at the first RK endpoint predicts the fine
        // side. All other extrapolated traces are coarse. Match the gas
        // predictor and its nonconstant-mode positivity contraction.
        bool const predict = !ader && local && (!first || stage != 0) && parent != provisional;
        double const theta = predict ? mix.scale[face] : 1.;
        double const a = provisional ? 2 : first ? (stage == 1 ? 0.5 : 3./16) :
            stage == 0 ? 3./8 : stage == 1 ? 5./8 : 7./16;
        double const c = first ? (stage == 1 ? 0 : 1./16) :
            stage == 0 ? 1./8 : stage == 1 ? 3./8 : 5./16;
        auto const mean = [&](int s) { return mix.initial[(base + s) * M]; };
        auto const trace = [&](int s) {
            double value = 0;
#pragma unroll
            for (int k = 0; k < K; ++k) {
                std::size_t const n = (base + s) * K + k;
                double q;
                if (predict) {
                    q = mix.initial[n] + a * mix.k0[n];
                    if (c != 0) q += c * mix.k1[n];
                    if (k) q *= theta;
                } else {
                    q = mix.state[n];
                }
                value += phi[k] * q;
            }
            return value;
        };

        FaceBlend blend;
        for (int s = 0; s < mix.count; ++s) {
            double const q = trace(s);
            if (cache) samples[s][t] = q;
            blend.include(q, mean(s));
        }
        auto const project = [&](int s, int mode, double const (&values)[N]) {
            double value;
            if constexpr (ader)
                value = average(st->weight, b.project[mode], values);
            else
                value = dot(b.project[mode], values);
            mix.flux[(face * mix.count + s) * L + mode] = value;
            if (mix.transfers && !provisional && !mode)
                mix.transfers[slot * mix.count + s] += (weight * dtOverH) * value;
            if (!ader && local && pass == int(two)) {
                // Cancel the coarse predictor and register both fine
                // integrals in units of the coarse timestep.
                std::size_t const n = (std::size_t(i) * mix.count + s) * L + mode;
                double &reg = mix.correction[n];
                if (first && stage == 0) {
                    reg = -0.5 * weight * value;
                } else {
                    if (provisional) reg -= weight * value;
                    reg += 0.5 * weight * mix.flux[n];
                }
            }
        };
        if (cache) {
            // Each lane normalizes its own nodes in place. Once all
            // species are ready, distribute independent modal outputs
            // over the block, preserving each quadrature sum's order.
            for (int s = 0; s < mix.count; ++s)
                samples[s][t] = f * blend.fraction(samples[s][t], mean(s));
            __syncthreads();
            for (int k = t; k < L * mix.count; k += N)
                project(k / L, k % L, samples[k / L]);
            if (two && !provisional) __syncthreads();
        } else {
            for (int s = 0; s < mix.count; ++s) {
                samples[0][t] = f * blend.fraction(trace(s), mean(s));
                __syncthreads();
                if (t < L) project(s, t, samples[0]);
                __syncthreads();
            }
        }
    }
}

// One writer per owned modal coefficient. Keep the gas lift order
// across directions and along the linked list of incident subfaces.
template <int D>
__global__ void liftMixtureFaces(Mixture mix, Basis<D> const *basis,
    Cell<D> const *cells, int d) {
    if (mix.error && *mix.error) return;
    using B = Basis<D>;
    int const i = blockIdx.x;
    int const left = cells[i].low[d];
    for (std::size_t n = threadIdx.x; n < std::size_t(mix.count) * B::modes; n += blockDim.x) {
        int const s = n / B::modes, m = n % B::modes;
        int const j = basis->trace[d][m];
        std::size_t const here = std::size_t(i) * mix.count + s;
        double const minus = left < 0 ? 0 : basis->lift[d][0][m] *
            mix.flux[(std::size_t(left) * mix.count + s) * B::surface + j];
        double const plus = cells[i].high[d] < 0 ? 0 : basis->lift[d][1][m] *
            mix.flux[here * B::surface + j];
        mix.out[here * B::modes + m] -= cells[i].metric->scale * (plus - minus);
    }
}

template <int D, bool ader>
__global__ void liftMixtureMortars(Mixture mix, Basis<D> const *basis, Cell<D> const *cells,
    Window step, int stage, MortarBasis<D> const *table, Mortar const *edges,
    MortarRow const *rows) {
    if (mix.error && *mix.error) return;
    using B = Basis<D>;
    auto const row = rows[blockIdx.x];
    int const i = row.cell;
    if (i >= step.active && !ader && stage != 2) return;
    if (row.first < 0 || row.first >= step.faces) return;
    for (std::size_t n = threadIdx.x; n < std::size_t(mix.count) * B::modes; n += blockDim.x) {
        int const s = n / B::modes, m = n % B::modes;
        double &out = mix.out[std::size_t(i) * mix.count * B::modes + n];
        double value = out;
        for (int j = row.first; j >= 0 && j < step.faces;) {
            auto const edge = edges[j];
            bool const parent = i == edge.coarse;
            std::size_t const offset = (std::size_t(j) * mix.count + s) * B::surface;
            j = parent ? edge.nextCoarse : edge.nextFine;
            auto const *flux = mix.flux + offset;
            double scale = cells[i].metric->scale;
            if (parent && step.start >= 0) {
                if constexpr (ader) {
                    scale *= 0.5;
                } else if (i < step.active) {
                    if (stage == 2) continue;
                    if (stage == 1) flux += std::size_t(step.faces) * mix.count * B::surface;
                } else {
                    flux = mix.correction + offset;
                    scale /= rkWeight(2);
                }
            }
            int const d = edge.axis, side = parent ? edge.coarseSide : 1 - edge.coarseSide;
            int const k = basis->trace[d][m];
            double modal = flux[k];
            if (parent) {
                auto const &restriction = table->restrictToParent[edge.half][k];
                modal = restriction[0] * flux[0];
#pragma unroll
                for (int a = 1; a < B::surface; ++a) modal += restriction[a] * flux[a];
            }
            value += (side ? -scale : scale) * (basis->lift[d][side][m] * modal);
        }
        out = value;
    }
}

template <int D, bool sr, bool ader>
void mixtureFaces(Mixture mix, Basis<D> const *b, SpaceTime<D> const *st,
    Cell<D> const *cells, Window step, int d, int stage, double const *mass) {
    if (!mix.count || (!step.active && !step.imports)) return;
    constexpr int nodes = ader ? Basis<D>::nodes : Basis<D>::faceNodes;
    auto const bytes = mixtureScratch(nodes, mix.count);
    splitMixture<D, ader, false><<<step.active + step.imports, nodes, bytes>>>(
        mix, b, st, cells, step, d, stage, mass, nullptr, nullptr);
    check(cudaGetLastError(), "CUDA species face split");
    if (step.active) {
        liftMixtureFaces<<<step.active, 32>>>(mix, b, cells, d);
        check(cudaGetLastError(), "CUDA species face lift");
    }
}

template <int D, bool sr, bool ader>
void mixtureMortars(Mixture mix, Basis<D> const *b, SpaceTime<D> const *st,
    Cell<D> const *cells, Window step, int stage, double const *mass,
    MortarBasis<D> const *table, Mortar const *edges, MortarRow const *rows) {
    if (!mix.count || !step.faces) return;
    constexpr int nodes = ader ? Basis<D>::nodes : Basis<D>::faceNodes;
    auto const bytes = mixtureScratch(nodes, mix.count);
    splitMixture<D, ader, true><<<step.faces, nodes, bytes>>>(
        mix, b, st, cells, step, 0, stage, mass, table, edges);
    check(cudaGetLastError(), "CUDA species mortar split");
    if (step.rows) {
        liftMixtureMortars<D, ader><<<step.rows, 32>>>(
            mix, b, cells, step, stage, table, edges, rows);
        check(cudaGetLastError(), "CUDA species mortar lift");
    }
}
