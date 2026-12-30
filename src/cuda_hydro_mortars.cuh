// Mortar and subcycle kernels in the private namespace of cuda_hydro.cu.

// Only the thread building a predicted mortar state runs this limiter,
// before tracing or splitting the face.
constexpr double predictionMargin = 0x1p-26;    // sqrt(DBL_EPSILON)

// Match dg_detail::visitValues: contract the first axis first, using
// fused operations even when ordinary CUDA contraction is disabled.
// The pure linear and quadratic columns give the 1D Bernstein weights.
template <int D>
__device__ double predictionMinimum(double const (&m)[Basis<D>::modes],
    double const (&bernstein)[3][3]) {
    double minimum = INFINITY;
    for (int i = 0; i < (D == 2 ? 1 : 3); ++i) {
        // The remaining plane is ordered 1, v, u, vv, uv, uu.
        double constant = m[0], v = m[1], u = m[2];
        if constexpr (D == 3) {
            auto const& x = bernstein[i];
            constant = fma(x[2], m[9], fma(x[1], m[3], constant));
            v = fma(x[1], m[7], v);
            u = fma(x[1], m[8], u);
        }
        for (int j = 0; j < 3; ++j) {
            double const a = fma(bernstein[j][2], m[D + 3], fma(bernstein[j][1], u, constant));
            double const b = fma(bernstein[j][1], m[D + 2], v);
            for (int k = 0; k < 3; ++k) {
                double const value = fma(bernstein[k][2], m[D + 1], fma(bernstein[k][1], b, a));
                minimum = fmin(minimum, value);
            }
        }
    }
    return minimum;
}

__device__ double predictionTheta(double mean, double minimum, double fraction) {
    double const margin = fraction * mean;
    return minimum < margin ? (mean - margin) / (mean - minimum) : 1;
}

// SRHDState::margin on an already normalized state. Rationalize E - norm
// only for positive E and undo the scale before comparing different states.
__device__ double predictionCone(Relativistic const& state, double delta, double scale) {
    auto const& u = state.u;
    double const s2 = u[0] * u[0] + u[1] * u[1];
    double const norm = sqrt(u[2] * u[2] + s2);
    double const energy = u[2] + u[3];
    return (energy <= 0 ? energy - norm : delta / (energy + norm)) / scale;
}

__device__ double predictionFraction(double mean, double control) {
    return control <= 0 ? (1 - predictionMargin) * mean / (mean - control) : 1;
}

template <int D, bool sr>
__device__ bool limitPrediction(Modes<D, sr>& modes,
    double const (&bernstein)[3][3], double *applied = nullptr) {
    static_assert(D == 2 || (D == 3 && !sr));
    auto& m = modes.value;
    double const density = m[D][0], energy = m[D + 1][0];
    if (!(density > 0 && energy > 0)) return false;
    double theta = 1;
    if constexpr (sr) {
        Relativistic mean{{m[0][0], m[1][0], density, energy}};
        double const meanScale = normalize(mean);
        double const meanDelta = discriminant(mean);
        if (!(meanDelta > 0)) return false;
        double const meanCone = predictionCone(mean, meanDelta, meanScale);
        // All four fields must refer to the same Bernstein control.
        for (int i = 0; i < 3; ++i) {
            Relativistic a, b;
            for (int f = 0; f < Relativistic::fields; ++f) {
                a.u[f] = fma(bernstein[i][2], m[f][5], fma(bernstein[i][1], m[f][2], m[f][0]));
                b.u[f] = fma(bernstein[i][1], m[f][4], m[f][1]);
            }
            for (int j = 0; j < 3; ++j) {
                Relativistic control;
                for (int f = 0; f < Relativistic::fields; ++f) {
                    control.u[f] = fma(bernstein[j][2], m[f][3], fma(bernstein[j][1], b.u[f], a.u[f]));
                }
                double const rho = control.u[2];
                bool const interior = rho > predictionMargin * density &&
                    control.u[3] > predictionMargin * energy;
                double const scale = normalize(control);
                double const delta = discriminant(control);
                if (interior && delta > predictionMargin * control.u[3] *
                        (2 * control.u[2] + control.u[3])) continue;
                double const cone = predictionCone(control, delta, scale);
                theta = fmin(theta, fmin(predictionFraction(density, rho),
                    predictionFraction(meanCone, cone)));
            }
        }
    } else {
        double const tau = m[D + 2][0];
        if (!(tau > 0)) return false;
        double const lower = predictionMinimum<D>(m[D], bernstein);
        // Unresolved density collapses the entire predictor to its mean.
        // All 3D patches also enforce the stronger 10% density floor.
        if (lower < predictionMargin * density) {
            theta = 0;
        } else {
            theta = predictionTheta(density, lower, D == 3 ? 0.1 : predictionMargin);
            for (int f = D + 1; f < D + 3; ++f) {
                theta = fmin(theta, predictionTheta(m[f][0],
                    predictionMinimum<D>(m[f], bernstein), predictionMargin));
            }
        }
    }
    if (applied) *applied = theta;
    if (theta != 1) {
        for (auto& field : m) {
            for (int k = 1; k < Basis<D>::modes; ++k)
                field[k] *= theta;
        }
    }
    return true;
}

// P_k(±1) is the sign of the lift coefficient. The tangential table
// already evaluates P_j on the requested child of the parent face.
template <int D>
__device__ double childValue(Basis<D> const &b, MortarBasis<D> const &a,
    Mortar edge, int m, int node) {
    int const j = b.trace[edge.axis][m];
    double const value = a.child[edge.half][j][node];
    return b.lift[edge.axis][edge.coarseSide][m] < 0 ? -value : value;
}

template <int D, bool sr>
struct History {
    Modes<D, sr> const *base;
    Modes<D, sr> *k0, *k1;
    Face<D, sr> *correction;
    // Local SSPRK retains the entire base for combination. Partitioned
    // solves have only the compact boundary and remote history slots.
    bool fullBase = false;

    __device__ Modes<D, sr> const &initial(int cell, int slot) const {
        return base[fullBase ? cell : slot];
    }
};

// Match the stage-scaled SSPRK(3,3) predictors used by Stage::coarse
// and Stage::fine. All threads see the same branch for this subface.
template <int D, bool sr>
__device__ void predictedModes(Modes<D, sr> &out, History<D, sr> h, int cell, int slot,
    int stage, bool first, bool provisional) {
    int const f = threadIdx.x / Basis<D>::modes, m = threadIdx.x % Basis<D>::modes;
    if (f >= Modes<D, sr>::fields) return;
    double const a = provisional ? 2 : first ? (stage == 1 ? 0.5 : 3./16)
        : stage == 0 ? 3./8 : stage == 1 ? 5./8 : 7./16;
    double const b = first ? (stage == 1 ? 0 : 1./16)
        : stage == 0 ? 1./8 : stage == 1 ? 3./8 : 5./16;
    double value = h.initial(cell, slot).value[f][m] + a * h.k0[slot].value[f][m];
    if (b != 0) value += b * h.k1[slot].value[f][m];
    out.value[f][m] = value;
}

// High bits retain the cell normals across fine-only substeps. Low bits
// still index same-level positive faces, including periodic seams.
template <int D>
__device__ bool transverseMortar(Cell<D> const *cells, Mortar edge) {
    auto const normals = (cells[edge.fine].transverse | cells[edge.coarse].transverse) >> D;
    return (normals & ~(1u << edge.axis)) != 0;
}

// Mortars use dt F in the fine-face orientation. A waiting parent can
// be the only local cell, in which case use half its dt for each fine tick.
template <int D>
__device__ void recordMortar(double *mass, Cell<D> const *cells, Window step,
    Mortar edge, double weight, double value) {
    if (mass && threadIdx.x == D * Basis<D>::surface) {
        bool const remote = step.owned && edge.fine >= step.owned;
        auto const &cell = cells[remote ? edge.coarse : edge.fine];
        double const dt = (remote && step.start >= 0 ? 0.25 : 0.5) * cell.metric->scale * cell.metric->h;
        mass[blockIdx.x] += (weight * dt) * value;
    }
}

template <int D, bool sr>
__global__ void rkMortars(Basis<D> const *basis, MortarBasis<D> const *table,
    Cell<D> const *cells, Mortar const *faces, Parameters params, Window step,
    Modes<D, sr> const *input, Face<D, sr> *fluxes, History<D, sr> history,
    StageRotation rotation, int *error, double *mass,
    double *partialMass = nullptr, double *scales = nullptr) {
    using B = Basis<D>;
    using M = Modes<D, sr>;
    int const i = blockIdx.x, t = threadIdx.x, s = rotation.stage;
    auto const edge = faces[i];
    auto const &b = *basis;
    bool const local = step.start >= 0;
    bool const first = advances(step, edge.coarse);
    bool const two = local && first && s == 1;
    auto const &fine = cells[edge.fine];
    __shared__ M parent, child;
    __shared__ double samples[M::fields][B::faceNodes];
    __shared__ bool valid;
    for (int pass = 0; pass <= int(two); ++pass) {
        bool const provisional = pass != 0;
        bool const predict = local && (!first || s != 0);
        if (predict) {
            int const donor = provisional ? edge.fine : edge.coarse;
            predictedModes(provisional ? child : parent, history, donor, cells[donor].mortar - 1,
                s, first, provisional);
        }
        if (!predict || provisional) load(parent, input[edge.coarse]);
        if (!provisional) load(child, input[edge.fine]);
        __syncthreads();
        if (predict) {
            if (t == 0) {
                valid = limitPrediction(provisional ? child : parent, table->bernstein,
                    scales ? scales + i + std::size_t(pass) * step.faces : nullptr);
                if (!valid) atomicExch(error, 3);
            }
            __syncthreads();
            if (!valid) return;
        }
        if (t < B::faceNodes) {
            int const q = b.endpoint[edge.axis][1 - edge.coarseSide][t];
            auto const small = evaluate(b, child, q);
            State<D, sr> large{};
            for (int m = 0; m < B::modes; ++m) {
                double const phi = childValue(b, *table, edge, m, t);
                for (int f = 0; f < M::fields; ++f)
                    large.u[f] += phi * parent.value[f][m];
            }
            // Both solves use the fine coordinates. Only the provisional
            // coarse endpoint samples the parent's angular rate.
            double const w = rotation.factor(provisional ? cells[edge.coarse] : fine) *
                speed(params, b, fine, edge.axis, q);
            auto const flux = riemann(edge.coarseSide ? large : small,
                edge.coarseSide ? small : large, edge.axis, params, w,
                !sr && transverseMortar(cells, edge), error);
            for (int f = 0; f < M::fields; ++f) samples[f][t] = flux.u[f];
        }
        __syncthreads();
        if (t < M::fields * B::surface) {
            int const f = t / B::surface, m = t % B::surface;
            double const value = dot(b.project[m], samples[f]);
            fluxes[i + std::size_t(pass) * step.faces].value[f][m] = value;
            double const weight = rkWeight(s);
            if (!provisional)
                recordMortar(mass, cells, step, edge, weight, value);
            if (partialMass && f == D)
                partialMass[(i + std::size_t(pass) * step.faces) * B::surface + m] = value;
            if (local && pass == int(two)) {
                auto &reg = history.correction[i].value[f][m];
                if (first && s == 0) {
                    reg = -0.5 * weight * value;
                } else {
                    if (provisional) reg -= weight * value;
                    reg += 0.5 * weight * fluxes[i].value[f][m];
                }
            }
        }
        __syncthreads();
    }
}

// Integrate the Riemann flux on the fine space-time rectangle. The
// parent can be in the inactive suffix of the previous predictor.
template <int D>
__global__ void aderMortars(Basis<D> const *basis, MortarBasis<D> const *table,
    SpaceTime<D> const *spaceTime, Cell<D> const *cells, Mortar const *faces,
    Parameters params, Window step, Predictor<D> const *polynomials,
    Face<D, false> *fluxes, amr::RotationProfile<3> const *rotation, double *mass,
    double *partialMass = nullptr) {
    using A = SpaceTime<D>;
    using B = Basis<D>;
    constexpr int fields = D + 3;
    int const i = blockIdx.x, t = threadIdx.x;
    auto const &b = *basis;
    auto const &a = *spaceTime;
    auto const edge = faces[i];
    __shared__ Predictor<D> parent, child;
    __shared__ double samples[fields][4 * B::faceNodes];
    if (t < fields * A::modes) {
        int const f = t / A::modes, k = t % A::modes;
        parent.value[f][k] = polynomials[edge.coarse].value[f][k];
        child.value[f][k] = polynomials[edge.fine].value[f][k];
    }
    __syncthreads();
    if (t < 4 * B::faceNodes) {
        int const j = t % B::faceNodes, time = t / B::faceNodes;
        int const q = b.endpoint[edge.axis][1 - edge.coarseSide][j];
        int const half = !advances(step, edge.coarse);
        auto const small = evaluate(b, a, child, q, time);
        State<D, false> large{};
        for (int k = 0; k < A::modes; ++k) {
            auto const map = a.map[k];
            double const temporal = step.start < 0 ? a.time[map.power][time] :
                table->time[half][map.power][time];
            double const phi = temporal * childValue(b, *table, edge, map.spatial, j);
            for (int f = 0; f < fields; ++f)
                large.u[f] += phi * parent.value[f][k];
        }
        auto const &fine = cells[edge.fine];
        double const factor = D == 3 && rotation ? rotation[fine.rotationSlot].factor[time] : 1;
        double const w = factor * speed(params, b, fine, edge.axis, q);
        auto const flux = riemann(edge.coarseSide ? large : small,
            edge.coarseSide ? small : large, edge.axis, params, w,
            transverseMortar(cells, edge), nullptr);
        for (int f = 0; f < fields; ++f) samples[f][t] = flux.u[f];
    }
    __syncthreads();
    if (t < fields * B::surface) {
        int const f = t / B::surface, m = t % B::surface;
        double const value = average(a.weight, b.project[m], samples[f]);
        fluxes[i].value[f][m] = value;
        recordMortar(mass, cells, step, edge, 1., value);
    }
    if (partialMass)
        projectMixtureMass(b, a, samples[D], partialMass, i);
}

// One writer per cell and modal coefficient, even along periodic seams
// and at corners. A waiting parent accumulates directly into its pending
// ADER corrector or receives the RK reflux in K2 at the second endpoint.
template <bool ader, int D, bool sr>
__global__ void liftMortars(Basis<D> const *basis, MortarBasis<D> const *table,
    Cell<D> const *cells, Mortar const *faces, MortarRow const *rows, Window step,
    Face<D, sr> const *fluxes, Modes<D, sr> *out, History<D, sr> h, int stage,
    int const *error) {
    // A resident tick checks the status only at its end. On failure do
    // not read an incomplete flux, but still initialize the K0/K1 slots
    // before any later stage can reference them.
    bool const rejected = error && *error;
    if (rejected && !h.fullBase) return;
    using B = Basis<D>;
    int const f = threadIdx.x / B::modes, m = threadIdx.x % B::modes;
    if (f >= Modes<D, sr>::fields) return;
    auto const row = rows[blockIdx.x];
    int const i = row.cell;
    bool const local = step.start >= 0;
    if (i >= step.active && (!ader && stage != 2)) return;
    if (i >= step.active && (row.first < 0 || row.first >= step.faces)) return;
    double value = out[i].value[f][m];
    for (int j = rejected ? -1 : row.first; j >= 0 && j < step.faces;) {
        auto const face = faces[j];
        bool const parent = i == face.coarse;
        int const index = j;
        auto const *flux = fluxes + index;
        j = parent ? face.nextCoarse : face.nextFine;
        double scale = cells[i].metric->scale;
        if (parent && local) {
            if constexpr (ader) {
                scale *= 0.5;
            } else if (i < step.active) {
                if (stage == 2) continue;
                if (stage == 1) flux += step.faces;
            } else {
                flux = h.correction + index;
                scale /= 2./3;
            }
        }
        int const d = face.axis, side = parent ? face.coarseSide : 1 - face.coarseSide;
        int const k = basis->trace[d][m];
        auto const &modes = flux->value[f];
        double const modal = parent ? dot(table->restrictToParent[face.half][k], modes) : modes[k];
        value += (side ? -scale : scale) * (basis->lift[d][side][m] * modal);
    }
    out[i].value[f][m] = value;
    if constexpr (!ader) {
        if (local && stage < 2) {
            int const index = cells[i].mortar - 1;
            (stage == 0 ? h.k0 : h.k1)[index].value[f][m] = value;
        }
    }
}

#include "cuda_species_stage.cuh"
#include "cuda_species_mortar.cuh"

// The same SSPRK predictor as Stage::fine and Stage::coarse, applied
// before dyadic projection. ADER reads a waiting parent's midpoint.
template <int D, bool sr>
struct GhostTime {
    Cell<D> const *cells;
    History<D, sr> h;
    SpaceTime<D> const *table;
    Predictor<D> const *polynomial;
    Window step;
    int stage;

    __device__ double sample(Modes<D, sr> const *input, int i, int f, int m, bool fine) const {
        if (!cells || (!stage && advances(step, i)))
            return input[i].value[f][m];
        if (polynomial) {
            int const zero = table->average[m];
            int const one = table->map[zero].above;
            int const two = one < 0 ? -1 : table->map[one].above;
            auto const &q = polynomial[i].value[f];
            return q[zero] - (two < 0 ? 0. : .5 * q[two]);
        }
        int const j = cells[i].mortar - 1;
        bool const first = advances(step, i);
        double const a = fine ? (stage == 1 ? 2. : 0.) : first ?
            (stage == 1 ? .5 : 3./16) : stage == 0 ? 3./8 : stage == 1 ? 5./8 : 7./16;
        double const b = fine ? (stage == 1 ? 0. : 1.) : first ?
            (stage == 1 ? 0. : 1./16) : stage == 0 ? 1./8 : stage == 1 ? 3./8 : 5./16;
        double value = h.initial(i, j).value[f][m] + a * h.k0[j].value[f][m];
        if (b) value += b * h.k1[j].value[f][m];
        return value;
    }
};

// Match the graded Legendre lines and axis order of amr::detail::transfer.
// Each lane transforms one field of one donor. Sum sibling contributions
// in child order, including when the siblings live on different patches.
template <int D, bool sr>
__global__ void transferGhosts(Basis<D> const *basis, Donors<D> const *sources,
    Modes<D, sr> const *input, Modes<D, sr> *ghosts, GhostTime<D, sr> time) {
    using M = Modes<D, sr>;
    constexpr int modes = Basis<D>::modes, children = 1 << D;
    __shared__ M rows[children];
    int const i = blockIdx.x, t = threadIdx.x;
    auto const &source = sources[i];
    bool const toParent = source.child < 0;
    int const c = t / M::fields, f = t % M::fields;
    if (c < (toParent ? children : 1)) {
        auto &v = rows[c].value[f];
        int const child = toParent ? c : source.child;
        for (int m = 0; m < modes; ++m) {
            double const a = time.sample(input, source.cell[c], f, m, toParent);
            v[m] = toParent ? a / children : a;
        }
        for (int d = 0; d < D; ++d) {
            double const sign = (child >> d) & 1 ? 1. : -1.;
            int const axis = basis->target[d][0];
            for (int j = 0; j < Basis<D>::lower; ++j) {
                if (j == axis) continue;
                int const k = basis->target[d][j];
                if (toParent) {
                    if (j == 0) {
                        int const q = basis->target[d][k];
                        v[q] = .25 * v[q] + 1.25 * sign * v[k];
                    }
                    v[k] = .5 * v[k] + 1.5 * sign * v[j];
                } else {
                    v[j] += .5 * sign * v[k];
                    v[k] *= .5;
                    if (j == 0) {
                        int const q = basis->target[d][k];
                        v[k] += .75 * sign * v[q];
                        v[q] *= .25;
                    }
                }
            }
        }
    }
    __syncthreads();
    if (t < M::fields * modes) {
        int const field = t / modes, mode = t % modes;
        double x = rows[0].value[field][mode];
        if (toParent)
            for (int j = 1; j < children; ++j)
                x += rows[j].value[field][mode];
        ghosts[i].value[field][mode] = x;
    }
}

// Only the means enter the host's drift integral. For the entropy
// stencil return K0,K1 or P0,P2 of newly waiting parent energy means.
// Previously waiting parents keep their values on both sides.
template <int D, bool sr>
__global__ void tickFields(Cell<D> const *cells, int count, int firstWaiting,
    Modes<D, sr> const *state, History<D, sr> history, SpaceTime<D> const *table,
    Predictor<D> const *polynomials, double *momentum, double *energy) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    if (momentum) {
        for (int d = 0; d < D; ++d)
            momentum[std::size_t(i) * D + d] = polynomials ?
                polynomials[i].value[d][0] : state[i].value[d][0];
    }
    if (!energy) return;
    int const j = cells[i].mortar - 1;
    if (j < firstWaiting) return;
    auto *out = energy + 2 * std::size_t(j - firstWaiting);
    if (polynomials) {
        int const zero = table->average[0];
        int const two = table->map[table->map[zero].above].above;
        out[0] = polynomials[i].value[D + 1][zero];
        out[1] = polynomials[i].value[D + 1][two];
    } else {
        out[0] = history.k0[j].value[D + 1][0];
        out[1] = history.k1[j].value[D + 1][0];
    }
}
