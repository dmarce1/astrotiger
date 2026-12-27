#pragma once

// CT trace synchronization, the stage update and positivity checks.
// Included inside the private namespace in cuda_mhd.cu.

    // Face-interior CT moments have exactly one owner. Edge corners are
    // handled separately because all incident quadrants contribute there.
    struct TraceRange {
        int first = 0, end = 0;
        bool mixedOnly = false;
        __device__ bool contains(int slot) const {
            return !end || (slot >= first && slot < end);
        }
    };

    template <int depth>
    __global__ void copyTraces(double *values, StagePlan::Copy const *copies, int count,
        TraceRange range) {
        int const t = blockIdx.x * blockDim.x + threadIdx.x;
        if (t < count * depth) {
            auto const move = copies[t / depth];
            if (range.contains(move.to))
                values[move.to + t % depth] = values[move.from + t % depth];
        }
    }

    template <int D, int N, bool electric>
    __global__ void shareEdges(double *values, StagePlan::Member const *members,
        StagePlan::Group const *groups, int count, TraceRange range) {
        int const t = blockIdx.x * blockDim.x + threadIdx.x;
        if (t >= count)
            return;
        constexpr int depth = Basis<D, N>::depth;
        auto const group = groups[t];
        if (!electric && range.end) {
            // Copy potentials only into the finest incident level.
            if (range.mixedOnly && range.contains(group.source))
                return;
            int highest = group.source;
            for (int j = group.begin; j < group.end; ++j)
                highest = max(highest, members[j].slot);
            if (!range.contains(highest))
                return;
        }
        double common[depth]{};
        if constexpr (electric) {
            for (int j = group.begin; j < group.end; ++j) {
                auto const member = members[j];
                auto const *value = values + member.slot;
                if constexpr (D == 3) {
                    static_assert(N == 3);
                    // restrictChild<1,3>, including the half-segment Jacobian.
                    if (member.half >= 0) {
                        double const sign = member.half ? 1. : -1.;
                        double const a = .5 * value[0], b = .5 * value[1], c = .5 * value[2];
                        common[0] += .25 * a;
                        common[1] += .25 * (.5 * b + 1.5 * sign * a);
                        common[2] += .25 * (.25 * c + 1.25 * sign * b);
                        continue;
                    }
                }
                for (int k = 0; k < depth; ++k)
                    common[k] += .25 * value[k];
            }
        } else {
            for (int k = 0; k < depth; ++k)
                common[k] = values[group.source + k];
        }
        for (int j = group.begin; j < group.end; ++j) {
            auto const member = members[j];
            if (!range.contains(member.slot))
                continue;
            auto *value = values + member.slot;
            if constexpr (D == 3) {
                if (member.half >= 0) {
                    double const sign = member.half ? 1. : -1.;
                    value[0] = common[0] + .5 * sign * common[1];
                    value[1] = .5 * common[1] + .75 * sign * common[2];
                    value[2] = .25 * common[2];
                    continue;
                }
            }
            for (int k = 0; k < depth; ++k)
                value[k] = common[k];
        }
    }

    // The layout schedule makes each pass conflict free. Contract the two
    // tangential sweeps in the same order as PotentialBasis::prolongTrace.
    template <int D, int N>
    __global__ void prolongTraces(Basis<D, N> const *table, double *values,
        StagePlan::Hanging const *faces, int count, TraceRange range) {
        constexpr int depth = Basis<D, N>::depth;
        int const t = blockIdx.x * blockDim.x + threadIdx.x;
        int const i = t / ((N + 1) * depth);
        if (i >= count)
            return;
        int const m = t / depth % (N + 1), k = t % depth;
        auto const face = faces[i];
        if (!range.contains(face.to))
            return;
        auto const *weights = table->tangential[face.tangential][m];
        auto const line = [&](int j) {
            auto const *x = values + face.from + j;
            double sum = weights[0] * x[0];
            for (int a = 1; a <= N; ++a)
                sum = __fma_rn(weights[a], x[a * face.stride], sum);
            return sum;
        };
        double value = line(0);
        if constexpr (D == 3) {
            auto const *axial = table->axial[face.axial][k];
            value *= axial[0];
            for (int j = 1; j < depth; ++j)
                value = __fma_rn(axial[j], line(j), value);
        }
        values[face.to + m * face.stride + k] = value;
    }

    __global__ void updateStage(double const *base, double const *rates, double *state,
        int count, double dt, double weight, bool first) {
        int const i = blockIdx.x * blockDim.x + threadIdx.x;
        if (i < count) {
            double const start = base[i];
            double const delta = first ? 0. : state[i] - start;
            state[i] = start + weight * (delta + dt * rates[i]);
        }
    }

    // Only 2D order two uses the slope limiter. The four neighboring means
    // stay fixed while each cell modifies its own slopes and potential.
    __global__ void limitSlopes(double *state, int count, bool ct,
        StagePlan::Stencil const *stencils, StagePlan::Fine const *fine,
        int first = 0, Slab<2, 2> slab = {}) {
        int const c = first + blockIdx.x * blockDim.x + threadIdx.x;
        if (c >= first + count)
            return;
        constexpr int width = Device<2, 2>::ctSize;
        static_assert(width == Device<2, 2>::glmSize);
        auto *value = state + c * width;
        for (int d = 0; d < 2; ++d) {
            for (int f = 0; f < (ct ? 6 : 9); ++f) {
                auto const neighbor = [&](int side) {
                    int const donor = stencils[c].donor[d][side];
                    if (donor >= 0) {
                        double value = state[donor * width + 3 * f];
                        if (slab.tick && slab.tick % slab.period(donor)) {
                            int const n = slab.period(donor);
                            int const field = ct && f == 5 ? 7 : f;
                            value += slab.modes[donor].increment(field, 0, double(slab.tick % n) / n);
                        }
                        return value;
                    }
                    double sum = 0;
                    for (int i = 0; i < 4; ++i)
                        sum += .25 * state[fine[-1 - donor].cells[i] * width + 3 * f];
                    return sum;
                };
                double const center = value[3 * f];
                // Graded 2D modes are 1, y, x.
                auto &slope = value[3 * f + 2 - d];
                double const sign = copysign(1., slope);
                double const lo = .5 * sign * (center - neighbor(0));
                double const hi = .5 * sign * (neighbor(1) - center);
                slope = sign * fmax(0., fmin(fabs(slope), fmin(lo, hi)));
            }
        }
        if (ct) {
            auto *a = value + 6 * 3;
            a[1] = .5 * (a[0] + a[2]);
            a[7] = .5 * (a[6] + a[8]);
            a[3] = .5 * (a[0] + a[6]);
            a[5] = .5 * (a[2] + a[8]);
            a[4] = .5 * (a[1] + a[7]);
        }
    }

    template <int D, int N>
    __device__ double magneticMode(Basis<D, N> const &b, typename Packed<D, N>::Cell const &x,
        Parameters const &p, int d, int m) {
        double value = 0;
        for (int i = 0; i < D; ++i) {
            if (i == d && !m)
                value += p.background[d];
            if (i == d)
                continue;
            int const pair = d + i - 1;
            double term = 0;
            for (int k = 0; k < b.block; ++k)
                term += x.potential[pair * b.block + k] * b.magnetic[pair][i < d][k][m];
            value += x.inverseH * term;
        }
        return value;
    }

    template <int D, int N>
    __global__ void checkStage(Basis<D, N> const *table, Geometry<D> const *geometry,
        double *state, Parameters p, bool limited, int *failed) {
        using T = Basis<D, N>;
        int const q = threadIdx.x, c = blockIdx.x;
        auto const &b = *table;
        if constexpr (D == 3 && N == 3) {
            if (p.ct) {
                // Complete the CT projection only after the shared traces are
                // final. Every row must read the same unmodified potential.
                auto const &op = b.interior;
                auto *a = state + c * Device<D, N>::ctSize + (8 - D) * T::modes;
                double change = 0;
                if (q < op.count)
                    for (int k = 0; k < op.length[q]; ++k)
                        change = __fma_rn(op.coefficient[k][q], a[op.source[k][q]], change);
                __syncthreads();
                if (q < op.count)
                    a[op.target[q]] += change;
                __syncthreads();
            }
        }
        auto const x = Packed<D, N>{state, geometry, p.ct}[c];
        __shared__ State mean;
        __shared__ double theta[T::nodes];
        if (q < 9) {
            if (p.ct && q == 8)
                mean.u[q] = 0;
            else if (p.ct && q >= 5 && q < 5 + D)
                mean.u[q] = magneticMode(b, x, p, q - 5, 0);
            else
                mean.u[q] = x.modal[q][0];
        }
        State const trial = sample<D, N>(b, x, p, q);
        __syncthreads();
        if (q == 0 && !mean.valid())
            atomicExch(failed, 1);
        double factor = 1;
        if (!interior(trial, mean.u[3])) {
            State anchor = mean;
            if (p.ct) {
                for (int d = 0; d < D; ++d) {
                    anchor.u[5 + d] = trial.u[5 + d];
                    if (limited)
                        anchor.u[4] += mean.u[5 + d] * (trial.u[5 + d] - mean.u[5 + d]);
                }
            }
            if (!anchor.valid()) {
                // Leave the exceptional cold-cell anchor decision to checkNodes.
                atomicExch(failed, 1);
            } else {
                double lo = 0, hi = 1;
                for (int step = 0; step < 24; ++step) {
                    double const t = .5 * (lo + hi);
                    State u{};
                    for (int f = 0; f < 8; ++f)
                        u.u[f] = anchor.u[f] + t * (trial.u[f] - anchor.u[f]);
                    if (interior(u, anchor.u[3]))
                        lo = t;
                    else
                        hi = t;
                }
                factor = lo;
            }
        }
        theta[q] = factor;
        // Every node has completed validation, including failure reporting.
        // Only a cell requiring rescaling needs the shared minimum.
        if (!__syncthreads_or(factor < 1.))
            return;
        if (!q)
            for (int i = 1; i < T::nodes; ++i)
                theta[0] = fmin(theta[0], theta[i]);
        __syncthreads();
        factor = theta[0];
        if (factor < 1.) {
            int const width = p.ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
            int const fluid = (p.ct ? 8 - D : 9) * T::modes;
            for (int i = q; i < fluid; i += T::nodes) {
                int const m = i % T::modes;
                if (!m)
                    continue;
                auto &v = state[c * width + i];
                v *= factor;
                if constexpr (D == 2 && N == 2) {
                    if (p.ct && limited && i / T::modes == 4)
                        for (int d = 0; d < D; ++d)
                            v += (1 - factor) * mean.u[5 + d] * magneticMode(b, x, p, d, m);
                }
            }
            __syncthreads();
            if (!sample<D, N>(b, x, p, q).valid())
                atomicExch(failed, 1);
        }
    }
