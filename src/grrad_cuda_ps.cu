// Spin-resolved bound states and photoionization in the material frame.
// Mirrors photon_pairs.hpp. Counts represent both constituents of an atom.
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include <cuda_runtime.h>

#include "grrad_cuda_kinetics.hpp"
#include "grrad_cuda_leptons.cuh"
#include "grrad_cuda_ps.hpp"
#include "grrad_cuda_ps_capture.cuh"
#include "grrad_cuda_ps_match.cuh"
#include "grrad_cuda_ps_projection.cuh"
#include "positronium_decay.hpp"

namespace grrad::gpu::collisions {
namespace ps {
namespace rates = ::radiation::angular::pairs::ps::decay_rates;
using ::radiation::angular::pairs::ps::orthoSeconds;
using ::radiation::angular::pairs::ps::paraSeconds;

__device__ bool capture(Model const &m, Zone &a, int k) {
    if (m.chi == 0) {
        return true;
    }
    auto const incident = a.shells[k];
    double const scale = (m.chi / a.w) * incident.density;
    double norm = 0;
    for (auto const &node : m.ps->radial) {
        double const u = a.theta * node[0];
        norm += node[1] * (1 + u) * sqrt(2 + u);
    }
    if (!(norm > 0 && isfinite(norm))) {
        return false;
    }
    auto *row = a.transitions + std::size_t(k) * m.bins + m.freeBins;
    int const step = m.relativisticPositronium ? 1 : 2;
    for (int i = 0; i < m.bins - m.freeBins; i += step) {
        Channel const state(m, i);
        double const spin = state.rel ? (state.ortho() ? .75 : .25) : 1.;
        Capture source{m, a, k, state, scale * spin, norm};
        source.partner(incident.gamma, 0., m.gammas ? 1. : 1 + a.z[0]);
        if (m.gammas) {
            for (int j = 0; j < m.freeBins; ++j) {
                if (a.z[j] > 0) {
                    auto const target = a.shells[j];
                    source.partner(incident.gamma, target.gamma, a.z[j] * target.density);
                }
            }
        }
        if (
#ifndef NDEBUG
            !isfinite(source.total) ||
#endif
            !source.ok) {
            return false;
        }
        if (state.rel) {
            row[i] = source.total;
        } else {
            row[i] = .25 * source.total;
            row[i + 1] = .75 * source.total;
        }
        a.extra[k] += .5 * source.total;
    }
    return isfinite(a.extra[k]);
}

__device__ bool decay(Model const &m, Zone &a, int k) {
    int const index = k - m.freeBins;
    Channel const state(m, index);
    double const mass = m.ps->mass[index], properTime = m.timeUnit / a.w;
    auto const cascade = [&](int daughter, double probability) {
        double const rate = properTime * (state.rel ? state.level.cascade[daughter] : probability);
        int const dest = m.freeBins + 2 * daughter + index % 2;
        a.transitions[std::size_t(k) * m.bins + dest] = rate;
        a.extra[k] += .5 * rate;
        double const gap = m.ps->levels[daughter].defect - state.level.defect;
        leptons::photon(m, a, k, gap * (1 - gap / (2 * mass)), .5 * rate);
    };
    switch (state.orbital()) {
    case 2: // 2P to 1S
        cascade(0, rates::twoPToGround);
        break;
    case 4: // 3P to 1S or 2S
        cascade(0, rates::threePToGround);
        cascade(1, rates::threePToTwoS);
        break;
    case 5: // 3D to 2P
        cascade(2, rates::threeDToTwoP);
        break;
    case 3: // 3S competes with direct annihilation.
        cascade(2, rates::threeSToTwoP);
        break;
    }
    if (state.level.l == 0) {
        // Cooke et al. (2015), arXiv:1503.05755, p. 2. Excited S states
        // use the ratio of the contact coefficients relative to the 1S pole.
        int const n = state.level.n;
        double lifetimeScale = properTime / (n * n * n);
        if (state.rel && n > 1) {
            lifetimeScale *= state.level.contact / m.ps->levels[0].contact;
        }
        if (!state.ortho()) {
            leptons::photon(m, a, k, .5 * mass, lifetimeScale / paraSeconds);
        } else {
            double const rate = lifetimeScale / orthoSeconds;
            a.extra[k] += .5 * rate;
            for (int i = 0; i < 128; ++i) {
                leptons::photon(m, a, k, .5 * mass * i / 127, 1.5 * rate * m.ps->marginal[i]);
            }
        }
    }
    return isfinite(a.extra[k]);
}

__global__ void boundStates(Model m, Zone *zones) {
    Zone &a = zones[blockIdx.x];
    if (a.status != 0) {
        return;
    }
    bool ok = true;
    for (int k = threadIdx.x; k < m.bins; k += blockDim.x) {
        ok &= k < m.freeBins ? capture(m, a, k) : decay(m, a, k);
    }
    if (__syncthreads_or(!ok) && threadIdx.x == 0) {
        a.status = -51;
    }
}

__device__ double crossSection(Channel state, Sample const &v, double energy, double q2) {
    if (state.rel) {
        double const k = (1 - .5 * state.level.defect) * energy / v.root;
        return v.total() * v.root / (4 * (2 * state.level.l + 1) * k * k);
    }
    double const x = 2 / alpha * sqrt(q2 / (1 + q2));
    double const w = state.level.n * x;
    double const d = 1 / (1 + w * w);
    return 256 * pi / (alpha * alpha * alpha) * d * d * dipole(state, x);
}

template <typename Add>
__device__ inline void dissociationAngles(Model const &m, Channel state, Sample const &v, Add add) {
    if (state.rel) {
        Angle angles[12];
        continuumAngles(m, state, v, angles);
        for (auto const &p : angles) {
            add(p.mu, p.sine, p.weight);
        }
    } else {
        integrate(m.table->gauss6, 0., 1., [&](double mu, double wt) {
            add(mu, sqrt(1 - mu * mu), 2 * wt * polarWeight(state, v.q, v.root, mu * mu));
        });
    }
}

// Deposit the two outgoing leptons into the same donor rows used by
// capture and cascades. Only transport models retain their lab moments.
__device__ void dissociate(Model const &m, Zone &a, Channel state, Sample const &v, int step,
    Ray const &ray, double x, double events) {
    int const k = m.freeBins + state.index;
    auto const add = [&](int l, double f) {
        for (int t = k; t < k + step; ++t) {
            a.transitions[std::size_t(t) * m.bins + l] += f * events;
        }
    };
    if (!m.gammas) {
        add(0, 1.);
        return;
    }
    double const energy = ray.doppler * x;
    if (m.leptonTransport) {
        double const mass = m.ps->mass[state.index];
        double h[3];
        for (int i = 0; i < 3; ++i) {
            h[i] = .5 * (mass * a.w * a.beta[i] + x * ray.lab[i]);
        }
        leptons::PairBoost const frame(h, .5 * (a.w * mass + x), v.root, ray.lab,
            x, .5 * mass * ray.doppler * x / v.root);
        dissociationAngles(m, state, v, [&](double mu, double sine, double wt) {
            frame.azimuth(v.q / v.root, mu, sine, wt, [&](double gamma, double p, double const *dir) {
                leptons::split(m.gammas, m.freeBins, gamma, [&](int l, double f) {
                    add(l, p * f);
                    for (int t = state.index; t < state.index + step; ++t) {
                        auto const slot = std::size_t(t) * m.freeBins + l;
                        leptons::deposit(a.photoFlux + slot * (m.fields - 1), m.fields, dir, p * f * events);
                    }
                });
            });
        });
    } else {
        double const mean = 1 + .5 * (energy - state.level.defect);
        double const spread = .5 * energy * v.q / v.root;
        dissociationAngles(m, state, v, [&](double mu, double, double wt) {
            auto const deposit = [&](int l, double f) { add(l, .5 * wt * f); };
            leptons::split(m.gammas, m.freeBins, mean - spread * mu, deposit);
            leptons::split(m.gammas, m.freeBins, mean + spread * mu, deposit);
        });
    }
}

// Assign one lane per distinct inverse cross section. Merge the opacities
// in spin and level order to keep the host donor accumulation order.
__global__ void photoionize(Model m, Zone *zones) {
    Zone &a = zones[blockIdx.x];
    if (a.status != 0) {
        return;
    }
    int const step = m.relativisticPositronium ? 1 : 2;
    int const lane = threadIdx.x, k = m.freeBins + lane * step;
    Channel const state(m, lane * step);
    __shared__ double opacity[12];
    bool ok = true;
    // In a stationary bath every ray in a band has the same energy.
    // Reuse its radial and hard projection sample within this channel.
    double previous = -1;
    Sample v{};
    for (int g = 0; g < m.n; ++g) {
        double const x = m.bands[g].photon / m.rest;
        double const count = a.state[std::size_t(g) * m.fields] / (x * m.b);
        for (int j = 0; j < m.m; ++j) {
            auto &node = a.nodes[std::size_t(g) * m.m + j];
            if (node.fraction == 0) {
                continue;
            }
            auto const &ray = a.rays[j];
            double const energy = ray.doppler * x;
            double const q2 = (1 - .5 * state.level.defect) * (energy - state.level.edge);
            opacity[lane] = 0;
            if (energy >= state.level.edge && (state.rel || q2 <= qMax * qMax)) {
                if (previous != energy) {
                    double const q = sqrt(q2), root = sqrt(1 + q2);
                    v = state.rel ? sample(*m.ps, state, q, root) : Sample{q, root};
                    previous = energy;
                }
                double const rate = m.chi * ray.doppler * crossSection(state, v, energy, q2);
                double const events = rate * node.fraction * count;
                opacity[lane] = rate * (a.z[k] + (step == 2 ? a.z[k + 1] : 0.));
                ok &= events >= 0 && isfinite(events) && isfinite(opacity[lane]) && rate >= 0;
                if (events > 0 && ok) {
                    dissociate(m, a, state, v, step, ray, x, events);
                }
            }
            __syncthreads();
            if (lane == 0) {
                for (int i = 0; i < int(blockDim.x); ++i) {
                    node.loss += opacity[i];
                    a.absorption[g] += node.fraction * opacity[i];
                }
                ok &= isfinite(node.loss) && isfinite(a.absorption[g]);
            }
            __syncthreads();
        }
    }
    if (__syncthreads_or(!ok) && lane == 0) {
        a.status = -52;
    }
}

void checkLaunch() {
    cudaError_t const error = cudaGetLastError();
    if (error != cudaSuccess) {
        throw std::runtime_error(std::string("Launch GR CUDA positronium: ") + cudaGetErrorString(error));
    }
}

} // namespace ps

void launchPsProjection(Model m, PsData *data) {
    if (m.relativisticPositronium && m.chi > 0) {
        dim3 const grid(91, (m.bins - m.freeBins) / 2);
        ps::projection::build<<<grid, 12>>>(m.table, data);
        ps::checkLaunch();
    }
}

void launchPs(Model m, Zone *zones, int count) {
    if (m.ps && count) {
        ps::boundStates<<<count, 32>>>(m, zones);
        ps::checkLaunch();
    }
}

void launchPhoto(Model m, Zone *zones, int count) {
    if (m.photoionization && m.chi > 0 && count) {
        int const channels = (m.bins - m.freeBins) / (m.relativisticPositronium ? 1 : 2);
        ps::photoionize<<<count, channels>>>(m, zones);
        ps::checkLaunch();
    }
}

} // namespace grrad::gpu::collisions
