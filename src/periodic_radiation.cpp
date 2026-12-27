// OctoTiger periodic transport tests (hpxr2c_radiation, profiles.hpp).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_radiation_launch.hpp"
#include "constants.hpp"
#ifdef ASTROTIGER_CUDA
#include "cuda_backend.hpp"
#endif
#include "cuda_radiation.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "m4_transport.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "periodic_radiation.hpp"
#include "problems.hpp"
#include "radiation_problems.hpp"
#include "transport_simd.hpp"

namespace problems::periodic {
namespace {
    constexpr double pi = std::numbers::pi;
    constexpr double sigma = 0.2;    // exp(-r^2/sigma^2)
    constexpr double amplitude = 0.01;
    constexpr double chi = kGaussianOpacities.chi;

    int wrap(int index, int width) {
        if (width <= 0) {
            throw std::invalid_argument("Periodic width must be positive");
        }
        if (index < 0 || index >= width) {
            index %= width;
            if (index < 0) {
                index += width;
            }
        }
        return index;
    }

    // Both inputs are already in [0, width). Avoid forming an overflowing sum.
    int shifted(int index, int offset, int width) {
        return index < width - offset ? index + offset : index - (width - offset);
    }

    // The reference table and the full-cube report use signed int offsets.
    int checkedCubeWidth(int width) {
        if (width <= 0) {
            throw std::invalid_argument("Periodic width must be positive");
        }
        if (width > std::numeric_limits<int>::max() / width / width) {
            throw std::length_error("Periodic radiation cube exceeds the index range");
        }
        return width;
    }

    double center(int i, int n) {
        return (2.0 * i + 1 - n) / n;
    }

    double sinc(double x) {
        return x == 0 ? 1 : std::sin(x) / x;
    }
}    // namespace

Sample wave(int phase, int width, double time) {
    // The integer mode sums to zero, so all three half-cell offsets cancel.
    phase = wrap(phase, width);
    double const norm = std::sqrt(14.0);
    double const average = sinc(2 * pi / width) * sinc(3 * pi / width) * sinc(pi / width);
    double const e = 1 + 0.5 * average * std::cos(pi * (2.0 * phase / width - norm * time));
    return {e, 2 * e / norm, -3 * e / norm, e / norm};
}

Sample front(int index, int width, double time) {
    // Integrate the filled half-period in cell units, including a cell
    // straddling the seam. Integer indices also give exact initial jumps.
    index = wrap(index, width);
    double const shift = 0.5 * width * std::remainder(time, 2.0);
    auto const primitive = [=](int edge) {
        double const x = edge - shift;
        double const turns = std::floor(x / width);
        return turns * (0.5 * width) + std::min(x - turns * width, 0.5 * width);
    };
    double const fraction = std::clamp(primitive(index + 1) - primitive(index), 0., 1.);
    double const e = 1e-10 + (1 - 1e-10) * fraction;
    return {e, e, 0, 0};
}

double gaussianAverage(int index, int width) {
    // Images beyond the nearest two are below exp(-225).
    double const x = center(wrap(index, width), width);
    double const h = 1.0 / width;
    double sum = 0;
    for (double shift : {-2., 0., 2.}) {
        sum += std::erf((x + shift + h) / sigma) - std::erf((x + shift - h) / sigma);
    }
    return std::sqrt(pi) * sigma * sum / (4 * h);
}

Telegraph::Telegraph(int width, double time)
  : half_(checkedCubeWidth(width / 2 + width % 2))
  , values_(half_ * half_ * half_) {
    // The Gaussian's first omitted coefficient is exp(-(2.1 pi)^2).
    // Apply three one-dimensional contractions to the separable cell
    // integrals. The only coupling between modes is the time propagator.
    constexpr int modes = 21;
    constexpr double alpha = chi / 2;
    using Row = std::array<double, modes>;
    std::vector<Row> cosine(half_), sine(half_);
    for (int l = 0; l < modes; ++l) {
        double const k = pi * l;
        double const a = (l ? 1. : .5) * std::sqrt(pi) * sigma *
            std::exp(-0.25 * k * k * sigma * sigma) * sinc(k / width);
        double const slope = a * (k / 3);
        for (int x = 0; x < half_; ++x) {
            double const angle = k * center(width / 2 + x, width);
            cosine[x][l] = a * std::cos(angle);
            sine[x][l] = slope * std::sin(angle);
        }
    }
    using Pair = std::array<double, 2>;
    double const decay = std::exp(-alpha * time);
    std::vector<Pair> layer(half_ * modes);
    for (int l = 0; l < modes; ++l) {
        std::fill(layer.begin(), layer.end(), Pair{});
        for (int m = 0; m < modes; ++m) {
            for (int n = 0; n < modes; ++n) {
                // A = E(t)/E(0), F_hat = -i k B E_hat(0)/3.
                double const omega2 = (pi * pi / 3) * (l * l + m * m + n * n);
                double const delta = alpha * alpha - omega2;
                double a, b;
                if (delta > 0) {
                    double const root = std::sqrt(delta);
                    double const fast = alpha + root;
                    double const slow = std::exp(-omega2 / fast * time);
                    b = -slow * std::expm1(-2 * root * time) / (2 * root);
                    a = slow + (alpha - root) * b;
                } else {
                    double const angle = std::sqrt(-delta) * time;
                    b = decay * time * sinc(angle);
                    a = decay * std::cos(angle) + alpha * b;
                }
                for (int z = 0; z < half_; ++z) {
                    auto& value = layer[m * half_ + z];
                    value[0] += cosine[z][n] * a;
                    value[1] += cosine[z][n] * b;
                }
            }
        }
        for (int z = 0; z < half_; ++z) {
            for (int y = 0; y < half_; ++y) {
                Pair row{};
                for (int m = 0; m < modes; ++m) {
                    row[0] += cosine[y][m] * layer[m * half_ + z][0];
                    row[1] += cosine[y][m] * layer[m * half_ + z][1];
                }
                for (int x = 0; x < half_; ++x) {
                    auto& value = values_[x + half_ * (y + half_ * z)];
                    value[0] += cosine[x][l] * row[0];
                    value[1] += sine[x][l] * row[1];
                }
            }
        }
    }
}

Sample Telegraph::operator()(int i, int j, int k) const {
    if (i < 0 || i >= half_ || j < 0 || j >= half_ || k < 0 || k >= half_) {
        throw std::out_of_range("Telegraph index outside the stored octant");
    }
    auto const at = [&](int x, int y, int z) -> auto const& {
        return values_[x + half_ * (y + half_ * z)];
    };
    return {1 + amplitude * at(i, j, k)[0], amplitude * at(i, j, k)[1], amplitude * at(j, i, k)[1],
        amplitude * at(k, j, i)[1]};
}

}    // namespace problems::periodic

namespace problems {
namespace {
    using namespace periodic;
    using M1 = radiation::detail::M1Cell;
    using radiation::M2;
    using radiation::M3;
    using radiation::M4;

    Sample sample(M1 const& u) {
        return {u[3], u[0], u[1], u[2]};
    }

    template <std::size_t count>
    Sample sample(std::array<double, count> const& u) {
        return {u[0], u[1], u[2], u[3]};
    }

    template <class State>
    State beam(Sample const& a) {
        auto const [e, x, y, z] = a;
        if constexpr (!std::is_same_v<State, M1>) {
            State ray{e, x, y, z, x * x / e, x * y / e, x * z / e, y * y / e, y * z / e};
            if constexpr (std::is_same_v<State, M3> || std::is_same_v<State, M4>) {
                // Q_ijk = P_ij F_k/(c E) on a single beam.
                ray[9] = ray[4] * (x / e);
                ray[10] = ray[4] * (y / e);
                ray[11] = ray[4] * (z / e);
                ray[12] = ray[7] * (x / e);
                ray[13] = ray[5] * (z / e);
                ray[14] = ray[7] * (y / e);
                ray[15] = ray[7] * (z / e);
            }
            if constexpr (std::is_same_v<State, M4>) {
                for (int f = 0; f < 7; ++f)
                    ray[16 + f] = ray[9 + f] * (x / e);
                ray[23] = ray[14] * (y / e);
                ray[24] = ray[15] * (y / e);
            }
            return ray;
        } else {
            // Leave one rounding guard for sqrt(F.F)/E at oblique incidence.
            constexpr double guard = 1 - 0x1p-50;
            return M1({guard * x, guard * y, guard * z, e});
        }
    }

    template <class State>
    void checkBeam(State& cell) {
        if constexpr (!std::is_same_v<State, M1>) {
            // At the cone boundary a few ulps of drift in a higher moment can
            // defeat rank detection. Check the one-beam identity
            // before removing any such drift, preserving E and F.
            auto const ray = beam<State>(sample(cell));
            for (std::size_t f = 4; f < cell.size(); ++f) {
                double const error = std::abs(cell[f] - ray[f]);
                if (!(error <= 1e-12 * cell[0])) {
                    throw std::runtime_error(f < 9 ? "Beam pressure lost alignment" :
                                                     "Higher beam moment lost alignment");
                }
                if (error > 0x1p-49 * cell[0]) {
                    cell[f] = ray[f];
                }
            }
        } else if (!cell.sanityCheck()) {
            double const norm = std::hypot(cell[0], cell[1], cell[2]);
            if (!(cell[3] > 0 && norm <= (1 + 1e-12) * cell[3])) {
                throw std::runtime_error("Unrealizable M1 beam");
            }
            for (int d = 0; d < 3; ++d) {
                cell[d] *= (1 - 0x1p-50) * cell[3] / norm;
            }
        }
    }

    // Translational symmetry leaves n distinct planes. A neighbor in direction
    // d shifts the plane by m_d. Update every moment on every plane.
    template <class State>
    std::vector<State> stream(int n, bool planar, int steps, double courant) {
        auto const profile = planar ? front : wave;
        std::vector<State> u(n), next(n);
        for (int i = 0; i < n; ++i) {
            u[i] = beam<State>(profile(i, n, 0));
        }
        for (int step = 0; step < steps; ++step) {
            next = u;
            for (int d = 0; d < (planar ? 1 : 3); ++d) {
                int const shift = wrap(planar ? 1 : kMode[d], n);
                if constexpr (std::is_same_v<State, M1>) {
                    radiation::detail::m1Faces(u.data(), next.data(), 0, shift, n - shift, d, courant, 0);
                    radiation::detail::m1Faces(u.data(), next.data(), n - shift, 0, shift, d, courant, 0);
                } else {
                    auto const physical = [d](State const& state) {
                        if constexpr (std::is_same_v<State, M3>) {
                            return radiation::m3Flux(state, d);
                        } else if constexpr (std::is_same_v<State, M4>) {
                            return radiation::m4Flux(state, d);
                        } else {
                            return radiation::m2Flux(state, d);
                        }
                    };
                    for (int i = 0; i < n; ++i) {
                        int const j = shifted(i, shift, n);
                        auto const left = physical(u[i]);
                        auto const right = physical(u[j]);
                        cell_simd::forEachPack<double, std::tuple_size_v<State>>(
                            [&]<typename V>(std::size_t f) {
                                using cell_simd::load;
                                using cell_simd::store;
                                V const flux = .5 * ((load<V>(left.data() + f) + load<V>(u[i].data() + f)) +
                                    (load<V>(right.data() + f) - load<V>(u[j].data() + f)));
                                store(next[i].data() + f, load<V>(next[i].data() + f) - courant * flux);
                                store(next[j].data() + f, load<V>(next[j].data() + f) + courant * flux);
                            });
                    }
                }
            }
            u.swap(next);
            for (auto& cell : u) {
                checkBeam(cell);
            }
        }
        return u;
    }

    template <class State>
    std::vector<State> pulse(int n, int steps, double dt, double ratio) {
        int const h = (n + 1) / 2, pitch = h + 2;
        double const dx = 2. / n;
        std::vector<State> u(pitch * pitch * pitch);
        std::vector<double> g(h);
        for (int i = 0; i < h; ++i) {
            g[i] = gaussianAverage(n / 2 + i, n);
        }
        for (int k = 0; k < h; ++k) {
            for (int j = 0; j < h; ++j) {
                for (int i = 0; i < h; ++i) {
                    double const e = 1 + amplitude * g[i] * g[j] * g[k];
                    auto& cell = u[(i + 1) + pitch * ((j + 1) + pitch * (k + 1))];
                    if constexpr (!std::is_same_v<State, M1>) {
                        cell = {e, 0, 0, 0, e / 3, 0, 0, e / 3, 0};
                        if constexpr (std::is_same_v<State, M4>)
                            radiation::setIsotropicFourth(cell);
                    } else {
                        cell = M1({0, 0, 0, e});
                    }
                }
            }
        }
#ifdef ASTROTIGER_CUDA
        if constexpr (!std::is_same_v<State, M4>) {
            if (n > 1 && dt > 0 && astro_cuda::enabled(std::size_t(h) * h * h)) {
                constexpr int rank = std::is_same_v<State, M1> ? 1 : std::is_same_v<State, M2> ? 2 : 3;
                static_assert(sizeof(State) == (rank + 1) * (rank + 1) * sizeof(double));
                double const cdt = (rank == 1 ? dt : getCodeConstants().c * dt) / ratio;
                auto *first = u[1 + pitch * (1 + pitch)].data();
                if (astro_cuda::radiationTransport(rank, {{h, h, h}, n % 2}, first, first, steps,
                        cdt / dx, 1 / (1 + chi * cdt), chi * dx, astro_cuda::angularRule(rank))) {
                    return u;
                }
            }
        }
#endif
        std::vector<State> next(u.size());
        // Auto dispatch may offload the padded grid even when the smaller
        // resident octant is below threshold. Reuse scratch for this pulse.
        astro_cuda::GrayWorkspace workspace;
        for (int step = 0; step < steps; ++step) {
            // A one-step stencil only needs one layer. On odd meshes
            // the center cell straddles zero, so mirror its next neighbor.
            // A one-cell periodic mesh is its own neighbor on both sides.
            int const mirror = std::min(h, 1 + n % 2);
            for (int d = 0, stride = 1; d < 3; ++d, stride *= pitch) {
                for (int i = 0; i < pitch; ++i) {
                    for (int j = 0; j < pitch; ++j) {
                        if ((d < 2 && (j == 0 || j == h + 1)) || (d == 0 && (i == 0 || i == h + 1)))
                            continue;
                        int const start = d == 0 ? pitch * (i + pitch * j) :
                                                   i + (d == 1 ? pitch * pitch : pitch) * j;
                        int const end = start + stride * (h + 1);
                        u[start] = u[start + stride * mirror];
                        u[end] = u[end - stride];
                        if constexpr (std::is_same_v<State, M1>) {
                            u[start][d] = -u[start][d];
                            u[end][d] = -u[end][d];
                        } else {
                            reflectTensor(u[start], d);
                            reflectTensor(u[end], d);
                        }
                    }
                }
            }
            if constexpr (!std::is_same_v<State, M1>) {
                auto const side = static_cast<std::size_t>(pitch);
                if constexpr (std::is_same_v<State, M3>) {
                    radiation::transportM3(u, next, {side, side, side}, dx, dt, chi, ratio, &workspace);
                } else if constexpr (std::is_same_v<State, M4>) {
                    radiation::transportM4(u, next, {side, side, side}, dx, dt, chi, ratio);
                } else {
                    radiation::transportM2(u, next, {side, side, side}, dx, dt, chi, ratio, &workspace);
                }
            } else {
                double const courant = dt / (dx * ratio);
                double const damping = 1 / (1 + chi * dt / ratio);
                next = u;
                for (int d = 0, stride = 1; d < 3; ++d, stride *= pitch) {
                    // Each slab ends in one plane with no forward face.
                    int const slab = stride * pitch;
                    for (int i = 0; i < pitch * pitch * pitch; i += slab) {
                        radiation::detail::m1Faces(u.data(), next.data(), i, i + stride,
                            slab - stride, d, courant, chi * dx);
                    }
                }
                for (auto& cell : next) {
                    for (int d = 0; d < 3; ++d)
                        cell[d] *= damping;
                }
            }
            u.swap(next);
        }
        return u;
    }

    void report(Run const& run, int steps, Sample const& expected, auto const& values) {
        int const n = run.width;
        bool const compact = run.name.starts_with("streaming_");
        bool const oblique = run.name.starts_with("streaming_wave");
        std::ofstream file;
        if (run.output) {
            file.exceptions(std::ios::badbit | std::ios::failbit);
            file.open(std::string(run.name) + ".csv");
            file << "x,y,z,E,Fx,Fy,Fz,E_ref,Fx_ref,Fy_ref,Fz_ref";
            if (compact) {
                file << ",phase_index";
            }
            file << '\n' << std::setprecision(17);
        }
        std::array<long double, 4> total{};
        Sample error{};
        double pulseError = 0, pulseNorm = 0, fluxError = 0, fluxNorm = 0;
        // Each streaming phase occurs in exactly n^2 cells. For the oblique
        // wave choose i=j at the middle of the box, so 2i-3j+k = k-i.
        int const count = compact ? n : n * n * n;
        for (int row = 0; row < count; ++row) {
            int const i = oblique ? n / 2 : row % n;
            int const j = compact ? n / 2 : row / n % n;
            int const k = compact ? (oblique ? shifted(row, i, n) : n / 2) : row / (n * n);
            auto const [u, ref] = values(i, j, k);
            if (!(u[0] > 0 && std::hypot(u[1], u[2], u[3]) <= u[0] * (1 + 1e-13))) {
                throw std::runtime_error("Invalid periodic radiation moments");
            }
            for (int f = 0; f < 4; ++f) {
                total[f] += u[f];
                double const diff = u[f] - ref[f];
                error[f] += diff * diff;
                if (!compact) {
                    if (f == 0) {
                        pulseError += std::abs(diff);
                        pulseNorm += std::abs(ref[0] - 1);
                    } else {
                        fluxError += std::abs(diff);
                        fluxNorm += std::abs(ref[f]);
                    }
                }
            }
            if (run.output) {
                file << center(i, n) << ',' << center(j, n) << ',' << center(k, n);
                for (double x : u) {
                    file << ',' << x;
                }
                for (double x : ref) {
                    file << ',' << x;
                }
                if (compact) {
                    file << ',' << row;
                }
                file << '\n';
            }
        }
        if (run.output) {
            file.close();
        }
        for (int f = 0; f < 4; ++f) {
            total[f] /= count;
            if (!(std::abs(total[f] - expected[f]) <= 1e-10 * expected[0])) {
                throw std::runtime_error("Periodic radiation energy or flux budget failed");
            }
            error[f] = std::sqrt(error[f] / count);
        }
        std::printf("steps=%d mean_energy=%.15g l2_E=%.12g l2_Fx=%.12g l2_Fy=%.12g l2_Fz=%.12g\n",
            steps, static_cast<double>(total[0]), error[0], error[1], error[2], error[3]);
        if (!compact && fluxNorm > 0) {
            std::printf("telegraph_relative_l1_excess=%.10g telegraph_relative_l1_F=%.10g\n",
                pulseError / pulseNorm, fluxError / fluxNorm);
        }
    }

    template <class State, int D>
    size_t evolve(Run const& run, amr::Radiation<State, D>& mesh, bool planar, bool gaussian) {
        auto const& options = getOptions().amr;
        // Measure Gaussian jumps against its perturbation amplitude. The
        // nearly uniform unit background otherwise suppresses refinement.
        auto const adapt = [&] {
            return mesh.adapt(options.threshold, gaussian ? amplitude : 0.);
        };
        for (int l = 0; l < options.levels; ++l) {
            if (!adapt()) {
                break;
            }
        }
        size_t steps = 0, fineSteps = 0, updates = 0, changes = 0;
        double time = 0;
        amr::distributed::Result traffic;
        while (time < run.finalTime) {
            int limit = options.batchCycles ? options.batchCycles : std::numeric_limits<int>::max();
            if (options.regridInterval) {
                limit = std::min(limit, options.regridInterval - int(steps % options.regridInterval));
            }
            amr::distributed::RadiationInterval const interval{time, run.finalTime, limit, planar, gaussian};
            auto const result = options.distributed && mesh.size() > 1 ?
                amr::distributed::launchRadiation(mesh, run.width, interval) :
                amr::distributed::evolveRadiation(mesh, interval);
            time = result.time;
            steps += result.cycles;
            fineSteps += result.fineSteps;
            updates += result.updates;
            traffic.bytes += result.bytes;
            traffic.packets += result.packets;
            traffic.transferBytes += result.transferBytes;
            traffic.transferPackets += result.transferPackets;
            if (options.regridInterval && steps % options.regridInterval == 0) {
                changes += adapt();
            }
        }
        int finest = 0;
        size_t cells = 0;
        for (size_t p = 0; p < mesh.size(); ++p) {
            finest = std::max(finest, mesh.region(p).level);
            cells += mesh.state(p).size();
        }
        if (options.distributed) {
            std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                        "transfer_buffers=%zu\n",
                amr::distributed::sites(), traffic.bytes, traffic.packets,
                traffic.transferBytes, traffic.transferPackets);
        }
        std::printf("amr dimensions=%d layout=%s patches=%zu cells=%zu finest_level=%d "
                    "layout_changes=%zu stepping=%s fine_steps=%zu cell_updates=%zu\n",
            D, options.layout.c_str(), mesh.size(), cells, finest, changes,
            options.subcycle ? "subcycle" : "synchronized", fineSteps, updates);
        return steps;
    }

    void adaptiveFront(Run const& run) {
        auto const& options = getOptions().amr;
        auto const mode = options.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
        amr::Radiation<Moments, 1> mesh(run.width, options.levels, mode, options.blockSize);
        double const hot = getCodeConstants().aR * sqr(sqr(5000.0));
        mesh.initialize([&](auto const& x) { return radiationFront((x[0] + 0.5) / run.width, hot); });
        auto const steps = evolve(run, mesh, true, false);
        std::ofstream file;
        if (run.output) {
            file.exceptions(std::ios::badbit | std::ios::failbit);
            file.open(std::string(run.name) + ".csv");
            file << "x,E,F,level,dx\n" << std::setprecision(17);
        }
        long double energy = 0, flux = 0;
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto const& [level, box] = mesh.region(p);
            double const dx = 1. / (run.width << level);
            forEach(box, [&](auto const& x) {
                auto const& u = mesh.state(p)[box.flatten(x)];
                energy += u[1] * dx;
                flux += u[0] * dx;
                if (run.output) {
                    file << (x[0] + .5) * dx << ',' << u[1] << ',' << u[0] << ','
                         << level << ',' << dx << '\n';
                }
            });
        }
        if (run.output) {
            file.close();
        }
        if (!(std::abs(energy - 0.5005 * hot) <= 1e-10 * hot &&
                std::abs(flux - 0.45 * hot) <= 1e-10 * hot)) {
            throw std::runtime_error("Adaptive slab radiation budget failed");
        }
        std::printf("steps=%zu energy=%.15Lg flux=%.15Lg\n", steps, energy, flux);
    }

    // Advance actual 3D leaf volumes. The uniform streaming tests can exploit
    // symmetry to store n phases, which cannot represent a mixed-level mesh.
    template <class State>
    void adaptive(Run const& run) {
        auto const& options = getOptions().amr;
        auto const mode = options.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
        bool const gaussian = run.name.starts_with("gaussian_diffusion");
        bool const planar = run.name.starts_with("streaming_front");
        int const n = run.width;
        double const ratio = getOptions().radiation.clightRsla;
        amr::Radiation<State> mesh(n, options.levels, mode, options.blockSize);
        auto const streaming = [&](auto const& x, int width, double time) {
            int const phase = kMode[0] * x[0] + kMode[1] * x[1] + kMode[2] * x[2];
            return planar ? front(x[0], width, time) : wave(phase, width, time);
        };
        std::vector<double> g;
        if (gaussian) {
            g.resize(n);
            for (int i = 0; i < n; ++i) {
                g[i] = gaussianAverage(i, n);
            }
        }
        mesh.initialize([&](auto const& x) {
            if (!gaussian) {
                return beam<State>(streaming(x, n, 0.));
            }
            double const e = 1 + amplitude * g[x[0]] * g[x[1]] * g[x[2]];
            if constexpr (std::is_same_v<State, M1>) {
                return M1({0, 0, 0, e});
            } else {
                State cell{e, 0, 0, 0, e / 3, 0, 0, e / 3, 0};
                if constexpr (std::is_same_v<State, M4>)
                    radiation::setIsotropicFourth(cell);
                return cell;
            }
        });
        auto const steps = evolve(run, mesh, planar, gaussian);
        std::ofstream file;
        if (run.output) {
            file.exceptions(std::ios::badbit | std::ios::failbit);
            file.open(std::string(run.name) + ".csv");
            file << "x,y,z,E,Fx,Fy,Fz,level,dx\n" << std::setprecision(17);
        }
        std::array<long double, 4> mean{};
        long double error = 0;
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto const& [level, box] = mesh.region(p);
            int const width = n << level;
            double const weight = 1. / (double(width) * width * width);
            forEach(box, [&](auto const& x) {
                auto const u = sample(mesh.state(p)[box.flatten(x)]);
                for (int f = 0; f < 4; ++f) {
                    mean[f] += weight * u[f];
                }
                if (!gaussian) {
                    double const delta = u[0] - streaming(x, width, run.finalTime / ratio)[0];
                    error += weight * delta * delta;
                }
                if (run.output) {
                    for (int coord : x) {
                        file << center(coord, width) << ',';
                    }
                    for (double value : u) {
                        file << value << ',';
                    }
                    file << level << ',' << 2. / width << '\n';
                }
            });
        }
        if (run.output) {
            file.close();
        }
        double const average = gaussian ? 1 + amplitude * std::pow(std::sqrt(pi) * sigma / 2, 3) :
                               planar ? 0.5 * (1 + 1e-10) : 1.;
        auto const expected = planar ? Sample{average, average, 0, 0} :
            Sample{average, 2 / std::sqrt(14.), -3 / std::sqrt(14.), 1 / std::sqrt(14.)};
        for (int f = 0; f < (gaussian ? 1 : 4); ++f) {
            if (!(std::abs(mean[f] - expected[f]) <= 1e-10 * average)) {
                throw std::runtime_error("Adaptive radiation energy or flux budget failed");
            }
        }
        std::printf("steps=%zu mean_energy=%.15Lg", steps, mean[0]);
        if (!gaussian) {
            std::printf(" l2_E=%.12Lg", std::sqrt(error));
        }
        std::printf("\n");
    }

    template <class State>
    void solve(Run const& run) {
        if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
            adaptive<State>(run);
            return;
        }
        bool const gaussian = run.name.starts_with("gaussian_diffusion");
        int const n = gaussian ? checkedCubeWidth(run.width) : run.width;
        if (n <= 0) {
            throw std::invalid_argument("Periodic width must be positive");
        }
        double const ratio = getOptions().radiation.clightRsla;
        double const t = run.finalTime / ratio;
        bool const planar = run.name.starts_with("streaming_front");
        double const maxStep = .8 * (2. / n) / (planar ? 1 : 3);
        double const count = std::ceil(t / maxStep);
        if (!(t >= 0 && count <= std::numeric_limits<int>::max())) {
            throw std::invalid_argument("Periodic radiation run exceeds the timestep count limit");
        }
        int const steps = std::max(1, static_cast<int>(count));
        if (gaussian) {
            auto const cells = pulse<State>(n, steps, run.finalTime / steps, ratio);
            Telegraph const ref(n, t);
            int const pitch = (n + 1) / 2 + 2;
            double const mean = 1 + amplitude * std::pow(std::sqrt(pi) * sigma / 2, 3);
            report(run, steps, Sample{mean, 0, 0, 0}, [&](int i, int j, int k) {
                auto const fold = [&](int x) { return std::max(x, n - 1 - x) - n / 2; };
                int const x = fold(i), y = fold(j), z = fold(k);
                Sample value = sample(cells[x + 1 + pitch * (y + 1 + pitch * (z + 1))]);
                Sample exact = ref(x, y, z);
                for (int d = 0; d < 3; ++d) {
                    if (std::array{i, j, k}[d] < n / 2) {
                        value[d + 1] = -value[d + 1];
                        exact[d + 1] = -exact[d + 1];
                    }
                }
                return std::pair{value, exact};
            });
        } else {
            auto const u = stream<State>(n, planar, steps, t * n / (2. * steps));
            auto const profile = planar ? front : wave;
            double const mean = planar ? .5 * (1 + 1e-10) : 1;
            Sample const expected = planar ?
                Sample{mean, mean, 0, 0} :
                Sample{1, 2 / std::sqrt(14.), -3 / std::sqrt(14.), 1 / std::sqrt(14.)};
            report(run, steps, expected, [&](int i, int, int k) {
                // The oblique report uses i == j, so 2i - 3j + k reduces to k - i.
                int const l = planar ? i : wrap(k - i, n);
                return std::pair{sample(u[l]), profile(l, n, t)};
            });
        }
    }

}    // namespace

void runPeriodicRadiation(Run const& run) {
    if (run.name == "radiation_front") {
        adaptiveFront(run);
    } else if (run.name.ends_with("_m4")) {
        solve<radiation::M4>(run);
    } else if (run.name.ends_with("_m3")) {
        solve<radiation::M3>(run);
    } else if (run.name.ends_with("_m2")) {
        solve<radiation::M2>(run);
    } else {
        solve<M1>(run);
    }
}

}    // namespace problems

namespace amr::distributed {

template <class State, int D>
Result evolveRadiation(Radiation<State, D>& mesh, RadiationInterval const& interval) {
    if (!mesh.size() || interval.maxCycles <= 0 || !(interval.end > interval.time) ||
        !std::isfinite(interval.time) || !std::isfinite(interval.end)) {
        throw std::invalid_argument("Invalid adaptive radiation interval");
    }
    auto const& options = getOptions();
    auto const stepping = options.amr.subcycle ? TimeStepping::subcycle : TimeStepping::synchronized;
    auto const check = [&](State& cell) {
        if constexpr (D == 1) {
            if (!cell.sanityCheck()) {
                throw std::runtime_error("Invalid adaptive front moments");
            }
        } else if (!interval.gaussian) {
            problems::checkBeam(cell);
        } else {
            auto const u = problems::sample(cell);
            if (!(u[0] > 0 && std::hypot(u[1], u[2], u[3]) <= u[0] * (1 + 1e-13))) {
                throw std::runtime_error("Invalid adaptive radiation moments");
            }
        }
    };
    Result result{interval.time};
    while (result.time < interval.end && result.cycles < interval.maxCycles) {
        double const dt = mesh.advance(interval.end - result.time, stepping,
            interval.gaussian ? problems::periodic::chi : 0., options.radiation.clightRsla,
            interval.planar, check, result.time);
        // Adding the rounded remainder can miss the exact end by one ulp.
        result.time = dt == interval.end - result.time ? interval.end : result.time + dt;
        ++result.cycles;
        result.fineSteps += mesh.lastFineSteps();
        result.updates += mesh.lastCellUpdates();
    }
    result.bytes = mesh.payloadBytes();
    result.packets = mesh.packets();
    return result;
}

template Result evolveRadiation(Radiation<RadiationState<double, 1>, 1>&, RadiationInterval const&);
template Result evolveRadiation(Radiation<RadiationState<double, 3>>&, RadiationInterval const&);
template Result evolveRadiation(Radiation<radiation::M2>&, RadiationInterval const&);
template Result evolveRadiation(Radiation<radiation::M3>&, RadiationInterval const&);
template Result evolveRadiation(Radiation<radiation::M4>&, RadiationInterval const&);

}    // namespace amr::distributed
