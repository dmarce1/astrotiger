// Slab gravity. Leave the spectrum in hpxfft's transposed layout throughout.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <fftw3-hpx.h>
#include <fftw3-hpx-pruned.hpp>
#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/channel_communicator.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/modules/runtime_local.hpp>
#include <hpx/modules/threading_base.hpp>
#include <hpx/parallel/algorithms/for_loop.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#ifdef OCTOII_CUDA
#include "amr_gpu_vote.hpp"
#include "cuda_backend.hpp"
#include "cuda_p3m_mesh.hpp"
#endif
#include "distributed_fft.hpp"
#include "gravity_fft_kernel.hpp"
#include "gravity_center.hpp"
#include "gravity_gradient.hpp"
#include "gravity_p3m.hpp"
#include "gravity_p3m_difference.hpp"
#include "gravity_p3m_grid.hpp"

namespace gravity {
namespace {
    namespace dist = amr::distributed;
    namespace c = hpx::collectives;
    using Plan = std::unique_ptr<fftw_hpx_plan_s, decltype(&fftw_hpx_destroy_plan)>;
    using Buffer = std::unique_ptr<double[], decltype(&fftw_free)>;

    void execute(Plan const &plan) {
        if (!plan || fftw_hpx_execute(plan.get()) != 0)
            throw std::runtime_error("Gravity hpxfft transform failed");
    }

    // Same low-rank remainder rule as fftw_hpx_local_size_transposed.
    struct Partition {
        int width;
        int sites;
        int begin(int rank) const {
            return (width / sites) * rank + std::min(rank, width % sites);
        }
        int count(int rank) const {
            return width / sites + int(rank < width % sites);
        }
        int owner(int i) const {
            int const small = width / sites, split = width % sites * (small + 1);
            return i < split ? i / (small + 1) : width % sites + (i - split) / small;
        }
    };

    void require(bool ok, char const *message) {
        if (dist::maximum({double(!ok), 0, 0, 0})[0])
            throw std::runtime_error(message);
    }

    void startThreads() {
        if (!hpx::threads::get_self_ptr())
            throw std::logic_error("Distributed gravity requires an HPX task");
        require(fftw_init_threads() != 0, "Cannot initialize gravity hpxfft threads");
        fftw_plan_with_nthreads(int(hpx::get_os_thread_count()));
        // FFTW cleanup invalidates all plans, including other live solvers.
        static bool registered = false;
        if (!registered) {
            hpx::register_pre_shutdown_function([] {
                fftw_cleanup_threads();
                registered = false;
            });
            registered = true;
        }
    }
}    // namespace

struct DistributedFft::Impl {
    int const n, d, g, m, r, pad, side;
    bool const gridPairs;
    double const h, G;
    double const gradient = std::isnormal(h) ? 0.5 / h : 0.;
    int const rank = int(dist::rank()), sites = int(dist::sites());
    Partition const physical{n, sites}, output{side, sites}, modes{d == 3 ? m : r, sites};
    int const first = physical.begin(rank), count = physical.count(rank);
    std::size_t const plane = std::size_t(side) * (d == 3 ? side : 1);
    std::vector<double> rho, phi, kernel;
    std::unique_ptr<detail::grid_p3m::Difference> difference;
    bool gpuP3m = false, usedGpu = false;
#ifdef OCTOII_CUDA
    std::unique_ptr<astro_cuda::P3mSlab> device;
#endif
    Buffer work{nullptr, fftw_free};
    Plan forward{nullptr, fftw_hpx_destroy_plan}, inverse{nullptr, fftw_hpx_destroy_plan};
    std::unique_ptr<fftw_hpx::PrunedPlan> pruned;
    c::communicator sums;
    c::channel_communicator channels;
    // Each plan owns its channels. Crop and cache run once. Both solve
    // remaps drain their receives before extract's all-site validity vote,
    // so no sender can reuse either tag while a previous packet is pending.
    static constexpr c::tag_arg cropTag{1}, cacheTag{2}, pairsTag{3}, potentialTag{4};
    std::size_t generation = 0, bytes = 0, packets = 0;
    double background = 0;
    bool wideGradient = detail::needsWideGradient(h);

    int wrap(int i) const { return i < 0 ? i + m : i >= m ? i - m : i; }
    int fold(int i) const { return std::min(i, m - i); }
    int rows(int size) const { return d == 3 ? size : 1; }
    std::size_t area(int size) const { return std::size_t(size) * rows(size); }
    std::size_t volume(int size) const {
        return d == 3 ? detail::volume<3>(size) : detail::volume<2>(size);
    }

    // Derive sender and order at both ends. No indices, requests or padding
    // go over the wire. Each nonempty pair exchanges one direct message.
    template <class Map, class Pack, class Unpack>
    void transfer(c::tag_arg tag, Partition from, Partition to, int halo, std::size_t size,
        Map map, Pack pack, Unpack unpack, int maxPlanes = std::numeric_limits<int>::max()) {
        using Packet = std::vector<double>;
        std::vector<hpx::future<Packet>> incoming(sites);
        std::vector<hpx::future<void>> outgoing;
        std::vector<double> local;
        auto const visit = [&](int dst, auto handle) {
            if (to.count(dst) == 0)
                return;
            int const lo = to.begin(dst);
            int const end = std::min(to.count(dst) + halo, maxPlanes - halo);
            for (int i = -halo; i < end; ++i) {
                int const src = map(lo + i);
                if (src < 0) continue;    // An isolated source beyond the physical mesh.
                handle(from.owner(src), src, i + halo);
            }
        };
        visit(rank, [&](int origin, int, int) {
            if (origin != rank && !incoming[origin].valid())
                incoming[origin] = c::get<Packet>(channels, c::that_site_arg(origin), tag);
        });
        for (int dst = 0; dst < sites; ++dst) {
            Packet out;
            if (dst != rank) {
                std::size_t count = 0;
                visit(dst, [&](int origin, int, int) { count += origin == rank; });
                if (!count)
                    continue;
                out.reserve(count * size);
            }
            visit(dst, [&](int origin, int src, int target) {
                if (origin != rank)
                    return;
                if (dst == rank) {
                    local.resize(size);
                    pack(src - from.begin(rank), local.data());
                    unpack(target, local.data());
                } else {
                    auto const start = out.size();
                    out.resize(start + size);
                    pack(src - from.begin(rank), out.data() + start);
                }
            });
            if (!out.empty()) {
                bytes += out.size() * sizeof(double);
                ++packets;
                outgoing.push_back(c::set(channels, c::that_site_arg(dst), std::move(out), tag));
            }
        }
        if (sites == 1)
            return;
        std::vector<Packet> received(sites);
        for (int p = 0; p < sites; ++p)
            if (incoming[p].valid())
                received[p] = incoming[p].get();
        for (auto &sent : outgoing)
            sent.get();
        std::vector<std::size_t> offset(sites);
        visit(rank, [&](int origin, int, int target) {
            if (origin != rank) {
                unpack(target, received[origin].data() + offset[origin]);
                offset[origin] += size;
            }
        });
    }

    void cosine(double *data, int width) {
        std::ptrdiff_t const shape[]{width, width, width};
        fftw_r2r_kind const kind[]{FFTW_REDFT00, FFTW_REDFT00, FFTW_REDFT00};
        Plan plan(fftw_hpx_plan_r2r(d, shape, data, data, kind,
            FFTW_ESTIMATE | FFTW_HPX_TRANSPOSED_OUT), fftw_hpx_destroy_plan);
        execute(plan);
    }

    template <int D>
    void freeSpace() {
        // Both DCT-I tensors are even and invariant under permutation.
        // Crop the transposed result directly on its new owners.
        Partition const full{m + 1, sites}, half{r, sites};
        int const q = full.width;
        auto const multiplier = detail::truncatedGreen<D>(m);
        auto *const data = work.get();
        for (int i = 0; i < full.count(rank); ++i) {
            double const x = full.begin(rank) + i;
            auto *const base = data + i * area(q);
            for (int j = 0; j < detail::planes<D>(q); ++j) {
                auto *const row = base + std::size_t(j) * q;
                double const xy = x * x + double(j) * j;
                for (int k = 0; k < j; ++k)
                    row[k] = base[std::size_t(k) * q + j];
                for (int k = j; k < q; ++k)
                    row[k] = multiplier(xy + double(k) * k);
            }
        }
        cosine(data, q);
        auto const size = area(r);
        Buffer cropped(fftw_alloc_real(std::max<std::size_t>(1, half.count(rank) * size)), fftw_free);
        require(bool(cropped), "Cannot allocate gravity Green spectrum");
        double const scale = 1. / (double(volume(2 * m)) * volume(m));
        transfer(cropTag, full, half, 0, size, [](int i) { return i; },
            [&](int i, double *dest) {
                auto const *src = data + i * area(q);
                for (int j = 0; j < detail::planes<D>(r); ++j, src += q, dest += r)
                    for (int k = 0; k < r; ++k)
                        dest[k] = scale * src[k];
            }, [&](int i, double const *src) { std::copy_n(src, size, cropped.get() + i * size); });
        cosine(cropped.get(), r);
        if (rank == 0)
            cropped[0] += detail::greenOffset<D>(n, m);
        cacheKernel<D>(cropped.get());
    }

    template <int D>
    void cacheKernel(double const *cropped) {
        // The distributed packed axis in 2D already has r modes. In 3D
        // cache just the half-width x rows for the needed y frequencies.
        auto const size = area(r);
        kernel.resize(modes.count(rank) * size);
        if constexpr (D == 2) {
            std::copy_n(cropped, kernel.size(), kernel.data());
        } else {
            Partition const half{r, sites};
            transfer(cacheTag, half, modes, 0, size, [&](int i) { return fold(i); },
                [&](int i, double *dest) { std::copy_n(cropped + i * size, size, dest); },
                [&](int i, double const *src) { std::copy_n(src, size, kernel.data() + i * size); });
        }
    }

    Impl(int width, double length, double constant, Boundary boundary, int dimensions, int order,
        Split split)
      : n(width), d(dimensions), g(order / 2)
      , m(boundary == Boundary::periodic ? n : detail::paddedWidth(n, g))
      , r(m / 2 + 1), pad(n == m ? 0 : g), side(n + 2 * pad)
      , gridPairs(split == Split::grid), h(length / width), G(constant) {
        startThreads();
        if (sites > 1) {
            static std::size_t id = 0;
            auto const name = "/octoII/gravity/fft/planes/" + std::to_string(++id) + "/";
            channels = c::create_channel_communicator(hpx::launch::sync, name.c_str(),
                c::num_sites_arg{std::size_t(sites)}, c::this_site_arg{std::size_t(rank)});
        }
        if (sites > 1 && n == m) {
            static std::size_t id = 0;
            auto const name = "/octoII/gravity/fft/sum/" + std::to_string(++id) + "/";
            sums = c::create_communicator(name.c_str(), c::num_sites_arg{std::size_t(sites)},
                c::this_site_arg{std::size_t(rank)});
        }
        volume(2 * m);
#ifdef OCTOII_CUDA
        // The device multiplier includes the compact stencil. All owners
        // must therefore agree whether to skip the real-space exchange.
        if (split != Split::none)
            gpuP3m = !amr::gravity_work::ownerPhase([&] {
                return int(!astro_cuda::enabled(volume(n)));
            });
#endif
        std::size_t space;
        if (m != n) {
            pruned = std::make_unique<fftw_hpx::PrunedPlan>(d, n, m, g);
            int const q = gridPairs ? r : m + 1;
            auto const setup = Partition{q, sites}.count(rank) * area(q);
            space = std::max(setup, std::size_t(pruned->doubles()));
        } else {
            std::ptrdiff_t nx, x0, ny, y0;
            std::ptrdiff_t const packed[]{m, modes.width, r};
            auto const capacity = fftw_hpx_local_size_transposed(d, packed, &nx, &x0, &ny, &y0);
            require(capacity >= 0 && nx == count && x0 == first &&
                ny == modes.count(rank) && y0 == modes.begin(rank), "Unexpected hpxfft slab partition");
            space = std::max<std::size_t>(1, 2 * capacity);
        }
        work.reset(fftw_alloc_real(space));
        require(bool(work), "Cannot allocate gravity hpxfft workspace");
        if (pruned) {
            if (gridPairs) {
                Partition const half{r, sites};
                detail::grid_p3m::isolated(work.get(), m, half.begin(rank), half.count(rank));
                if (gpuP3m) {
                    // Fold the short-range term into the even Green kernel
                    // once, before its distributed cosine transform.
                    auto const weights = detail::grid_p3m::shortKernel();
                    int const first = half.begin(rank);
                    for (int i = first; i < std::min(3, first + half.count(rank)); ++i)
                        for (int j = 0; j < 3; ++j)
                            for (int k = 0; k < 3; ++k) {
                                int const q = i * i + j * j + k * k;
                                if (q < 9)
                                    work[(std::size_t(i - first) * r + j) * r + k] +=
                                        weights[q] / volume(m);
                            }
                }
                cosine(work.get(), r);
                cacheKernel<3>(work.get());
            } else if (d == 3)
                freeSpace<3>();
            else
                freeSpace<2>();
            require(pruned->bind(work.get()), "Cannot plan pruned gravity transforms");
        } else {
            std::ptrdiff_t const shape[]{m, m, m};
            auto *const spectrum = reinterpret_cast<fftw_complex *>(work.get());
            forward.reset(fftw_hpx_plan_dft_r2c(d, shape, work.get(), spectrum,
                FFTW_ESTIMATE | FFTW_HPX_TRANSPOSED_OUT));
            inverse.reset(fftw_hpx_plan_dft_c2r(d, shape, spectrum, work.get(),
                FFTW_ESTIMATE | FFTW_HPX_TRANSPOSED_IN));
            if (!forward || !inverse)
                throw std::runtime_error("Cannot plan gravity transforms");
            // Periodic P3M uses a separable filter. Reuse the otherwise
            // empty free-space kernel buffer for its folded 1D weights.
            if (gridPairs)
                kernel = detail::grid_p3m::filter(n);
            else if (split == Split::particle)
                kernel = p3m::cloudFilter(n);
        }
#ifdef OCTOII_CUDA
        if (gpuP3m)
            amr::gravity_work::ownerPhase([&] {
                if (modes.count(rank)) {
                    std::vector<double> cloud;
                    if (!pruned)
                        cloud = gridPairs ? p3m::cloudFilter(n) : std::exchange(kernel, {});
                    device = std::make_unique<astro_cuda::P3mSlab>(m, modes.begin(rank),
                        modes.count(rank), detail::grid_p3m::shortKernel(), std::move(cloud), kernel);
                    std::vector<double>().swap(kernel);
                }
                return 0;
            });
#endif
        rho.resize(count * area(n));
        if (count)
            phi.resize((count + 2 * g) * plane);
        bytes = packets = 0;
    }

    double mean(long double local) {
        if (sites > 1)
            local = c::all_reduce(sums, std::move(local), std::plus<long double>{},
                c::this_site_arg{std::size_t(rank)}, c::generation_arg{++generation}).get();
        return detail::boundedMean(local / volume(n));
    }

    double normalize(double &factor) {
        // Preserve the serial solver's second centering pass for sources
        // with large almost uniform backgrounds. Isolated DC carries mass.
        if (n == m) {
            std::span<double const> samples(rho);
            double const average = mean(std::accumulate(rho.begin(), rho.end(), 0.L));
            auto const center = detail::centerOffsets(samples, rho, average,
                [&](auto, double offset) {
                    long double sum = 0;
                    for (double &v : rho) {
                        v -= offset;
                        sum += v;
                    }
                    return mean(sum);
                });
            factor = center.factor;
            background = center.background();
            for (double &v : rho)
                v -= center.correction;
        }
        double peak = 0;
        bool invalid = false;
        for (double v : rho) {
            invalid |= !std::isfinite(v);
            peak = std::max(peak, std::abs(v));
        }
        auto const global = dist::maximum({peak, double(invalid), 0, 0});
        if (global[1])
            throw std::invalid_argument("Nonfinite distributed gravity source");
        if (global[0] == 0)
            return 0;
        int exponent;
        std::frexp(global[0], &exponent);
        return std::ldexp(1., std::clamp(-exponent, -1022, 1023));
    }

    // Keep small slabs serial. Each worker owns complete, contiguous
    // planes, and the loop finishes before the next HPXFFT transform.
    void forPlanes(int planes, std::size_t samples, auto const &rowBlock) const {
        if (planes < 2 || planes * samples < 65536 || !hpx::threads::get_self_ptr() ||
            hpx::this_thread::get_pool()->get_os_thread_count() == 1) {
            for (int i = 0; i < planes; ++i)
                rowBlock(i);
        } else {
            hpx::experimental::for_loop(hpx::execution::par, 0, planes, rowBlock);
        }
    }

    void load(double scale) {
        std::size_t const pitch = m + 2;
        if (pruned) {
            pruned->load(rho.data(), scale);
            return;
        }
        forPlanes(count, area(n), [&](int i) {
            auto *dest = work.get() + std::size_t(i) * rows(n) * pitch;
            auto const *src = rho.data() + i * area(n);
            for (int j = 0; j < rows(n); ++j, src += n, dest += pitch)
                for (int k = 0; k < n; ++k)
                    dest[k] = src[k] * scale;
        });
    }

    void multiplyHost(bool correction) {
        int const strip = rows(r);
        double const factor = -double(n) * n / (detail::pi * volume(n));
        forPlanes(modes.count(rank), std::size_t(m) * strip, [&](int i) {
            auto *p = reinterpret_cast<fftw_complex *>(work.get()) + std::size_t(i) * m * strip;
            int const y = fold(i + modes.begin(rank));
            for (int j = 0; j < m; ++j, p += strip) {
                int const x = fold(j);
                if (correction) {
                    difference->multiply(p, x, y, kernel, factor);
                } else if (n != m) {
                    auto const *w = kernel.data() + (std::size_t(i) * r + x) * strip;
                    for (int k = 0; k < strip; ++k) {
                        p[k][0] *= w[k];
                        p[k][1] *= w[k];
                    }
                } else {
                    double const xy = double(x) * x + double(y) * y;
                    if (xy == 0)
                        p[0][0] = p[0][1] = 0;
                    auto const apply = [&](auto numerator) {
                        for (int k = xy == 0; k < strip; ++k) {
                            double const weight = numerator(k) / (xy + double(k) * k);
                            p[k][0] *= weight;
                            p[k][1] *= weight;
                        }
                    };
                    if (kernel.empty())
                        apply([=](int) { return factor; });
                    else {
                        double const window = factor * kernel[x] * kernel[y];
                        apply([&](int k) { return window * kernel[k]; });
                    }
                }
            }
        });
    }

    void multiply(bool correction) {
#ifdef OCTOII_CUDA
        if (gpuP3m) {
            amr::gravity_work::ownerPhase([&] {
                if (device) {
                    device->multiply(work.get(), correction);
                    usedGpu = true;
                }
                return 0;
            });
        } else
#endif
            multiplyHost(correction);
        int const strip = rows(r);
        for (int peer = 0; peer < sites; ++peer) {
            if (peer == rank)
                continue;
            auto const a = std::size_t(physical.count(rank)) * modes.count(peer);
            auto const b = std::size_t(modes.count(rank)) * output.count(peer);
            bytes += (a + b) * strip * sizeof(fftw_complex);
            packets += (a != 0) + (b != 0);
        }
    }

    // Accumulate the same compact stencil as the local solver before
    // extracting ghosts. Each output slab needs just two extra source
    // planes on either side, even for a sixth-order gradient.
    template <bool periodic>
    void addPairs(double scale) {
        int const lo = output.begin(rank);
        int const hi = lo + output.count(rank);
        auto *const data = periodic ? work.get() : pruned->spatial();
        auto const row = [&](int i, int j) -> double * {
            int const x = i + pad;
            if (x < lo || x >= hi) return nullptr;
            return data + (std::size_t(x - lo) * m + (j + pad)) * (m + 2);
        };
        auto const source = [&](int i) {
            if constexpr (periodic) return i & (n - 1);
            return i < pad || i >= pad + n ? -1 : i - pad;
        };
        // Borrow the unused output buffer except on tiny or empty
        // physical slabs. Isolated FFT output may have more owners.
        auto const needed = std::size_t(10) * side + 4;
        std::vector<double> small;
        if (lo != hi && phi.size() < needed)
            small.resize(needed);
        auto *const scratch = small.empty() ? phi.data() : small.data();
        auto const size = area(n);
        transfer(pairsTag, physical, output, 2, size, source,
            [&](int i, double *dest) {
                auto const *src = rho.data() + i * size;
                for (std::size_t j = 0; j < size; ++j)
                    dest[j] = scale * src[j];
            }, [&](int i, double const *src) {
                detail::grid_p3m::addPairs<periodic>({src, size}, n, pad, scratch, row,
                    source(lo + i - 2));
            }, periodic ? n : side + 4);
    }

    void extract(long double scale) {
        long double const units = static_cast<long double>(G) * h * h / scale;
        std::size_t const pitch = m + 2;
        auto const *data = pruned ? pruned->spatial() : work.get();
        auto const pack = [&](int i, double *out) {
            auto const *src = data + i * rows(m) * pitch;
            for (int j = 0; j < rows(side); ++j, out += side, src += pitch)
                std::copy_n(src, side, out);
        };
        // As in the local solve, the multiplier can exceed double range
        // even when every product is representable.
        bool const normal = units >= std::numeric_limits<double>::min() &&
            units <= std::numeric_limits<double>::max();
        double const factor = normal ? double(units) : 0.;
        bool valid = true;
        transfer(potentialTag, output, physical, g, plane, [&](int i) { return pad ? i + pad : wrap(i); }, pack,
            [&](int i, double const *src) {
                auto *dst = phi.data() + i * plane;
                if (normal) {
                    for (std::size_t j = 0; j < plane; ++j) {
                        dst[j] = factor * src[j];
                        valid &= std::isfinite(dst[j]);
                    }
                } else {
                    for (std::size_t j = 0; j < plane; ++j) {
                        long double const value = units * src[j];
                        bool const fits = std::abs(value) <= std::numeric_limits<double>::max();
                        dst[j] = fits ? double(value) : 0.;
                        valid &= fits;
                    }
                }
            });
        // Neighbors must agree on the representation of split cloud prefixes.
        // Use the existing validity vote, including empty localities.
        bool const wide = detail::needsWideGradient(h, units, phi, /*interpolate=*/true);
        auto const flags = dist::maximum({double(!valid), double(wide), 0, 0});
        if (flags[0])
            throw std::runtime_error("Nonfinite distributed gravity potential");
        wideGradient = flags[1] != 0;
    }

    void solve(Timings *timings, bool correction = false) {
        using Clock = std::chrono::steady_clock;
        auto const stamp = [&] { return timings ? Clock::now() : Clock::time_point{}; };
        if (timings)
            *timings = {};
        bytes = packets = 0;
        usedGpu = false;
        double factor = 1.;
        double const scale = normalize(factor);
        if (!scale) {
            std::fill(phi.begin(), phi.end(), 0.);
            wideGradient = detail::needsWideGradient(h);
            return;
        }
        auto const start = stamp();
        load(scale);
        auto const ready = stamp();
        if (pruned)
            pruned->forward();
        else
            execute(forward);
        multiply(correction);
        if (pruned)
            pruned->inverse();
        else
            execute(inverse);
        auto const done = stamp();
        if (gridPairs && !correction && !gpuP3m) {
            if (pruned)
                addPairs<false>(scale);
            else
                addPairs<true>(scale);
        }
        extract(static_cast<long double>(scale) * factor);
        if (timings) {
            using Milliseconds = std::chrono::duration<double, std::milli>;
            timings->redistribute = Milliseconds((ready - start) + (stamp() - done)).count();
            timings->transforms = Milliseconds(done - ready).count();
        }
    }

    double const *row(int i, int j) const {
        int x = i - first + g;
        if (n == m) {
            if (x < 0)
                x += n;
            if (x >= count + 2 * g)
                x -= n;
            j &= n - 1;
        }
        return phi.data() + x * plane + (d == 3 ? std::size_t(j + pad) * side : 0) + pad;
    }

    double at(int i, int j, int k) const {
        int const last = d == 3 ? k : j;
        return row(i, j)[n == m ? last & (n - 1) : last];
    }
};

DistributedFft::DistributedFft(int n, double length, double G, Boundary boundary,
    int dimensions, int order, Split split) {
    if (n < order || n > (1 << 26) || !std::has_single_bit(unsigned(n)) ||
        (order != 2 && order != 4 && order != 6) || (dimensions != 2 && dimensions != 3) ||
        !(length / n > 0 && std::isfinite(length) && G > 0 && std::isfinite(G)) ||
        (boundary != Boundary::periodic && boundary != Boundary::multipole && boundary != Boundary::james))
        throw std::invalid_argument("Invalid distributed gravity FFT geometry");
    if (split == Split::particle && (dimensions != 3 || boundary != Boundary::periodic))
        throw std::invalid_argument("P3M clouds require a periodic 3D FFT");
    if (split == Split::grid && dimensions != 3)
        throw std::invalid_argument("P3M gravity requires three dimensions");
    impl_ = std::make_unique<Impl>(n, length, G, boundary, dimensions, order, split);
}

DistributedFft::~DistributedFft() = default;
int DistributedFft::firstPlane() const { return impl_->first; }
int DistributedFft::planeCount() const { return impl_->count; }
std::size_t DistributedFft::owner(int i) const { return impl_->physical.owner(i & (impl_->n - 1)); }
double DistributedFft::spacing() const { return impl_->h; }
double DistributedFft::background() const { return impl_->background; }
std::span<double> DistributedFft::scalarSource() { return impl_->rho; }
std::span<double const> DistributedFft::potentialSlab() const { return impl_->phi; }
bool DistributedFft::wideGather() const { return impl_->wideGradient; }
double const *DistributedFft::potentialRow(int i, int j) const { return impl_->row(i, j); }
double DistributedFft::potential(int i, int j, int k) const { return impl_->at(i, j, k); }
std::size_t DistributedFft::bytes() const { return impl_->bytes; }
std::size_t DistributedFft::packets() const { return impl_->packets; }
bool DistributedFft::usedGpu() const { return impl_->usedGpu; }
void DistributedFft::solve(Timings *timings) { impl_->solve(timings); }

void DistributedFft::solveP3mCorrection() {
    if (!impl_->gridPairs || impl_->pruned)
        throw std::invalid_argument("A particle mesh correction requires a periodic P3M grid");
    if (!impl_->gpuP3m && !impl_->difference)
        impl_->difference = std::make_unique<detail::grid_p3m::Difference>(impl_->n);
    impl_->solve(nullptr, true);
}

std::array<double, 3> DistributedFft::acceleration(int i, int j, int k) const {
    auto const &field = *impl_;
    if (field.wideGradient) [[unlikely]] {
        return detail::wideAcceleration(field.d, field.g, field.h, [&](int axis, int offset) {
            return field.at(i + (axis == 0 ? offset : 0), j + (axis == 1 ? offset : 0),
                k + (axis == 2 ? offset : 0));
        });
    }
    // Dominant AMR and particle path. Reuse the center row and index the
    // x ghosts directly. Only transverse coordinates need periodic wrapping.
    if (field.g == 1 && field.d == 3 && !field.pad) {
        auto const *row = field.row(i, j);
        auto const mask = field.n - 1;
        auto const z = k & mask;
        auto const *cell = row + z;
        return {(*(cell - field.plane) - *(cell + field.plane)) * field.gradient,
            (field.row(i, j - 1)[z] - field.row(i, j + 1)[z]) * field.gradient,
            (row[(k - 1) & mask] - row[(k + 1) & mask]) * field.gradient};
    }
    std::array<double, 3> result{};
    for (int axis = 0; axis < field.d; ++axis) {
        auto const delta = [&](int radius) {
            int const x = axis == 0 ? radius : 0;
            int const y = axis == 1 ? radius : 0;
            int const z = axis == 2 ? radius : 0;
            return field.at(i - x, j - y, k - z) - field.at(i + x, j + y, k + z);
        };
        double const a = delta(1);
        if (field.g == 1)
            result[axis] = a * field.gradient;
        else if (field.g == 2)
            result[axis] = (8 * a - delta(2)) / (12 * field.h);
        else
            result[axis] = (45 * a - 9 * delta(2) + delta(3)) / (60 * field.h);
    }
    return result;
}

}    // namespace gravity
