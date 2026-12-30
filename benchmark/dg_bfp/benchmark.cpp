#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <experimental/simd>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

#include <sched.h>

#include "simd.hpp"
#include "volume.hpp"

namespace {
using namespace fused_dg;
constexpr int lanes = Block::width;
using Storage = bfp::asm_hybrid_block<lanes>;
static_assert(sizeof(Block) == 132 && sizeof(Storage) == sizeof(Block));
constexpr std::array names{"float", "double", "storage", "separate", "fused", "optimized",
    "guarded", "specialized", "streamed"};

void require(bool ok, char const* message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

template <class T, int M>
struct Rows {
    std::array<std::vector<T>, M> rows;
    explicit Rows(int n) {
        for (auto& r : rows) {
            r.resize(n);
        }
    }
    auto& operator[](int j) {
        return rows[j];
    }
    auto const& operator[](int j) const {
        return rows[j];
    }
};

template <int D, class T>
[[gnu::always_inline]] inline auto nativeVolume(std::array<T, modes<D>> const& m) {
    auto nodes = dgSynthesize<T, D, order, rule>(m);
    for (auto& v : nodes) {
        v = v * v * T(0.5f);
    }
    return dgAnalyzeDerivative<T, D, order, rule>(0, nodes);
}

template <int D, class T>
[[gnu::noinline]] void native(Rows<T, modes<D>> const& input, Rows<T, outputs<D>>& output, int n) {
    using V = std::experimental::native_simd<T>;
    for (int i = 0; i < n; i += V::size()) {
        std::array<V, modes<D>> m;
        for (int j = 0; j < modes<D>; ++j) {
            m[j] = cell_simd::load<V>(&input[j][i]);
        }
        auto const y = nativeVolume<D>(m);
        for (int j = 0; j < outputs<D>; ++j) {
            cell_simd::store(&output[j][i], y[j]);
        }
    }
}

// Each input block uses its own exponent. Only the decoded inputs are
// paired. Reuse the output scratch after packing each independent block.
template <int D, int blocks>
[[gnu::always_inline]] inline void storageBatch(
    Rows<Storage, modes<D>> const& input, Rows<Storage, outputs<D>>& output, int i) {
    using V = std::experimental::native_simd<double>;
    static_assert(lanes % V::size() == 0 && (blocks == 1 || blocks == 2));
    std::array<std::array<double, lanes * blocks>, modes<D>> x;
    std::array<std::array<double, lanes>, outputs<D>> out;
    for (int j = 0; j < modes<D>; ++j) {
        input[j][i].store(x[j].data());
        if constexpr (blocks == 2) {
            input[j][i + 1].store(x[j].data() + lanes);
        }
    }
    for (int b = 0; b < blocks; ++b) {
        for (int k = 0; k < lanes; k += V::size()) {
            std::array<V, modes<D>> m;
            for (int j = 0; j < modes<D>; ++j) {
                m[j] = cell_simd::load<V>(x[j].data() + b * lanes + k);
            }
            auto const y = nativeVolume<D>(m);
            for (int j = 0; j < outputs<D>; ++j) {
                cell_simd::store(out[j].data() + k, y[j]);
            }
        }
        for (int j = 0; j < outputs<D>; ++j) {
            output[j][i + b].assign(out[j].data());
        }
    }
}

// Keep the one-block loop as both the storage control and odd tail.
template <int D, bool paired = false>
[[gnu::noinline]] void storage(
    Rows<Storage, modes<D>> const& input, Rows<Storage, outputs<D>>& output, int n) {
    int const count = n / lanes;
    int i = 0;
    if constexpr (paired) {
        for (; i + 1 < count; i += 2) {
            storageBatch<D, 2>(input, output, i);
        }
    }
    for (; i < count; ++i) {
        storageBatch<D, 1>(input, output, i);
    }
}

template <Policy P, int D>
[[gnu::noinline]] void direct(
    Rows<Block, modes<D>> const& input, Rows<Block, outputs<D>>& output, int n) {
    for (int i = 0; i < n / lanes; ++i) {
        std::array<Block, modes<D>> m;
        for (int j = 0; j < modes<D>; ++j) {
            m[j] = input[j][i];
        }
        auto const y = volume<P, D>(m);
        for (int j = 0; j < outputs<D>; ++j) {
            output[j][i] = y[j];
        }
    }
}

template <int D>
[[gnu::noinline]] void streamed(
    Rows<Block, modes<D>> const& input, Rows<Block, outputs<D>>& output, int n) {
    Stream<D> scratch;
    std::array<Block, modes<D>> m;
    std::array<Block, outputs<D>> y;
    for (int i = 0; i < n / lanes; ++i) {
        for (int j = 0; j < modes<D>; ++j) {
            m[j] = input[j][i];
        }
        scratch.apply(m.data(), y.data());
        for (int j = 0; j < outputs<D>; ++j) {
            output[j][i] = y[j];
        }
    }
}

struct Error {
    long double peak = 0, sum2 = 0;
    void add(long double x, long double reference) {
        long double const e = std::abs(x - reference);
        require(std::isfinite(e), "nonfinite result");
        peak = std::max(peak, e);
        sum2 += e * e;
    }
};

double unpack(auto const& b, int k) {
    return std::ldexp(double(b.mantissa[k]), b.exponent);
}
bool same(auto const& a, auto const& b) {
    return a.exponent == b.exponent && a.mantissa == b.mantissa;
}

template <int D>
struct Case {
    int n;
    Rows<float, modes<D>> xf;
    Rows<double, modes<D>> xd;
    Rows<Storage, modes<D>> xs;
    Rows<Block, modes<D>> xb;
    Rows<float, outputs<D>> yf;
    Rows<double, outputs<D>> yd;
    Rows<Storage, outputs<D>> ys;
    Rows<Block, outputs<D>> separate, fusedResult, optimizedResult, guardedResult;
    Rows<Block, outputs<D>> specializedResult, streamedResult;
    explicit Case(int cells)
      : n(cells)
      , xf(n)
      , xd(n)
      , xs(n / lanes)
      , xb(n / lanes)
      , yf(n)
      , yd(n)
      , ys(n / lanes)
      , separate(n / lanes)
      , fusedResult(n / lanes)
      , optimizedResult(n / lanes)
      , guardedResult(n / lanes)
      , specializedResult(n / lanes)
      , streamedResult(n / lanes) {
        for (int j = 0; j < modes<D>; ++j) {
            for (int i = 0; i < n; ++i) {
                int const k = i % 4096;
                double const x = j == 0 ?
                    1.0 + 0.25 * std::sin(0.03125 * k) :
                    std::ldexp(std::cos((j + 1) * 0.019 * k + 0.32 * j), j <= D ? -5 : -10);
                xd[j][i] = x;
                xf[j][i] = static_cast<float>(x);
            }
            for (int i = 0; i < n / lanes; ++i) {
                xs[j][i].assign(&xd[j][i * lanes]);
                xb[j][i].assign(&xd[j][i * lanes]);
                require(same(xs[j][i], xb[j][i]), "inconsistent packing");
            }
        }
    }

    void run(int id, int reps = 1, bool paired = false) {
        auto repeat = [&](auto op) {
            for (int r = 0; r < reps; ++r) {
                op();
                asm volatile("" ::: "memory");
            }
        };
        switch (id) {
        case 0:
            repeat([&] { native<D>(xf, yf, n); });
            break;
        case 1:
            repeat([&] { native<D>(xd, yd, n); });
            break;
        case 2:
            if (paired) {
                repeat([&] { storage<D, true>(xs, ys, n); });
            } else {
                repeat([&] { storage<D>(xs, ys, n); });
            }
            break;
        case 3:
            repeat([&] { direct<Policy::separate, D>(xb, separate, n); });
            break;
        case 4:
            repeat([&] { direct<Policy::fused, D>(xb, fusedResult, n); });
            break;
        case 5:
            repeat([&] { direct<Policy::optimized, D>(xb, optimizedResult, n); });
            break;
        case 6:
            repeat([&] { direct<Policy::guarded, D>(xb, guardedResult, n); });
            break;
        case 7:
            repeat([&] { direct<Policy::specialized, D>(xb, specializedResult, n); });
            break;
        case 8:
            repeat([&] { streamed<D>(xb, streamedResult, n); });
            break;
        }
    }

    void check() {
        static_assert(std::numeric_limits<long double>::digits > 53);
        for (int id = 0; id < int(names.size()); ++id) {
            run(id);
        }
        Rows<Block, outputs<D>> oracle(n / lanes);
        direct<Policy::exact, D>(xb, oracle, n);
        std::array<Error, names.size()> error;
        for (int i = 0; i < n; ++i) {
            std::array<double, modes<D>> d;
            std::array<long double, modes<D>> extended;
            std::array<float, modes<D>> f;
            for (int j = 0; j < modes<D>; ++j) {
                extended[j] = d[j] = xd[j][i];
                f[j] = xf[j][i];
            }
            auto const ref = nativeVolume<D>(extended);
            auto const nativeD = nativeVolume<D>(d);
            require(nativeD == volume<Policy::scalar, D>(d), "DG slice or coefficient mismatch");
            auto const nativeF = nativeVolume<D>(f);
            int const b = i / lanes, k = i % lanes;
            for (int j = 0; j < outputs<D>; ++j) {
                require(nativeF[j] == yf[j][i] && nativeD[j] == yd[j][i], "native SIMD mismatch");
                if (!k) {
                    require(same(fusedResult[j][b], oracle[j][b]), "exact block mismatch");
                    require(same(optimizedResult[j][b], oracle[j][b]), "optimized block mismatch");
                    require(same(guardedResult[j][b], oracle[j][b]), "guarded block mismatch");
                    require(same(specializedResult[j][b], oracle[j][b]), "specialized mismatch");
                    require(same(streamedResult[j][b], oracle[j][b]), "streamed mismatch");
                }
                error[0].add(yf[j][i], ref[j]);
                error[1].add(yd[j][i], ref[j]);
                error[2].add(unpack(ys[j][b], k), ref[j]);
                error[3].add(unpack(separate[j][b], k), ref[j]);
                error[4].add(unpack(fusedResult[j][b], k), ref[j]);
                error[5].add(unpack(optimizedResult[j][b], k), ref[j]);
                error[6].add(unpack(guardedResult[j][b], k), ref[j]);
                error[7].add(unpack(specializedResult[j][b], k), ref[j]);
                error[8].add(unpack(streamedResult[j][b], k), ref[j]);
            }
        }
        for (int id = 0; id < int(names.size()); ++id) {
            auto const count = n * outputs<D>;
            std::printf("%d,%d,%s,%d,%.14Le,%.14Le\n", D, n, names[id], count,
                std::sqrt(error[id].sum2 / count), error[id].peak);
        }
    }
    void checkStorage() {
        int const count = n / lanes;
        Rows<Storage, outputs<D>> result(count);
        auto const compare = [&] {
            // Different sentinels catch missed writes, including zero tails.
            for (int j = 0; j < outputs<D>; ++j) {
                for (int i = 0; i < count; ++i) {
                    ys[j][i].mantissa.fill(17);
                    result[j][i].mantissa.fill(-19);
                }
            }
            storage<D>(xs, ys, n);
            storage<D, true>(xs, result, n);
            for (int j = 0; j < outputs<D>; ++j) {
                for (int i = 0; i < count; ++i) {
                    require(same(ys[j][i], result[j][i]), "paired storage mismatch");
                }
            }
        };
        compare();
        // Stress independent scales within a pair and across pairs. Include
        // an all-zero block and both positive and negative coefficients.
        constexpr std::array shifts{-35, 31, 0, -18, 20};
        for (int j = 0; j < modes<D>; ++j) {
            for (int i = 0; i < count; ++i) {
                auto& x = xs[j][i];
                if (i % 5 == 2) {
                    x = {};
                } else {
                    x.exponent += shifts[i % 5];
                    for (int k = 0; k < lanes; k += 2) {
                        x.mantissa[k] = -x.mantissa[k];
                    }
                }
            }
        }
        compare();
        std::printf("%d,%d,%d,%d\n", D, count, n, 2 * n * outputs<D>);
    }

    void measure(int rounds, bool compareStorage = false) {
        cpu_set_t mask;
        require(sched_getaffinity(0, sizeof(mask), &mask) == 0 && CPU_COUNT(&mask) == 1,
            "pin to one CPU");
        using Clock = std::chrono::steady_clock;
        int const total = compareStorage ? 2 : int(names.size());
        int const cpu = sched_getcpu();
        for (int r = 0; r < rounds; ++r) {
            for (int k = 0; k < total; ++k) {
                int const id = compareStorage ? 2 : (r + (r / total % 2 ? total - k : k)) % total;
                bool const paired = compareStorage && (r + k) % 2 == 1;
                // A single warm-up leaves short samples sensitive to the previous
                // method's AVX frequency state. Time a full warmed batch instead.
                int const chunk = std::max(1, (id < 3 ? 32768 : 2048) / n);
                int reps = 0;
                auto const warm = Clock::now();
                do {
                    run(id, chunk, paired);
                    reps += chunk;
                } while (Clock::now() - warm < std::chrono::milliseconds(3));
                auto const start = Clock::now();
                run(id, reps, paired);
                auto const stop = Clock::now();
                require(cpu == sched_getcpu(), "CPU migration");
                double const ns =
                    std::chrono::duration<double, std::nano>(stop - start).count() / (reps * n);
                std::printf("%d,%d,%s,%d,%.9f\n", D, n, paired ? "storage_pair" : names[id], r, ns);
            }
        }
    }
};
}    // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 1) {
            std::puts("dimension,cells,method,coefficients,rms,max_abs");
            Case<2>(4096).check();
            Case<3>(4096).check();
        } else if (argc == 2 && std::string_view(argv[1]) == "--check-storage") {
            std::puts("dimension,blocks,cells,coefficients_checked");
            for (int count : {0, 1, 2, 3, 4, 5, 7, 31, 127, 128, 129, 2048}) {
                Case<2>(count * lanes).checkStorage();
                Case<3>(count * lanes).checkStorage();
            }
        } else if (argc == 2 && std::string_view(argv[1]) == "--time-storage") {
            std::puts("dimension,cells,method,round,ns_per_field_cell");
            for (int n : {32, 64, 96, 4096, 65536}) {
                int const rounds = n == 4096 ? 36 : 24;
                Case<2>(n).measure(rounds, true);
                Case<3>(n).measure(rounds, true);
            }
        } else if (argc == 2 && std::string_view(argv[1]) == "--time") {
            std::puts("dimension,cells,method,round,ns_per_field_cell");
            for (int n : {64, 4096, 65536}) {
                int const rounds = int(names.size()) * (n == 4096 ? 4 : 2);
                Case<2>(n).measure(rounds);
                Case<3>(n).measure(rounds);
            }
        } else {
            throw std::runtime_error("Usage: dg_bfp [--time | --check-storage | --time-storage]");
        }
    } catch (std::exception const& e) {
        std::fprintf(stderr, "%s\n", e.what());
        return EXIT_FAILURE;
    }
}
