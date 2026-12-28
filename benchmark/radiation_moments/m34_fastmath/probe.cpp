// Isolate the predictor, its guarded Newton loop and the public axial closure.
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "gray_m4.hpp"
#include "gray_slab_correction.hpp"

namespace {
using namespace radiation;
namespace predict = radiation::gray::predict;

template <std::size_t N>
using State = std::array<double, N>;

template <std::size_t N>
State<N> moments(double x, double v, double t, double z) {
    double const p = x * x + v * (1 - x * x);
    double const cross = (x + t) * v * (1 - p);
    double const q = x * p + cross;
    State<N> u{1., x, p, q};
    if constexpr (N == 5) {
        double const lo = p * p + cross * cross / (p - x * x);
        double const hi = p - (x - q) * (x - q) / (1 - p);
        u[4] = lo + (.4 + z) * (hi - lo);
    }
    return u;
}

template <std::size_t N>
auto grid() {
    constexpr int n = N == 4 ? 11 : 7;
    auto const point = [](int i) {
        return i == n / 2 ? 0. : std::cos((i + .5) * std::numbers::pi / n);
    };
    std::vector<State<N>> states;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                for (int l = 0; l < (N == 4 ? 1 : n); ++l)
                    states.push_back(moments<N>(.84 * point(i), .345 + .165 * point(j),
                        (N == 4 ? .27 : .08) * point(k), .08 * point(l)));
    return states;
}

// Stress the relative odd-moment tolerances and eventual fallback separately.
// Near the subnormal range a nonzero residual can exceed a rounded-zero bound.
template <std::size_t N>
auto weakSkew() {
    std::vector<State<N>> states;
    for (double v : {.181, .25, .41, .509})
        for (double t : {0x1p-500, 0x1p-1000, 0x1p-1010, 0x1p-1030, 0x1p-1060})
            for (double sign : {-1., 1.}) {
                states.push_back(moments<N>(0., v, sign * t, 0.));
                if constexpr (N == 5)
                    for (double z : {-.079, .079})
                        states.push_back(moments<N>(0., v, sign * t, z));
            }
    return states;
}

template <std::size_t N>
double closeMoment(State<N> const &u) {
    if constexpr (N == 4)
        return closeAxialM3(u);
    else
        return closeAxialM4(u);
}

template <std::size_t N>
void check() {
    auto states = grid<N>();
    auto const original = states.size();
    auto const weak = weakSkew<N>();
    states.insert(states.end(), weak.begin(), weak.end());
    // Probe weak odd components, symmetry and the predictor's rejection gates.
    for (double x : {0., -1.e-25, 1.e-25, -.841, .841})
        for (double v : {.179, .181, 1. / 3, .509, .511})
            for (double t : {0., 1.e-24, -.081, .081, -.271, .271})
                states.push_back(moments<N>(x, v, t, 0.));
    if constexpr (N == 5)
        for (double z : {-.081, .081})
            states.push_back(moments<N>(0., 1. / 3, 0., z));
#ifdef M34_COUNTS
    unsigned long last = 0, failed = 0;
#endif
    std::size_t predicted = 0, corrected = 0, closed = 0;
    for (std::size_t i = 0; i < states.size(); ++i) {
        auto const &u = states[i];
        State<N> a{};
        double fast = 0, full = 0;
        bool const seed = predict::initial(u, a);
#ifdef M34_COUNTS
        predict::accepted[N - 4] = predict::exhausted[N - 4] = 0;
#endif
        bool const success = predict::corrected<gray::Rule>(u, fast);
#ifdef M34_COUNTS
        last += predict::accepted[N - 4];
        failed += predict::exhausted[N - 4];
        if (i + 1 == original || i + 1 == original + weak.size() || i + 1 == states.size())
            std::fprintf(stderr, "M%zu checked=%zu fifth_accept=%lu exhausted=%lu\n",
                N - 1, i + 1, last, failed);
#endif
        bool valid = true;
        try {
            full = closeMoment(u);
        } catch (std::domain_error const &) {
            valid = false;
        }
        if ((i < original && !valid) || !std::isfinite(full) || !std::isfinite(fast))
            throw std::runtime_error("invalid closing moment on grid");
        predicted += seed;
        corrected += success;
        closed += valid;
        auto const output = [&](double value) {
            if (!std::isfinite(value) || std::fwrite(&value, sizeof value, 1, stdout) != 1)
                throw std::runtime_error("invalid output");
        };
        for (double value : a)
            output(value);
        for (double value : {double(seed), double(success), fast, double(valid), full})
            output(value);
    }
    std::fprintf(stderr, "M%zu grid=%zu checked=%zu predicted=%zu corrected=%zu closed=%zu\n",
        N - 1, original, states.size(), predicted, corrected, closed);
}

template <std::size_t N>
void measure(std::string_view stage, int repeats) {
    auto const states = stage == "weak" ? weakSkew<N>() : grid<N>();
    auto const time = [&](auto const &evaluate) {
        auto const start = std::chrono::steady_clock::now();
        for (int r = 0; r < repeats; ++r)
            for (auto const &u : states)
                evaluate(u);
        auto const elapsed = std::chrono::steady_clock::now() - start;
        std::printf("%zu %.9f\n", states.size() * repeats,
            std::chrono::duration<double>(elapsed).count());
    };
    if (stage == "initial") {
        time([](State<N> const &u) {
            State<N> a{};
            bool const ok = predict::initial(u, a);
            asm volatile("" : : "m"(a), "r"(ok) : "memory");
        });
    } else if (stage == "corrected" || stage == "weak") {
        time([](State<N> const &u) {
            double value = 0;
            bool const ok = predict::corrected<gray::Rule>(u, value);
            asm volatile("" : : "m"(value), "r"(ok) : "memory");
        });
    } else if (stage == "closure") {
        time([](State<N> const &u) {
            double const value = closeMoment(u);
            asm volatile("" : : "m"(value) : "memory");
        });
    } else {
        throw std::invalid_argument("unknown stage");
    }
}
}    // namespace

int main(int argc, char **argv) {
    if (argc == 2 && std::string_view(argv[1]) == "check") {
        check<4>();
        check<5>();
    } else if (argc == 4 && std::atoi(argv[3]) > 0) {
        if (std::string_view(argv[1]) == "3")
            measure<4>(argv[2], std::atoi(argv[3]));
        else if (std::string_view(argv[1]) == "4")
            measure<5>(argv[2], std::atoi(argv[3]));
        else
            return 2;
    } else {
        return 2;
    }
}
