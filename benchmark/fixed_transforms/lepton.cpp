// Compile with the original StreamingDG renamed to ReferenceDG (see README).
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <random>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "lepton_dg.hpp"
#include "reference.hpp"

namespace {

using radiation::leptons::ReferenceDG;
using radiation::leptons::StreamingDG;
using radiation::leptons::lepton_detail::liftPair;

void check(double a, double b) {
    if (!std::isfinite(a) || std::bit_cast<std::uint64_t>(a) != std::bit_cast<std::uint64_t>(b)) {
        std::fprintf(stderr, "different values %a and %a\n", a, b);
        throw std::runtime_error("Lepton DG mismatch");
    }
}

// Cover each column, both orientations, aliased cells and the sign of zero.
template <int D, int N>
void checkFaces() {
    using Modes = std::array<double, kModeSize<D, N>>;
    using Face = std::array<double, kModeSize<D - 1, N>>;
    std::mt19937_64 engine(42);
    std::uniform_real_distribution<double> random(-1., 1.);
    for (int d = 0; d < D; ++d) {
        for (int sign : {-1, 1}) {
            for (bool same : {false, true}) {
                for (int n = -int(Face{}.size()); n < 128; ++n) {
                    Face face{};
                    Modes a{}, b{};
                    double const nu = n < 0 ? 1. : .037;
                    if (n < 0) {
                        face[-1 - n] = 1.;
                    } else if (n < 4) {
                        using L = std::numeric_limits<double>;
                        face.fill(std::array{0., -0., L::denorm_min(), L::max() / N}[n]);
                        a.fill(-0.);
                        b.fill(-0.);
                    } else {
                        for (auto& v : face) {
                            v = random(engine);
                        }
                        for (auto& v : a) {
                            v = random(engine);
                        }
                        for (auto& v : b) {
                            v = random(engine);
                        }
                    }
                    auto x = a, y = b;
                    auto const out = dgLift<double, D, N>(dg::toFace(d, sign), face);
                    auto const in = dgLift<double, D, N>(dg::toFace(d, -sign), face);
                    for (int m = 0; m < int(a.size()); ++m) {
                        a[m] -= nu * out[m];
                        (same ? a : b)[m] += nu * in[m];
                    }
                    dg_detail::withIndex<D>(d, [&]<int axis>() {
                        liftPair<D, N, axis>(sign, nu, face, x, same ? x : y);
                    });
                    for (int m = 0; m < int(a.size()); ++m) {
                        check(a[m], x[m]);
                        check(b[m], y[m]);
                    }
                }
            }
        }
    }
}

// Use unrelated tensor entries so a wrong permutation cannot hide behind
// symmetries of the spatial test problem. No inversion is needed here.
template <int D, int R>
void checkFlux() {
    using namespace radiation::leptons;
    using Shell = typename StreamingDG<D, R, 2>::Shell;
    using Rows = lepton_detail::FluxRows<D, R, 7>;
    std::mt19937_64 engine(42);
    std::uniform_real_distribution<double> random(-1., 1.);
    constexpr int expected = R == 1 || D == 1 ? D * Rows::fields :
        D == 2 ? Rows::fields + 2 * R + 1 : 3 * (R + 1) * (R + 2) / 2;
    static_assert(sizeof(Rows) == expected * sizeof(typename Rows::Row));
    Rows rows;
    std::array<std::array<Shell, D>, 7> reference;
    for (int q = 0; q < 7; ++q) {
        Shell u;
        auto fill = [&](auto& values) {
            for (double& v : values) {
                v = q == 0 ? -0. : random(engine);
            }
        };
        fill(u);
        u[0] += 2.;
        decltype(closeShell<D, R>(u)) closure;
        if constexpr (R == 1) {
            closure = closeShell<D, R>(u);
        } else if constexpr (R == 2) {
            fill(closure.q);
        } else if constexpr (R == 3) {
            fill(closure.r);
        } else {
            fill(closure.s);
        }
        for (int d = 0; d < D; ++d) {
            reference[q][d] = shellFlux<R>(u, closure, d);
            rows.save(q, d, reference[q][d]);
        }
    }
    for (int d = 0; d < D; ++d) {
        for (int f = 0; f < Rows::fields; ++f) {
            for (int q = 0; q < 7; ++q) {
                check(reference[q][d][f], rows(d, f)[q]);
            }
        }
    }
}

template <int D, int N, int R = 1>
struct Case {
    using Before = ReferenceDG<D, R, N>;
    using After = StreamingDG<D, R, N>;
    using Grid = std::vector<typename After::Cell>;
    static constexpr double courant = .5 / (D * N * (N + 1));

    static Grid initial(int width) {
        Grid data(ipow(width, D));
        std::mt19937_64 engine(42);
        std::uniform_real_distribution<double> random(-1., 1.);
        for (auto& cell : data) {
            if constexpr (R > 1) {
                // A pencil parallel to x has an analytic boundary closure.
                double const v = 1. + .1 * random(engine);
                for (int j = 0; j <= R; ++j) {
                    cell[j * j][0] = v;
                }
            } else {
                for (auto& field : cell) {
                    for (auto& v : field) {
                        v = .05 * random(engine) / After::modes;
                    }
                    field[0] = .14 * random(engine);
                }
                cell[0][0] += 1.;
            }
        }
        return data;
    }

    static void checkGrid(auto const& a, auto const& b) {
        for (std::size_t i = 0; i < a.size(); ++i) {
            for (int f = 0; f < After::fields; ++f) {
                for (int m = 0; m < After::modes; ++m) {
                    check(a[i][f][m], b[i][f][m]);
                }
            }
        }
    }

    static void compare(int width, bool limited) {
        Grid a = initial(width);
        if (limited) {
            for (int j = 0; j <= (R == 1 ? 0 : R); ++j) {
                a[0][j * j][1] = 1.8;
            }
        }
        Grid b = a, next(a.size()), work(a.size()), other(a.size()), scratch(a.size());
        for (double step : {courant, 3. * courant, 5. * courant}) {
            auto const old = Before::advance(a, next, work, width, step);
            auto const now = After::advance(b, other, scratch, width, step);
            if ((old.data() == next.data()) != (now.data() == other.data())) {
                throw std::runtime_error("Wrong output buffer");
            }
            checkGrid(old, now);
            if constexpr (R > 1) {
                if (width > 2 && step == courant && now[0][0][D] == 0.) {
                    throw std::runtime_error("Expected a nonzero higher mode after transport");
                }
            }
            if (old.data() == next.data()) {
                a.swap(next);
                b.swap(other);
            }
        }
    }

    static void run(bool time) {
        if constexpr (R == 1) {
            checkFaces<D, N>();
        }
        constexpr int width = R > 1 ? 3 : D == 1 ? 256 : D == 2 ? 16 : 6;
        compare(1, false);
        compare(2, true);
        compare(width, false);
        if (!time) {
            return;
        }
        Grid const input = initial(width);
        Grid state = input, next(input.size()), work(input.size()), expected;
        int const repeats = std::max(3, 48000 / int(input.size() * After::points * R * R));
        auto const sample = [&]<typename Scheme>() {
            state = input;
            using Clock = std::chrono::steady_clock;
            auto const start = Clock::now();
            for (int j = 0; j < repeats; ++j) {
                auto result = Scheme::advance(state, next, work, width, courant);
                asm volatile("" : : "g"(result.data()) : "memory");
                state.swap(next);    // Exactly one substep.
            }
            auto const elapsed = Clock::now() - start;
            if (expected.empty()) {
                expected = state;
            } else {
                checkGrid(expected, state);
            }
            return std::chrono::duration<double, std::nano>(elapsed).count() /
                (repeats * input.size());
        };
        for (int i = -2; i < 16; ++i) {
            double before, after;
            if (i % 2 == 0) {
                before = sample.template operator()<Before>();
                after = sample.template operator()<After>();
            } else {
                after = sample.template operator()<After>();
                before = sample.template operator()<Before>();
            }
            if (i >= 0) {
                std::printf("%d,%d,%d,%d,%d,%d,%.3f,%.3f\n", R, D, N, width, repeats, i,
                    before, after);
            }
        }
    }
};

template <int D>
void test(bool time) {
    checkFlux<D, 1>();
    checkFlux<D, 2>();
    checkFlux<D, 3>();
    checkFlux<D, 4>();
    Case<D, 2>::run(time);
    Case<D, 3>::run(time);
    Case<D, 4>::run(time);
    if constexpr (D > 1) {
        Case<D, 2, 2>::run(time);
        Case<D, 2, 3>::run(time);
        Case<D, 2, 4>::run(time);
    }
    if constexpr (D == 3) {
        Case<D, 3, 4>::run(time);
        Case<D, 4, 4>::run(time);
    }
}

}    // namespace

int main(int argc, char** argv) {
    bool const time = argc == 2 && std::string_view(argv[1]) == "--time";
    if (time) {
        std::puts("rank,dim,order,width,repeats,pair,old_ns_cell,new_ns_cell");
    }
    test<1>(time);
    test<2>(time);
    test<3>(time);
    std::fprintf(stderr, "All lift, flux and M1-M4 advance comparisons passed.\n");
}
