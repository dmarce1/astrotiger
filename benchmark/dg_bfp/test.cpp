#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <optional>
#include <random>
#include <source_location>
#include <stdexcept>

#include "fused.hpp"

namespace {

using fused_dg::Block;
using fused_dg::Weight;
using std::size_t;

constexpr std::int32_t kHalf = 1 << 30;
constexpr Weight kOne{kHalf, -30};
constexpr Weight kMinusOne{-kHalf, -30};

Block uniform(std::int32_t m, std::int16_t e) {
    Block x{};
    x.mantissa.fill(m);
    x.exponent = e;
    return x;
}

void require(bool pass, char const* what, unsigned line) {
    if (!pass) {
        std::fprintf(stderr, "fused dot failure at line %u (%s)\n", line, what);
        std::exit(EXIT_FAILURE);
    }
}

template <size_t N>
void check(std::array<Block, N> const& input, std::array<Weight, N> const& w,
    std::optional<Block> const& known = {},
    std::source_location where = std::source_location::current()) {
    std::array<Block const*, N> x{};
    for (size_t i = 0; i < N; ++i) {
        x[i] = &input[i];
        require(w[i].m != INT32_MIN, "invalid coefficient", where.line());
        for (auto const m : x[i]->mantissa) {
            require(m != INT32_MIN, "invalid input", where.line());
        }
    }
    auto const ref = fused_dg::exact<N>(x, w.data());
    auto const got = fused_dg::fused<N>(x, w.data());
    if (known) {
        require(ref.exponent == known->exponent && ref.mantissa == known->mantissa,
            "oracle disagrees with hand result", where.line());
    }
    require(got.exponent == ref.exponent, "exponent", where.line());
    bool nonzero = false;
    for (size_t j = 0; j < got.mantissa.size(); ++j) {
        require(got.mantissa[j] != INT32_MIN, "invalid output", where.line());
        require(got.mantissa[j] == ref.mantissa[j], "mantissa", where.line());
        nonzero |= got.mantissa[j] != 0;
    }
    require(nonzero || got.exponent == 0, "noncanonical zero", where.line());
}

void examples() {
    auto const zero = uniform(0, 0);
    auto const a = uniform(kHalf, 0);
    check(std::array{zero}, std::array{kOne}, zero);
    check(std::array{a}, std::array{Weight{0, 0}}, zero);
    check(std::array{a}, std::array{kMinusOne}, uniform(-kHalf, 0));
    check(std::array{a, a}, std::array{kOne, kMinusOne}, zero);

    // Multiplication by 1.5 produces both even and odd ties, with both signs.
    auto t = a;
    auto even = uniform(kHalf + kHalf / 2, 0);
    for (size_t i = 0; i < 4; ++i) {
        int const sign = i < 2 ? 1 : -1;
        t.mantissa[i] = sign * (kHalf + (i % 2 ? 3 : 1));
        even.mantissa[i] = sign * (kHalf + kHalf / 2 + (i % 2 ? 4 : 2));
    }
    constexpr Weight oneAndHalf{kHalf + kHalf / 2, -30};
    check(std::array{t}, std::array{oneAndHalf}, even);

    // Add 2^-100, enough to break exact half ties even across a wide exponent gap.
    auto sticky = even;
    ++sticky.mantissa[1];
    ++sticky.mantissa[2];
    check(std::array{t, uniform(kHalf, -130)}, std::array{oneAndHalf, kOne}, sticky);

    // The peak rounds into the next binade. The second lane must round only once.
    auto b = a;
    auto c = uniform(kHalf, -2);
    auto carry = uniform(5 * (kHalf / 8), 1);
    b.mantissa[0] = INT32_MAX;
    c.mantissa[0] = 2;
    carry.mantissa[0] = kHalf;
    b.mantissa[1] = kHalf + 1;
    c.mantissa[1] = 1;
    carry.mantissa[1] = kHalf / 2 + 1;
    check(std::array{b, c}, std::array{kOne, kOne}, carry);

    auto const top = uniform(INT32_MAX, 0);
    constexpr Weight big{INT32_MAX, -30};
    check(
        std::array{top, top, top, top}, std::array{big, big, big, big}, uniform(INT32_MAX - 1, 3));

    auto const huge = uniform(kHalf, INT16_MAX);
    auto const tiny = uniform(kHalf, INT16_MIN);
    check(std::array{huge, tiny, huge}, std::array{kOne, kOne, kMinusOne}, tiny);
    check(std::array{tiny}, std::array{Weight{kHalf, -31}}, uniform(kHalf / 2, INT16_MIN));
    check(std::array{tiny}, std::array{Weight{kHalf, -61}}, zero);
    auto edge = tiny;
    edge.mantissa[0] += 1;
    auto sub = uniform(0, INT16_MIN);
    sub.mantissa[0] = 1;
    check(std::array{edge}, std::array{Weight{kHalf, -61}}, sub);

    std::array<Block const*, 1> const x{&huge};
    constexpr Weight twice{kHalf, -29};
    for (auto op : {&fused_dg::exact<1>, &fused_dg::fused<1>}) {
        bool caught = false;
        try {
            (void) op(x, &twice);
        } catch (std::overflow_error const&) {
            caught = true;
        }
        require(caught, "exponent overflow", __LINE__);
    }
}

template <size_t N>
void randomDots(std::mt19937& rng) {
    constexpr std::array gaps{0, 1, 3, 5, 10, 15, 29, 30, 31, 32, 62, 63, 64, 95};
    auto const signedValue = [&](bool normalized) {
        std::int32_t const m = (rng() & INT32_MAX) | (normalized ? kHalf : 0);
        return rng() & 1 ? -m : m;
    };
    for (int trial = 0; trial < 320; ++trial) {
        std::array<Block, N> x{};
        std::array<Weight, N> w{};
        for (size_t j = 0; j < N; ++j) {
            int const gap = j == 0 ? 0 : gaps[rng() % gaps.size()];
            w[j] = {signedValue(true), std::int16_t(-30 - int(rng() % 4))};
            x[j].exponent = std::int16_t(-60 - gap - w[j].e);
            for (auto& m : x[j].mantissa) {
                m = signedValue(false);
            }
            x[j].mantissa[trial % 32] = signedValue(true);
        }
        check(x, w);
    }
}

}    // namespace

int main() {
    examples();
    std::mt19937 rng(42);
    randomDots<2>(rng);
    randomDots<3>(rng);
    randomDots<4>(rng);
    std::puts("Fused dot hand cases and 960 seeded comparisons passed");
}
