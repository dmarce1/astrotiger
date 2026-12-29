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
#include "optimized.hpp"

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
    if constexpr (N == 4) {
        auto out = uniform(1, 123);
        fused_dg::optimized::projectRow(out, x, w.data());
        require(out.exponent == ref.exponent && out.mantissa == ref.mantissa, "direct projection",
            where.line());
    }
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

template <bool endpoints, size_t N>
void checkPair(std::array<Block, N> const& input, unsigned line) {
    // The interior odd weight has low bits to force signed borrows, even
    // when adjacent lanes carry opposite signs.
    constexpr Weight odd = endpoints ? kOne : Weight{INT32_MAX - 2, -32};
    constexpr Weight even = endpoints ? kOne : Weight{-kHalf - 7, -33};
    constexpr std::array positive{kOne, odd, even};
    constexpr std::array negative{kOne, Weight{-odd.m, odd.e}, even};
    std::array<Block const*, N> x;
    for (size_t i = 0; i < N; ++i) {
        x[i] = &input[i];
    }
    Block left = uniform(27, 42), right = uniform(-3, 8);
    fused_dg::optimized::pair<endpoints>(left, right, x, negative.data(), positive.data());
    auto const a = fused_dg::exact(x, negative.data());
    auto const b = fused_dg::exact(x, positive.data());
    require(left.exponent == a.exponent && left.mantissa == a.mantissa, "negative node", line);
    require(right.exponent == b.exponent && right.mantissa == b.mantissa, "positive node", line);
}

void pairedExamples() {
    auto const a = uniform(kHalf, -30);
    auto const top = uniform(INT32_MAX, 0);
    auto const tiny = uniform(kHalf, INT16_MIN);
    checkPair<true>(std::array{a, a}, __LINE__);    // One side cancels exactly.
    checkPair<true>(std::array{top, top, top}, __LINE__);
    checkPair<true>(std::array{top, top, tiny}, __LINE__);
    checkPair<true>(std::array{tiny, tiny}, __LINE__);
    // At d = 32 the odd product can leave a single low bit. Subtraction
    // must borrow even though the opposite node needs no carry.
    for (int d : {1, 29, 30, 31, 32}) {
        auto odd = uniform(kHalf + 1, std::int16_t(3 - d));
        odd.mantissa[0] = -715827883;    // (2^31 - 3) * m == 1 mod 2^32
        odd.mantissa[1] = -odd.mantissa[0];
        checkPair<false>(std::array{top, odd}, __LINE__);
    }
    checkPair<false>(std::array{a, top, top}, __LINE__);
    checkPair<false>(std::array{tiny, top, tiny}, __LINE__);
    checkPair<false>(std::array{uniform(0, 0), uniform(0, 0)}, __LINE__);
    auto const huge = uniform(INT32_MAX, INT16_MAX);
    Block left, right;
    std::array<Block const*, 2> const x{&huge, &huge};
    constexpr std::array negative{kOne, kMinusOne};
    constexpr std::array positive{kOne, kOne};
    bool caught = false;
    try {
        fused_dg::optimized::pair<true>(left, right, x, negative.data(), positive.data());
    } catch (std::overflow_error const&) {
        caught = true;
    }
    require(caught, "paired exponent overflow", __LINE__);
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
        if constexpr (N == 2 || N == 3) {
            checkPair<true>(x, __LINE__);
            checkPair<false>(x, __LINE__);
        }
    }
}

}    // namespace

int main() {
    examples();
    pairedExamples();
    std::mt19937 rng(42);
    randomDots<2>(rng);
    randomDots<3>(rng);
    randomDots<4>(rng);
    std::puts(
        "Fused dot tests passed, including 1280 seeded mirrored pairs and 320 seeded projections");
}
