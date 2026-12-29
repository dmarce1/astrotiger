#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <optional>
#include <random>
#include <source_location>
#include <stdexcept>

#if defined(__AVX512F__)
#include <immintrin.h>
#endif

#include "fused.hpp"
#include "optimized.hpp"
#include "volume.hpp"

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
        out = uniform(-5, 17);
        fused_dg::optimized::projectRow<true>(out, x, w.data());
        require(out.exponent == ref.exponent && out.mantissa == ref.mantissa, "mirrored projection",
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
    left = right = uniform(-1, 123);
    fused_dg::optimized::pair<endpoints, N, true>(left, right, x, negative.data(), positive.data());
    require(left.exponent == a.exponent && left.mantissa == a.mantissa, "guarded negative", line);
    require(right.exponent == b.exponent && right.mantissa == b.mantissa, "guarded positive", line);
    left = right = uniform(-1, 123);
    fused_dg::optimized::pair<endpoints, N, false, true>(
        left, right, x, negative.data(), positive.data());
    require(left.exponent == a.exponent && left.mantissa == a.mantissa, "fixed negative", line);
    require(right.exponent == b.exponent && right.mantissa == b.mantissa, "fixed positive", line);
    if constexpr (!endpoints) {
        left = right = uniform(8, 10);
        fused_dg::optimized::pair<false, N, false, true, true>(
            left, right, x, negative.data(), positive.data());
        require(left.exponent == a.exponent && left.mantissa == a.mantissa, "deferred left", line);
        require(
            right.exponent == b.exponent && right.mantissa == b.mantissa, "deferred right", line);
    }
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
    caught = false;
    try {
        fused_dg::optimized::pair<true, 2, true>(left, right, x, negative.data(), positive.data());
    } catch (std::overflow_error const&) {
        caught = true;
    }
    require(caught, "guarded exponent overflow", __LINE__);
}

void mirroredExamples() {
    auto const a = uniform(INT32_MAX, 0);
    auto const b = uniform(-INT32_MAX, 0);
    auto const c = uniform(INT32_MAX - 1, -31);
    constexpr Weight w{INT32_MAX, -30};
    constexpr std::array weights{w, w, w, w};
    // The all-positive and all-negative sums approach the signed limit.
    // Exercise both matched pairs, either one alone and complete cancellation.
    check(std::array{a, a, a, a}, weights);
    check(std::array{b, b, b, b}, weights);
    check(std::array{a, a, b, b}, weights, uniform(0, 0));
    check(std::array{a, c, c, a}, weights);
    check(std::array{a, b, c, a}, weights);
    check(std::array{a, b, b, c}, weights);
    check(std::array{a, c, b, c}, std::array{w, Weight{-kHalf, 1}, w, Weight{kHalf, 1}});
}

template <bool derivative, bool odd>
void checkFixed(std::array<Block, 4> const& input, unsigned line) {
    using namespace fused_dg;
    constexpr auto c = optimized::weights<derivative, odd>;
    constexpr std::array w{
        Weight{odd ? -c[0].m : c[0].m, c[0].e}, Weight{odd ? -c[1].m : c[1].m, c[1].e}, c[1], c[0]};
    std::array<Block const*, 4> const x{&input[0], &input[1], &input[2], &input[3]};
    std::optional<Block> ref;
    try {
        ref = exact(x, w.data());
    } catch (std::overflow_error const&) {
    }
    auto const run = [&]<bool defer>() {
        auto out = uniform(7, 99);
        try {
            optimized::projectFixed<derivative, odd, defer>(out, x, w.data());
            require(ref && ref->exponent == out.exponent && ref->mantissa == out.mantissa,
                "fixed projection", line);
        } catch (std::overflow_error const&) {
            require(!ref, "unexpected fixed projection overflow", line);
        }
    };
    run.template operator()<false>();
    if constexpr (!derivative && !odd) {
        run.template operator()<true>();
    }
}

void fixedExamples(std::mt19937& rng) {
    auto const checkRows = [](std::array<Block, 4> const& x, unsigned line) {
        checkFixed<false, false>(x, line);
        checkFixed<false, true>(x, line);
        checkFixed<true, false>(x, line);
        checkFixed<true, true>(x, line);
    };
    for (int e : {INT16_MIN, 0, INT16_MAX}) {
        auto const a = uniform(INT32_MAX, std::int16_t(e));
        auto const b = uniform(-INT32_MAX, std::int16_t(e));
        checkRows({a, a, a, a}, __LINE__);
        checkRows({b, b, b, b}, __LINE__);
        checkRows({b, b, a, a}, __LINE__);
        checkRows({a, b, a, b}, __LINE__);
    }
    checkRows({}, __LINE__);
    // Exercise the residual just above an even tie and the correction to
    // a negative peak just below a carry. S and T are widened pair sums.
    auto const pairs = [](std::int64_t s, std::int64_t t) {
        return std::array{uniform(std::int32_t(s / 2), 0), uniform(std::int32_t(t / 2), 0),
            uniform(std::int32_t(t - t / 2), 0), uniform(std::int32_t(s - s / 2), 0)};
    };
    for (int sign : {-1, 1}) {
        checkRows(pairs(sign * 2863311532ll, sign * 715827883ll), __LINE__);
        checkRows(pairs(sign * 2863311527ll, sign * 715827884ll), __LINE__);
        checkRows(pairs(sign * 715827879ll, -sign * 1431655764ll), __LINE__);
        checkRows(pairs(sign * 715827884ll, -sign * 1431655765ll), __LINE__);
        checkRows(pairs(sign, 0), __LINE__);
    }
    for (int trial = 0; trial < 320; ++trial) {
        std::array<Block, 4> x{};
        for (auto& b : x) {
            b.exponent = -30;
            for (auto& m : b.mantissa) {
                auto const v = std::int32_t(rng() & INT32_MAX);
                m = rng() & 1 ? v : -v;
            }
        }
        if (trial % 4 == 0) {
            x[trial / 4 % 4].exponent -= trial % 8 ? 1 : 42;
        } else if (trial % 4 != 1) {
            // Odd analysis uses shifts 25 and 26 for these differences.
            x[2] = x[1];
            x[3] = x[0];
            x[0].mantissa[19] = kHalf;
            x[3].mantissa[19] = kHalf + (1 << (trial % 4 == 2 ? 27 : 28));
        }
        checkRows(x, __LINE__);
    }
}

void fluxRows(std::mt19937& rng) {
    using namespace fused_dg;
    auto const& w = rows<Policy::specialized, Matrices::analysis>;
    auto const checkFlux = [&](std::array<Block, 4> const& input) {
        std::array<Block const*, 4> const x{&input[0], &input[1], &input[2], &input[3]};
        std::array<Block, 2> out{uniform(17, 22), uniform(13, -24)};
        optimized::projectFlux(out[0], out[1], x, w[0].data(), w[1].data());
        for (int i = 0; i < 2; ++i) {
            auto const ref = exact(x, w[i].data());
            require(out[i].exponent == ref.exponent && out[i].mantissa == ref.mantissa,
                "joint flux projection", __LINE__);
        }
    };
    auto const top = uniform(INT32_MAX, 0);
    auto const zero = uniform(0, 0);
    checkFlux({top, top, top, top});
    checkFlux({top, top, zero, zero});
    checkFlux({zero, zero, top, top});
    checkFlux({});
    for (int trial = 0; trial < 320; ++trial) {
        std::array<Block, 4> input;
        for (auto& b : input) {
            b.exponent = trial % 8 ? -30 : INT16_MIN;
            for (auto& m : b.mantissa) {
                m = std::int32_t(rng() & INT32_MAX);
            }
        }
        if (trial % 4 == 1) {
            input[trial / 4 % 4].exponent -= trial % 8 == 1 ? 1 : 40;
        } else if (trial % 4 == 2) {
            input[2] = input[1];
            input[3] = input[0];
        }
        checkFlux(input);
    }
}

template <int D>
void streamExamples(std::mt19937& rng) {
    using namespace fused_dg;
    Stream<D> scratch;
    for (int trial = 0; trial < 32; ++trial) {
        std::array<Block, modes<D>> input{};
        for (auto& x : input) {
            if (trial % 4 == 3) {
                break;    // Follow a nonzero field with a canonical zero field.
            }
            x.exponent = std::int16_t(-30 - int(rng() % (trial % 2 ? 50 : 3)));
            for (auto& m : x.mantissa) {
                auto const v = std::int32_t(rng() & INT32_MAX);
                m = rng() & 1 ? v : -v;
            }
            x.mantissa[trial] = kHalf;
        }
        auto const ref = volume<Policy::exact, D>(input);
        scratch.apply(input.data(), input.data());
        for (int i = 0; i < outputs<D>; ++i) {
            require(input[i].exponent == ref[i].exponent && input[i].mantissa == ref[i].mantissa,
                "streamed volume with overlapping input and output", __LINE__);
        }
    }
}

void checkSquare(Block input) {
    auto const run = [](auto flux, Block& x) {
        try {
            flux(x);
            return 0;
        } catch (std::underflow_error const&) {
            return -1;
        } catch (std::overflow_error const&) {
            return 1;
        }
    };
    auto ref = input;
    int const expected = run(fused_dg::optimized::genericFlux, ref);
    int const got = run(fused_dg::optimized::squareHalf, input);
    require(got == expected, "square exception", __LINE__);
    if (!got) {
        require(input.exponent == ref.exponent && input.mantissa == ref.mantissa,
            "square rounding or exponent", __LINE__);
    }
}

void squareExamples(std::mt19937& rng) {
    checkSquare(uniform(0, 0));
    for (int e : {INT16_MIN, -16416, -16415, -16400, -16399, -15, 0, 16368, 16369, INT16_MAX}) {
        for (int m : {1, kHalf - 1, kHalf, 1518500249, 1518500250, INT32_MAX}) {
            auto x = uniform(0, std::int16_t(e));
            x.mantissa[31] = -m;
            x.mantissa[7] = m / 3;
            checkSquare(x);
        }
    }
    // This square is a half tie at shift 31. Both signs must round down.
    auto tie = uniform(46341 * 32768, -30);
    tie.mantissa[0] = -tie.mantissa[0];
    checkSquare(tie);
    fused_dg::optimized::squareHalf(tie);
    require(tie.exponent == -30 && tie.mantissa[0] == (46341ll * 46341) / 2, "square tie to even",
        __LINE__);
    for (int trial = 0; trial < 512; ++trial) {
        auto x = uniform(0, std::int16_t(int(rng() % 101) - 50));
        int const bound = trial % 2 ? 1518500249 : INT32_MAX;
        for (auto& m : x.mantissa) {
            auto const v = std::int32_t(rng() % bound);
            m = rng() & 1 ? v : -v;
        }
        x.mantissa[trial % 32] = -bound;
        checkSquare(x);
    }
}

#if defined(__AVX512F__)
template <int s>
void deferredBoundaries() {
    using namespace fused_dg;
    constexpr auto upper = std::int64_t(0xffffffffu) << (s - 1);
    // At s = 32 the upper threshold would require a shift of 33,
    // outside the writer's bias headroom. Test that threshold on the
    // predicate itself, then exercise the writer up to the actual maximum
    // ceil((2^31 - 1) * (1431655765 / 2 + 2 * 1789569707)).
    constexpr auto maxHigh = INT64_MAX - (std::int64_t(3) << 30) + 1;
    for (auto const boundary : {upper / 2, upper}) {
        for (int delta : {-1, 0, 1}) {
            auto const raw = boundary + delta;
            require(optimized::matchesShift<s, true>(_mm512_set1_epi64(raw)) ==
                    (raw > upper / 2 && raw < upper),
                "conservative shift threshold", __LINE__);
            auto const magnitude = raw > maxHigh ? maxHigh - 1 + delta : raw;
            for (int sign : {-1, 1}) {
                for (int r : {0, 1, 2, 3}) {
                    auto const h = sign * magnitude;
                    optimized::Groups sum{};
                    sum[3].high = _mm512_set1_epi64(h);
                    sum[3].low = _mm512_set1_epi64(std::int64_t(r) << 30);
                    Block out;
                    require(
                        optimized::finish<false, false, s, optimized::Peak::deferred>(out, sum, 0),
                        "deferred finish", __LINE__);
                    auto const peak = magnitude - (sign < 0 && r != 0);
                    int const shift = rightShift(peak);
                    auto const q = h >> shift;
                    auto const half = std::int64_t(1) << (shift - 1);
                    auto const rem = h & (2 * half - 1);
                    auto const rounded = q + (rem > half || (rem == half && (r || (q & 1))));
                    require(out.exponent == shift && out.mantissa[31] == rounded,
                        "deferred shift at signed threshold", __LINE__);
                }
            }
        }
    }
}

template <int s>
void shiftBoundaries() {
    constexpr auto upper = std::int64_t(0xffffffffu) << (s - 1);
    for (auto const peak : {upper / 2 - 1, upper / 2, upper - 1, upper}) {
        auto const peaks = _mm512_set_epi64(peak, 0, 0, 0, 0, 0, 0, 0);
        require(fused_dg::optimized::matchesShift<s>(peaks) == (fused_dg::rightShift(peak) == s),
            "predicted shift boundary", __LINE__);
    }
}
#endif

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
    mirroredExamples();
    squareExamples(rng);
    fixedExamples(rng);
    fluxRows(rng);
    streamExamples<2>(rng);
    streamExamples<3>(rng);
#if defined(__AVX512F__)
    deferredBoundaries<29>();
    deferredBoundaries<32>();
    shiftBoundaries<25>();
    shiftBoundaries<26>();
    shiftBoundaries<29>();
    shiftBoundaries<30>();
    shiftBoundaries<32>();
#endif
    std::puts("Fused, guarded, specialized and streamed DG tests passed, including "
              "320 joint projections and 64 overlapping volume checks");
}
