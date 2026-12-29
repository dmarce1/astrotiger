// Exact coefficients for operator construction. No fractions on the mesh.
#pragma once

#include <bit>
#include <compare>
#include <concepts>
#include <cstdint>
#include <limits>
#include <stdexcept>

class Rational {
public:
    using Integer = std::int64_t;

private:
    // Every product of two components, and the sum of two cross products
    // with positive denominators, fits in a signed double-width integer.
    using Wide = __int128_t;
    Integer num_ = 0;
    Integer den_ = 1;

    static constexpr Rational reduce(Wide n, Wide d) {
        if (!d)
            throw std::domain_error("Zero rational denominator");
        if (!n)
            return {};
        if (d < 0) {
            d = -d;
            n = -n;
        }
        Wide a = n < 0 ? -n : n;
        Wide b = d;
        while (b) {
            Wide const r = a % b;
            a = b;
            b = r;
        }
        n /= a;
        d /= a;
        using Limits = std::numeric_limits<Integer>;
        if (n < Limits::min() || n > Limits::max() || d > Limits::max())
            throw std::overflow_error("Reduced rational exceeds integer range");
        Rational result;
        result.num_ = Integer(n);
        result.den_ = Integer(d);
        return result;
    }

public:
    constexpr Rational() = default;
    // Keep extended integer inputs narrower than the working type, even
    // when the compiler includes __int128 in std::integral.
    template <std::integral N>
        requires (sizeof(N) <= sizeof(Integer))
    constexpr Rational(N n) : Rational(reduce(n, 1)) {}
    template <std::integral N, std::integral D>
        requires (sizeof(N) <= sizeof(Integer) && sizeof(D) <= sizeof(Integer))
    constexpr Rational(N n, D d) : Rational(reduce(n, d)) {}
    constexpr Integer numerator() const { return num_; }
    constexpr Integer denominator() const { return den_; }

    constexpr explicit operator double() const {
        constexpr int bits = std::numeric_limits<double>::digits;
        constexpr Integer exact = Integer(1) << bits;
        if (den_ == 1 || (den_ <= exact && num_ >= -exact && num_ <= exact))
            return double(num_) / double(den_);

        // Round the ratio, not the two operands. Scale the magnitude to a
        // 53-bit quotient. Even the shifted numerator needs at most 116 bits.
        Wide n = num_ < 0 ? -Wide(num_) : num_;
        Wide d = den_;
        int shift = bits - 1 + int(std::bit_width(std::uint64_t(d))) -
            int(std::bit_width(std::uint64_t(n)));
        if (shift >= 0)
            n <<= shift;
        else
            d <<= -shift;
        if (n < (d << (bits - 1))) {
            n <<= 1;
            ++shift;
        }
        Wide q = n / d;
        Wide const twiceRemainder = 2 * (n % d);
        if (twiceRemainder > d || (twiceRemainder == d && (q & 1)))
            ++q;
        double const value = double(num_ < 0 ? -q : q);
        return shift >= 0 ? value / double(Wide(1) << shift) : value * double(Wide(1) << -shift);
    }
    constexpr explicit operator long double() const {
        return static_cast<long double>(num_) / den_;
    }

    friend constexpr bool operator==(Rational, Rational) = default;
    friend constexpr auto operator<=>(Rational a, Rational b) {
        return Wide(a.num_) * b.den_ <=> Wide(b.num_) * a.den_;
    }
    constexpr Rational operator-() const {
        return reduce(-Wide(num_), den_);
    }
    friend constexpr Rational operator+(Rational a, Rational b) {
        return reduce(Wide(a.num_) * b.den_ + Wide(b.num_) * a.den_, Wide(a.den_) * b.den_);
    }
    friend constexpr Rational operator-(Rational a, Rational b) {
        return reduce(Wide(a.num_) * b.den_ - Wide(b.num_) * a.den_, Wide(a.den_) * b.den_);
    }
    friend constexpr Rational operator*(Rational a, Rational b) {
        return reduce(Wide(a.num_) * b.num_, Wide(a.den_) * b.den_);
    }
    friend constexpr Rational operator/(Rational a, Rational b) {
        return reduce(Wide(a.num_) * b.den_, Wide(a.den_) * b.num_);
    }
    constexpr Rational &operator+=(Rational b) { return *this = *this + b; }
    constexpr Rational &operator-=(Rational b) { return *this = *this - b; }
    constexpr Rational &operator*=(Rational b) { return *this = *this * b; }
    constexpr Rational &operator/=(Rational b) { return *this = *this / b; }
};
