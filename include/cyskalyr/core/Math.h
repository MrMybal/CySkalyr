// CySkalyr - Math.h
// Deterministic elementary functions: sqrt, sin, cos, tan, asin, acos, atan, atan2, exp, log, pow.
//
//   constexpr f32 s = cyskalyr::sin(0.5f);             // usable in constant expressions
//   const SinCos<f32> sc = cyskalyr::sinCos(angle);    // one argument reduction for both
//
// Ordered comparisons are written with > and >= only (see Scalar.h: MSVC's constant evaluator
// mishandles < and <= on NaN).
//
// Why not <cmath>: the C library's transcendental functions differ between platforms and
// compilers (and are not constexpr in C++20). Every function below is built only from IEEE-exact
// operations (+ - * / and comparisons) applied in a fixed order, so:
//   - the result is the same bit pattern on every compiler, OS and CPU, at compile time and at
//     run time (strict IEEE evaluation is required: no fast-math, no FMA contraction);
//   - a NaN result is a NaN on every platform, but its sign and payload are unspecified.
//
// Accuracy (measured, see docs/Validation.md):
//   - sqrt is correctly rounded (it is the hardware square root at run time and an exact integer
//     algorithm at compile time);
//   - f32 functions are computed in f64 and rounded once: error <= 0.5 ulp + 2^-20 ulp;
//   - f64 functions use compensated ("double-double") intermediate steps: error below 1 ulp.
//
// Calling convention: write cyskalyr::sin(x), or `using cyskalyr::sin;`. After a global
// `using namespace cyskalyr;` an unqualified sin(x) on a built-in type is ambiguous with <cmath>'s
// ::sin and does not compile. That is deliberate: these functions are not templates, so the
// compiler can never silently pick the C library's non-deterministic version instead.
//
// Special values follow IEEE-754 / C Annex F (signed zeros, infinities, NaN, pow corner cases).
// Angles are in radians.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include "cyskalyr/core/Config.h"
#include "cyskalyr/core/Scalar.h"
#include "cyskalyr/core/detail/DoubleDouble.h"
#include "cyskalyr/core/detail/FloatBits.h"
#include "cyskalyr/core/detail/MathTables.h"

#include <bit>
#include <cmath>
#include <limits>
#include <type_traits>

namespace cyskalyr {

/// Sine and cosine of the same angle.
template <Real T> struct SinCos {
    T sin;
    T cos;
};

namespace detail {

inline constexpr f64 kNaN64 = std::numeric_limits<f64>::quiet_NaN();
inline constexpr f64 kInf64 = std::numeric_limits<f64>::infinity();
inline constexpr f32 kNaN32 = std::numeric_limits<f32>::quiet_NaN();
inline constexpr f32 kInf32 = std::numeric_limits<f32>::infinity();

// ---------------------------------------------------------------------------------------------------
// Square root: correctly rounded, by digit recurrence on the mantissa (compile-time path).
// ---------------------------------------------------------------------------------------------------
[[nodiscard]] constexpr f64 sqrtExact(f64 x) noexcept {
    using Bits = FloatBits<f64>;
    if (x != x) {
        return kNaN64;
    }
    if (x == 0.0) {
        return x; // keeps the sign of zero
    }
    if (0.0 > x) {
        return kNaN64;
    }
    if (x == kInf64) {
        return x;
    }
    const u64 bits = toBits(x);
    int exponent = static_cast<int>(bits >> 52);
    u64 mantissa = bits & Bits::kMantissaMask;
    if (exponent == 0) { // subnormal: normalise
        const int shift = std::countl_zero(mantissa) - 11;
        mantissa <<= shift;
        exponent = 1 - shift;
    } else {
        mantissa |= Bits::kImplicitBit;
    }
    exponent -= 1023; // x == mantissa * 2^(exponent - 52), mantissa in [2^52, 2^53)
    if ((exponent & 1) != 0) {
        mantissa <<= 1;
        exponent -= 1;
    }
    // Integer square root of mantissa * 2^54 (108 bits), two bits per step: 54 result bits.
    u64 root = 0;
    u64 remainder = 0;
    for (int pair = 53; pair >= 0; --pair) {
        const u64 next = pair >= 27 ? (mantissa >> (2 * (pair - 27))) & 3u : 0u;
        remainder = (remainder << 2) | next;
        const u64 trial = (root << 2) | 1u;
        root <<= 1;
        if (remainder >= trial) {
            remainder -= trial;
            root |= 1u;
        }
    }
    // root has 54 bits: 53 result bits and one rounding bit; `remainder != 0` is the sticky bit.
    u64 result = root >> 1;
    if ((root & 1u) != 0 && (remainder != 0 || (result & 1u) != 0)) {
        ++result;
    }
    int resultExponent = exponent / 2 + 1023;
    if (result == (Bits::kImplicitBit << 1)) {
        result >>= 1;
        ++resultExponent;
    }
    return fromBits<f64>((static_cast<u64>(resultExponent) << 52) | (result & Bits::kMantissaMask));
}

// ---------------------------------------------------------------------------------------------------
// Polynomials
// ---------------------------------------------------------------------------------------------------
/// c[0] + c[1] z + ... + c[count-1] z^(count-1), by Horner's rule (the order of operations is part
/// of the specified result).
[[nodiscard]] CY_FORCEINLINE constexpr f64 horner(const f64* coefficients, int count, f64 z) noexcept {
    f64 result = coefficients[count - 1];
    for (int i = count - 2; i >= 0; --i) {
        result = coefficients[i] + z * result;
    }
    return result;
}

// ---------------------------------------------------------------------------------------------------
// Argument reduction: x = quadrant * pi/2 + (hi + lo), |hi + lo| <= pi/4 (+ a rounding margin)
// ---------------------------------------------------------------------------------------------------
struct Reduced {
    f64 hi = 0.0;
    f64 lo = 0.0;
    int quadrant = 0; ///< 0..3
};

struct U128 {
    u64 hi = 0;
    u64 lo = 0;
};

[[nodiscard]] constexpr U128 mul64(u64 a, u64 b) noexcept {
    const u64 a0 = a & 0xFFFFFFFFull;
    const u64 a1 = a >> 32;
    const u64 b0 = b & 0xFFFFFFFFull;
    const u64 b1 = b >> 32;
    const u64 p00 = a0 * b0;
    const u64 p01 = a0 * b1;
    const u64 p10 = a1 * b0;
    const u64 p11 = a1 * b1;
    const u64 middle = (p00 >> 32) + (p01 & 0xFFFFFFFFull) + (p10 & 0xFFFFFFFFull);
    return {p11 + (p01 >> 32) + (p10 >> 32) + (middle >> 32), (p00 & 0xFFFFFFFFull) | (middle << 32)};
}

/// 64 bits of the binary expansion of 2/pi starting at the 0-based fractional bit `position`
/// (bit 0 weighs 2^-1). Negative positions address the integer part, which is zero.
[[nodiscard]] constexpr u64 twoOverPiBitsAt(int position) noexcept {
    const int wordIndex = position >= 0 ? position / 64 : -((63 - position) / 64);
    const int shift = position - wordIndex * 64;
    const auto word = [](int index) constexpr noexcept -> u64 {
        return (index < 0 || index >= static_cast<int>(tables::kTwoOverPiWordCount)) ? 0u
                                                                                     : tables::kTwoOverPiBits[index];
    };
    const u64 first = word(wordIndex);
    return shift == 0 ? first : (first << shift) | (word(wordIndex + 1) >> (64 - shift));
}

/// Payne-Hanek reduction for large arguments (ax finite, ax >= 2^20): multiplies the mantissa by
/// the 192 bits of 2/pi that matter for this exponent, in integer arithmetic.
[[nodiscard]] constexpr Reduced reduceLarge(f64 ax) noexcept {
    using Bits = FloatBits<f64>;
    const u64 bits = toBits(ax);
    const int exponent = static_cast<int>(bits >> 52) - 1075; // ax == mantissa * 2^exponent
    const u64 mantissa = (bits & Bits::kMantissaMask) | Bits::kImplicitBit;
    // Bits of 2/pi weighing 2^(2 - exponent) or more only add multiples of 4 to x * 2/pi.
    const int position = exponent - 2;
    const u64 w0 = twoOverPiBitsAt(position);
    const u64 w1 = twoOverPiBitsAt(position + 64);
    const u64 w2 = twoOverPiBitsAt(position + 128);
    // Low 192 bits of mantissa * (w0:w1:w2): x * 2/pi modulo 4, with 190 fractional bits.
    const U128 m2 = mul64(mantissa, w2);
    const U128 m1 = mul64(mantissa, w1);
    const u64 p2 = m2.lo;
    const u64 p1 = m1.lo + m2.hi;
    const u64 carry = p1 < m1.lo ? 1u : 0u;
    const u64 p0 = mantissa * w0 + m1.hi + carry;
    int quadrant = static_cast<int>(p0 >> 62);
    u64 f[3] = {(p0 << 2) | (p1 >> 62), (p1 << 2) | (p2 >> 62), p2 << 2};
    const bool negative = (f[0] >> 63) != 0; // fraction >= 1/2: round the quotient up
    if (negative) {
        ++quadrant;
        f[2] = ~f[2] + 1u;
        f[1] = ~f[1] + (f[2] == 0 ? 1u : 0u);
        f[0] = ~f[0] + ((f[2] == 0 && f[1] == 0) ? 1u : 0u);
    }
    int leadingZeros = 0;
    if (f[0] != 0) {
        leadingZeros = std::countl_zero(f[0]);
    } else if (f[1] != 0) {
        leadingZeros = 64 + std::countl_zero(f[1]);
    } else if (f[2] != 0) {
        leadingZeros = 128 + std::countl_zero(f[2]);
    } else {
        return {0.0, 0.0, quadrant & 3};
    }
    const int wordShift = leadingZeros / 64;
    const int bitShift = leadingZeros % 64;
    const auto wordAt = [&f](int index) constexpr noexcept -> u64 { return index < 3 ? f[index] : 0u; };
    const auto shifted = [&](int index) constexpr noexcept -> u64 {
        return bitShift == 0 ? wordAt(index) : (wordAt(index) << bitShift) | (wordAt(index + 1) >> (64 - bitShift));
    };
    const u64 n0 = shifted(wordShift);
    const u64 n1 = shifted(wordShift + 1);
    // The fraction is (n0:n1) * 2^-(128 + leadingZeros): split it into two 53-bit pieces.
    const f64 fractionHi = static_cast<f64>(n0 >> 11) * pow2(-53 - leadingZeros);
    const f64 fractionLo = static_cast<f64>(((n0 & 0x7FFull) << 42) | (n1 >> 22)) * pow2(-106 - leadingZeros);
    const DoubleDouble fraction = quickTwoSum(fractionHi, fractionLo);
    const DoubleDouble r = ddMul(fraction, DoubleDouble{tables::kPio2Hi, tables::kPio2Lo});
    return negative ? Reduced{-r.hi, -r.lo, quadrant & 3} : Reduced{r.hi, r.lo, quadrant & 3};
}

/// Cody-Waite reduction for pi/4 < ax <= 2^20: the multiples of the first three pieces of pi/2
/// are exact, the remainder is returned as a double-double.
[[nodiscard]] constexpr Reduced reduceMedium(f64 ax) noexcept {
    const f64 kd = static_cast<f64>(static_cast<i32>(ax * tables::kTwoOverPiF64 + 0.5));
    const f64 a = ax - kd * tables::kPio2_1;
    const DoubleDouble s1 = twoSum(a, -(kd * tables::kPio2_2));
    const DoubleDouble s2 = twoSum(s1.hi, -(kd * tables::kPio2_3));
    const DoubleDouble r = twoSum(s2.hi, (s1.lo + s2.lo) - kd * tables::kPio2_4);
    return {r.hi, r.lo, static_cast<int>(static_cast<i32>(kd) & 3)};
}

inline constexpr f64 kMediumReductionLimit = 0x1.0p20;

[[nodiscard]] constexpr Reduced reduce(f64 ax) noexcept {
    return kMediumReductionLimit >= ax ? reduceMedium(ax) : reduceLarge(ax);
}

// ---------------------------------------------------------------------------------------------------
// f64 kernels on [-pi/4, pi/4], argument r + lo
// ---------------------------------------------------------------------------------------------------
/// sin(r + lo) - r: the small part of the sine.
[[nodiscard]] CY_FORCEINLINE constexpr f64 sinTail(f64 r, f64 lo) noexcept {
    const f64 z = r * r;
    const f64 v = z * r;
    const f64 p = horner(tables::kSinCoefficients + 1, 7, z);
    return (v * tables::kSinCoefficients[0] + (lo - 0.5 * z * lo)) + v * z * p;
}

[[nodiscard]] CY_FORCEINLINE constexpr f64 sinKernel(f64 r, f64 lo) noexcept {
    return r + sinTail(r, lo);
}

/// cos(r + lo) as an unevaluated sum hi + lo (hi = 1 - r^2/2).
[[nodiscard]] CY_FORCEINLINE constexpr DoubleDouble cosParts(f64 r, f64 lo) noexcept {
    const f64 z = r * r;
    const f64 halfZ = 0.5 * z;
    const f64 w = 1.0 - halfZ;
    const f64 p = z * z * horner(tables::kCosCoefficients, 8, z);
    return {w, ((1.0 - w) - halfZ) + (p - r * lo)};
}

struct SinCosParts {
    DoubleDouble sin;
    DoubleDouble cos;
};

/// sin(r + lo) and cos(r + lo) as double-doubles accurate to a few hundredths of an ulp: r^2 is
/// formed exactly (Dekker product) and the leading correction of the sine, -r^3/6, is evaluated
/// in double-double. Used by tan(), whose division would otherwise amplify the quarter-ulp errors
/// of the plain kernels.
[[nodiscard]] CY_FORCEINLINE constexpr SinCosParts sinCosPartsExact(f64 r, f64 lo) noexcept {
    const DoubleDouble square = twoProd(r, r);
    const f64 z = square.hi;
    // sin = r + (-r^3/6) + (lo - z lo / 2) + r^5 * P(z)
    const DoubleDouble cubeOverSix =
        ddMul(ddMul(square, r), DoubleDouble{tables::kMinusSixthHi, tables::kMinusSixthLo});
    const f64 sinTailLow = (lo - 0.5 * z * lo) + (z * r) * z * horner(tables::kSinCoefficients + 1, 7, z);
    const DoubleDouble sinHead = twoSum(r, cubeOverSix.hi);
    // cos = (1 - z/2) + z^2 * Q(z) - r lo
    const f64 halfZ = 0.5 * z;
    const f64 w = 1.0 - halfZ;
    const f64 cosPolynomial = z * z * horner(tables::kCosCoefficients, 8, z);
    const f64 cosLo = ((1.0 - w) - halfZ) + ((cosPolynomial - r * lo) - 0.5 * square.lo);
    return {quickTwoSum(sinHead.hi, sinHead.lo + (cubeOverSix.lo + sinTailLow)), quickTwoSum(w, cosLo)};
}

[[nodiscard]] CY_FORCEINLINE constexpr f64 cosKernel(f64 r, f64 lo) noexcept {
    const DoubleDouble c = cosParts(r, lo);
    return c.hi + c.lo;
}

// ---------------------------------------------------------------------------------------------------
// f32 kernels, evaluated in f64 (the single final rounding to f32 gives the 0.5 ulp accuracy)
// ---------------------------------------------------------------------------------------------------
struct ReducedFast {
    f64 r = 0.0;
    int quadrant = 0;
};

[[nodiscard]] constexpr ReducedFast reduceFast(f64 ax) noexcept {
    if (kMediumReductionLimit >= ax) {
        const f64 kd = static_cast<f64>(static_cast<i32>(ax * tables::kTwoOverPiF64 + 0.5));
        const f64 r = ((ax - kd * tables::kPio2_1) - kd * tables::kPio2_2) - kd * tables::kPio2_3;
        return {r, static_cast<int>(static_cast<i32>(kd) & 3)};
    }
    const Reduced large = reduceLarge(ax);
    return {large.hi + large.lo, large.quadrant};
}

[[nodiscard]] CY_FORCEINLINE constexpr f64 sinKernelFast(f64 r) noexcept {
    const f64 z = r * r;
    return r + r * z * horner(tables::kSinCoefficients, 6, z); // through r^13
}

[[nodiscard]] CY_FORCEINLINE constexpr f64 cosKernelFast(f64 r) noexcept {
    const f64 z = r * r;
    return 1.0 + z * (-0.5 + z * horner(tables::kCosCoefficients, 6, z)); // through r^14
}

// ---------------------------------------------------------------------------------------------------
// Exponential and logarithm (f64)
// ---------------------------------------------------------------------------------------------------
/// y * 2^k for y in [0.5, 2) and k in [-1075, 1024], with a single rounding when the result is
/// subnormal.
[[nodiscard]] constexpr f64 scaleByPow2(f64 y, int k) noexcept {
    if (k > 1023) {
        return (y * pow2(1023)) * pow2(k - 1023);
    }
    if (k < -1022) {
        return (y * pow2(k + 53)) * pow2(-53);
    }
    return y * pow2(k);
}

/// exp(x + xLo) for -745.14 <= x <= 709.79 and |xLo| far below one ulp of x.
[[nodiscard]] constexpr f64 expCore(f64 x, f64 xLo) noexcept {
    const f64 scaled = x * tables::kInvLn2F64;
    const int k = static_cast<int>(0.0 > scaled ? scaled - 0.5 : scaled + 0.5);
    const f64 kd = static_cast<f64>(k);
    const f64 hi = x - kd * tables::kLn2Hi; // exact
    const f64 lo = kd * tables::kLn2Lo - xLo;
    const f64 r = hi - lo;
    const f64 c = (hi - r) - lo; // rounding error of r
    const f64 p = r * r * horner(tables::kExpCoefficients, 12, r);
    const DoubleDouble s = twoSum(1.0, r);
    return scaleByPow2(s.hi + (s.lo + (p + c)), k);
}

inline constexpr f64 kExpOverflow = 0x1.62e42fefa39efp+9; ///< log(DBL_MAX) rounded down.
inline constexpr f64 kExpUnderflow = -745.14;             ///< exp() rounds to +0 below this.

struct LogParts {
    f64 f = 0.0; ///< mantissa in (sqrt(1/2), sqrt(2)] minus 1 (exact)
    int k = 0;   ///< x == (1 + f) * 2^k
};

/// Decomposes a positive finite x (subnormals included).
[[nodiscard]] constexpr LogParts logDecompose(f64 x) noexcept {
    using Bits = FloatBits<f64>;
    int k = 0;
    u64 bits = toBits(x);
    if ((bits >> 52) == 0) {
        bits = toBits(x * 0x1.0p54);
        k = -54;
    }
    k += static_cast<int>(bits >> 52) - 1023;
    const u64 mantissa = bits & Bits::kMantissaMask;
    f64 m = fromBits<f64>((1023ull << 52) | mantissa); // [1, 2)
    if (mantissa > 0x6A09E667F3BCDull) {               // m > sqrt(2)
        m *= 0.5;
        ++k;
    }
    return {m - 1.0, k};
}

[[nodiscard]] constexpr f64 logPositive(f64 x) noexcept {
    const LogParts parts = logDecompose(x);
    const f64 f = parts.f;
    const f64 kd = static_cast<f64>(parts.k);
    const f64 s = f / (2.0 + f);
    const f64 z = s * s;
    const f64 r = z * horner(tables::kLogCoefficients, 13, z);
    const f64 halfSquare = 0.5 * f * f;
    return kd * tables::kLn2Hi - ((halfSquare - (s * (halfSquare + r) + kd * tables::kLn2Lo)) - f);
}

/// log(x) as a double-double (relative error about 2^-65), for x positive and finite.
[[nodiscard]] constexpr DoubleDouble logPositiveDD(f64 x) noexcept {
    const LogParts parts = logDecompose(x);
    const f64 kd = static_cast<f64>(parts.k);
    // s = f / (2 + f) and z = s^2 in double-double.
    const DoubleDouble s = ddDiv(DoubleDouble{parts.f, 0.0}, twoSum(2.0, parts.f));
    const DoubleDouble zExact = twoProd(s.hi, s.hi);
    const DoubleDouble z = quickTwoSum(zExact.hi, zExact.lo + 2.0 * s.hi * s.lo);
    // log(1 + f) = s * (2 + (2/3) z + tail), tail = (2/5) z^2 + (2/7) z^3 + ...
    const f64 tail = z.hi * z.hi * horner(tables::kLogCoefficients + 1, 12, z.hi);
    const DoubleDouble third = ddMul(z, DoubleDouble{tables::kTwoThirdsHi, tables::kTwoThirdsLo});
    const DoubleDouble head = twoSum(2.0, third.hi);
    const DoubleDouble u = quickTwoSum(head.hi, head.lo + (third.lo + tail));
    const DoubleDouble logM = ddMul(s, u);
    // + k * ln 2 (k * kLn2Hi is exact).
    const DoubleDouble kLow = twoProd(kd, tables::kLn2Lo);
    const DoubleDouble a = twoSum(kd * tables::kLn2Hi, logM.hi);
    const DoubleDouble b = twoSum(a.hi, kLow.hi);
    return quickTwoSum(b.hi, (a.lo + b.lo) + (logM.lo + kLow.lo + kd * tables::kLn2Lo2));
}

// ---------------------------------------------------------------------------------------------------
// Inverse tangent
// ---------------------------------------------------------------------------------------------------
/// atan(y / x) for 0 <= y <= x, x > 0, as a double-double. The quotient is split around the
/// nearest multiple of 1/8: atan(y/x) = atan(c) + atan((y - c x) / (x + c y)).
[[nodiscard]] constexpr DoubleDouble atanFirstOctant(DoubleDouble y, DoubleDouble x) noexcept {
    const int index = static_cast<int>((y.hi / x.hi) * 8.0 + 0.5);
    DoubleDouble t;
    if (index == 0) {
        t = ddDiv(y, x);
    } else {
        const f64 c = 0.125 * static_cast<f64>(index);
        t = ddDiv(ddSub(y, ddMul(x, c)), ddAdd(x, ddMul(y, c)));
    }
    const f64 z = t.hi * t.hi;
    const f64 polynomial = t.hi * z * horner(tables::kAtanCoefficients, 8, z);
    const DoubleDouble sum = twoSum(tables::kAtanTableHi[index], t.hi);
    return quickTwoSum(sum.hi, sum.lo + (tables::kAtanTableLo[index] + t.lo + polynomial));
}

/// Same quantity in plain f64 (relative error about 2^-44): enough for the f32 functions.
[[nodiscard]] constexpr f64 atanFirstOctantFast(f64 y, f64 x) noexcept {
    const f64 q = y / x;
    const int index = static_cast<int>(q * 8.0 + 0.5);
    f64 t = q;
    if (index != 0) {
        const f64 c = 0.125 * static_cast<f64>(index);
        t = (y - c * x) / (x + c * y);
    }
    const f64 z = t * t;
    return tables::kAtanTableHi[index] + (t + t * z * horner(tables::kAtanCoefficients, 4, z));
}

inline constexpr DoubleDouble kPio2DD{tables::kPio2Hi, tables::kPio2Lo};
inline constexpr DoubleDouble kPiDD{tables::kPiHi, tables::kPiLo};

/// sqrt((1 - ax)(1 + ax)) as a double-double, for 0 <= ax < 1.
[[nodiscard]] constexpr DoubleDouble sqrtOneMinusSquare(f64 ax, f64 root) noexcept {
    const DoubleDouble w = ddMul(twoSum(1.0, -ax), twoSum(1.0, ax));
    const DoubleDouble square = twoProd(root, root);
    return quickTwoSum(root, (((w.hi - square.hi) - square.lo) + w.lo) / (2.0 * root));
}

template <Real T> [[nodiscard]] constexpr bool isIntegerValue(T value) noexcept {
    return isFinite(value) && trunc(value) == value;
}

template <Real T> [[nodiscard]] constexpr bool isOddInteger(T value) noexcept {
    if (!isIntegerValue(value) || !(FloatBits<T>::kIntegerThreshold * T(2) > abs(value))) {
        return false; // not an integer, or so large that it is even
    }
    const T half = value * T(0.5);
    return trunc(half) != half;
}

} // namespace detail

// ===================================================================================================
// Square root
// ===================================================================================================
/// Correctly rounded square root. NaN for negative arguments, sqrt(-0) == -0.
[[nodiscard]] constexpr f64 sqrt(f64 x) noexcept {
    if (std::is_constant_evaluated()) {
        return detail::sqrtExact(x);
    }
    return std::sqrt(x);
}

[[nodiscard]] constexpr f32 sqrt(f32 x) noexcept {
    if (std::is_constant_evaluated()) {
        // Rounding the f64 square root to f32 is still a correct rounding (53 >= 2 * 24 + 2).
        return static_cast<f32>(detail::sqrtExact(static_cast<f64>(x)));
    }
    return std::sqrt(x);
}

/// 1 / sqrt(x): two correctly rounded operations (never the approximate rsqrt instructions, whose
/// results depend on the CPU vendor).
template <Real T> [[nodiscard]] constexpr T rsqrt(T x) noexcept {
    return T(1) / sqrt(x);
}

// ===================================================================================================
// Trigonometry (f64)
// ===================================================================================================
[[nodiscard]] constexpr f64 sin(f64 x) noexcept {
    if (!isFinite(x)) {
        return detail::kNaN64;
    }
    const f64 ax = abs(x);
    if (0x1.0p-27 > ax) {
        return x; // sin x rounds to x; keeps -0
    }
    f64 result = 0.0;
    if (detail::tables::kQuarterPiF64 >= ax) {
        result = detail::sinKernel(ax, 0.0);
    } else {
        const detail::Reduced r = detail::reduce(ax);
        switch (r.quadrant) {
        case 0: result = detail::sinKernel(r.hi, r.lo); break;
        case 1: result = detail::cosKernel(r.hi, r.lo); break;
        case 2: result = -detail::sinKernel(r.hi, r.lo); break;
        default: result = -detail::cosKernel(r.hi, r.lo); break;
        }
    }
    return signBit(x) ? -result : result;
}

[[nodiscard]] constexpr f64 cos(f64 x) noexcept {
    if (!isFinite(x)) {
        return detail::kNaN64;
    }
    const f64 ax = abs(x);
    if (0x1.0p-27 > ax) {
        return 1.0;
    }
    if (detail::tables::kQuarterPiF64 >= ax) {
        return detail::cosKernel(ax, 0.0);
    }
    const detail::Reduced r = detail::reduce(ax);
    switch (r.quadrant) {
    case 0: return detail::cosKernel(r.hi, r.lo);
    case 1: return -detail::sinKernel(r.hi, r.lo);
    case 2: return -detail::cosKernel(r.hi, r.lo);
    default: return detail::sinKernel(r.hi, r.lo);
    }
}

/// sin(x) and cos(x) with a single argument reduction. Same values as sin() and cos().
[[nodiscard]] constexpr SinCos<f64> sinCos(f64 x) noexcept {
    if (!isFinite(x)) {
        return {detail::kNaN64, detail::kNaN64};
    }
    const f64 ax = abs(x);
    if (0x1.0p-27 > ax) {
        return {x, 1.0};
    }
    detail::Reduced r{ax, 0.0, 0};
    if (ax > detail::tables::kQuarterPiF64) {
        r = detail::reduce(ax);
    }
    const f64 s = detail::sinKernel(r.hi, r.lo);
    const f64 c = detail::cosKernel(r.hi, r.lo);
    SinCos<f64> result{};
    switch (r.quadrant) {
    case 0: result = {s, c}; break;
    case 1: result = {c, -s}; break;
    case 2: result = {-s, -c}; break;
    default: result = {-c, s}; break;
    }
    if (signBit(x)) {
        result.sin = -result.sin;
    }
    return result;
}

[[nodiscard]] constexpr f64 tan(f64 x) noexcept {
    if (!isFinite(x)) {
        return detail::kNaN64;
    }
    const f64 ax = abs(x);
    if (0x1.0p-27 > ax) {
        return x;
    }
    detail::Reduced r{ax, 0.0, 0};
    if (ax > detail::tables::kQuarterPiF64) {
        r = detail::reduce(ax);
    }
    // sin and cos as double-doubles, then one compensated division.
    const detail::SinCosParts parts = detail::sinCosPartsExact(r.hi, r.lo);
    const f64 result = (r.quadrant & 1) != 0 ? -detail::ddValue(detail::ddDiv(parts.cos, parts.sin))
                                             : detail::ddValue(detail::ddDiv(parts.sin, parts.cos));
    return signBit(x) ? -result : result;
}

// ===================================================================================================
// Trigonometry (f32)
// ===================================================================================================
[[nodiscard]] constexpr f32 sin(f32 x) noexcept {
    if (!isFinite(x)) {
        return detail::kNaN32;
    }
    const f64 ax = static_cast<f64>(abs(x));
    if (0x1.0p-12 > ax) {
        return x;
    }
    f64 result = 0.0;
    if (detail::tables::kQuarterPiF64 >= ax) {
        result = detail::sinKernelFast(ax);
    } else {
        const detail::ReducedFast r = detail::reduceFast(ax);
        switch (r.quadrant) {
        case 0: result = detail::sinKernelFast(r.r); break;
        case 1: result = detail::cosKernelFast(r.r); break;
        case 2: result = -detail::sinKernelFast(r.r); break;
        default: result = -detail::cosKernelFast(r.r); break;
        }
    }
    return static_cast<f32>(signBit(x) ? -result : result);
}

[[nodiscard]] constexpr f32 cos(f32 x) noexcept {
    if (!isFinite(x)) {
        return detail::kNaN32;
    }
    const f64 ax = static_cast<f64>(abs(x));
    if (0x1.0p-13 > ax) {
        return 1.0f;
    }
    if (detail::tables::kQuarterPiF64 >= ax) {
        return static_cast<f32>(detail::cosKernelFast(ax));
    }
    const detail::ReducedFast r = detail::reduceFast(ax);
    switch (r.quadrant) {
    case 0: return static_cast<f32>(detail::cosKernelFast(r.r));
    case 1: return static_cast<f32>(-detail::sinKernelFast(r.r));
    case 2: return static_cast<f32>(-detail::cosKernelFast(r.r));
    default: return static_cast<f32>(detail::sinKernelFast(r.r));
    }
}

/// sin(x) and cos(x) with a single argument reduction. Same values as sin() and cos().
[[nodiscard]] constexpr SinCos<f32> sinCos(f32 x) noexcept {
    if (!isFinite(x)) {
        return {detail::kNaN32, detail::kNaN32};
    }
    const f64 ax = static_cast<f64>(abs(x));
    if (0x1.0p-13 > ax) {
        return {x, 1.0f};
    }
    detail::ReducedFast r{ax, 0};
    if (ax > detail::tables::kQuarterPiF64) {
        r = detail::reduceFast(ax);
    }
    // Below 2^-12 sin() returns x itself: the kernel rounds to the same value.
    const f64 s = detail::sinKernelFast(r.r);
    const f64 c = detail::cosKernelFast(r.r);
    f64 sine = 0.0;
    f64 cosine = 0.0;
    switch (r.quadrant) {
    case 0:
        sine = s;
        cosine = c;
        break;
    case 1:
        sine = c;
        cosine = -s;
        break;
    case 2:
        sine = -s;
        cosine = -c;
        break;
    default:
        sine = -c;
        cosine = s;
        break;
    }
    return {static_cast<f32>(signBit(x) ? -sine : sine), static_cast<f32>(cosine)};
}

[[nodiscard]] constexpr f32 tan(f32 x) noexcept {
    if (!isFinite(x)) {
        return detail::kNaN32;
    }
    const f64 ax = static_cast<f64>(abs(x));
    if (0x1.0p-12 > ax) {
        return x;
    }
    detail::ReducedFast r{ax, 0};
    if (ax > detail::tables::kQuarterPiF64) {
        r = detail::reduceFast(ax);
    }
    const f64 s = detail::sinKernelFast(r.r);
    const f64 c = detail::cosKernelFast(r.r);
    const f64 result = (r.quadrant & 1) != 0 ? -c / s : s / c;
    return detail::narrowToF32(signBit(x) ? -result : result);
}

// ===================================================================================================
// Trigonometry of angles in degrees
// ===================================================================================================
namespace detail {

struct DegreeReduction {
    f64 remainder = 0.0; ///< degrees, in [-45, 45]
    int quadrant = 0;    ///< 0..3: the angle is quadrant * 90 + remainder
};

/// Exact reduction of a finite angle in degrees: every step is exact in f64.
[[nodiscard]] constexpr DegreeReduction reduceDegrees(f64 angleInDegrees) noexcept {
    const f64 wrapped = cyskalyr::fmod(angleInDegrees, 360.0); // exact, in (-360, 360)
    const int k = static_cast<int>(cyskalyr::round(wrapped / 90.0));
    return {wrapped - 90.0 * static_cast<f64>(k), k & 3};
}

template <Real T> [[nodiscard]] constexpr SinCos<T> sinCosOfQuadrant(int quadrant, T sine, T cosine) noexcept {
    switch (quadrant) {
    case 0: return {sine, cosine};
    case 1: return {cosine, -sine};
    case 2: return {-sine, -cosine};
    default: return {-cosine, sine};
    }
}

/// sin and cos of a multiple of 90 degrees: exactly 0 and +-1, with positive zeros.
template <Real T> [[nodiscard]] constexpr SinCos<T> sinCosOfRightAngle(int quadrant) noexcept {
    switch (quadrant) {
    case 0: return {T(0), T(1)};
    case 1: return {T(1), T(0)};
    case 2: return {T(0), T(-1)};
    default: return {T(-1), T(0)};
    }
}

} // namespace detail

/// sin and cos of an angle given in DEGREES. The reduction to [-45, 45] degrees is exact, so the
/// multiples of 90 degrees give exactly 0 and +-1 (sinCosDegrees(180) is {0, -1}, where
/// sinCos(pi) cannot be: pi is not representable). Same accuracy as sinCos otherwise.
[[nodiscard]] constexpr SinCos<f64> sinCosDegrees(f64 angleInDegrees) noexcept {
    if (!isFinite(angleInDegrees)) {
        return {detail::kNaN64, detail::kNaN64};
    }
    const detail::DegreeReduction reduced = detail::reduceDegrees(angleInDegrees);
    if (reduced.remainder == 0.0) {
        return detail::sinCosOfRightAngle<f64>(reduced.quadrant);
    }
    const detail::DoubleDouble radiansValue = detail::ddMul(
        detail::DoubleDouble{detail::tables::kDegToRadHi, detail::tables::kDegToRadLo}, reduced.remainder);
    return detail::sinCosOfQuadrant(reduced.quadrant, detail::sinKernel(radiansValue.hi, radiansValue.lo),
                                    detail::cosKernel(radiansValue.hi, radiansValue.lo));
}

[[nodiscard]] constexpr SinCos<f32> sinCosDegrees(f32 angleInDegrees) noexcept {
    if (!isFinite(angleInDegrees)) {
        return {detail::kNaN32, detail::kNaN32};
    }
    const detail::DegreeReduction reduced = detail::reduceDegrees(static_cast<f64>(angleInDegrees));
    if (reduced.remainder == 0.0) {
        return detail::sinCosOfRightAngle<f32>(reduced.quadrant);
    }
    const f64 radiansValue = reduced.remainder * detail::tables::kDegToRadHi;
    const SinCos<f64> result = detail::sinCosOfQuadrant(reduced.quadrant, detail::sinKernelFast(radiansValue),
                                                        detail::cosKernelFast(radiansValue));
    return {static_cast<f32>(result.sin), static_cast<f32>(result.cos)};
}

// ===================================================================================================
// Inverse trigonometry (f64)
// ===================================================================================================
/// Arc tangent, in [-pi/2, pi/2].
[[nodiscard]] constexpr f64 atan(f64 x) noexcept {
    if (isNaN(x)) {
        return detail::kNaN64;
    }
    const f64 ax = abs(x);
    if (0x1.0p-27 > ax) {
        return x;
    }
    detail::DoubleDouble r = detail::kPio2DD;
    if (1.0 >= ax) {
        r = detail::atanFirstOctant({ax, 0.0}, {1.0, 0.0});
    } else if (0x1.0p60 > ax) {
        r = detail::ddSub(detail::kPio2DD, detail::atanFirstOctant({1.0, 0.0}, {ax, 0.0}));
    } else if (!isInf(ax)) {
        r = detail::ddSub(detail::kPio2DD, {1.0 / ax, 0.0}); // atan(1/ax) == 1/ax to 2^-120
    }
    return copySign(r.hi + r.lo, x);
}

/// Angle of the vector (x, y), in [-pi, pi]. Note the argument order: y first.
[[nodiscard]] constexpr f64 atan2(f64 y, f64 x) noexcept {
    namespace tables = detail::tables;
    if (isNaN(x) || isNaN(y)) {
        return detail::kNaN64;
    }
    const f64 ax = abs(x);
    const f64 ay = abs(y);
    if (ay == 0.0) {
        return signBit(x) ? copySign(tables::kPiF64, y) : y;
    }
    if (ax == 0.0) {
        return copySign(tables::kHalfPiF64, y);
    }
    if (isInf(ax)) {
        if (isInf(ay)) {
            return copySign(signBit(x) ? tables::kThreeQuarterPiF64 : tables::kQuarterPiF64, y);
        }
        return copySign(signBit(x) ? tables::kPiF64 : 0.0, y);
    }
    if (isInf(ay)) {
        return copySign(tables::kHalfPiF64, y);
    }
    // Both finite and non-zero. Bring the pair into a range where the compensated products
    // neither overflow nor underflow (the ratio is at least 2^-30 in the branches that need it).
    f64 scale = 1.0;
    const f64 larger = (max)(ax, ay);
    if (larger > 0x1.0p900) {
        scale = 0x1.0p-200;
    } else if (0x1.0p-900 > larger) {
        scale = 0x1.0p200;
    }
    detail::DoubleDouble r{};
    if (ax >= ay) {
        const f64 q = ay / ax;
        r = 0x1.0p-30 > q ? detail::DoubleDouble{q, 0.0}
                          : detail::atanFirstOctant({ay * scale, 0.0}, {ax * scale, 0.0});
    } else {
        const f64 q = ax / ay;
        r = detail::ddSub(detail::kPio2DD, 0x1.0p-30 > q
                                               ? detail::DoubleDouble{q, 0.0}
                                               : detail::atanFirstOctant({ax * scale, 0.0}, {ay * scale, 0.0}));
    }
    if (signBit(x)) {
        r = detail::ddSub(detail::kPiDD, r);
    }
    return copySign(r.hi + r.lo, y);
}

/// Arc sine, in [-pi/2, pi/2]. NaN outside [-1, 1].
[[nodiscard]] constexpr f64 asin(f64 x) noexcept {
    const f64 ax = abs(x);
    if (!(1.0 >= ax)) {
        return detail::kNaN64;
    }
    if (0x1.0p-27 > ax) {
        return x;
    }
    if (ax == 1.0) {
        return copySign(detail::tables::kHalfPiF64, x);
    }
    const f64 root = sqrt((1.0 - ax) * (1.0 + ax));
    const detail::DoubleDouble s = detail::sqrtOneMinusSquare(ax, root);
    const detail::DoubleDouble r = s.hi >= ax ? detail::atanFirstOctant({ax, 0.0}, s)
                                              : detail::ddSub(detail::kPio2DD, detail::atanFirstOctant(s, {ax, 0.0}));
    return copySign(r.hi + r.lo, x);
}

/// Arc cosine, in [0, pi]. NaN outside [-1, 1].
[[nodiscard]] constexpr f64 acos(f64 x) noexcept {
    const f64 ax = abs(x);
    if (!(1.0 >= ax)) {
        return detail::kNaN64;
    }
    if (ax == 1.0) {
        return signBit(x) ? detail::tables::kPiF64 : 0.0;
    }
    const f64 root = sqrt((1.0 - ax) * (1.0 + ax));
    const detail::DoubleDouble s = detail::sqrtOneMinusSquare(ax, root);
    detail::DoubleDouble r = ax >= s.hi ? detail::atanFirstOctant(s, {ax, 0.0})
                                        : detail::ddSub(detail::kPio2DD, detail::atanFirstOctant({ax, 0.0}, s));
    if (signBit(x)) {
        r = detail::ddSub(detail::kPiDD, r);
    }
    return r.hi + r.lo;
}

// ===================================================================================================
// Inverse trigonometry (f32)
// ===================================================================================================
[[nodiscard]] constexpr f32 atan(f32 x) noexcept {
    if (isNaN(x)) {
        return detail::kNaN32;
    }
    const f64 ax = static_cast<f64>(abs(x));
    if (0x1.0p-12 > ax) {
        return x;
    }
    f64 r = detail::tables::kPio2Hi;
    if (1.0 >= ax) {
        r = detail::atanFirstOctantFast(ax, 1.0);
    } else if (!isInf(x)) {
        r = detail::tables::kPio2Hi - detail::atanFirstOctantFast(1.0, ax);
    }
    return copySign(static_cast<f32>(r), x);
}

/// Angle of the vector (x, y), in [-pi, pi]. Note the argument order: y first.
[[nodiscard]] constexpr f32 atan2(f32 y, f32 x) noexcept {
    namespace tables = detail::tables;
    if (isNaN(x) || isNaN(y)) {
        return detail::kNaN32;
    }
    const f64 ax = static_cast<f64>(abs(x));
    const f64 ay = static_cast<f64>(abs(y));
    if (ay == 0.0) {
        return signBit(x) ? copySign(tables::kPiF32, y) : y;
    }
    if (ax == 0.0) {
        return copySign(tables::kHalfPiF32, y);
    }
    if (isInf(x)) {
        if (isInf(y)) {
            return copySign(signBit(x) ? tables::kThreeQuarterPiF32 : tables::kQuarterPiF32, y);
        }
        return copySign(signBit(x) ? tables::kPiF32 : 0.0f, y);
    }
    if (isInf(y)) {
        return copySign(tables::kHalfPiF32, y);
    }
    f64 r = ax >= ay ? detail::atanFirstOctantFast(ay, ax) : tables::kPio2Hi - detail::atanFirstOctantFast(ax, ay);
    if (signBit(x)) {
        r = tables::kPiHi - r;
    }
    return copySign(static_cast<f32>(r), y);
}

[[nodiscard]] constexpr f32 asin(f32 x) noexcept {
    const f64 ax = static_cast<f64>(abs(x));
    if (!(1.0 >= ax)) {
        return detail::kNaN32;
    }
    if (0x1.0p-12 > ax) {
        return x;
    }
    if (ax == 1.0) {
        return copySign(detail::tables::kHalfPiF32, x);
    }
    const f64 s = sqrt((1.0 - ax) * (1.0 + ax));
    const f64 r =
        s >= ax ? detail::atanFirstOctantFast(ax, s) : detail::tables::kPio2Hi - detail::atanFirstOctantFast(s, ax);
    return copySign(static_cast<f32>(r), x);
}

[[nodiscard]] constexpr f32 acos(f32 x) noexcept {
    const f64 ax = static_cast<f64>(abs(x));
    if (!(1.0 >= ax)) {
        return detail::kNaN32;
    }
    if (ax == 1.0) {
        return signBit(x) ? detail::tables::kPiF32 : 0.0f;
    }
    const f64 s = sqrt((1.0 - ax) * (1.0 + ax));
    f64 r = ax >= s ? detail::atanFirstOctantFast(s, ax) : detail::tables::kPio2Hi - detail::atanFirstOctantFast(ax, s);
    if (signBit(x)) {
        r = detail::tables::kPiHi - r;
    }
    return static_cast<f32>(r);
}

// ===================================================================================================
// Exponential, logarithm, power
// ===================================================================================================
/// e^x. Overflows to +infinity above log(max), underflows gradually to +0.
[[nodiscard]] constexpr f64 exp(f64 x) noexcept {
    if (isNaN(x)) {
        return detail::kNaN64;
    }
    if (x > detail::kExpOverflow) {
        return detail::kInf64;
    }
    if (detail::kExpUnderflow > x) {
        return 0.0;
    }
    if (0x1.0p-28 > abs(x)) {
        return 1.0 + x;
    }
    return detail::expCore(x, 0.0);
}

[[nodiscard]] constexpr f32 exp(f32 x) noexcept {
    return detail::narrowToF32(exp(static_cast<f64>(x)));
}

/// Natural logarithm. log(0) == -infinity, NaN for negative arguments.
[[nodiscard]] constexpr f64 log(f64 x) noexcept {
    if (isNaN(x)) {
        return detail::kNaN64;
    }
    if (x == 0.0) {
        return -detail::kInf64;
    }
    if (signBit(x)) {
        return detail::kNaN64;
    }
    if (isInf(x)) {
        return x;
    }
    return detail::logPositive(x);
}

[[nodiscard]] constexpr f32 log(f32 x) noexcept {
    return detail::narrowToF32(log(static_cast<f64>(x)));
}

namespace detail {

/// IEEE-754 / C Annex F special cases of pow, shared by the f32 and f64 overloads. `core(ax, y)`
/// evaluates ax^y for finite ax > 0, ax != 1 and finite y != 0.
template <Real T, typename Core> [[nodiscard]] constexpr T powWithSpecialCases(T x, T y, Core core) noexcept {
    const T infinity = std::numeric_limits<T>::infinity();
    if (y == T(0) || x == T(1)) {
        return T(1); // even when the other argument is NaN
    }
    if (isNaN(x) || isNaN(y)) {
        return std::numeric_limits<T>::quiet_NaN();
    }
    const T ax = abs(x);
    const bool yIsOdd = isOddInteger(y);
    if (isInf(y)) {
        if (ax == T(1)) {
            return T(1);
        }
        return ((ax > T(1)) == (y > T(0))) ? infinity : T(0);
    }
    if (ax == T(0)) {
        if (T(0) > y) {
            return yIsOdd ? copySign(infinity, x) : infinity;
        }
        return yIsOdd ? x : T(0);
    }
    if (isInf(x)) {
        if (!signBit(x)) {
            return T(0) > y ? T(0) : infinity;
        }
        if (T(0) > y) {
            return yIsOdd ? -T(0) : T(0);
        }
        return yIsOdd ? -infinity : infinity;
    }
    if (signBit(x) && !isIntegerValue(y)) {
        return std::numeric_limits<T>::quiet_NaN();
    }
    const T magnitude = ax == T(1) ? T(1) : core(ax, y);
    return (signBit(x) && yIsOdd) ? -magnitude : magnitude;
}

[[nodiscard]] constexpr f64 powCore(f64 ax, f64 y) noexcept {
    // Exact or correctly rounded shortcuts.
    if (y == 1.0) {
        return ax;
    }
    if (y == 2.0 && 0x1.0p511 > ax && ax > 0x1.0p-511) {
        return ax * ax;
    }
    if (y == -1.0 && ax >= 0x1.0p-1022) {
        return 1.0 / ax;
    }
    if (y == 0.5) {
        return cyskalyr::sqrt(ax);
    }
    if (abs(y) >= 0x1.0p64) {
        return ((ax > 1.0) == (y > 0.0)) ? kInf64 : 0.0; // |y log x| >= 2^11
    }
    const DoubleDouble exponent = ddMul(logPositiveDD(ax), y);
    if (exponent.hi > kExpOverflow) {
        return kInf64;
    }
    if (kExpUnderflow > exponent.hi) {
        return 0.0;
    }
    return expCore(exponent.hi, exponent.lo);
}

[[nodiscard]] constexpr f32 powCoreF32(f32 ax, f32 y) noexcept {
    const f64 axd = static_cast<f64>(ax);
    if (y == 1.0f) {
        return ax;
    }
    if (y == 2.0f) {
        return narrowToF32(axd * axd);
    }
    if (y == -1.0f) {
        return narrowToF32(1.0 / axd);
    }
    if (y == 0.5f) {
        return cyskalyr::sqrt(ax);
    }
    // The f64 logarithm leaves an error of about 2^-45 on the result: far below one f32 ulp.
    return narrowToF32(cyskalyr::exp(static_cast<f64>(y) * logPositive(axd)));
}

} // namespace detail

/// x^y, with the IEEE-754 special cases (pow(x, 0) == 1, pow(-8, 3) == -512, pow(-1, 0.5) is NaN...).
[[nodiscard]] constexpr f64 pow(f64 x, f64 y) noexcept {
    return detail::powWithSpecialCases(
        x, y, [](f64 ax, f64 exponent) constexpr noexcept { return detail::powCore(ax, exponent); });
}

[[nodiscard]] constexpr f32 pow(f32 x, f32 y) noexcept {
    return detail::powWithSpecialCases(
        x, y, [](f32 ax, f32 exponent) constexpr noexcept { return detail::powCoreF32(ax, exponent); });
}

} // namespace cyskalyr
