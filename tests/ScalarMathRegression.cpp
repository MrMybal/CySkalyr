// CySkalyr - ScalarMathRegression.cpp
// Jalon 0: the deterministic elementary functions of core/Math.h.
//
// - Accuracy in ulps: f32 functions against the C library evaluated in f64 (a reference accurate
//   to 2^-29 f32 ulp), over a strided sweep of ALL f32 bit patterns (every pattern when the
//   environment variable CYSKALYR_TEST_EXHAUSTIVE is set); f64 functions against long double where
//   it is wider than f64 (x86-64 Linux: 64-bit mantissa), otherwise against the C library's f64.
// - Exact reference vectors (mpmath, tests/MathReferenceVectors.h): the same on every platform,
//   hard cases included (arguments next to multiples of pi/2, pow with a base next to 1).
// - Special values (signed zeros, infinities, NaN, domain errors, the pow corner cases).
// - Compile-time evaluation gives the same bits as run-time evaluation.
// - Digests of fixed pseudo-random input sets: identical on every compiler / OS / CPU.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "MathReferenceVectors.h"
#include "TestSupport.h"

#include "cyskalyr/core/Angle.h"
#include "cyskalyr/core/Constants.h"
#include "cyskalyr/core/Math.h"

#include <array>
#include <cfloat>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <vector>

// The tests live inside namespace cyskalyr so that unqualified calls (sin, floor, fmod...) name
// CySkalyr's functions: at global scope they would be ambiguous with <cmath>'s (see Math.h).
namespace cyskalyr::tests {

using namespace cyskalyr::test;

namespace {

constexpr f32 kInfF = std::numeric_limits<f32>::infinity();
constexpr f64 kInfD = std::numeric_limits<f64>::infinity();
constexpr f32 kNaNF = std::numeric_limits<f32>::quiet_NaN();
constexpr f64 kNaND = std::numeric_limits<f64>::quiet_NaN();

/// long double is a usable higher-precision reference when its mantissa is wider than f64's.
constexpr bool kHasExtendedReference = LDBL_MANT_DIG >= 64;
using Extended = long double;

bool exhaustive() {
    CY_WARNING_PUSH
    CY_WARNING_DISABLE_MSVC(4996) // getenv: read once, before any thread starts
    CY_WARNING_DISABLE_GNU("-Wdeprecated-declarations")
    static const bool value = std::getenv("CYSKALYR_TEST_EXHAUSTIVE") != nullptr;
    CY_WARNING_POP
    return value;
}

/// Calls fn(x) for a strided sweep of every f32 bit pattern (all patterns in exhaustive mode).
template <typename Fn> void forEachF32(Fn&& fn) {
    const u64 stride = exhaustive() ? 1u : static_cast<u64>(509) * static_cast<u64>(kWorkDivisor);
    for (u64 bits = 0; bits <= 0xFFFFFFFFull; bits += stride) {
        fn(detail::fromBits<f32>(static_cast<u32>(bits)));
    }
}

/// Spacing of the f64 values at |reference|.
[[maybe_unused]] Extended ulpF64At(Extended reference) {
    const Extended magnitude = std::fabs(reference);
    if (magnitude < static_cast<Extended>(0x1.0p-1022)) {
        return static_cast<Extended>(0x1.0p-1074);
    }
    int exponent = 0;
    (void)std::frexp(magnitude, &exponent);
    return std::ldexp(static_cast<Extended>(1), exponent - 1 - 52);
}

/// Records the error of an f64 result. With an extended reference the error is measured exactly;
/// otherwise it is the distance in representable values to the C library's own result.
void recordF64(UlpStats& stats, f64 actual, Extended reference, f64 inputA, f64 inputB = 0.0) {
    const bool referenceOverflows = std::fabs(reference) > static_cast<Extended>(std::numeric_limits<f64>::max());
    if (std::isnan(reference) || referenceOverflows || !isFinite(actual)) {
        const bool agree =
            std::isnan(reference)
                ? isNaN(actual)
                : (referenceOverflows ? (isInf(actual) && signBit(actual) == std::signbit(reference)) : false);
        // A result one ulp below the overflow threshold may legitimately round either way.
        const bool nearOverflow = std::fabs(reference) > static_cast<Extended>(0x1.fffffffffffffp+1023);
        if (!agree && !nearOverflow) {
            ++stats.mismatchedSpecials;
            stats.worstInputA = inputA;
            stats.worstInputB = inputB;
        }
        ++stats.samples;
        return;
    }
    if constexpr (kHasExtendedReference) {
        stats.record(static_cast<f64>(std::fabs(static_cast<Extended>(actual) - reference) / ulpF64At(reference)),
                     inputA, inputB);
    } else {
        stats.record(static_cast<f64>(ulpDistance(actual, static_cast<f64>(reference))), inputA, inputB);
    }
}

/// Bound asserted on the f64 functions: below one ulp when measured exactly; at most two
/// representable values from the C library otherwise (its own error adds to ours).
constexpr f64 kF64Bound = kHasExtendedReference ? 1.0 : 2.0;

/// f32 functions are computed in f64 and rounded once.
constexpr f64 kF32Bound = 0.5 + 1.0e-4;

void expectWithin(const UlpStats& stats, f64 bound, const char* name) {
    stats.print(name);
    CHECK(stats.samples > 0);
    CHECK(stats.mismatchedSpecials == 0);
    if (!(stats.worst <= bound)) {
        reportFailure(__FILE__, __LINE__, std::string(name) + ": error bound exceeded");
        ++cyskalyr::test::stats().checks;
    } else {
        ++cyskalyr::test::stats().checks;
    }
}

// --- f64 input generators ---------------------------------------------------------------------------
f64 trigInput(cysokl::Pcg32& rng) {
    switch (rng.nextBounded(6)) {
    case 0: return randomRange(rng, -Constants<f64>::pi, Constants<f64>::pi);
    case 1: return randomLogUniform(rng, -40, 4);
    case 2: return randomLogUniform(rng, 4, 30);
    case 3: return randomLogUniform(rng, 30, 1024);
    case 4: { // next to a multiple of pi/2, where the reduction cancels the most
        const f64 k = static_cast<f64>(rng.nextBounded(1u << 22));
        f64 x = k * Constants<f64>::halfPi;
        for (u32 i = rng.nextBounded(4); i > 0; --i) {
            x = rng.nextBool() ? nextUp(x) : nextDown(x);
        }
        return rng.nextBool() ? -x : x;
    }
    default: return randomRange(rng, -100.0, 100.0);
    }
}

f64 unitInput(cysokl::Pcg32& rng) {
    switch (rng.nextBounded(4)) {
    case 0: return randomRange(rng, -1.0, 1.0);
    case 1: {
        // One draw per statement: the evaluation order inside an expression is unspecified.
        const int shift = static_cast<int>(rng.nextBounded(53));
        const f64 fraction = rng.nextDouble();
        const f64 sign = rng.nextBool() ? -1.0 : 1.0;
        return sign * (1.0 - std::ldexp(fraction, -shift));
    }
    case 2: return randomLogUniform(rng, -60, 0);
    default: return randomRange(rng, -0.75, 0.75);
    }
}

} // namespace

// ===================================================================================================
// Square root
// ===================================================================================================
static_assert(sqrt(4.0) == 2.0 && sqrt(2.0) == Constants<f64>::sqrt2 && sqrt(0.25f) == 0.5f && sqrt(2.0f) == kSqrt2);
static_assert(sqrt(0x1.0p-1074) == 0x1.0p-537 && sqrt(std::numeric_limits<f64>::max()) == 0x1.fffffffffffffp+511);
static_assert(detail::toBits(sqrt(-0.0)) == 0x8000000000000000ull && detail::toBits(sqrt(-0.0f)) == 0x80000000u);
static_assert(isNaN(sqrt(-1.0)) && isNaN(sqrt(kNaNF)) && sqrt(kInfD) == kInfD && sqrt(kInfF) == kInfF);
static_assert(sqrt(9.0f) == 3.0f && sqrt(1.0e-45f) == 0x1.6a09e6p-75f && rsqrt(4.0f) == 0.5f && rsqrt(0.25) == 2.0);

CYSKALYR_TEST(SqrtIsCorrectlyRoundedOnBothPaths) {
    // The run-time path (hardware sqrt), the compile-time algorithm executed at run time, and
    // the C library must agree bit for bit.
    cysokl::Pcg32 rng(0x5152ull);
    int failures = 0;
    const int count = 2000000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const f64 x = opaque(i % 4 == 0 ? randomBitsF64(rng) : std::fabs(randomLogUniform(rng, -1074, 1024)));
        const f64 expected = std::sqrt(x);
        if (!sameBits(sqrt(x), expected) || !sameBits(detail::sqrtExact(x), expected)) {
            if (++failures <= 5) {
                std::fprintf(stderr, "  sqrt(f64) mismatch at %a\n", x);
            }
        }
    }
    CHECK_EQ(failures, 0);
    // Subnormals and the neighbourhood of exact squares.
    for (int i = 0; i < 200000 / kWorkDivisor; ++i) {
        const int rootExponent = rng.rangeInt(-500, 500);
        const f64 root = std::ldexp(1.0 + rng.nextDouble(), rootExponent);
        f64 x = root * root;
        x = opaque(rng.nextBool() ? nextUp(x) : (rng.nextBool() ? nextDown(x) : x));
        CHECK_BITS(detail::sqrtExact(x), std::sqrt(x));
        const f64 subnormal = opaque(detail::fromBits<f64>(rng.nextU64() >> 12));
        CHECK_BITS(detail::sqrtExact(subnormal), std::sqrt(subnormal));
    }
    failures = 0;
    forEachF32([&](f32 raw) {
        const f32 x = opaque(raw);
        const f32 expected = std::sqrt(x);
        const f32 compileTimeAlgorithm = static_cast<f32>(detail::sqrtExact(static_cast<f64>(x)));
        if (!sameBits(sqrt(x), expected) || !sameBits(compileTimeAlgorithm, expected)) {
            ++failures;
        }
        if (x > 0.0f && isFinite(x)) {
            const f32 inverse = rsqrt(x);
            if (!sameBits(inverse, 1.0f / expected)) {
                ++failures;
            }
        }
    });
    CHECK_EQ(failures, 0);
}

// ===================================================================================================
// f32 accuracy: strided sweep of every bit pattern
// ===================================================================================================
CYSKALYR_TEST(F32TrigonometryWithinHalfUlp) {
    UlpStats sinStats, cosStats, tanStats;
    int inconsistent = 0;
    forEachF32([&](f32 raw) {
        const f32 x = opaque(raw);
        const f64 xd = static_cast<f64>(x);
        const f32 s = sin(x);
        const f32 c = cos(x);
        recordF32(sinStats, s, std::sin(xd), xd);
        recordF32(cosStats, c, std::cos(xd), xd);
        recordF32(tanStats, tan(x), std::tan(xd), xd);
        // sinCos is sin and cos; sin and tan are odd, cos is even.
        const SinCos<f32> sc = sinCos(x);
        if (!sameBits(sc.sin, s) || !sameBits(sc.cos, c) || !sameBits(sin(-x), -s) || !sameBits(cos(-x), c) ||
            !sameBits(tan(-x), -tan(x))) {
            ++inconsistent;
        }
    });
    expectWithin(sinStats, kF32Bound, "sin(f32)");
    expectWithin(cosStats, kF32Bound, "cos(f32)");
    expectWithin(tanStats, kF32Bound, "tan(f32)");
    CHECK_EQ(inconsistent, 0);
}

CYSKALYR_TEST(F32InverseTrigonometryWithinHalfUlp) {
    UlpStats asinStats, acosStats, atanStats;
    int inconsistent = 0;
    forEachF32([&](f32 raw) {
        const f32 x = opaque(raw);
        const f64 xd = static_cast<f64>(x);
        recordF32(atanStats, atan(x), std::atan(xd), xd);
        if (!sameBits(atan(-x), -atan(x))) {
            ++inconsistent;
        }
        if (isNaN(x) || abs(x) > 1.0f) {
            if (!isNaN(asin(x)) || !isNaN(acos(x))) {
                ++inconsistent;
            }
            return;
        }
        recordF32(asinStats, asin(x), std::asin(xd), xd);
        recordF32(acosStats, acos(x), std::acos(xd), xd);
        if (!sameBits(asin(-x), -asin(x))) {
            ++inconsistent;
        }
    });
    expectWithin(asinStats, kF32Bound, "asin(f32)");
    expectWithin(acosStats, kF32Bound, "acos(f32)");
    expectWithin(atanStats, kF32Bound, "atan(f32)");
    CHECK_EQ(inconsistent, 0);
}

CYSKALYR_TEST(F32ExpLogWithinHalfUlp) {
    UlpStats expStats, logStats;
    forEachF32([&](f32 raw) {
        const f32 x = opaque(raw);
        const f64 xd = static_cast<f64>(x);
        recordF32(expStats, exp(x), std::exp(xd), xd);
        if (x > 0.0f) {
            recordF32(logStats, log(x), std::log(xd), xd);
        }
    });
    expectWithin(expStats, kF32Bound, "exp(f32)");
    expectWithin(logStats, kF32Bound, "log(f32)");
}

CYSKALYR_TEST(F32Atan2AndPowWithinHalfUlp) {
    cysokl::Pcg32 rng(0xA7A2ull);
    UlpStats atan2Stats, powStats;
    const int count = (exhaustive() ? 400000000 : 6000000) / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        f32 y = 0.0f;
        f32 x = 0.0f;
        switch (i & 3) {
        case 0:
            y = randomBitsF32(rng);
            x = randomBitsF32(rng);
            break;
        case 1:
            y = static_cast<f32>(randomRange(rng, -10.0, 10.0));
            x = static_cast<f32>(randomRange(rng, -10.0, 10.0));
            break;
        case 2:
            y = static_cast<f32>(randomLogUniform(rng, -140, 127));
            x = static_cast<f32>(randomLogUniform(rng, -140, 127));
            break;
        default: // near the diagonals and the axes
            x = static_cast<f32>(randomLogUniform(rng, -20, 20));
            const f32 factor = static_cast<f32>(rng.rangeInt(-1, 1));
            const f32 steps = static_cast<f32>(rng.rangeInt(-3, 3));
            y = x * factor + steps * ulp(x);
            break;
        }
        y = opaque(y);
        x = opaque(x);
        recordF32(atan2Stats, atan2(y, x), std::atan2(static_cast<f64>(y), static_cast<f64>(x)), static_cast<f64>(y),
                  static_cast<f64>(x));

        f32 base = 0.0f;
        f32 exponent = 0.0f;
        switch (i & 3) {
        case 0:
            base = static_cast<f32>(std::fabs(randomLogUniform(rng, -30, 30)));
            exponent = static_cast<f32>(randomRange(rng, -40.0, 40.0));
            break;
        case 1:
            base = static_cast<f32>(randomRange(rng, 0.0, 4.0));
            exponent = static_cast<f32>(randomRange(rng, -8.0, 8.0));
            break;
        case 2:
            base = static_cast<f32>(randomRange(rng, -20.0, 20.0));
            exponent = static_cast<f32>(rng.rangeInt(-30, 30));
            break;
        default:
            base = 1.0f + static_cast<f32>(randomRange(rng, -1.0e-3, 1.0e-3));
            exponent = static_cast<f32>(randomLogUniform(rng, 0, 20));
            break;
        }
        base = opaque(base);
        exponent = opaque(exponent);
        recordF32(powStats, pow(base, exponent), std::pow(static_cast<f64>(base), static_cast<f64>(exponent)),
                  static_cast<f64>(base), static_cast<f64>(exponent));
    }
    expectWithin(atan2Stats, kF32Bound, "atan2(f32)");
    expectWithin(powStats, kF32Bound, "pow(f32)");
}

// ===================================================================================================
// f64 accuracy
// ===================================================================================================
CYSKALYR_TEST(F64TrigonometryBelowOneUlp) {
    cysokl::Pcg32 rng(0x7216ull);
    UlpStats sinStats, cosStats, tanStats;
    int inconsistent = 0;
    const int count = 3000000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const f64 x = opaque(trigInput(rng));
        const Extended xe = static_cast<Extended>(x);
        const f64 s = sin(x);
        const f64 c = cos(x);
        const f64 t = tan(x);
        recordF64(sinStats, s, std::sin(xe), x);
        recordF64(cosStats, c, std::cos(xe), x);
        recordF64(tanStats, t, std::tan(xe), x);
        const SinCos<f64> sc = sinCos(x);
        if (!sameBits(sc.sin, s) || !sameBits(sc.cos, c) || !sameBits(sin(-x), -s) || !sameBits(cos(-x), c) ||
            !sameBits(tan(-x), -t)) {
            ++inconsistent;
        }
    }
    expectWithin(sinStats, kF64Bound, "sin(f64)");
    expectWithin(cosStats, kF64Bound, "cos(f64)");
    expectWithin(tanStats, kF64Bound, "tan(f64)");
    CHECK_EQ(inconsistent, 0);
}

CYSKALYR_TEST(F64InverseTrigonometryBelowOneUlp) {
    cysokl::Pcg32 rng(0x1A7ull);
    UlpStats asinStats, acosStats, atanStats, atan2Stats;
    int inconsistent = 0;
    const int count = 2000000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const f64 u = opaque(unitInput(rng));
        recordF64(asinStats, asin(u), std::asin(static_cast<Extended>(u)), u);
        recordF64(acosStats, acos(u), std::acos(static_cast<Extended>(u)), u);
        const f64 a = opaque(i % 3 == 0 ? randomBitsF64(rng) : randomLogUniform(rng, -60, 80));
        recordF64(atanStats, atan(a), std::atan(static_cast<Extended>(a)), a);
        if (!sameBits(asin(-u), -asin(u)) || !sameBits(atan(-a), -atan(a))) {
            ++inconsistent;
        }
        f64 y = 0.0;
        f64 x = 0.0;
        switch (i & 3) {
        case 0:
            y = randomBitsF64(rng);
            x = randomBitsF64(rng);
            break;
        case 1:
            y = randomRange(rng, -10.0, 10.0);
            x = randomRange(rng, -10.0, 10.0);
            break;
        case 2:
            y = randomLogUniform(rng, -1070, 1023);
            x = randomLogUniform(rng, -1070, 1023);
            break;
        default:
            x = randomLogUniform(rng, -40, 40);
            const f64 factor = static_cast<f64>(rng.rangeInt(-1, 1));
            const f64 steps = static_cast<f64>(rng.rangeInt(-3, 3));
            y = x * factor + steps * ulp(x);
            break;
        }
        y = opaque(y);
        x = opaque(x);
        const f64 angle = atan2(y, x);
        const Extended reference = std::atan2(static_cast<Extended>(y), static_cast<Extended>(x));
        // Results in the subnormal range go through one extra rounding in the reference division.
        if (!(std::fabs(reference) < static_cast<Extended>(0x1.0p-1021))) {
            recordF64(atan2Stats, angle, reference, y, x);
        } else if (ulpDistance(angle, static_cast<f64>(reference)) > 2) {
            ++inconsistent;
        }
    }
    expectWithin(asinStats, kF64Bound, "asin(f64)");
    expectWithin(acosStats, kF64Bound, "acos(f64)");
    expectWithin(atanStats, kF64Bound, "atan(f64)");
    expectWithin(atan2Stats, kF64Bound, "atan2(f64)");
    CHECK_EQ(inconsistent, 0);
}

CYSKALYR_TEST(F64ExpLogPowBelowOneUlp) {
    cysokl::Pcg32 rng(0xE4Bull);
    UlpStats expStats, logStats, powStats;
    int subnormalFailures = 0;
    const int count = 2000000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const f64 e = opaque(i % 4 == 0 ? randomLogUniform(rng, -60, 10) : randomRange(rng, -750.0, 712.0));
        const Extended expReference = std::exp(static_cast<Extended>(e));
        if (expReference >= static_cast<Extended>(0x1.0p-1021)) {
            recordF64(expStats, exp(e), expReference, e);
        } else if (ulpDistance(exp(e), static_cast<f64>(expReference)) > 2) {
            ++subnormalFailures; // gradual underflow: one extra rounding is allowed
        }

        f64 l = 0.0;
        switch (i & 3) {
        case 0: l = std::fabs(randomLogUniform(rng, -1074, 1024)); break;
        case 1: l = 1.0 + randomLogUniform(rng, -52, -1); break; // next to 1, where log cancels
        case 2: l = randomRange(rng, 0.0, 4.0); break;
        default: l = std::fabs(randomBitsF64(rng)); break;
        }
        l = opaque(l);
        recordF64(logStats, log(l), std::log(static_cast<Extended>(l)), l);

        f64 base = 0.0;
        f64 exponent = 0.0;
        switch (i & 3) {
        case 0:
            base = std::fabs(randomLogUniform(rng, -30, 30));
            exponent = randomRange(rng, -30.0, 30.0);
            break;
        case 1:
            base = randomRange(rng, 0.0, 4.0);
            exponent = randomRange(rng, -8.0, 8.0);
            break;
        case 2:
            base = randomRange(rng, -20.0, 20.0);
            exponent = static_cast<f64>(rng.rangeInt(-200, 200));
            break;
        default:
            // Base next to 1 with a huge exponent. The C library's f64 pow is off by thousands of
            // ulps there (MSVC): only an extended-precision reference can judge this case. The
            // exact vectors of ExactReferenceVectors cover it on every platform.
            if (kHasExtendedReference) {
                base = 1.0 + randomLogUniform(rng, -40, -4);
                exponent = randomLogUniform(rng, 0, 44);
            } else {
                base = randomRange(rng, 0.5, 2.0);
                exponent = randomRange(rng, -100.0, 100.0);
            }
            break;
        }
        base = opaque(base);
        exponent = opaque(exponent);
        const Extended powReference = std::pow(static_cast<Extended>(base), static_cast<Extended>(exponent));
        const f64 power = pow(base, exponent);
        if (std::isnan(powReference) || std::fabs(powReference) >= static_cast<Extended>(0x1.0p-1021) ||
            powReference == 0) {
            recordF64(powStats, power, powReference, base, exponent);
        } else if (ulpDistance(power, static_cast<f64>(powReference)) > 2) {
            ++subnormalFailures;
        }
    }
    expectWithin(expStats, kF64Bound, "exp(f64)");
    expectWithin(logStats, kF64Bound, "log(f64)");
    expectWithin(powStats, kF64Bound, "pow(f64)");
    CHECK_EQ(subnormalFailures, 0);
}

// ===================================================================================================
// Exact reference vectors
// ===================================================================================================
namespace {

struct VectorStats {
    u64 worst = 0;
    int count = 0;
    int notCorrectlyRounded = 0;
};

template <typename Vector, usize N, typename Fn>
VectorStats checkUnaryVectors(const Vector (&vectors)[N], Fn fn, const char* name) {
    VectorStats result;
    for (const Vector& v : vectors) {
        const u64 distance = ulpDistance(fn(opaque(v.input)), v.expected);
        ++result.count;
        result.notCorrectlyRounded += distance != 0 ? 1 : 0;
        if (distance > result.worst) {
            result.worst = distance;
        }
        if (distance > 1) {
            std::fprintf(stderr, "  %s(%s) = %s, exact value rounds to %s\n", name, hexOf(v.input).c_str(),
                         hexOf(fn(v.input)).c_str(), hexOf(v.expected).c_str());
        }
    }
    return result;
}

template <typename Vector, usize N, typename Fn>
VectorStats checkBinaryVectors(const Vector (&vectors)[N], Fn fn, const char* name) {
    VectorStats result;
    for (const Vector& v : vectors) {
        const u64 distance = ulpDistance(fn(opaque(v.a), opaque(v.b)), v.expected);
        ++result.count;
        result.notCorrectlyRounded += distance != 0 ? 1 : 0;
        if (distance > result.worst) {
            result.worst = distance;
        }
        if (distance > 1) {
            std::fprintf(stderr, "  %s(%s, %s) = %s, exact value rounds to %s\n", name, hexOf(v.a).c_str(),
                         hexOf(v.b).c_str(), hexOf(fn(v.a, v.b)).c_str(), hexOf(v.expected).c_str());
        }
    }
    return result;
}

/// An error below one ulp means the result is one of the two neighbours of the exact value:
/// at most one representable value away from its correct rounding. f32 results must be the
/// correct rounding itself.
void expectVectors(const VectorStats& stats, const char* name, bool mustBeCorrectlyRounded) {
    std::printf("       %-12s %4d exact vectors, %4d correctly rounded, worst distance %llu\n", name, stats.count,
                stats.count - stats.notCorrectlyRounded, static_cast<unsigned long long>(stats.worst));
    CHECK(stats.count > 100);
    CHECK(stats.worst <= 1);
    if (mustBeCorrectlyRounded) {
        CHECK_EQ(stats.notCorrectlyRounded, 0);
    }
}

} // namespace

CYSKALYR_TEST(ExactReferenceVectors) {
    namespace ref = cyskalyr::test::reference;
#define CYSKALYR_UNARY_VECTORS(Name, fn)                                                                               \
    expectVectors(checkUnaryVectors(ref::k##Name##VectorsF64, [](f64 x) { return fn(x); }, #fn), #fn "(f64)", false);  \
    expectVectors(checkUnaryVectors(ref::k##Name##VectorsF32, [](f32 x) { return fn(x); }, #fn), #fn "(f32)", true);
#define CYSKALYR_BINARY_VECTORS(Name, fn)                                                                              \
    expectVectors(                                                                                                     \
        checkBinaryVectors(ref::k##Name##VectorsF64, [](f64 a, f64 b) { return fn(a, b); }, #fn), #fn "(f64)", false); \
    expectVectors(                                                                                                     \
        checkBinaryVectors(ref::k##Name##VectorsF32, [](f32 a, f32 b) { return fn(a, b); }, #fn), #fn "(f32)", true);
    CYSKALYR_UNARY_VECTORS(Sin, sin)
    CYSKALYR_UNARY_VECTORS(Cos, cos)
    CYSKALYR_UNARY_VECTORS(Tan, tan)
    CYSKALYR_UNARY_VECTORS(Asin, asin)
    CYSKALYR_UNARY_VECTORS(Acos, acos)
    CYSKALYR_UNARY_VECTORS(Atan, atan)
    CYSKALYR_BINARY_VECTORS(Atan2, atan2)
    CYSKALYR_UNARY_VECTORS(Exp, exp)
    CYSKALYR_UNARY_VECTORS(Log, log)
    CYSKALYR_BINARY_VECTORS(Pow, pow)
#undef CYSKALYR_UNARY_VECTORS
#undef CYSKALYR_BINARY_VECTORS
}

// ===================================================================================================
// Special values
// ===================================================================================================
namespace {

template <Real T> std::vector<T> specialValues() {
    using L = std::numeric_limits<T>;
    return {T(0),
            -T(0),
            L::denorm_min(),
            -L::denorm_min(),
            L::min(),
            -L::min(),
            T(0.5),
            T(-0.5),
            T(1),
            T(-1),
            T(2),
            T(-2),
            T(3),
            T(-3),
            T(0.75),
            T(-4),
            T(1.5),
            T(-2.5),
            T(1.0e10),
            T(-1.0e10),
            L::max(),
            -L::max(),
            L::infinity(),
            -L::infinity(),
            L::quiet_NaN(),
            nextDown(T(1)),
            nextUp(T(1)),
            -nextDown(T(1)),
            T(1.0e-10),
            T(-1.0e-10),
            T(100),
            T(-101),
            T(4503599627370496.0),
            T(-4503599627370497.0)};
}

/// The C library's result as the reference for type T. For f32 the function is evaluated in f64
/// and rounded: the float overloads are not reliable (MSVC's powf underflows to 0 where the exact
/// value rounds to the smallest subnormal).
template <Real T, typename Fn> T referenceOf(Fn fn, T x) {
    if constexpr (std::is_same_v<T, f32>) {
        return detail::narrowToF32(fn(static_cast<f64>(x)));
    } else {
        return fn(x);
    }
}

template <Real T, typename Fn> T referenceOf(Fn fn, T x, T y) {
    if constexpr (std::is_same_v<T, f32>) {
        return detail::narrowToF32(fn(static_cast<f64>(x), static_cast<f64>(y)));
    } else {
        return fn(x, y);
    }
}

/// Same class as the C library (NaN / signed infinity / signed zero), otherwise within `maxUlps`.
template <Real T> bool agreesWithStd(T actual, T expected, u64 maxUlps) {
    if (isNaN(expected)) {
        return isNaN(actual);
    }
    if (isInf(expected) || expected == T(0)) {
        return sameBits(actual, expected);
    }
    return ulpDistance(actual, expected) <= maxUlps;
}

template <Real T> void checkSpecialValues(const char* typeName) {
    const std::vector<T> values = specialValues<T>();
    // f32 results are correctly rounded most of the time and the C library's are within 1 ulp:
    // allow 1. f64: the two errors add up, allow 2.
    const u64 tolerance = std::is_same_v<T, f32> ? 1u : 2u;
    int failures = 0;
    const auto fail = [&](const char* fn, T a, T b, T actual, T expected) {
        if (++failures <= 12) {
            std::fprintf(stderr, "  %s(%s) special mismatch at (%s, %s): %s vs std %s\n", fn, typeName,
                         hexOf(a).c_str(), hexOf(b).c_str(), hexOf(actual).c_str(), hexOf(expected).c_str());
        }
    };
    for (const T rawX : values) {
        const T x = opaque(rawX);
#define CYSKALYR_CHECK_UNARY(fn)                                                                                       \
    if (const T expected = referenceOf([](f64 v) { return std::fn(v); }, x);                                           \
        !agreesWithStd(fn(x), expected, tolerance)) {                                                                  \
        fail(#fn, x, T(0), fn(x), expected);                                                                           \
    }
        CYSKALYR_CHECK_UNARY(sqrt)
        CYSKALYR_CHECK_UNARY(sin)
        CYSKALYR_CHECK_UNARY(cos)
        CYSKALYR_CHECK_UNARY(tan)
        CYSKALYR_CHECK_UNARY(asin)
        CYSKALYR_CHECK_UNARY(acos)
        CYSKALYR_CHECK_UNARY(atan)
        CYSKALYR_CHECK_UNARY(exp)
        CYSKALYR_CHECK_UNARY(log)
#undef CYSKALYR_CHECK_UNARY
        for (const T rawY : values) {
            const T y = opaque(rawY);
            const T expectedAngle = referenceOf([](f64 a, f64 b) { return std::atan2(a, b); }, x, y);
            if (!agreesWithStd(atan2(x, y), expectedAngle, tolerance)) {
                fail("atan2", x, y, atan2(x, y), expectedAngle);
            }
            const T expectedPower = referenceOf([](f64 a, f64 b) { return std::pow(a, b); }, x, y);
            if (!agreesWithStd(pow(x, y), expectedPower, tolerance)) {
                fail("pow", x, y, pow(x, y), expectedPower);
            }
        }
    }
    CHECK_EQ(failures, 0);
}

} // namespace

// NaN in, NaN out, at compile time (also guards the "> and >= only" rule, see Scalar.h).
static_assert(isNaN(sin(kNaND)) && isNaN(cos(kNaNF)) && isNaN(tan(kNaND)) && isNaN(tan(kNaNF)) &&
              isNaN(sinCos(kNaNF).cos));
static_assert(isNaN(asin(kNaND)) && isNaN(asin(kNaNF)) && isNaN(acos(kNaND)) && isNaN(acos(kNaNF)) &&
              isNaN(atan(kNaND)) && isNaN(atan(kNaNF)));
static_assert(isNaN(atan2(kNaND, 1.0)) && isNaN(atan2(1.0, kNaND)) && isNaN(atan2(kNaNF, 1.0f)) &&
              isNaN(atan2(1.0f, kNaNF)));
static_assert(isNaN(exp(kNaNF)) && isNaN(exp(kNaND)) && isNaN(log(kNaND)) && isNaN(log(kNaNF)) && isNaN(sqrt(kNaND)) &&
              isNaN(sqrt(kNaNF)));
static_assert(isNaN(pow(kNaND, 2.0)) && isNaN(pow(2.0, kNaND)) && isNaN(pow(kNaNF, 2.0f)) && isNaN(pow(2.0f, kNaNF)));

// The IEEE-754 / C Annex F table, at compile time.
static_assert(detail::toBits(sin(-0.0)) == 0x8000000000000000ull && detail::toBits(sin(-0.0f)) == 0x80000000u);
static_assert(sin(0.0) == 0.0 && cos(0.0) == 1.0 && cos(-0.0f) == 1.0f &&
              detail::toBits(tan(-0.0)) == 0x8000000000000000ull);
static_assert(isNaN(sin(kInfD)) && isNaN(cos(-kInfF)) && isNaN(tan(kInfD)) && isNaN(sin(kNaNF)) && isNaN(cos(kNaND)));
static_assert(asin(1.0) == Constants<f64>::halfPi && asin(-1.0f) == -kHalfPi && acos(1.0) == 0.0 &&
              acos(-1.0) == Constants<f64>::pi);
static_assert(acos(0.0) == Constants<f64>::halfPi && acos(0.0f) == kHalfPi && acos(-1.0f) == kPi && isNaN(asin(1.5)) &&
              isNaN(acos(-1.0001f)));
static_assert(atan(kInfD) == Constants<f64>::halfPi && atan(-kInfF) == -kHalfPi &&
              atan(1.0) == Constants<f64>::quarterPi && atan(1.0f) == kQuarterPi);
static_assert(detail::toBits(atan(-0.0)) == 0x8000000000000000ull && detail::toBits(asin(-0.0f)) == 0x80000000u);
static_assert(atan2(0.0, 1.0) == 0.0 && detail::toBits(atan2(-0.0, 1.0)) == 0x8000000000000000ull);
static_assert(atan2(0.0, -1.0) == Constants<f64>::pi && atan2(-0.0, -1.0) == -Constants<f64>::pi &&
              atan2(0.0f, -0.0f) == kPi);
static_assert(atan2(1.0, 0.0) == Constants<f64>::halfPi && atan2(-1.0f, 0.0f) == -kHalfPi &&
              atan2(1.0, 1.0) == Constants<f64>::quarterPi);
static_assert(atan2(kInfD, kInfD) == Constants<f64>::quarterPi &&
              atan2(kInfD, -kInfD) == detail::tables::kThreeQuarterPiF64);
static_assert(atan2(1.0, kInfD) == 0.0 && atan2(1.0f, -kInfF) == kPi && atan2(-kInfD, 1.0) == -Constants<f64>::halfPi);
static_assert(exp(0.0) == 1.0 && exp(-0.0f) == 1.0f && exp(kInfD) == kInfD && exp(-kInfD) == 0.0 && isNaN(exp(kNaND)));
static_assert(exp(710.0) == kInfD && exp(-746.0) == 0.0 && exp(89.0f) == kInfF && exp(-104.0f) == 0.0f &&
              exp(-745.0) == 0x1.0p-1074);
static_assert(log(1.0) == 0.0 && log(1.0f) == 0.0f && log(0.0) == -kInfD && log(-0.0f) == -kInfF && isNaN(log(-1.0)) &&
              log(kInfD) == kInfD);
static_assert(pow(2.0, 10.0) == 1024.0 && pow(2.0f, -2.0f) == 0.25f && pow(-8.0, 3.0) == -512.0 &&
              pow(-2.0f, 2.0f) == 4.0f);
static_assert(pow(kNaND, 0.0) == 1.0 && pow(1.0, kNaND) == 1.0 && pow(-1.0, kInfD) == 1.0 && isNaN(pow(-1.0, 0.5)) &&
              isNaN(pow(kNaNF, 1.0f)));
static_assert(pow(0.0, -1.0) == kInfD && pow(-0.0, -1.0) == -kInfD && pow(-0.0, -2.0) == kInfD &&
              detail::toBits(pow(-0.0, 3.0)) == 0x8000000000000000ull);
static_assert(pow(0.5, kInfD) == 0.0 && pow(0.5, -kInfD) == kInfD && pow(2.0, kInfD) == kInfD &&
              pow(2.0, -kInfD) == 0.0);
static_assert(pow(-kInfD, 3.0) == -kInfD && pow(-kInfD, 2.0) == kInfD &&
              detail::toBits(pow(-kInfD, -3.0)) == 0x8000000000000000ull && pow(kInfD, -1.0) == 0.0);
static_assert(pow(9.0, 0.5) == 3.0 && pow(4.0f, 0.5f) == 2.0f && pow(4.0, -1.0) == 0.25 && pow(1.0e200, 2.0) == kInfD &&
              pow(1.0e-200, 2.0) == 0.0);

CYSKALYR_TEST(SpecialValuesMatchTheCLibrary) {
    checkSpecialValues<f32>("f32");
    checkSpecialValues<f64>("f64");
}

CYSKALYR_TEST(PowExactCases) {
    // Powers of two over the whole range, subnormal results included.
    for (int n = -1074; n <= 1023; ++n) {
        CHECK_BITS(pow(opaque(2.0), static_cast<f64>(n)), std::ldexp(1.0, n));
        CHECK_BITS(pow(opaque(0.5), static_cast<f64>(-n)), std::ldexp(1.0, n));
    }
    for (int n = -149; n <= 127; ++n) {
        CHECK_BITS(pow(opaque(2.0f), static_cast<f32>(n)), std::ldexp(1.0f, n));
    }
    // Integer powers whose exact value is representable must come out exact.
    for (int base = 2; base <= 30; ++base) {
        f64 exact = 1.0;
        for (int n = 0; exact < 0x1.0p53; ++n, exact *= static_cast<f64>(base)) {
            CHECK_BITS(pow(opaque(static_cast<f64>(base)), static_cast<f64>(n)), exact);
            CHECK_BITS(pow(opaque(-static_cast<f64>(base)), static_cast<f64>(n)), (n & 1) != 0 ? -exact : exact);
            if (exact < 0x1.0p24) {
                CHECK_BITS(pow(opaque(static_cast<f32>(base)), static_cast<f32>(n)), static_cast<f32>(exact));
            }
        }
    }
    cysokl::Pcg32 rng(404);
    for (int i = 0; i < 20000; ++i) {
        const f64 x = opaque(std::fabs(randomLogUniform(rng, -200, 200)));
        CHECK_BITS(pow(x, 1.0), x);
        CHECK_BITS(pow(x, 2.0), x * x);
        CHECK_BITS(pow(x, -1.0), 1.0 / x);
        CHECK_BITS(pow(x, 0.5), std::sqrt(x));
        const f32 xf = opaque(static_cast<f32>(std::fabs(randomLogUniform(rng, -40, 40))));
        CHECK_BITS(pow(xf, 1.0f), xf);
        CHECK_BITS(pow(xf, 2.0f), xf * xf);
        CHECK_BITS(pow(xf, -1.0f), 1.0f / xf);
        CHECK_BITS(pow(xf, 0.5f), std::sqrt(xf));
    }
    CHECK_BITS(exp(opaque(1.0)), Constants<f64>::e);
    CHECK_BITS(exp(opaque(1.0f)), Constants<f32>::e);
    CHECK_BITS(log(opaque(Constants<f64>::e)), 1.0);
    CHECK_BITS(log(opaque(2.0)), Constants<f64>::ln2);
    CHECK_BITS(log(opaque(2.0f)), Constants<f32>::ln2);
    CHECK_BITS(log(opaque(10.0)), Constants<f64>::ln10);
}

// ===================================================================================================
// Compile time == run time
// ===================================================================================================
namespace {

template <typename T, usize N, typename Fn> constexpr std::array<T, N> mapArray(const std::array<T, N>& inputs, Fn fn) {
    std::array<T, N> outputs{};
    for (usize i = 0; i < N; ++i) {
        outputs[i] = fn(inputs[i]);
    }
    return outputs;
}

constexpr std::array<f32, 16> kAnglesF32 = {0.5f,       -1.25f, 2.75f,   0.7853982f, 1.5707964f, 3.1415927f,
                                            6.2831855f, 100.0f, -1.0e6f, 3.0e38f,    1.0e-5f,    -1.0e-20f,
                                            12345.678f, 0.1f,   -7.0f,   16777216.0f};
constexpr std::array<f64, 16> kAnglesF64 = {0.5,
                                            -1.25,
                                            2.75,
                                            0.7853981633974483,
                                            1.5707963267948966,
                                            3.141592653589793,
                                            6.283185307179586,
                                            100.0,
                                            -1.0e6,
                                            1.0e300,
                                            1.0e-5,
                                            -1.0e-200,
                                            12345.678,
                                            0.1,
                                            -7.0,
                                            9007199254740992.0};
constexpr std::array<f32, 12> kUnitF32 = {0.0f, 0.1f,   -0.25f,    0.5f, -0.70710677f, 0.75f,
                                          0.9f, -0.99f, 0.999999f, 1.0f, -1.0f,        1.0e-6f};
constexpr std::array<f64, 12> kUnitF64 = {0.0, 0.1,  -0.25, 0.5, -0.7071067811865476, 0.75, 0.9, -0.99, 0.999999999999,
                                          1.0, -1.0, 1.0e-9};
constexpr std::array<f32, 12> kPositiveF32 = {1.0e-40f, 1.0e-20f, 0.001f,     0.5f,  0.99f,      1.0f,
                                              1.01f,    2.0f,     2.7182817f, 10.0f, 12345.678f, 3.0e38f};
constexpr std::array<f64, 12> kPositiveF64 = {4.9e-324, 1.0e-300,          0.001, 0.5,       0.99,   1.0, 1.01,
                                              2.0,      2.718281828459045, 10.0,  12345.678, 1.7e308};
constexpr std::array<f32, 12> kExponentsF32 = {-100.0f, -50.0f, -10.5f, -1.0f, -1.0e-5f, 0.0f,
                                               1.0e-5f, 0.5f,   1.0f,   10.5f, 50.0f,    88.0f};
constexpr std::array<f64, 12> kExponentsF64 = {-740.0,  -700.0, -10.5, -1.0, -1.0e-10, 0.0,
                                               1.0e-10, 0.5,    1.0,   10.5, 300.0,    709.0};

// Evaluated by the compiler.
constexpr auto kSinF32 = mapArray(kAnglesF32, [](f32 x) { return sin(x); });
constexpr auto kCosF32 = mapArray(kAnglesF32, [](f32 x) { return cos(x); });
constexpr auto kTanF32 = mapArray(kAnglesF32, [](f32 x) { return tan(x); });
constexpr auto kAtanF32 = mapArray(kAnglesF32, [](f32 x) { return atan(x); });
constexpr auto kSinF64 = mapArray(kAnglesF64, [](f64 x) { return sin(x); });
constexpr auto kCosF64 = mapArray(kAnglesF64, [](f64 x) { return cos(x); });
constexpr auto kTanF64 = mapArray(kAnglesF64, [](f64 x) { return tan(x); });
constexpr auto kAtanF64 = mapArray(kAnglesF64, [](f64 x) { return atan(x); });
constexpr auto kAsinF32 = mapArray(kUnitF32, [](f32 x) { return asin(x); });
constexpr auto kAcosF32 = mapArray(kUnitF32, [](f32 x) { return acos(x); });
constexpr auto kAsinF64 = mapArray(kUnitF64, [](f64 x) { return asin(x); });
constexpr auto kAcosF64 = mapArray(kUnitF64, [](f64 x) { return acos(x); });
constexpr auto kLogF32 = mapArray(kPositiveF32, [](f32 x) { return log(x); });
constexpr auto kLogF64 = mapArray(kPositiveF64, [](f64 x) { return log(x); });
constexpr auto kSqrtF32 = mapArray(kPositiveF32, [](f32 x) { return sqrt(x); });
constexpr auto kSqrtF64 = mapArray(kPositiveF64, [](f64 x) { return sqrt(x); });
constexpr auto kExpF32 = mapArray(kExponentsF32, [](f32 x) { return exp(x); });
constexpr auto kExpF64 = mapArray(kExponentsF64, [](f64 x) { return exp(x); });
constexpr auto kPowF32 = mapArray(kPositiveF32, [](f32 x) { return pow(x, 0.37f) + pow(x, -1.75f); });
constexpr auto kPowF64 =
    mapArray(kPositiveF64, [](f64 x) { return pow(x, 0.37) + pow(1.0 + x * 1.0e-310, 12345.678); });
constexpr auto kAtan2F32 = mapArray(kAnglesF32, [](f32 x) { return atan2(x, 3.0f) + atan2(-2.0f, x); });
constexpr auto kAtan2F64 = mapArray(kAnglesF64, [](f64 x) { return atan2(x, 3.0) + atan2(-2.0, x); });
constexpr auto kFmodF64 = mapArray(kAnglesF64, [](f64 x) { return fmod(x, 0.3); });

template <typename T, usize N, typename Fn>
void expectRuntimeMatches(const std::array<T, N>& inputs, const std::array<T, N>& compileTime, Fn fn,
                          const char* name) {
    for (usize i = 0; i < N; ++i) {
        const T runtime = fn(opaque(inputs[i]));
        if (!checkSameBits(runtime, compileTime[i], name, __FILE__, __LINE__)) {
            std::fprintf(stderr, "    input %s\n", hexOf(inputs[i]).c_str());
        }
    }
}

} // namespace

CYSKALYR_TEST(CompileTimeEqualsRunTime) {
    expectRuntimeMatches(kAnglesF32, kSinF32, [](f32 x) { return sin(x); }, "sin(f32)");
    expectRuntimeMatches(kAnglesF32, kCosF32, [](f32 x) { return cos(x); }, "cos(f32)");
    expectRuntimeMatches(kAnglesF32, kTanF32, [](f32 x) { return tan(x); }, "tan(f32)");
    expectRuntimeMatches(kAnglesF32, kAtanF32, [](f32 x) { return atan(x); }, "atan(f32)");
    expectRuntimeMatches(kAnglesF64, kSinF64, [](f64 x) { return sin(x); }, "sin(f64)");
    expectRuntimeMatches(kAnglesF64, kCosF64, [](f64 x) { return cos(x); }, "cos(f64)");
    expectRuntimeMatches(kAnglesF64, kTanF64, [](f64 x) { return tan(x); }, "tan(f64)");
    expectRuntimeMatches(kAnglesF64, kAtanF64, [](f64 x) { return atan(x); }, "atan(f64)");
    expectRuntimeMatches(kUnitF32, kAsinF32, [](f32 x) { return asin(x); }, "asin(f32)");
    expectRuntimeMatches(kUnitF32, kAcosF32, [](f32 x) { return acos(x); }, "acos(f32)");
    expectRuntimeMatches(kUnitF64, kAsinF64, [](f64 x) { return asin(x); }, "asin(f64)");
    expectRuntimeMatches(kUnitF64, kAcosF64, [](f64 x) { return acos(x); }, "acos(f64)");
    expectRuntimeMatches(kPositiveF32, kLogF32, [](f32 x) { return log(x); }, "log(f32)");
    expectRuntimeMatches(kPositiveF64, kLogF64, [](f64 x) { return log(x); }, "log(f64)");
    expectRuntimeMatches(kPositiveF32, kSqrtF32, [](f32 x) { return sqrt(x); }, "sqrt(f32)");
    expectRuntimeMatches(kPositiveF64, kSqrtF64, [](f64 x) { return sqrt(x); }, "sqrt(f64)");
    expectRuntimeMatches(kExponentsF32, kExpF32, [](f32 x) { return exp(x); }, "exp(f32)");
    expectRuntimeMatches(kExponentsF64, kExpF64, [](f64 x) { return exp(x); }, "exp(f64)");
    expectRuntimeMatches(
        kPositiveF32, kPowF32, [](f32 x) { return pow(x, opaque(0.37f)) + pow(x, opaque(-1.75f)); }, "pow(f32)");
    expectRuntimeMatches(
        kPositiveF64, kPowF64, [](f64 x) { return pow(x, opaque(0.37)) + pow(1.0 + x * 1.0e-310, opaque(12345.678)); },
        "pow(f64)");
    expectRuntimeMatches(
        kAnglesF32, kAtan2F32, [](f32 x) { return atan2(x, opaque(3.0f)) + atan2(opaque(-2.0f), x); }, "atan2(f32)");
    expectRuntimeMatches(
        kAnglesF64, kAtan2F64, [](f64 x) { return atan2(x, opaque(3.0)) + atan2(opaque(-2.0), x); }, "atan2(f64)");
    expectRuntimeMatches(kAnglesF64, kFmodF64, [](f64 x) { return fmod(x, opaque(0.3)); }, "fmod(f64)");
}

// ===================================================================================================
// Cross-platform digests
// ===================================================================================================
namespace {

struct DigestCase {
    const char* name;
    u64 expected;
    u64 (*compute)();
};

template <typename Fn> u64 digestF32(u64 seed, Fn fn) {
    cysokl::Pcg32 rng(seed);
    Digest digest;
    for (int i = 0; i < 20000; ++i) {
        digest.add(fn(opaque(randomBitsF32(rng))));
        digest.add(fn(opaque(static_cast<f32>(randomRange(rng, -8.0, 8.0)))));
    }
    return digest.value();
}

template <typename Fn> u64 digestF64(u64 seed, Fn fn) {
    cysokl::Pcg32 rng(seed);
    Digest digest;
    for (int i = 0; i < 20000; ++i) {
        digest.add(fn(opaque(randomBitsF64(rng))));
        digest.add(fn(opaque(randomRange(rng, -8.0, 8.0))));
    }
    return digest.value();
}

// Reference values produced by the first validated build (MSVC x64); every other toolchain and
// CPU must reproduce them exactly. They change only if an algorithm of Math.h changes.
const DigestCase kDigests[] = {
    {"sin(f32)", 0x6AD6CE44C016DACAull, [] { return digestF32(1, [](f32 x) { return sin(x); }); }},
    {"cos(f32)", 0xB44CDCC02FB61E30ull, [] { return digestF32(2, [](f32 x) { return cos(x); }); }},
    {"tan(f32)", 0xC9674464078D0A05ull, [] { return digestF32(3, [](f32 x) { return tan(x); }); }},
    {"asin(f32)", 0x136157A2664035DEull, [] { return digestF32(4, [](f32 x) { return asin(x * 0.125f); }); }},
    {"acos(f32)", 0xAD3C63CE02FD63BAull, [] { return digestF32(5, [](f32 x) { return acos(x * 0.125f); }); }},
    {"atan(f32)", 0x2592E5893527B0C0ull, [] { return digestF32(6, [](f32 x) { return atan(x); }); }},
    {"atan2(f32)", 0x41FD2F7D2D463531ull,
     [] { return digestF32(7, [](f32 x) { return atan2(x, 1.5f) + atan2(-0.75f, x); }); }},
    {"exp(f32)", 0x0A26B4C98AEB6936ull, [] { return digestF32(8, [](f32 x) { return exp(x); }); }},
    {"log(f32)", 0xF20C6FC93173ED34ull, [] { return digestF32(9, [](f32 x) { return log(abs(x)); }); }},
    {"pow(f32)", 0x3575CCA0FF5617D7ull,
     [] { return digestF32(10, [](f32 x) { return pow(abs(x), 0.3f) + pow(1.5f, x); }); }},
    {"sqrt(f32)", 0x4CB180D62DFC9075ull, [] { return digestF32(11, [](f32 x) { return sqrt(abs(x)); }); }},
    {"sin(f64)", 0x85C5DE526840147Full, [] { return digestF64(21, [](f64 x) { return sin(x); }); }},
    {"cos(f64)", 0x096365DEA7A8642Aull, [] { return digestF64(22, [](f64 x) { return cos(x); }); }},
    {"tan(f64)", 0x2E955C1E712E1534ull, [] { return digestF64(23, [](f64 x) { return tan(x); }); }},
    {"asin(f64)", 0xCCD63EBB1B87242Dull, [] { return digestF64(24, [](f64 x) { return asin(x * 0.125); }); }},
    {"acos(f64)", 0xE474EB760DECB7CAull, [] { return digestF64(25, [](f64 x) { return acos(x * 0.125); }); }},
    {"atan(f64)", 0x08EFDBE7F0F81995ull, [] { return digestF64(26, [](f64 x) { return atan(x); }); }},
    {"atan2(f64)", 0x29E173C02A2E749Aull,
     [] { return digestF64(27, [](f64 x) { return atan2(x, 1.5) + atan2(-0.75, x); }); }},
    {"exp(f64)", 0x5616D0F35F7430EFull, [] { return digestF64(28, [](f64 x) { return exp(x); }); }},
    {"log(f64)", 0x7CB6D27485F12CF8ull, [] { return digestF64(29, [](f64 x) { return log(abs(x)); }); }},
    {"pow(f64)", 0x6B0B1F3B11D8E414ull,
     [] { return digestF64(30, [](f64 x) { return pow(abs(x), 0.3) + pow(1.5, x); }); }},
    {"sqrt(f64)", 0xA2D582BBC3498388ull, [] { return digestF64(31, [](f64 x) { return sqrt(abs(x)); }); }},
    {"fmod(f64)", 0x7329D87A8AF6AD7Full,
     [] { return digestF64(32, [](f64 x) { return fmod(x, 0.7) + wrapAngle(x); }); }},
};

} // namespace

CYSKALYR_TEST(ResultsAreIdenticalOnEveryPlatform) {
    bool printTable = false;
    for (const DigestCase& entry : kDigests) {
        const u64 actual = entry.compute();
        if (actual != entry.expected) {
            printTable = true;
        }
        CHECK_EQ(actual, entry.expected);
    }
    if (printTable) {
        for (const DigestCase& entry : kDigests) {
            std::fprintf(stderr, "    {\"%s\", 0x%016llXull,\n", entry.name,
                         static_cast<unsigned long long>(entry.compute()));
        }
    }
}

} // namespace cyskalyr::tests

int main(int argc, char** argv) {
    return cyskalyr::test::runAll("cyskalyr_scalar_math_regression", argc, argv);
}
