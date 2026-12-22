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

#include "cyskalyr/core/FastMath.h"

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

// ---------------------------------------------------------------------------------------------------
// Rounding to an integer in one conversion
// ---------------------------------------------------------------------------------------------------
namespace {

/// An integral value as an i64: ends of the range beyond them, 0 for NaN.
template <Real T> i64 integralAsI64(T integral) {
    if (std::isnan(integral)) {
        return 0;
    }
    if (integral >= T(9223372036854775808.0)) {
        return std::numeric_limits<i64>::max();
    }
    if (integral <= T(-9223372036854775808.0)) {
        return std::numeric_limits<i64>::min();
    }
    return static_cast<i64>(integral);
}

template <Real T> bool integerRoundingAgrees(T raw) {
    const T x = opaque(raw);
    bool ok = truncToI64(x) == integralAsI64(std::trunc(x)) && floorToI64(x) == integralAsI64(std::floor(x)) &&
              ceilToI64(x) == integralAsI64(std::ceil(x)) && roundToI64(x) == integralAsI64(std::round(x));
    // The same values as the float functions of the library followed by a conversion.
    ok = ok && floorToI64(x) == integralAsI64(floor(x)) && roundToI64(x) == integralAsI64(round(x));
    if (T(2147483000.0) > std::fabs(x)) { // the i32 forms require the result to fit
        ok = ok && floorToInt(x) == static_cast<i32>(std::floor(x)) && ceilToInt(x) == static_cast<i32>(std::ceil(x)) &&
             roundToInt(x) == static_cast<i32>(std::round(x));
    }
    return ok;
}

} // namespace

CYSKALYR_TEST(IntegerRoundingIsTheRoundedFloat) {
    // f32: a strided sweep of every bit pattern (all of them in exhaustive mode).
    u64 swept = 0;
    u64 wrong = 0;
    forEachF32([&](f32 x) {
        ++swept;
        wrong += integerRoundingAgrees(x) ? 0u : 1u;
    });
    CHECK_EQ(wrong, u64{0});

    // f64: every bit pattern cannot be visited. Random patterns, then the places where the
    // functions differ from one another: integers, halves and their neighbours, at every scale
    // up to the end of the i64 range.
    cysokl::Pcg32 rng(0x13A13ull);
    u64 wrongWide = 0;
    const int count = 2000000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const f64 bits = randomBitsF64(rng);
        wrongWide += integerRoundingAgrees(bits) ? 0u : 1u;
        const f64 scale = randomLogUniform(rng, -2, 64);
        const f64 sign = rng.rangeInt(0, 1) == 0 ? 1.0 : -1.0;
        const f64 half = std::floor(scale) + 0.5 * static_cast<f64>(rng.rangeInt(0, 2));
        const int steps = rng.rangeInt(-3, 3);
        f64 value = sign * half;
        for (int step = 0; step < (steps > 0 ? steps : -steps); ++step) {
            value = steps > 0 ? nextUp(value) : nextDown(value);
        }
        wrongWide += integerRoundingAgrees(value) ? 0u : 1u;
    }
    CHECK_EQ(wrongWide, u64{0});
    std::printf("       integer rounding: %llu f32 patterns and %d f64 values, no difference\n",
                static_cast<unsigned long long>(swept), 2 * count);
}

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
template <Real T> void checkClampFinite(u64 seed) {
    using Bits = detail::FloatBits<T>;
    cysokl::Pcg32 rng(seed);
    int notNumbers = 0;
    int infinities = 0;
    for (int i = 0; i < 1000000 / kWorkDivisor; ++i) {
        // Any bits at all, with one value in four among the NaN and the infinities.
        const u64 high = rng.nextU32();
        const u64 low = rng.nextU32();
        typename Bits::UInt bits = static_cast<typename Bits::UInt>((high << 32) | low);
        if (i % 4 == 0) {
            bits |= Bits::kExponentMask;
            bits = i % 8 == 0 ? static_cast<typename Bits::UInt>(bits & (Bits::kExponentMask | Bits::kSignMask)) : bits;
        }
        const T value = opaque(detail::fromBits<T>(bits));
        const T lower = static_cast<T>(-1.5);
        const T upper = static_cast<T>(40.0);
        const T fallback = static_cast<T>(3.25);
        const T result = clampFinite(value, lower, upper, fallback);
        CHECK(result >= lower && upper >= result);
        if (std::isnan(value)) {
            ++notNumbers;
            CHECK(result == fallback);
        } else {
            infinities += std::isinf(value) ? 1 : 0;
            CHECK(result == std::fmin(std::fmax(value, lower), upper));
            CHECK(sameBits(result, clamp(value, lower, upper)));
        }
    }
    CHECK(notNumbers > 1000 && infinities > 1000);
    // Both signs of zero are kept, and a range may be a single value.
    CHECK(signBit(clampFinite(opaque(-T(0)), T(-1), T(1), T(0))) && !signBit(clampFinite(opaque(T(0)), T(-1), T(1), T(0))));
    CHECK(clampFinite(opaque(T(9)), T(2), T(2), T(7)) == T(2));
}
CYSKALYR_TEST(ClampFiniteAlwaysGivesANumber) {
    checkClampFinite<f32>(0x4244ull);
    checkClampFinite<f64>(0x4245ull);
}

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

CYSKALYR_TEST(CbrtIsCorrectlyRounded) {
    // f32: computed in f64 and rounded once, against the C library's f64 cube root.
    UlpStats singleStats;
    forEachF32([&](f32 raw) {
        const f32 x = opaque(raw);
        const f64 xd = static_cast<f64>(x);
        recordF32(singleStats, cbrt(x), std::cbrt(xd), xd);
    });
    expectWithin(singleStats, kF32Bound, "cbrt(f32)");

    // f64: every exponent, subnormal numbers included, of both signs.
    cysokl::Pcg32 rng(0xCB27ull);
    UlpStats wideStats;
    int notOdd = 0;
    int notMonotonic = 0;
    const int count = 2000000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const f64 x = opaque(randomLogUniform(rng, -1073, 1023));
        const f64 root = cbrt(x);
        recordF64(wideStats, root, std::cbrt(static_cast<Extended>(x)), x);
        notOdd += sameBits(cbrt(-x), -root) ? 0 : 1;
        // The next number up has a root that is not smaller.
        const f64 next = std::nextafter(x, kInfD);
        notMonotonic += cbrt(next) >= root ? 0 : 1;
    }
    expectWithin(wideStats, kF64Bound, "cbrt(f64)");
    if (kHasExtendedReference) {
        CHECK(0.5 + 1.0e-3 >= wideStats.worst); // correctly rounded, as far as an 80-bit reference can tell
    }
    CHECK_EQ(notOdd, 0);
    CHECK_EQ(notMonotonic, 0);

    // Perfect cubes give their root exactly, whatever the scale.
    int inexact = 0;
    for (int n = 1; n <= 200000; n += (n < 4096 ? 1 : 37)) {
        const f64 root = static_cast<f64>(n);
        const f64 cube = root * root * root; // exact: below 2^53
        inexact += cbrt(opaque(cube)) == root ? 0 : 1;
        inexact += cbrt(opaque(-cube)) == -root ? 0 : 1;
        inexact += cbrt(opaque(std::ldexp(cube, 900))) == std::ldexp(root, 300) ? 0 : 1;
        inexact += cbrt(opaque(std::ldexp(cube, -1050))) == std::ldexp(root, -350) ? 0 : 1;
    }
    for (int n = 1; n <= 255; ++n) {
        const f32 root = static_cast<f32>(n);
        inexact += cbrt(opaque(root * root * root)) == root ? 0 : 1; // exact: below 2^24
        inexact += cbrt(opaque(std::ldexp(root * root * root, -120))) == std::ldexp(root, -40) ? 0 : 1;
    }
    CHECK_EQ(inexact, 0);
    // The smallest numbers.
    CHECK_BITS(cbrt(opaque(0x1.0p-1074)), 0x1.0p-358);
    CHECK_BITS(cbrt(opaque(0x1.0p-149f)), static_cast<f32>(std::cbrt(0x1.0p-149)));
    CHECK_BITS(cbrt(opaque(-0.0)), -0.0);
    CHECK_BITS(cbrt(opaque(-0.0f)), -0.0f);
}

CYSKALYR_TEST(Exp2LogsAndTanhAreAccurate) {
    // f32: computed in f64 and rounded once, against the C library's f64 functions.
    UlpStats exp2Single, log2Single, log10Single, log1pSingle, tanhSingle;
    forEachF32([&](f32 raw) {
        const f32 x = opaque(raw);
        const f64 xd = static_cast<f64>(x);
        recordF32(exp2Single, exp2(x), std::exp2(xd), xd);
        recordF32(tanhSingle, tanh(x), std::tanh(xd), xd);
        if (x > 0.0f) {
            recordF32(log2Single, log2(x), std::log2(xd), xd);
            recordF32(log10Single, log10(x), std::log10(xd), xd);
        }
        if (x > -1.0f) {
            recordF32(log1pSingle, log1p(x), std::log1p(xd), xd);
        }
    });
    expectWithin(exp2Single, kF32Bound, "exp2(f32)");
    expectWithin(log2Single, kF32Bound, "log2(f32)");
    expectWithin(log10Single, kF32Bound, "log10(f32)");
    expectWithin(log1pSingle, kF32Bound, "log1p(f32)");
    expectWithin(tanhSingle, kF32Bound, "tanh(f32)");

    cysokl::Pcg32 rng(0xE2106ull);
    UlpStats exp2Stats, log2Stats, log10Stats, log1pStats, tanhStats;
    int subnormalFailures = 0;
    const int count = 2000000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const f64 e = opaque(i % 4 == 0 ? randomLogUniform(rng, -60, 10) : randomRange(rng, -1080.0, 1030.0));
        const Extended exp2Reference = std::exp2(static_cast<Extended>(e));
        if (exp2Reference >= static_cast<Extended>(0x1.0p-1021)) {
            recordF64(exp2Stats, exp2(e), exp2Reference, e);
        } else if (ulpDistance(exp2(e), static_cast<f64>(exp2Reference)) > 2) {
            ++subnormalFailures; // gradual underflow: one extra rounding is allowed
        }
        const f64 p = opaque(std::fabs(randomLogUniform(rng, -1073, 1023)));
        recordF64(log2Stats, log2(p), std::log2(static_cast<Extended>(p)), p);
        recordF64(log10Stats, log10(p), std::log10(static_cast<Extended>(p)), p);
        const f64 q = opaque(i % 2 == 0 ? randomLogUniform(rng, -60, 60) : randomRange(rng, -1.0, 4.0));
        if (q > -1.0) {
            recordF64(log1pStats, log1p(q), std::log1p(static_cast<Extended>(q)), q);
        }
        const f64 h = opaque(i % 2 == 0 ? randomLogUniform(rng, -40, 5) : randomRange(rng, -22.0, 22.0));
        recordF64(tanhStats, tanh(h), std::tanh(static_cast<Extended>(h)), h);
    }
    expectWithin(exp2Stats, kF64Bound, "exp2(f64)");
    expectWithin(log2Stats, kF64Bound, "log2(f64)");
    expectWithin(log10Stats, kF64Bound, "log10(f64)");
    expectWithin(log1pStats, kF64Bound, "log1p(f64)");
    expectWithin(tanhStats, kF64Bound, "tanh(f64)");
    CHECK_EQ(subnormalFailures, 0);

    // Powers of two and of ten come out exactly.
    int inexact = 0;
    for (int n = -1074; n <= 1023; ++n) {
        inexact += sameBits(exp2(opaque(static_cast<f64>(n))), std::ldexp(1.0, n)) ? 0 : 1;
        inexact += sameBits(log2(opaque(std::ldexp(1.0, n))), static_cast<f64>(n)) ? 0 : 1;
    }
    for (int n = -149; n <= 127; ++n) {
        inexact += sameBits(exp2(opaque(static_cast<f32>(n))), std::ldexp(1.0f, n)) ? 0 : 1;
        inexact += sameBits(log2(opaque(std::ldexp(1.0f, n))), static_cast<f32>(n)) ? 0 : 1;
    }
    f64 powerOfTen = 1.0;
    for (int n = 0; n <= 22; ++n) { // exact up to 10^22
        inexact += sameBits(log10(opaque(powerOfTen)), static_cast<f64>(n)) ? 0 : 1;
        powerOfTen *= 10.0;
    }
    f32 powerOfTenSingle = 1.0f;
    for (int n = 0; n <= 10; ++n) { // exact up to 10^10
        inexact += sameBits(log10(opaque(powerOfTenSingle)), static_cast<f32>(n)) ? 0 : 1;
        powerOfTenSingle *= 10.0f;
    }
    CHECK_EQ(inexact, 0);
}

/// x * 2^shift rounded once to nearest even, from the integer mantissa: independent of the C
/// library, whose ldexp is not correctly rounded for subnormal results everywhere (MSVC).
f64 referenceLdexp(f64 x, int shift) {
    if (x == 0.0 || !isFinite(x)) {
        return x;
    }
    int exponent = 0;
    const f64 fraction = std::frexp(std::fabs(x), &exponent);        // [0.5, 1)
    u64 mantissa = static_cast<u64>(std::ldexp(fraction, 53));       // 53-bit integer, exact
    const long long scale = static_cast<long long>(exponent) - 53 + shift; // |x| == mantissa * 2^scale
    f64 magnitude = 0.0;
    if (scale >= -1074) {
        magnitude = scale > 1100 ? kInfD : std::ldexp(static_cast<f64>(mantissa), static_cast<int>(scale)); // exact
    } else {
        const long long drop = -1074 - scale; // bits lost below the smallest subnormal
        if (drop > 54) {
            magnitude = 0.0;
        } else {
            const u64 kept = drop >= 64 ? 0 : mantissa >> drop;
            const u64 rest = mantissa & ((u64{1} << drop) - 1);
            const u64 half = u64{1} << (drop - 1);
            mantissa = kept + ((rest > half || (rest == half && (kept & 1u) != 0)) ? 1u : 0u);
            magnitude = std::ldexp(static_cast<f64>(mantissa), -1074); // exact
        }
    }
    return std::signbit(x) ? -magnitude : magnitude;
}

CYSKALYR_TEST(LdexpAndFrexpAreExact) {
    cysokl::Pcg32 rng(0x1DE8ull);
    int wrong = 0;
    int libraryDisagrees = 0;
    for (int i = 0; i < 400000 / kWorkDivisor; ++i) {
        const f64 x = opaque(randomBitsF64(rng));
        const int shift = rng.rangeInt(-2200, 2200);
        wrong += sameBits(ldexp(x, shift), referenceLdexp(x, shift)) ? 0 : 1;
        libraryDisagrees += sameBits(std::ldexp(x, shift), referenceLdexp(x, shift)) ? 0 : 1;
        int expected = 0;
        const f64 mantissa = std::frexp(x, &expected);
        const FrexpResult<f64> parts = frexp(x);
        // The C library leaves the exponent of an infinity or a NaN unspecified: ours is 0.
        wrong += sameBits(parts.mantissa, mantissa) && (parts.exponent == expected || !isFinite(x)) ? 0 : 1;
        wrong += isFinite(x) || parts.exponent == 0 ? 0 : 1;
        wrong += !isFinite(x) || sameBits(ldexp(parts.mantissa, parts.exponent), x) ? 0 : 1;

        const f32 y = opaque(randomBitsF32(rng));
        const int shiftSingle = rng.rangeInt(-400, 400);
        // In f64 the product is exact (normal range): one rounding to f32.
        const f32 expectedSingleProduct = static_cast<f32>(std::ldexp(static_cast<f64>(y), shiftSingle));
        wrong += sameBits(ldexp(y, shiftSingle), expectedSingleProduct) ? 0 : 1;
        libraryDisagrees += sameBits(std::ldexp(y, shiftSingle), expectedSingleProduct) ? 0 : 1;
        int expectedSingle = 0;
        const f32 mantissaSingle = std::frexp(y, &expectedSingle);
        const FrexpResult<f32> partsSingle = frexp(y);
        wrong += sameBits(partsSingle.mantissa, mantissaSingle) &&
                         (partsSingle.exponent == expectedSingle || !isFinite(y))
                     ? 0
                     : 1;
    }
    std::printf("       ldexp / frexp: exact; the C library's ldexp differs on %d results\n", libraryDisagrees);
    CHECK_EQ(wrong, 0);
}

// ---------------------------------------------------------------------------------------------------
// Short kernels with a rounding test (Jalon 18): the earlier bits, faster
// ---------------------------------------------------------------------------------------------------
// The f32 functions first try a short f64 kernel and keep its result only when it is far from the
// middle of two f32 values; otherwise the earlier algorithm decides. The earlier sin is not
// correctly rounded at these four inputs: the short kernel must leave them to it (margin 256).
static_assert(detail::toBits(sin(0x1.c847eap+8f)) == detail::toBits(-0x1.5cfdccp-1f));
static_assert(detail::toBits(sin(-0x1.c847eap+8f)) == detail::toBits(0x1.5cfdccp-1f));
static_assert(detail::toBits(sin(0x1.c716dcp+12f)) == detail::toBits(-0x1.6930f4p-1f));
static_assert(detail::toBits(sin(-0x1.c716dcp+12f)) == detail::toBits(0x1.6930f4p-1f));

/// A value the compiler evaluates (the run-time result is compared with it).
#define CYSKALYR_COMPILE_TIME(expression) ([] { constexpr auto value = (expression); return value; }())

CYSKALYR_TEST(ShortKernelsKeepTheEarlierBits) {
    struct Pinned {
        f32 x;
        f32 sinX;
    };
    constexpr Pinned kHardCases[] = {{0x1.c847eap+8f, -0x1.5cfdccp-1f},
                                     {-0x1.c847eap+8f, 0x1.5cfdccp-1f},
                                     {0x1.c716dcp+12f, -0x1.6930f4p-1f},
                                     {-0x1.c716dcp+12f, 0x1.6930f4p-1f}};
    for (const Pinned& c : kHardCases) {
        CHECK_BITS(sin(opaque(c.x)), c.sinX);
        CHECK_BITS(sinCos(opaque(c.x)).sin, c.sinX);
    }
    // The sign of zero is the one of the argument (the short kernel leaves 0 to the earlier code).
    CHECK_BITS(sin(opaque(-0.0f)), -0.0f);
    CHECK_BITS(sinCos(opaque(-0.0f)).sin, -0.0f);
    CHECK_BITS(cos(opaque(-0.0f)), 1.0f);
    // Ends of the domains of the short kernels, and just outside.
    CHECK_BITS(sin(opaque(0x1.0p13f)), CYSKALYR_COMPILE_TIME(sin(0x1.0p13f)));
    CHECK_BITS(sin(opaque(0x1.000002p13f)), CYSKALYR_COMPILE_TIME(sin(0x1.000002p13f)));
    CHECK_BITS(exp(opaque(88.7f)), CYSKALYR_COMPILE_TIME(exp(88.7f)));
    CHECK_BITS(exp(opaque(-87.3f)), CYSKALYR_COMPILE_TIME(exp(-87.3f)));
    CHECK_BITS(exp2(opaque(127.99f)), CYSKALYR_COMPILE_TIME(exp2(127.99f)));
    CHECK_BITS(exp2(opaque(-126.0f)), CYSKALYR_COMPILE_TIME(exp2(-126.0f)));
    CHECK_BITS(log(opaque(0x1.0p-126f)), CYSKALYR_COMPILE_TIME(log(0x1.0p-126f)));
    CHECK_BITS(log(opaque(0x1.fffffep127f)), CYSKALYR_COMPILE_TIME(log(0x1.fffffep127f)));
    CHECK_BITS(log2(opaque(0x1.0p-127f)), -127.0f); // subnormal: the earlier code
    CHECK_BITS(log2(opaque(1.0f)), 0.0f);
    CHECK_BITS(log(opaque(1.0f)), 0.0f);
    CHECK_BITS(pow(opaque(2.0f), opaque(0.5f)), CYSKALYR_COMPILE_TIME(pow(2.0f, 0.5f)));
}

CYSKALYR_TEST(Atan2AndAcosShortKernelsKeepTheEarlierBits) {
    // atan2(f32): the short kernel takes normal |y| and |x| (Jalon 19), the earlier algorithm the
    // rest. Random bit patterns, ratios close to 1 (where the octant changes), to tan(pi/8) and
    // tan(3 pi/8) (where the reduction changes), and the boundaries of the domain.
    cysokl::Pcg32 rng(0xA7A2ull);
    int wrong = 0;
    const auto check = [&](f32 y, f32 x) {
        wrong += sameBits(atan2(opaque(y), opaque(x)), detail::atan2Earlier(y, x)) ? 0 : 1;
    };
    const int count = 400000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const f32 a = randomBitsF32(rng);
        const f32 b = randomBitsF32(rng);
        check(a, b);
        const f32 x = static_cast<f32>(randomLogUniform(rng, -130, 130)) * (i % 2 == 0 ? 1.0f : -1.0f);
        constexpr f32 kRatios[] = {1.0f, 0x1.a827ap-2f, 0x1.3504f4p+1f, 0x1.fffffep-1f, 0x1.000002p+0f};
        const f32 ratio = kRatios[i % 5] * static_cast<f32>(randomRange(rng, 0.999, 1.001));
        check(x * ratio * (i % 3 == 0 ? -1.0f : 1.0f), x);
    }
    constexpr f32 kEdges[] = {0.0f,         0x1.0p-149f,   0x1.fffffcp-127f, 0x1.0p-126f, 0x1.000002p-126f, 1.0f,
                              0x1.fffffep127f, 0x1.0p127f, kInfF,            kNaNF,       0x1.0p-64f,       0x1.0p64f};
    for (const f32 y : kEdges) {
        for (const f32 x : kEdges) {
            check(y, x);
            check(-y, x);
            check(y, -x);
            check(-y, -x);
        }
    }
    CHECK_EQ(wrong, 0);
    // acos on [0, 1): the short kernel of slerp (with FMA; acos itself without).
    int wrongAcos = 0;
    const u32 stride = 61u * static_cast<u32>(kWorkDivisor);
    for (u32 bits = 0; bits < 0x3f800000u; bits += stride) {
        const f32 c = detail::fromBits<f32>(bits);
        wrongAcos += sameBits(detail::acosShortUnit(opaque(c)), acos(c)) ? 0 : 1;
    }
    for (const f32 c : {0.5f, 0x1.fffffep-2f, 0x1.000002p-1f, 0x1.fffffep-1f, 0.0f}) {
        wrongAcos += sameBits(detail::acosShortUnit(opaque(c)), acos(c)) ? 0 : 1;
    }
    CHECK_EQ(wrongAcos, 0);
}

// ---------------------------------------------------------------------------------------------------
// cyskalyr::fast: the functions of the platform, as a choice
// ---------------------------------------------------------------------------------------------------
// In a constant expression there is no C library: the exact function is what is evaluated.
static_assert(fast::sin(0.5f) == sin(0.5f) && fast::exp2(10.0) == 1024.0 && fast::pow(2.0f, 0.5f) == pow(2.0f, 0.5f));
static_assert(fast::sinCos(0.5).sin == sin(0.5) && fast::cbrt(-8.0) == -2.0 && fast::log1p(0.0f) == 0.0f);
static_assert(fast::atan2(1.0, 1.0) == atan2(1.0, 1.0) && fast::tanh(40.0f) == 1.0f && fast::log10(1000.0) == 3.0);

/// Number of representable values between two results (0 when they are the same bits).
template <Real T> i64 lastPlaceDistance(T a, T b) {
    if (isNaN(a) || isNaN(b)) {
        return isNaN(a) && isNaN(b) ? 0 : (i64{1} << 40);
    }
    using Bits = detail::FloatBits<T>;
    const auto ordered = [](T value) {
        const auto bits = detail::toBits(value);
        const i64 magnitude = static_cast<i64>(bits & ~Bits::kSignMask);
        return (bits & Bits::kSignMask) != 0 ? -magnitude : magnitude;
    };
    const i64 difference = ordered(a) - ordered(b);
    return 0 > difference ? -difference : difference;
}

/// The fast functions are not specified to the bit: what is checked is that they ARE the same
/// functions (a few representable values from the exact ones, on every platform of the matrix)
/// and that the special values agree.
CYSKALYR_TEST(FastFunctionsAreTheSameFunctions) {
    cysokl::Pcg32 rng(0xFA57ull);
    i64 worstSingle = 0;
    i64 worstDouble = 0;
    const auto single = [&](f32 fastValue, f32 exactValue) {
        worstSingle = (max)(worstSingle, lastPlaceDistance(fastValue, exactValue));
    };
    const auto wide = [&](f64 fastValue, f64 exactValue) {
        worstDouble = (max)(worstDouble, lastPlaceDistance(fastValue, exactValue));
    };
    for (int i = 0; i < 60000 / kWorkDivisor; ++i) {
        const f64 angle = opaque(randomRange(rng, -20.0, 20.0));
        const f64 unit = opaque(randomRange(rng, -1.0, 1.0));
        const f64 other = opaque(randomRange(rng, -5.0, 5.0));
        const f64 positive = opaque(std::fabs(randomLogUniform(rng, -40, 40)));
        const f64 exponent = opaque(randomRange(rng, -30.0, 30.0));
        const f64 base = opaque(randomRange(rng, 0.05, 20.0));
        const f64 power = opaque(randomRange(rng, -6.0, 6.0));
        const f64 small = opaque(randomRange(rng, -0.9, 9.0));
        const f32 a = static_cast<f32>(angle);
        const f32 u = static_cast<f32>(unit);
        const f32 o = static_cast<f32>(other);
        const f32 p = static_cast<f32>(positive);
        const f32 e = static_cast<f32>(exponent);
        const f32 b = static_cast<f32>(base);
        const f32 w = static_cast<f32>(power);
        const f32 s = static_cast<f32>(small);

        wide(fast::sin(angle), sin(angle));
        wide(fast::cos(angle), cos(angle));
        wide(fast::tan(angle), tan(angle));
        wide(fast::sinCos(angle).cos, cos(angle));
        wide(fast::asin(unit), asin(unit));
        wide(fast::acos(unit), acos(unit));
        wide(fast::atan(other), atan(other));
        wide(fast::atan2(unit, other), atan2(unit, other));
        wide(fast::tanh(other), tanh(other));
        wide(fast::exp(exponent), exp(exponent));
        wide(fast::exp2(exponent), exp2(exponent));
        wide(fast::log(positive), log(positive));
        wide(fast::log2(positive), log2(positive));
        wide(fast::log10(positive), log10(positive));
        wide(fast::log1p(small), log1p(small));
        wide(fast::pow(base, power), pow(base, power));
        wide(fast::cbrt(other), cbrt(other));

        single(fast::sin(a), sin(a));
        single(fast::cos(a), cos(a));
        single(fast::tan(a), tan(a));
        single(fast::sinCos(a).sin, sin(a));
        single(fast::asin(u), asin(u));
        single(fast::acos(u), acos(u));
        single(fast::atan(o), atan(o));
        single(fast::atan2(u, o), atan2(u, o));
        single(fast::tanh(o), tanh(o));
        single(fast::exp(e), exp(e));
        single(fast::exp2(e), exp2(e));
        single(fast::log(p), log(p));
        single(fast::log2(p), log2(p));
        single(fast::log10(p), log10(p));
        single(fast::log1p(s), log1p(s));
        single(fast::pow(b, w), pow(b, w));
        single(fast::cbrt(o), cbrt(o));
    }
    std::printf("       fast functions: at most %lld (f32) and %lld (f64) representable values from the exact ones "
                "on this platform\n",
                static_cast<long long>(worstSingle), static_cast<long long>(worstDouble));
    CHECK(8 >= worstSingle);
    CHECK(8 >= worstDouble);
    // The special values of the C library are those of the exact functions.
    CHECK(fast::log(opaque(0.0f)) == -kInfF && isNaN(fast::acos(opaque(2.0f))) && fast::exp(opaque(-kInfD)) == 0.0);
    CHECK(isNaN(fast::log(opaque(-1.0))) && 1 >= lastPlaceDistance(fast::atan(opaque(kInfF)), atan(kInfF)) &&
          1 >= lastPlaceDistance(fast::cbrt(opaque(-27.0f)), -3.0f));
    // The polynomials of fast::sin, cos and atan2 (f32) keep the sign of zero.
    CHECK_BITS(fast::sin(opaque(-0.0f)), -0.0f);
    CHECK_BITS(fast::sinCos(opaque(-0.0f)).sin, -0.0f);
    CHECK_BITS(fast::sin(opaque(0.0f)), 0.0f);
    CHECK_BITS(fast::cos(opaque(-0.0f)), 1.0f);
    CHECK_BITS(fast::atan2(opaque(-0.0f), opaque(1.0f)), -0.0f);
    CHECK_BITS(fast::atan2(opaque(0.0f), opaque(2.0f)), 0.0f);
    // Zero and subnormal arguments take the polynomial too: same results as the exact function.
    CHECK_BITS(fast::atan2(opaque(-0.0f), opaque(-2.0f)), atan2(-0.0f, -2.0f));
    CHECK_BITS(fast::atan2(opaque(3.0f), opaque(-0.0f)), atan2(3.0f, -0.0f));
    CHECK(1 >= lastPlaceDistance(fast::atan2(opaque(-1.0e-40f), opaque(1.0f)), atan2(-1.0e-40f, 1.0f)) &&
          1 >= lastPlaceDistance(fast::atan2(opaque(1.0f), opaque(-1.0e-40f)), atan2(1.0f, -1.0e-40f)));
    CHECK(isNaN(fast::sin(opaque(kNaND))) && 1 >= lastPlaceDistance(fast::pow(opaque(2.0), 10.0), 1024.0) &&
          1 >= lastPlaceDistance(fast::exp2(opaque(-1.0f)), 0.5f));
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
    CYSKALYR_UNARY_VECTORS(Cbrt, cbrt)
    CYSKALYR_UNARY_VECTORS(Exp2, exp2)
    CYSKALYR_UNARY_VECTORS(Log2, log2)
    CYSKALYR_UNARY_VECTORS(Log10, log10)
    CYSKALYR_UNARY_VECTORS(Log1p, log1p)
    CYSKALYR_UNARY_VECTORS(Tanh, tanh)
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
static_assert(isNaN(cbrt(kNaND)) && isNaN(cbrt(kNaNF)));
static_assert(cbrt(27.0) == 3.0 && cbrt(-8.0) == -2.0 && cbrt(-125.0f) == -5.0f && cbrt(0.001f) == 0.1f);
static_assert(cbrt(0.0) == 0.0 && signBit(cbrt(-0.0)) && signBit(cbrt(-0.0f)) && !signBit(cbrt(0.0f)));
static_assert(cbrt(kInfD) == kInfD && cbrt(-kInfD) == -kInfD && cbrt(-kInfF) == -kInfF);
static_assert(cbrt(2.0) == 0x1.428a2f98d728bp+0 && cbrt(0x1.0p1023) == 0x1.0p341 && cbrt(0x1.0p-1074) == 0x1.0p-358);
static_assert(exp2(10.0) == 1024.0 && exp2(-1074.0) == 0x1.0p-1074 && exp2(1024.0) == kInfD && exp2(-1075.0) == 0.0);
static_assert(exp2(0.5f) == 0x1.6a09e6p+0f && exp2(-kInfF) == 0.0f && isNaN(exp2(kNaND)));
static_assert(log2(1024.0) == 10.0 && log2(0.125f) == -3.0f && log10(1000.0) == 3.0 && log10(kInfD) == kInfD);
static_assert(log2(0.0) == -kInfD && log10(0.0f) == -kInfF && isNaN(log2(-1.0)) && isNaN(log10(-1.0f)));
static_assert(log1p(0.0) == 0.0 && signBit(log1p(-0.0)) && log1p(-1.0) == -kInfD && isNaN(log1p(-2.0)));
static_assert(log1p(1.0e-300) == 1.0e-300 && log1p(kInfD) == kInfD && isNaN(log1p(kNaNF)));
static_assert(tanh(0.0) == 0.0 && signBit(tanh(-0.0f)) && tanh(40.0) == 1.0 && tanh(-kInfD) == -1.0);
static_assert(isNaN(tanh(kNaND)) && tanh(1.0e-300) == 1.0e-300 && tanh(-30.0f) == -1.0f);
static_assert(frexp(8.0).mantissa == 0.5 && frexp(8.0).exponent == 4 && frexp(-0.75f).mantissa == -0.75f);
static_assert(frexp(-0.75f).exponent == 0 && frexp(0x1.0p-1074).exponent == -1073 && frexp(0.0).exponent == 0);
static_assert(ldexp(0.75, 4) == 12.0 && ldexp(1.0f, -149) == 0x1.0p-149f && ldexp(1.0, 2000) == kInfD);
static_assert(ldexp(-1.0, -2000) == 0.0 && signBit(ldexp(-1.0, -2000)) && ldexp(0x1.0p-1074, 1074) == 1.0);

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
constexpr auto kCbrtF32 = mapArray(kAnglesF32, [](f32 x) { return cbrt(x); });
constexpr auto kCbrtF64 = mapArray(kAnglesF64, [](f64 x) { return cbrt(x); });
constexpr auto kCbrtWideF64 = mapArray(kPositiveF64, [](f64 x) { return cbrt(x); });
constexpr auto kExp2F32 = mapArray(kExponentsF32, [](f32 x) { return exp2(x); });
constexpr auto kExp2F64 = mapArray(kExponentsF64, [](f64 x) { return exp2(x); });
constexpr auto kLogsF32 = mapArray(kPositiveF32, [](f32 x) { return (log2(x) + log10(x)) + log1p(x); });
constexpr auto kLogsF64 = mapArray(kPositiveF64, [](f64 x) { return (log2(x) + log10(x)) + log1p(x); });
constexpr auto kTanhF32 = mapArray(kAnglesF32, [](f32 x) { return tanh(x); });
constexpr auto kTanhF64 = mapArray(kAnglesF64, [](f64 x) { return tanh(x); });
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
    expectRuntimeMatches(kAnglesF32, kCbrtF32, [](f32 x) { return cbrt(x); }, "cbrt(f32)");
    expectRuntimeMatches(kAnglesF64, kCbrtF64, [](f64 x) { return cbrt(x); }, "cbrt(f64)");
    expectRuntimeMatches(kPositiveF64, kCbrtWideF64, [](f64 x) { return cbrt(x); }, "cbrt(f64), every scale");
    expectRuntimeMatches(kExponentsF32, kExp2F32, [](f32 x) { return exp2(x); }, "exp2(f32)");
    expectRuntimeMatches(kExponentsF64, kExp2F64, [](f64 x) { return exp2(x); }, "exp2(f64)");
    expectRuntimeMatches(
        kPositiveF32, kLogsF32, [](f32 x) { return (log2(x) + log10(x)) + log1p(x); }, "log2, log10, log1p (f32)");
    expectRuntimeMatches(
        kPositiveF64, kLogsF64, [](f64 x) { return (log2(x) + log10(x)) + log1p(x); }, "log2, log10, log1p (f64)");
    expectRuntimeMatches(kAnglesF32, kTanhF32, [](f32 x) { return tanh(x); }, "tanh(f32)");
    expectRuntimeMatches(kAnglesF64, kTanhF64, [](f64 x) { return tanh(x); }, "tanh(f64)");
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
    {"cbrt(f32)", 0x3526A54309AD0D36ull, [] { return digestF32(40, [](f32 x) { return cbrt(x); }); }},
    {"cbrt(f64)", 0x3D7A62EBD4FFCAF1ull, [] { return digestF64(41, [](f64 x) { return cbrt(x); }); }},
    {"exp2(f32)", 0xA434637115D170CBull, [] { return digestF32(42, [](f32 x) { return exp2(x); }); }},
    {"exp2(f64)", 0xA6AEF540E2EFB78Dull, [] { return digestF64(43, [](f64 x) { return exp2(x); }); }},
    {"log2(f32)", 0xCAEF9D0ADF11FC1Dull, [] { return digestF32(44, [](f32 x) { return log2(abs(x)); }); }},
    {"log2(f64)", 0x340F5D9E518185B0ull, [] { return digestF64(45, [](f64 x) { return log2(abs(x)); }); }},
    {"log10(f32)", 0x7388DE2FB4A6FE87ull, [] { return digestF32(46, [](f32 x) { return log10(abs(x)); }); }},
    {"log10(f64)", 0xD0A8195F8929A8FDull, [] { return digestF64(47, [](f64 x) { return log10(abs(x)); }); }},
    {"log1p(f32)", 0x89BBF8DBB624029Bull, [] { return digestF32(48, [](f32 x) { return log1p(x); }); }},
    {"log1p(f64)", 0x1981BBE4175D98CDull, [] { return digestF64(49, [](f64 x) { return log1p(x); }); }},
    {"tanh(f32)", 0x025573394FA721C2ull, [] { return digestF32(50, [](f32 x) { return tanh(x); }); }},
    {"tanh(f64)", 0x45EB4ADE38134A3Eull, [] { return digestF64(51, [](f64 x) { return tanh(x); }); }},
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
