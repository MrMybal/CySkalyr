// CySkalyr - TestSupport.h
// Helpers shared by the regression tests: bit-exact comparisons, ULP error measurement, random
// floating-point inputs and cross-platform result digests.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include "TestHarness.h"

#include "cyskalyr/core/Approx.h"
#include "cyskalyr/core/Config.h"
#include "cyskalyr/core/Scalar.h"
#include "cyskalyr/core/detail/FloatBits.h"

#include "cysokl/hash/Hash.h"
#include "cysokl/types/Random.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>

namespace cyskalyr::test {

/// Work multiplier: unoptimised and sanitizer builds run fewer iterations of the sampled sweeps.
#if CYSOKL_DEBUG || CYSOKL_ASAN_ACTIVE || CYSOKL_TSAN_ACTIVE
inline constexpr int kWorkDivisor = 16;
#else
inline constexpr int kWorkDivisor = 1;
#endif

/// Returns `value` through a volatile object: the compiler cannot fold the computation that
/// follows, so the run-time code path is the one being tested.
template <typename T> [[nodiscard]] inline T opaque(T value) noexcept {
    volatile T barrier = value;
    return barrier;
}

/// Bit-for-bit equality; any NaN equals any NaN (sign and payload of NaN results are unspecified).
template <Real T> [[nodiscard]] inline bool sameBits(T a, T b) noexcept {
    if (isNaN(a) || isNaN(b)) {
        return isNaN(a) && isNaN(b);
    }
    return detail::toBits(a) == detail::toBits(b);
}

template <Real T> [[nodiscard]] inline std::string hexOf(T value) {
    char buffer[64];
    std::snprintf(buffer, sizeof(buffer), "%a", static_cast<double>(value));
    return buffer;
}

template <Real T> inline bool checkSameBits(T actual, T expected, const char* what, const char* file, int line) {
    ++stats().checks;
    if (sameBits(actual, expected)) {
        return true;
    }
    reportFailure(file, line, std::string(what) + "  [" + hexOf(actual) + " vs " + hexOf(expected) + "]");
    return false;
}

/// Order-dependent digest of a stream of results. NaNs are canonicalised, so the digest is the
/// same wherever the results are the same up to the unspecified NaN sign / payload.
class Digest {
  public:
    void add(u64 value) noexcept { hash_ = cysokl::hashCombine(hash_, value); }
    void add(f32 value) noexcept { add(isNaN(value) ? u64{0x7FC00000u} : u64{detail::toBits(value)}); }
    void add(f64 value) noexcept { add(isNaN(value) ? u64{0x7FF8000000000000u} : detail::toBits(value)); }
    [[nodiscard]] u64 value() const noexcept { return hash_; }

  private:
    u64 hash_ = 0x43795363616C7972ull; // "CyScalyr"
};

/// Any bit pattern: every exponent is equally likely, NaN and infinities included.
[[nodiscard]] inline f32 randomBitsF32(cysokl::Pcg32& rng) noexcept {
    return detail::fromBits<f32>(rng.nextU32());
}
[[nodiscard]] inline f64 randomBitsF64(cysokl::Pcg32& rng) noexcept {
    return detail::fromBits<f64>(rng.nextU64());
}

/// Uniform in [low, high).
[[nodiscard]] inline f64 randomRange(cysokl::Pcg32& rng, f64 low, f64 high) noexcept {
    return low + (high - low) * rng.nextDouble();
}

/// Signed value whose magnitude is log-uniform in [2^minExponent, 2^maxExponent).
[[nodiscard]] inline f64 randomLogUniform(cysokl::Pcg32& rng, int minExponent, int maxExponent) noexcept {
    const int exponent = rng.rangeInt(minExponent, maxExponent - 1);
    const f64 magnitude = std::ldexp(1.0 + rng.nextDouble(), exponent);
    return rng.nextBool() ? -magnitude : magnitude;
}

/// Spacing of the f32 values at |reference| (the ulp an f32 result is measured against).
[[nodiscard]] inline f64 ulpF32At(f64 reference) noexcept {
    const f64 magnitude = std::fabs(reference);
    if (magnitude < 0x1.0p-126) {
        return 0x1.0p-149;
    }
    int exponent = 0;
    (void)std::frexp(magnitude, &exponent); // magnitude in [2^(exponent-1), 2^exponent)
    return std::ldexp(1.0, exponent - 1 - 23);
}

/// Tracks the largest error of a function, in ulps of the result type.
struct UlpStats {
    f64 worst = 0.0;
    f64 worstInputA = 0.0;
    f64 worstInputB = 0.0;
    u64 samples = 0;
    u64 mismatchedSpecials = 0; ///< NaN / infinity where the reference has a finite value, or the reverse.

    void record(f64 errorInUlps, f64 inputA, f64 inputB = 0.0) noexcept {
        ++samples;
        if (errorInUlps > worst) {
            worst = errorInUlps;
            worstInputA = inputA;
            worstInputB = inputB;
        }
    }

    void print(const char* name) const {
        std::printf("       %-18s max error %.4f ulp over %llu samples (worst at %a, %a)\n", name, worst,
                    static_cast<unsigned long long>(samples), worstInputA, worstInputB);
    }
};

/// Records the error of an f32 result against an f64 reference (itself accurate to ~2^-29 f32 ulp).
inline void recordF32(UlpStats& stats, f32 actual, f64 reference, f64 inputA, f64 inputB = 0.0) noexcept {
    const f64 limit = 0x1.ffffffp+127; // values at or beyond this round to infinity in f32
    const bool referenceSpecial = std::isnan(reference) || std::fabs(reference) >= limit;
    if (referenceSpecial || !isFinite(actual)) {
        const bool agree = std::isnan(reference) ? isNaN(actual)
                                                 : (std::fabs(reference) >= limit
                                                        ? (isInf(actual) && signBit(actual) == std::signbit(reference))
                                                        : false);
        if (!agree) {
            ++stats.mismatchedSpecials;
            stats.worstInputA = inputA;
            stats.worstInputB = inputB;
        }
        ++stats.samples;
        return;
    }
    stats.record(std::fabs(static_cast<f64>(actual) - reference) / ulpF32At(reference), inputA, inputB);
}

} // namespace cyskalyr::test

#define CHECK_BITS(actual, expected)                                                                                   \
    ::cyskalyr::test::checkSameBits((actual), (expected), #actual " == " #expected, __FILE__, __LINE__)
