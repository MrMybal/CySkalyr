// CySkalyr - Contracts.cpp
// Jalon 0 contracts: version and CySokl linkage, floating-point environment, error codes,
// constants, scalar helpers (compile-time and run-time, against the C library where one exists),
// approximate comparisons and angle helpers.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/CySkalyr.h"

#include "cysokl/platform/Cpu.h"
#include "cysokl/types/Status.h"

#include <cmath>
#include <cstring>
#include <limits>
#include <type_traits>

// The tests live inside namespace cyskalyr so that unqualified calls (sin, floor, fmod...) name
// CySkalyr's functions: at global scope they would be ambiguous with <cmath>'s (see Math.h).
namespace cyskalyr::tests {

using namespace cyskalyr::test;

namespace {

constexpr f32 kInfF = std::numeric_limits<f32>::infinity();
constexpr f64 kInfD = std::numeric_limits<f64>::infinity();
constexpr f32 kNaNF = std::numeric_limits<f32>::quiet_NaN();
constexpr f64 kNaND = std::numeric_limits<f64>::quiet_NaN();

template <Real T> constexpr bool bitEqual(T a, T b) {
    return detail::toBits(a) == detail::toBits(b);
}

constexpr bool isIntegerValueForTest(f32 x) {
    return detail::isIntegerValue(x) || detail::isOddInteger(x);
}

} // namespace

// ---------------------------------------------------------------------------------------------------
// Compile-time contracts
// ---------------------------------------------------------------------------------------------------
// Primitives are CySokl's, not redefinitions.
static_assert(std::is_same_v<cyskalyr::f32, cysokl::f32> && std::is_same_v<cyskalyr::f64, cysokl::f64>);
static_assert(std::is_same_v<cyskalyr::u64, cysokl::u64> && std::is_same_v<cyskalyr::usize, cysokl::usize>);
static_assert(Real<f32> && Real<f64> && !Real<int> && !Real<long double>);

// Version.
static_assert(CYSKALYR_VERSION ==
              CYSKALYR_VERSION_MAJOR * 1000000 + CYSKALYR_VERSION_MINOR * 10000 + CYSKALYR_VERSION_PATCH);
static_assert(kCySkalyrVersion.major == CYSKALYR_VERSION_MAJOR && kCySkalyrVersion.minor == CYSKALYR_VERSION_MINOR);

// Error codes: CySkalyr's range inside CySokl's user codes.
static_assert(static_cast<u16>(MathError::SingularMatrix) == 0x8100);
static_assert(static_cast<u16>(cysokl::ErrorCode::UserBase) == 0x8000);
static_assert(isMathError(toErrorCode(MathError::SingularMatrix)) && isMathError(toErrorCode(MathError::OutOfDomain)));
static_assert(!isMathError(cysokl::ErrorCode::Ok) && !isMathError(static_cast<cysokl::ErrorCode>(0x8200)));
static_assert(makeStatus(MathError::DegenerateInput).code() == toErrorCode(MathError::DegenerateInput));
static_assert(!makeStatus(MathError::DegenerateInput).ok());

// Constants: exact bit patterns of the nearest representable values.
static_assert(detail::toBits(kPi) == 0x40490FDBu);
static_assert(detail::toBits(Constants<f64>::pi) == 0x400921FB54442D18ull);
static_assert(detail::toBits(Constants<f64>::e) == 0x4005BF0A8B145769ull);
static_assert(detail::toBits(Constants<f64>::sqrt2) == 0x3FF6A09E667F3BCDull);
static_assert(detail::toBits(Constants<f64>::ln2) == 0x3FE62E42FEFA39EFull);
static_assert(kTwoPi == 2.0f * kPi && kHalfPi == 0.5f * kPi && kQuarterPi == 0.25f * kPi);
static_assert(Constants<f64>::twoPi == 2.0 * Constants<f64>::pi && Constants<f64>::halfPi == 0.5 * Constants<f64>::pi);
static_assert(kEpsilon == 0x1.0p-23f && Constants<f64>::epsilon == 0x1.0p-52);

// Units: 1 world unit = 1 cm.
static_assert(kCmPerMeter == 100.0 && kCmPerKm == 100000.0);
static_assert(metersToCm(1.5) == 150.0 && cmToMeters(150.0) == 1.5);
static_assert(metersToCm(2.0f) == 200.0f && cmToMeters(250.0f) == 2.5f);
static_assert(cmToMeters(metersToCm(0.1)) == 0.1 && cmToMeters(metersToCm(1234.5678)) == 1234.5678);

// Classification.
static_assert(isNaN(kNaNF) && !isNaN(1.0f) && !isNaN(kInfF) && isNaN(kNaND));
static_assert(isInf(kInfF) && isInf(-kInfD) && !isInf(kNaNF) && !isInf(3.0e38f));
static_assert(isFinite(0.0f) && isFinite(-3.0e38f) && !isFinite(kInfD) && !isFinite(kNaND));
static_assert(signBit(-0.0f) && !signBit(0.0f) && signBit(-1.0) && !signBit(kInfD));
static_assert(bitEqual(abs(-0.0f), 0.0f) && abs(-2.5) == 2.5 && abs(-7) == 7 && abs(kInfF) == kInfF);
static_assert(bitEqual(copySign(3.0f, -0.0f), -3.0f) && bitEqual(copySign(-3.0, 1.0), 3.0));
static_assert(sign(-4.0f) == -1.0f && sign(0.0f) == 0.0f && sign(2.0) == 1.0 && sign(-3) == -1 && sign(kNaNF) == 0.0f);

// min / max / clamp (NaN: the second operand wins when the comparison fails).
static_assert((min)(1, 2) == 1 && (max)(1, 2) == 2 && (min)(3.0f, 1.0f, 2.0f) == 1.0f && (max)(3.0, 1.0, 4.0) == 4.0);
static_assert((min)(kNaNF, 1.0f) == 1.0f && isNaN((min)(1.0f, kNaNF)));
static_assert(clamp(5, 0, 3) == 3 && clamp(-1.0f, 0.0f, 1.0f) == 0.0f && clamp(0.25, 0.0, 1.0) == 0.25);
static_assert(saturate(1.5f) == 1.0f && saturate(-0.5) == 0.0 && saturate(0.75f) == 0.75f);
static_assert(square(3) == 9 && cube(-2.0f) == -8.0f);
// clampFinite: a finite result whatever the value is.
static_assert(clampFinite(0.25, 0.0, 1.0, 0.5) == 0.25 && clampFinite(-3.0f, -1.0f, 2.0f, 0.0f) == -1.0f &&
              clampFinite(7.0f, -1.0f, 2.0f, 0.0f) == 2.0f);
static_assert(clampFinite(kNaNF, -1.0f, 2.0f, 0.5f) == 0.5f && clampFinite(-kNaND, 0.0, 1.0, 0.75) == 0.75 &&
              clampFinite(kInfF, -1.0f, 2.0f, 0.0f) == 2.0f && clampFinite(-kInfF, -1.0f, 2.0f, 0.0f) == -1.0f);

// NaN at compile time. These guard the "> and >= only" rule of the headers: MSVC's constant
// evaluator returns true for < and <= when an operand is NaN.
static_assert(isNaN(trunc(kNaNF)) && isNaN(floor(kNaND)) && isNaN(ceil(kNaNF)) && isNaN(round(kNaND)) &&
              isNaN(roundEven(kNaNF)));
static_assert(isNaN(fmod(kNaND, 1.0)) && isNaN(fmod(1.0f, kNaNF)) && isNaN(mod(kNaND, 3.0)));
static_assert(clamp(kNaNF, 0.0f, 1.0f) == 0.0f && saturate(kNaND) == 0.0 && isNaN((max)(1.0, kNaND)) &&
              (max)(kNaND, 1.0) == 1.0);
static_assert(step(1.0f, kNaNF) == 1.0f && !nearlyZero(kNaNF) && !nearlyEqual(kNaND, 1.0) &&
              !nearlyEqual(1.0f, kNaNF) && isNaN(ulp(kNaNF)));
static_assert(isNaN(wrapAngle(kNaNF)) && isNaN(wrapAnglePositive(kNaND)) && isNaN(wrapDegrees(kNaNF)) &&
              isNaN(wrapDegreesPositive(kNaND)));
static_assert(!isIntegerValueForTest(kNaNF));
#if !defined(__clang__)
// Clang refuses to constant-evaluate arithmetic whose result is NaN (as it would `nan + 1`): the
// purely arithmetic helpers are checked with NaN at compile time on MSVC and GCC only.
static_assert(isNaN(fract(kNaNF)) && isNaN(wrap(kNaNF, 0.0f, 1.0f)) && isNaN(pingPong(kNaND, 2.0)) &&
              isNaN(snap(kNaNF, 0.5f)));
static_assert(isNaN(lerp(kNaNF, 1.0f, 0.5f)) && smoothstep(0.0, 1.0, kNaND) == 0.0);
static_assert(isNaN(deltaAngle(kNaNF, 1.0f)) && isNaN(moveTowards(kNaND, 1.0, 0.5)) && isNaN(radians(kNaNF)));
#endif

// Rounding, signed zeros included.
static_assert(trunc(2.7f) == 2.0f && trunc(-2.7f) == -2.0f && bitEqual(trunc(-0.3f), -0.0f));
static_assert(floor(2.7) == 2.0 && floor(-2.1) == -3.0 && bitEqual(floor(-0.0), -0.0) && floor(-0.3f) == -1.0f);
static_assert(ceil(2.1) == 3.0 && ceil(-2.9) == -2.0 && bitEqual(ceil(-0.3), -0.0) && ceil(0.3f) == 1.0f);
static_assert(round(2.5f) == 3.0f && round(-2.5f) == -3.0f && round(0.49999997f) == 0.0f &&
              bitEqual(round(-0.3), -0.0));
static_assert(roundEven(2.5f) == 2.0f && roundEven(3.5f) == 4.0f && roundEven(-2.5) == -2.0 && roundEven(-3.5) == -4.0);
static_assert(roundEven(2.4f) == 2.0f && roundEven(2.6f) == 3.0f && roundEven(0.5) == 0.0 && roundEven(1.5) == 2.0);
static_assert(floor(1.0e20f) == 1.0e20f && ceil(-1.0e300) == -1.0e300 && floor(kInfD) == kInfD && isNaN(round(kNaNF)));
static_assert(fract(2.75f) == 0.75f && fract(-0.25) == 0.75);
static_assert(floorToInt(-0.5f) == -1 && ceilToInt(0.5f) == 1 && roundToInt(2.5) == 3 && roundToInt(-2.5) == -3);
static_assert(floorToInt(-2147483648.0) == std::numeric_limits<i32>::min() && ceilToInt(2147483646.5) == 2147483647);
// The same as an i64, in one conversion; defined for every input.
static_assert(truncToI64(-2.7) == -2 && truncToI64(2.7f) == 2 && floorToI64(-2.5f) == -3 && floorToI64(2.5) == 2 &&
              ceilToI64(2.1) == 3 && ceilToI64(-2.1f) == -2 && floorToI64(-0.0) == 0 && ceilToI64(-0.25) == 0);
static_assert(roundToI64(2.5) == 3 && roundToI64(-2.5f) == -3 && roundToI64(2.4f) == 2 && roundToI64(-2.6) == -3 &&
              roundToI64(0.49999999999999994) == 0 && roundToI64(-0.49999997f) == 0 && roundToI64(0.5f) == 1);
static_assert(roundToI64(4503599627370497.0) == 4503599627370497ll && roundToI64(4503599627370495.5) == 4503599627370496ll &&
              floorToI64(9223372036854774784.0) == 9223372036854774784ll && roundToI64(16777216.0f) == 16777216);
static_assert(floorToI64(-9223372036854775808.0) == std::numeric_limits<i64>::min() &&
              ceilToI64(1.0e19) == std::numeric_limits<i64>::max() && roundToI64(-1.0e30f) == std::numeric_limits<i64>::min() &&
              truncToI64(-kInfD) == std::numeric_limits<i64>::min() && floorToI64(kInfF) == std::numeric_limits<i64>::max() &&
              truncToI64(kNaND) == 0 && floorToI64(kNaNF) == 0 && ceilToI64(kNaND) == 0 && roundToI64(kNaNF) == 0);

// Remainders.
static_assert(fmod(5.5, 2.0) == 1.5 && fmod(-5.5, 2.0) == -1.5 && fmod(5.5f, -2.0f) == 1.5f &&
              bitEqual(fmod(-4.0, 2.0), -0.0));
static_assert(isNaN(fmod(1.0, 0.0)) && isNaN(fmod(kInfD, 2.0)) && fmod(3.0, kInfD) == 3.0);
static_assert(fmod(1.0e300, 3.0) == 0.0 && fmod(0x1.0p1000, 3.0) == 1.0); // long divisions over ~1000 binary digits
static_assert(mod(-1.0f, 3.0f) == 2.0f && mod(4.0, 3.0) == 1.0 && mod(1.0, -3.0) == -2.0 && mod(-6.0, 3.0) == 0.0);
static_assert(wrap(370.0f, 0.0f, 360.0f) == 10.0f && wrap(-10.0, 0.0, 360.0) == 350.0 &&
              wrap(360.0, 0.0, 360.0) == 0.0);
static_assert(pingPong(2.5f, 2.0f) == 1.5f && pingPong(4.5, 2.0) == 0.5 && pingPong(-0.5, 2.0) == 0.5);
static_assert(snap(7.3f, 0.5f) == 7.5f && snap(-7.3, 2.0) == -8.0);

// Interpolation.
static_assert(lerp(2.0f, 6.0f, 0.25f) == 3.0f && lerp(2.0, 6.0, 0.0) == 2.0 && lerp(2.0, 6.0, 1.0) == 6.0);
static_assert(inverseLerp(2.0f, 6.0f, 3.0f) == 0.25f && remap(5.0, 0.0, 10.0, 100.0, 200.0) == 150.0);
static_assert(remapClamped(15.0f, 0.0f, 10.0f, 0.0f, 1.0f) == 1.0f && remapClamped(-5.0, 0.0, 10.0, 2.0, 4.0) == 2.0);
static_assert(step(1.0f, 0.5f) == 0.0f && step(1.0f, 1.0f) == 1.0f);
static_assert(smoothstep(0.0f, 1.0f, 0.5f) == 0.5f && smoothstep(0.0, 2.0, -1.0) == 0.0 &&
              smoothstep(0.0, 2.0, 3.0) == 1.0);
static_assert(smootherstep(0.0, 1.0, 0.5) == 0.5 && smootherstep(0.0f, 1.0f, 0.0f) == 0.0f &&
              smootherstep(0.0f, 1.0f, 1.0f) == 1.0f);
static_assert(moveTowards(0.0f, 10.0f, 3.0f) == 3.0f && moveTowards(9.0, 10.0, 3.0) == 10.0 &&
              moveTowards(0.0, -10.0, 4.0) == -4.0);

// Approximate comparisons and ulp arithmetic.
static_assert(nearlyEqual(1.0f, 1.0f + 1.0e-6f) && !nearlyEqual(1.0f, 1.001f) && nearlyEqual(1.0e10, 1.0e10 + 1.0e-3) &&
              !nearlyEqual(1.0e10, 1.0e10 + 1.0));
static_assert(nearlyEqual(kInfF, kInfF) && !nearlyEqual(kInfF, -kInfF) && !nearlyEqual(kNaNF, kNaNF) &&
              !nearlyEqual(1.0e30f, kInfF));
static_assert(nearlyZero(1.0e-7f) && !nearlyZero(1.0e-3f));
static_assert(ulpDistance(1.0f, 1.0f) == 0 && ulpDistance(1.0f, 1.0f + kEpsilon) == 1 && ulpDistance(-0.0f, 0.0f) == 0);
static_assert(ulpDistance(1.0, 1.0 - 0x1.0p-53) == 1 && ulpDistance(-1.0, -1.0 - 0x1.0p-52) == 1);
static_assert(ulpDistance(-0x1.0p-149f, 0x1.0p-149f) == 2 &&
              ulpDistance(kNaNF, 1.0f) == std::numeric_limits<u64>::max());
static_assert(ulpDistance(-kInfD, kInfD) == 2 * 0x7FF0000000000000ull);
static_assert(nearlyEqualUlps(1.0f, 1.0f + 2.0f * kEpsilon, 2) && !nearlyEqualUlps(1.0f, 1.0f + 2.0f * kEpsilon, 1));
static_assert(nextUp(1.0f) == 1.0f + kEpsilon && nextDown(1.0) == 1.0 - 0x1.0p-53 && nextUp(0.0f) == 0x1.0p-149f);
static_assert(bitEqual(nextUp(-0x1.0p-149f), -0.0f) && nextDown(0.0) == -0x1.0p-1074 &&
              nextUp(Constants<f32>::max) == kInfF);
static_assert(nextUp(kInfF) == kInfF && nextDown(kInfD) == Constants<f64>::max && isNaN(nextUp(kNaND)));
static_assert(ulp(1.0f) == kEpsilon && ulp(-1.0) == 0x1.0p-52 && ulp(0.0f) == 0x1.0p-149f &&
              ulp(Constants<f32>::max) == 0x1.0p104f);

// Angles: radians everywhere, degrees only through explicit conversions.
static_assert(radians(180.0f) == kPi && degrees(Constants<f64>::pi) == 180.0 &&
              radians(90.0) == Constants<f64>::halfPi);
static_assert(wrapAngle(0.5f) == 0.5f && wrapAngle(kPi) == kPi && wrapAngle(-kPi) == kPi);
static_assert(wrapAnglePositive(-0.0f) == 0.0f && wrapAnglePositive(0.25) == 0.25);
static_assert(wrapDegrees(190.0f) == -170.0f && wrapDegrees(-180.0) == 180.0 && wrapDegrees(540.0) == 180.0 &&
              wrapDegrees(720.0f) == 0.0f);
static_assert(wrapDegreesPositive(-90.0f) == 270.0f && wrapDegreesPositive(360.0) == 0.0 &&
              wrapDegreesPositive(725.0) == 5.0);
static_assert(180.0_deg == kPi && 90_deg == kHalfPi && 1.5_rad == 1.5f && 2_rad == 2.0f);

// ---------------------------------------------------------------------------------------------------
// Run-time tests
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(VersionAndCySoklLinkage) {
    CHECK(linkedVersion() == kCySkalyrVersion);
    CHECK(std::strcmp(versionString(), CYSKALYR_VERSION_STRING) == 0);
    CHECK(std::strcmp(versionString(), "0.12.1") == 0);
    // One CySokl per process: the headers CySkalyr was built against, the headers of this test and
    // the linked CySokl library must all be the same version.
    CHECK(builtAgainstCySoklVersion() == cysokl::kCySoklVersion);
    CHECK(cysokl::linkedVersion() == cysokl::kCySoklVersion);
    CHECK(cysokl::kCySoklVersion.isCompatibleWith(cysokl::Version{0, 2, 0}));
    std::printf("       CySkalyr %s on CySokl %s, cpu backend %s\n", versionString(), cysokl::versionString(),
                cysokl::toString(cysokl::activeCpuBackend()));
}

CYSKALYR_TEST(FloatEnvironmentIsStrict) {
    // No implicit FMA contraction and no value-changing optimisation, in this test and in the library.
    CHECK(floatEnvironmentIsStrict());
    CHECK(libraryFloatEnvironmentIsStrict());
}

CYSKALYR_TEST(ErrorCodes) {
    const cysokl::Status status = makeStatus(MathError::SingularMatrix, "matrix is singular");
    CHECK(!status.ok());
    CHECK(status.code() == toErrorCode(MathError::SingularMatrix));
    CHECK(std::strcmp(status.message(), "matrix is singular") == 0);
    CHECK(std::strcmp(cysokl::toString(status.code()), "user") == 0);
    CHECK(std::strcmp(toString(MathError::SingularMatrix), "singular_matrix") == 0);
    CHECK(std::strcmp(toString(MathError::NonFiniteInput), "non_finite_input") == 0);
    CHECK(std::strcmp(toString(MathError::DegenerateInput), "degenerate_input") == 0);
    CHECK(std::strcmp(toString(MathError::NotNormalized), "not_normalized") == 0);
    CHECK(std::strcmp(toString(MathError::OutOfDomain), "out_of_domain") == 0);
    CHECK(std::strcmp(toString(static_cast<MathError>(0x81FF)), "unknown_math_error") == 0);
    const cysokl::Result<int> failed = makeStatus(MathError::OutOfDomain);
    CHECK(!failed.ok() && isMathError(failed.code()));
}

CYSKALYR_TEST(ConstantsMatchTheCLibrary) {
    // The hexadecimal literals are the nearest values of the mathematical constants.
    CHECK_BITS(Constants<f64>::pi, std::acos(-1.0));
    CHECK_BITS(Constants<f64>::halfPi, std::asin(1.0));
    CHECK_BITS(Constants<f64>::sqrt2, std::sqrt(2.0));
    CHECK_BITS(Constants<f64>::sqrt3, std::sqrt(3.0));
    CHECK_BITS(Constants<f32>::sqrt2, std::sqrt(2.0f));
    CHECK_BITS(Constants<f32>::pi, static_cast<f32>(std::acos(-1.0)));
    CHECK_BITS(Constants<f64>::invSqrt2, std::sqrt(0.5));
    CHECK_BITS(Constants<f64>::goldenRatio, (1.0 + std::sqrt(5.0)) / 2.0);
    CHECK(nearlyEqualUlps(Constants<f64>::e, std::exp(1.0), 1));
    CHECK(nearlyEqualUlps(Constants<f64>::ln2, std::log(2.0), 1));
    CHECK(nearlyEqualUlps(Constants<f64>::ln10, std::log(10.0), 1));
    CHECK(nearlyEqualUlps(Constants<f64>::invPi * Constants<f64>::pi, 1.0, 1));
    CHECK(nearlyEqualUlps(Constants<f64>::invTwoPi * Constants<f64>::twoPi, 1.0, 1));
    CHECK(nearlyEqualUlps(Constants<f64>::degToRad * Constants<f64>::radToDeg, 1.0, 1));
    CHECK(nearlyEqualUlps(Constants<f64>::invLn2 * Constants<f64>::ln2, 1.0, 1));
    CHECK(nearlyEqualUlps(Constants<f32>::degToRad * 180.0f, kPi, 1));
    CHECK(kCmPerMeter * kMetersPerCm == 1.0);
    CHECK(kCmPerKm * kKmPerCm == 1.0);
}

namespace {

/// Interesting values for the rounding and remainder functions.
template <Real T> std::vector<T> edgeValues() {
    using L = std::numeric_limits<T>;
    std::vector<T> v = {
        T(0),          -T(0),     T(0.25),       T(-0.25),       T(0.5),         T(-0.5),         T(0.75),
        T(-0.75),      T(1),      T(-1),         T(1.5),         T(-1.5),        T(2.5),          T(-2.5),
        T(3.5),        T(-3.5),   T(1.0e6),      T(-1.0e6),      T(8388607.5),   T(-8388607.5),   T(8388608),
        T(16777216),   T(1.0e15), T(-1.0e15),    L::min(),       -L::min(),      L::denorm_min(), -L::denorm_min(),
        L::max(),      -L::max(), L::infinity(), -L::infinity(), L::quiet_NaN(), L::epsilon(),    T(0.49999997),
        T(-0.49999997)};
    v.push_back(nextDown(T(0.5)));
    v.push_back(nextUp(T(0.5)));
    v.push_back(nextDown(T(1)));
    v.push_back(nextUp(T(1)));
    v.push_back(nextDown(detail::FloatBits<T>::kIntegerThreshold));
    v.push_back(-nextDown(detail::FloatBits<T>::kIntegerThreshold));
    v.push_back(detail::FloatBits<T>::kIntegerThreshold * T(0.5) + T(0.5));
    return v;
}

template <Real T> T randomValue(cysokl::Pcg32& rng) {
    if constexpr (std::is_same_v<T, f32>) {
        return randomBitsF32(rng);
    } else {
        return randomBitsF64(rng);
    }
}

/// An integral value as an i64, the way the *ToI64 functions define it: ends of the range beyond
/// them, 0 for NaN. Written with the C library's classification only.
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

template <Real T> void checkRoundingAgainstStd(const char* typeName) {
    cysokl::Pcg32 rng(0xC0FFEEull);
    std::vector<T> values = edgeValues<T>();
    // Around the ends of the i32 and i64 ranges, and where an f64 stops holding halves.
    for (const T limit : {T(2147483648.0), T(4294967296.0), T(4503599627370496.0), T(9007199254740992.0),
                          T(9223372036854775808.0), T(18446744073709551616.0)}) {
        for (const T value : {limit, nextDown(limit), nextUp(limit), limit - T(0.5), limit + T(0.5), limit - T(1)}) {
            values.push_back(value);
            values.push_back(-value);
        }
    }
    const int randomCount = 400000 / kWorkDivisor;
    for (int i = 0; i < randomCount; ++i) {
        values.push_back(randomValue<T>(rng));
        // Values near the half-integers, where the rounding modes differ.
        values.push_back(static_cast<T>(rng.rangeInt(-2000, 2000)) * T(0.5) +
                         static_cast<T>(rng.rangeInt(-2, 2)) * std::numeric_limits<T>::epsilon());
    }
    int failures = 0;
    for (const T raw : values) {
        const T x = opaque(raw);
        bool ok = sameBits(trunc(x), std::trunc(x)) && sameBits(floor(x), std::floor(x)) &&
                  sameBits(ceil(x), std::ceil(x)) && sameBits(round(x), std::round(x)) &&
                  sameBits(roundEven(x), std::nearbyint(x)) && sameBits(abs(x), std::fabs(x)) &&
                  isNaN(x) == std::isnan(x) && isInf(x) == std::isinf(x) && isFinite(x) == std::isfinite(x) &&
                  signBit(x) == std::signbit(x) && sameBits(copySign(T(2), x), std::copysign(T(2), x));
        // The integer forms: the C library's rounding, converted by hand.
        ok = ok && truncToI64(x) == integralAsI64(std::trunc(x)) && floorToI64(x) == integralAsI64(std::floor(x)) &&
             ceilToI64(x) == integralAsI64(std::ceil(x)) && roundToI64(x) == integralAsI64(std::round(x));
        if (T(2147483000.0) > std::fabs(x)) { // the i32 forms require the result to fit
            ok = ok && floorToInt(x) == static_cast<i32>(std::floor(x)) && ceilToInt(x) == static_cast<i32>(std::ceil(x)) &&
                 roundToInt(x) == static_cast<i32>(std::round(x));
        }
        if (!ok && ++failures <= 5) {
            std::fprintf(stderr, "  rounding mismatch (%s) at %s\n", typeName, hexOf(x).c_str());
        }
    }
    CHECK_EQ(failures, 0);
}

template <Real T> void checkRemainderAgainstStd(const char* typeName) {
    cysokl::Pcg32 rng(0xF00Dull);
    const std::vector<T> edges = edgeValues<T>();
    int failures = 0;
    const auto checkPair = [&](T rawX, T rawY) {
        const T x = opaque(rawX);
        const T y = opaque(rawY);
        const T expected = std::fmod(x, y);
        // fmod() at run time, and its exact compile-time algorithm executed at run time.
        const T exact = static_cast<T>(detail::fmodExact(static_cast<f64>(x), static_cast<f64>(y)));
        if ((!sameBits(fmod(x, y), expected) || !sameBits(exact, expected)) && ++failures <= 5) {
            std::fprintf(stderr, "  fmod mismatch (%s) at %s, %s: %s / %s vs %s\n", typeName, hexOf(x).c_str(),
                         hexOf(y).c_str(), hexOf(fmod(x, y)).c_str(), hexOf(exact).c_str(), hexOf(expected).c_str());
        }
    };
    for (const T x : edges) {
        for (const T y : edges) {
            checkPair(x, y);
        }
    }
    const int randomCount = 200000 / kWorkDivisor;
    for (int i = 0; i < randomCount; ++i) {
        checkPair(randomValue<T>(rng), randomValue<T>(rng));
        // Close magnitudes: short long divisions with non-trivial remainders.
        const T x = static_cast<T>(randomLogUniform(rng, -20, 20));
        checkPair(x, x * static_cast<T>(randomRange(rng, 0.001, 3.0)));
    }
    CHECK_EQ(failures, 0);
}

} // namespace

CYSKALYR_TEST(RoundingMatchesTheCLibraryBitForBit) {
    checkRoundingAgainstStd<f32>("f32");
    checkRoundingAgainstStd<f64>("f64");
}

CYSKALYR_TEST(FmodIsExact) {
    checkRemainderAgainstStd<f32>("f32");
    checkRemainderAgainstStd<f64>("f64");
}

CYSKALYR_TEST(FlooredModuloAndWrap) {
    cysokl::Pcg32 rng(77);
    for (int i = 0; i < 20000; ++i) {
        const f64 x = randomRange(rng, -1.0e6, 1.0e6);
        const f64 y = randomRange(rng, 0.001, 1000.0) * (rng.nextBool() ? 1.0 : -1.0);
        const f64 m = mod(x, y);
        CHECK(m == 0.0 || signBit(m) == signBit(y));
        CHECK(abs(m) <= abs(y));
        const f64 low = randomRange(rng, -500.0, 500.0);
        const f64 high = low + randomRange(rng, 0.001, 1000.0);
        const f64 w = wrap(x, low, high);
        CHECK(w >= low && w < high);
        const f64 length = randomRange(rng, 0.001, 100.0);
        const f64 p = pingPong(x, length);
        CHECK(p >= 0.0 && p <= length);
    }
    CHECK_BITS(wrap(5.0f, 0.0f, 10.0f), 5.0f);
    CHECK_BITS(wrap(-0x1.0p-60, 0.0, 1.0), 0.0); // rounds up to `high`: brought back to `low`
}

CYSKALYR_TEST(InterpolationProperties) {
    cysokl::Pcg32 rng(123);
    for (int i = 0; i < 20000; ++i) {
        const f32 a = static_cast<f32>(randomRange(rng, -1000.0, 1000.0));
        const f32 b = static_cast<f32>(randomRange(rng, -1000.0, 1000.0));
        const f32 t0 = rng.nextFloat();
        const f32 t1 = rng.nextFloat();
        CHECK_BITS(lerp(a, b, 0.0f), a);
        // Monotonic in t.
        const f32 l0 = lerp(a, b, (min)(t0, t1));
        const f32 l1 = lerp(a, b, (max)(t0, t1));
        CHECK(a <= b ? l0 <= l1 : l0 >= l1);
        const f32 s = smoothstep(a, a + 1.0f + abs(b), a + t0 * (1.0f + abs(b)));
        CHECK(s >= 0.0f && s <= 1.0f);
        const f32 moved = moveTowards(a, b, 10.0f);
        CHECK(abs(moved - a) <= 10.0f * 1.0001f && abs(b - moved) <= abs(b - a));
    }
}

CYSKALYR_TEST(UlpArithmeticMatchesNextafter) {
    cysokl::Pcg32 rng(999);
    const int count = 200000 / kWorkDivisor;
    int failures = 0;
    for (int i = 0; i < count; ++i) {
        const f32 xf = opaque(randomBitsF32(rng));
        const f64 xd = opaque(randomBitsF64(rng));
        const bool ok =
            sameBits(nextUp(xf), std::nextafter(xf, kInfF)) && sameBits(nextDown(xf), std::nextafter(xf, -kInfF)) &&
            sameBits(nextUp(xd), std::nextafter(xd, kInfD)) && sameBits(nextDown(xd), std::nextafter(xd, -kInfD));
        if (!ok) {
            ++failures;
        }
        if (isFinite(xf) && isFinite(nextUp(xf))) {
            CHECK(ulpDistance(xf, nextUp(xf)) == 1u);
            CHECK(ulpDistance(nextUp(nextUp(xf)), xf) == 2u);
        }
    }
    CHECK_EQ(failures, 0);
    // nextUp(-0) is the smallest positive value, like nextafter.
    CHECK_BITS(nextUp(-0.0f), std::nextafter(-0.0f, kInfF));
    CHECK_BITS(nextDown(0.0), std::nextafter(0.0, -kInfD));
    CHECK(!nearlyEqualUlps(kNaND, kNaND, std::numeric_limits<u64>::max() - 1));
}

CYSKALYR_TEST(AngleHelpers) {
    cysokl::Pcg32 rng(31415);
    for (int i = 0; i < 50000; ++i) {
        const f64 angle = randomRange(rng, -1000.0, 1000.0);
        const f64 wrapped = wrapAngle(angle);
        CHECK(wrapped > -Constants<f64>::pi && wrapped <= Constants<f64>::pi);
        // Same direction: the difference is a multiple of 2 pi.
        const f64 turns = (angle - wrapped) / Constants<f64>::twoPi;
        CHECK(nearlyEqual(turns, round(turns), 1.0e-9, 0.0));
        const f64 positive = wrapAnglePositive(angle);
        CHECK(positive >= 0.0 && positive < Constants<f64>::twoPi);

        const f32 degreesValue = static_cast<f32>(rng.rangeInt(-100000, 100000)) * 0.25f;
        const f32 wrappedDegrees = wrapDegrees(degreesValue);
        CHECK(wrappedDegrees > -180.0f && wrappedDegrees <= 180.0f);
        // Exact: quarter degrees stay quarter degrees, and the turn count is an integer.
        const f32 turnsF = (degreesValue - wrappedDegrees) / 360.0f;
        CHECK_BITS(turnsF, round(turnsF));
        const f32 positiveDegrees = wrapDegreesPositive(degreesValue);
        CHECK(positiveDegrees >= 0.0f && positiveDegrees < 360.0f);

        const f64 from = randomRange(rng, -10.0, 10.0);
        const f64 to = randomRange(rng, -10.0, 10.0);
        const f64 delta = deltaAngle(from, to);
        CHECK(delta > -Constants<f64>::pi && delta <= Constants<f64>::pi);
        CHECK(nearlyEqual(wrapAngle(from + delta), wrapAngle(to), 1.0e-9, 0.0) ||
              nearlyEqual(abs(wrapAngle(from + delta) - wrapAngle(to)), Constants<f64>::twoPi, 1.0e-9, 0.0));
        CHECK(nearlyEqual(lerpAngle(from, to, 0.0), from, 0.0, 0.0));
    }
    CHECK_BITS(radians(opaque(180.0f)), kPi);
    CHECK_BITS(degrees(opaque(Constants<f64>::halfPi)), 90.0);
    CHECK(deltaAngle(radians(350.0f), radians(10.0f)) > 0.0f); // shortest way crosses 0
    CHECK(nearlyEqual(deltaAngle(radians(350.0f), radians(10.0f)), radians(20.0f), 1.0e-5f, 0.0f));
}

} // namespace cyskalyr::tests

int main(int argc, char** argv) {
    return cyskalyr::test::runAll("cyskalyr_contracts", argc, argv);
}
