// CySkalyr - LinearAlgebraRegression.cpp
// Jalon 1: Vec2 / Vec3 / Vec4 and their f64 and i32 variants.
//
// - Layout contracts and every operation at compile time (static_assert).
// - Vec4 (f32) at run time goes through the SIMD layer: its results are compared bit for bit
//   with the same expressions evaluated by the compiler (constant evaluation uses the scalar
//   path) and with scalar reference formulas on large random inputs.
// - Algebraic properties, normalisation accuracy, geometry helpers, hashing and type identity.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/core/Angle.h"
#include "cyskalyr/linear/Vec2.h"
#include "cyskalyr/linear/Vec3.h"
#include "cyskalyr/linear/Vec4.h"

#include "cysokl/containers/HashMap.h"
#include "cysokl/hash/Hasher.h"
#include "cysokl/types/TypeId.h"

#include <array>
#include <cmath>
#include <limits>
#include <type_traits>

namespace cyskalyr::tests {

using namespace cyskalyr::test;

namespace {

constexpr f32 kNaNF = std::numeric_limits<f32>::quiet_NaN();
constexpr f32 kInfF = std::numeric_limits<f32>::infinity();

template <VecComponent T> TVec2<T> opaqueVec(const TVec2<T>& v) {
    return {opaque(v.x), opaque(v.y)};
}
template <VecComponent T> TVec3<T> opaqueVec(const TVec3<T>& v) {
    return {opaque(v.x), opaque(v.y), opaque(v.z)};
}
template <VecComponent T> TVec4<T> opaqueVec(const TVec4<T>& v) {
    return {opaque(v.x), opaque(v.y), opaque(v.z), opaque(v.w)};
}

template <Real T> bool sameBits(const TVec2<T>& a, const TVec2<T>& b) {
    return test::sameBits(a.x, b.x) && test::sameBits(a.y, b.y);
}
template <Real T> bool sameBits(const TVec3<T>& a, const TVec3<T>& b) {
    return test::sameBits(a.x, b.x) && test::sameBits(a.y, b.y) && test::sameBits(a.z, b.z);
}
template <Real T> bool sameBits(const TVec4<T>& a, const TVec4<T>& b) {
    return test::sameBits(a.x, b.x) && test::sameBits(a.y, b.y) && test::sameBits(a.z, b.z) && test::sameBits(a.w, b.w);
}

bool sameBits(f32 a, f32 b) {
    return test::sameBits(a, b);
}

/// One individually rounded f32 operation (volatile barrier: no fusing, no reordering).
f32 exact(f32 value) {
    return opaque(value);
}

} // namespace

// ===================================================================================================
// Compile-time contracts
// ===================================================================================================
// Layout: no padding, SIMD alignment for Vec4 only.
static_assert(sizeof(Vec2) == 8 && sizeof(Vec3) == 12 && sizeof(Vec4) == 16);
static_assert(sizeof(DVec2) == 16 && sizeof(DVec3) == 24 && sizeof(DVec4) == 32);
static_assert(sizeof(IVec2) == 8 && sizeof(IVec3) == 12 && sizeof(IVec4) == 16);
static_assert(alignof(Vec2) == 4 && alignof(Vec3) == 4 && alignof(Vec4) == 16 && alignof(DVec4) == 8 &&
              alignof(IVec4) == 4);
static_assert(offsetof(Vec3, y) == 4 && offsetof(Vec3, z) == 8 && offsetof(Vec4, w) == 12 && offsetof(DVec3, z) == 16);
static_assert(std::is_trivially_copyable_v<Vec2> && std::is_trivially_copyable_v<Vec3> &&
              std::is_trivially_copyable_v<Vec4>);
static_assert(std::is_trivially_copyable_v<DVec3> && std::is_trivially_copyable_v<IVec3> &&
              std::is_standard_layout_v<DVec4>);
static_assert(std::is_same_v<Vec3, TVec3<f32>> && std::is_same_v<DVec3, TVec3<f64>> &&
              std::is_same_v<IVec3, TVec3<i32>>);

// Construction and constants: zero by default.
static_assert(Vec2{} == Vec2{0.0f, 0.0f} && Vec3{} == Vec3::zero() && Vec4{} == Vec4::zero() &&
              IVec3{} == IVec3{0, 0, 0});
static_assert(Vec3(2.0f) == Vec3{2.0f, 2.0f, 2.0f} && Vec4(1.0f) == Vec4::one() && DVec2(3.0) == DVec2{3.0, 3.0});
static_assert(Vec3(Vec2{1.0f, 2.0f}, 3.0f) == Vec3{1.0f, 2.0f, 3.0f} &&
              Vec4(Vec3{1.0f, 2.0f, 3.0f}, 4.0f) == Vec4{1.0f, 2.0f, 3.0f, 4.0f});
static_assert(Vec4{1.0f, 2.0f, 3.0f, 4.0f}.xyz() == Vec3{1.0f, 2.0f, 3.0f} &&
              Vec3{1.0f, 2.0f, 3.0f}.xy() == Vec2{1.0f, 2.0f});
static_assert(Vec2::unitX() + Vec2::unitY() == Vec2::one() &&
              Vec4::unitX() + Vec4::unitY() + Vec4::unitZ() + Vec4::unitW() == Vec4::one());
static_assert(Vec3{1.0f, 2.0f, 3.0f}[0] == 1.0f && Vec3{1.0f, 2.0f, 3.0f}[2] == 3.0f &&
              Vec4{1.0f, 2.0f, 3.0f, 4.0f}[3] == 4.0f);

// Conversions between component types.
static_assert(DVec3(Vec3{1.5f, -2.25f, 3.0f}) == DVec3{1.5, -2.25, 3.0} &&
              Vec3(DVec3{0.5, 0.25, -4.0}) == Vec3{0.5f, 0.25f, -4.0f});
static_assert(IVec3(Vec3{1.9f, -1.9f, 0.5f}) == IVec3{1, -1, 0} && Vec2(IVec2{3, -4}) == Vec2{3.0f, -4.0f});
static_assert(Vec4(DVec4{1.0, 2.0, 3.0, 4.0}) == Vec4{1.0f, 2.0f, 3.0f, 4.0f} &&
              IVec4(DVec4{1.5, 2.5, -3.5, 4.0}) == IVec4{1, 2, -3, 4});

// Cyngine's frame: left-handed, +X forward, +Y right, +Z up.
static_assert(Vec3::forward() == Vec3{1.0f, 0.0f, 0.0f} && Vec3::right() == Vec3{0.0f, 1.0f, 0.0f} &&
              Vec3::up() == Vec3{0.0f, 0.0f, 1.0f});
static_assert(Vec3::backward() == -Vec3::forward() && Vec3::left() == -Vec3::right() && Vec3::down() == -Vec3::up());
static_assert(cross(Vec3::forward(), Vec3::right()) == Vec3::up() &&
              cross(DVec3::forward(), DVec3::right()) == DVec3::up());
static_assert(cross(Vec3::right(), Vec3::forward()) == Vec3::down() &&
              cross(IVec3{1, 0, 0}, IVec3{0, 1, 0}) == IVec3{0, 0, 1});

// Arithmetic.
static_assert(Vec2{1.0f, 2.0f} + Vec2{3.0f, 4.0f} == Vec2{4.0f, 6.0f} &&
              Vec2{5.0f, 6.0f} - Vec2{1.0f, 2.0f} == Vec2{4.0f, 4.0f});
static_assert(Vec3{1.0f, 2.0f, 3.0f} * Vec3{2.0f, 3.0f, 4.0f} == Vec3{2.0f, 6.0f, 12.0f} &&
              Vec3{8.0f, 6.0f, 4.0f} / Vec3{2.0f, 3.0f, 4.0f} == Vec3{4.0f, 2.0f, 1.0f});
static_assert(Vec4{1.0f, 2.0f, 3.0f, 4.0f} * 2.0f == Vec4{2.0f, 4.0f, 6.0f, 8.0f} &&
              2.0f * Vec4{1.0f, 2.0f, 3.0f, 4.0f} == Vec4{2.0f, 4.0f, 6.0f, 8.0f});
static_assert(Vec4{2.0f, 4.0f, 6.0f, 8.0f} / 2.0f == Vec4{1.0f, 2.0f, 3.0f, 4.0f} &&
              -Vec4{1.0f, -2.0f, 0.0f, 4.0f} == Vec4{-1.0f, 2.0f, 0.0f, -4.0f});
static_assert(Vec4{1.0f, 2.0f, 3.0f, 4.0f} + Vec4{4.0f, 3.0f, 2.0f, 1.0f} == Vec4(5.0f) &&
              Vec4{1.0f, 2.0f, 3.0f, 4.0f} - Vec4::one() == Vec4{0.0f, 1.0f, 2.0f, 3.0f});
static_assert(Vec4{1.0f, 2.0f, 3.0f, 4.0f} * Vec4{2.0f, 2.0f, 2.0f, 0.5f} == Vec4{2.0f, 4.0f, 6.0f, 2.0f} &&
              Vec4{1.0f, 2.0f, 3.0f, 4.0f} / Vec4{1.0f, 2.0f, 3.0f, 4.0f} == Vec4::one());
static_assert(IVec3{7, -8, 9} / IVec3{2, 2, 2} == IVec3{3, -4, 4} && IVec2{3, 4} * 2 == IVec2{6, 8} &&
              -IVec4{1, -2, 3, -4} == IVec4{-1, 2, -3, 4});
static_assert(DVec3{1.0, 2.0, 3.0} * 0.5 == DVec3{0.5, 1.0, 1.5} &&
              DVec4{1.0, 2.0, 3.0, 4.0} + DVec4::one() == DVec4{2.0, 3.0, 4.0, 5.0});
constexpr Vec3 compoundAssign() {
    Vec3 v{1.0f, 2.0f, 3.0f};
    v += Vec3::one();
    v *= 2.0f;
    v -= Vec3{1.0f, 0.0f, 0.0f};
    v /= Vec3{1.0f, 2.0f, 4.0f};
    v *= Vec3{2.0f, 2.0f, 2.0f};
    v /= 2.0f;
    v[1] = 9.0f;
    return v;
}
static_assert(compoundAssign() == Vec3{3.0f, 9.0f, 2.0f});

// Products, lengths, normalisation.
static_assert(dot(Vec2{1.0f, 2.0f}, Vec2{3.0f, 4.0f}) == 11.0f && cross(Vec2{1.0f, 0.0f}, Vec2{0.0f, 1.0f}) == 1.0f);
static_assert(dot(Vec3{1.0f, 2.0f, 3.0f}, Vec3{4.0f, 5.0f, 6.0f}) == 32.0f &&
              dot(Vec4{1.0f, 2.0f, 3.0f, 4.0f}, Vec4{5.0f, 6.0f, 7.0f, 8.0f}) == 70.0f);
static_assert(dot(IVec3{1, 2, 3}, IVec3{4, 5, 6}) == 32 && lengthSquared(IVec2{3, 4}) == 25 &&
              distanceSquared(IVec3{1, 1, 1}, IVec3{2, 3, 4}) == 14);
static_assert(cross(Vec3{1.0f, 2.0f, 3.0f}, Vec3{4.0f, 5.0f, 6.0f}) == Vec3{-3.0f, 6.0f, -3.0f});
static_assert(length(Vec2{3.0f, 4.0f}) == 5.0f && length(Vec3{2.0f, 3.0f, 6.0f}) == 7.0f &&
              length(Vec4{1.0f, 1.0f, 1.0f, 1.0f}) == 2.0f);
static_assert(length(DVec3{2.0, 3.0, 6.0}) == 7.0 && distance(Vec3{1.0f, 1.0f, 1.0f}, Vec3{3.0f, 4.0f, 7.0f}) == 7.0f &&
              distance(DVec2{0.0, 0.0}, DVec2{3.0, 4.0}) == 5.0);
static_assert(normalize(Vec2{3.0f, 4.0f}) == Vec2{0.6f, 0.8f} && normalize(Vec3{0.0f, 0.0f, 5.0f}) == Vec3::up());
static_assert(normalize(Vec4{2.0f, 0.0f, 0.0f, 0.0f}) == Vec4::unitX() &&
              normalize(DVec3{3.0, 0.0, 4.0}) == DVec3{0.6, 0.0, 0.8});
static_assert(normalizeOr(Vec3::zero(), Vec3::up()) == Vec3::up() &&
              normalizeOr(Vec3{0.0f, 2.0f, 0.0f}, Vec3::up()) == Vec3::right());
static_assert(normalizeOr(Vec3{1.0e-30f, 0.0f, 0.0f}, Vec3::up()) == Vec3::up()); // the square underflows
static_assert(isNormalized(Vec3::up()) && !isNormalized(Vec3{1.0f, 1.0f, 0.0f}) && isNormalized(DVec4::unitW()));

// Component-wise functions.
static_assert((min)(Vec3{1.0f, 5.0f, 3.0f}, Vec3{2.0f, 4.0f, 3.0f}) == Vec3{1.0f, 4.0f, 3.0f} &&
              (max)(Vec2{1.0f, 5.0f}, Vec2{2.0f, 4.0f}) == Vec2{2.0f, 5.0f});
static_assert((min)(Vec4{1.0f, 5.0f, 3.0f, -1.0f}, Vec4{2.0f, 4.0f, 3.0f, 0.0f}) == Vec4{1.0f, 4.0f, 3.0f, -1.0f});
static_assert((max)(Vec4{1.0f, 5.0f, 3.0f, -1.0f}, Vec4{2.0f, 4.0f, 3.0f, 0.0f}) == Vec4{2.0f, 5.0f, 3.0f, 0.0f});
static_assert(clamp(Vec3{-1.0f, 0.5f, 2.0f}, Vec3::zero(), Vec3::one()) == Vec3{0.0f, 0.5f, 1.0f} &&
              clamp(IVec2{-5, 9}, IVec2{0, 0}, IVec2{4, 4}) == IVec2{0, 4});
static_assert(saturate(Vec4{-1.0f, 0.25f, 2.0f, 1.0f}) == Vec4{0.0f, 0.25f, 1.0f, 1.0f} &&
              saturate(Vec2{-1.0f, 2.0f}) == Vec2{0.0f, 1.0f});
static_assert(abs(Vec3{-1.0f, 2.0f, -3.0f}) == Vec3{1.0f, 2.0f, 3.0f} &&
              abs(IVec4{-1, 2, -3, 4}) == IVec4{1, 2, 3, 4} &&
              abs(Vec4{-1.0f, 2.0f, -0.0f, -4.0f}) == Vec4{1.0f, 2.0f, 0.0f, 4.0f});
static_assert(minComponent(Vec3{3.0f, -1.0f, 2.0f}) == -1.0f && maxComponent(Vec4{3.0f, -1.0f, 2.0f, 7.0f}) == 7.0f &&
              minComponent(IVec2{4, 2}) == 2 && maxComponent(Vec2{4.0f, 2.0f}) == 4.0f);
static_assert(floor(Vec3{1.5f, -1.5f, 2.0f}) == Vec3{1.0f, -2.0f, 2.0f} &&
              ceil(Vec2{1.5f, -1.5f}) == Vec2{2.0f, -1.0f});
static_assert(round(Vec4{0.5f, 1.5f, -0.5f, 2.4f}) == Vec4{1.0f, 2.0f, -1.0f, 2.0f} &&
              trunc(DVec3{1.9, -1.9, 0.1}) == DVec3{1.0, -1.0, 0.0} &&
              fract(Vec2{1.25f, -0.25f}) == Vec2{0.25f, 0.75f});
static_assert(lerp(Vec2{0.0f, 10.0f}, Vec2{10.0f, 20.0f}, 0.5f) == Vec2{5.0f, 15.0f} &&
              lerp(Vec3::zero(), Vec3{2.0f, 4.0f, 8.0f}, 0.25f) == Vec3{0.5f, 1.0f, 2.0f});
static_assert(lerp(Vec4::zero(), Vec4{4.0f, 8.0f, 12.0f, 16.0f}, 0.25f) == Vec4{1.0f, 2.0f, 3.0f, 4.0f} &&
              lerp(DVec4::one(), DVec4(3.0), 0.5) == DVec4(2.0));

// Classification and approximate comparison.
static_assert(isNaN(Vec3{0.0f, kNaNF, 0.0f}) && !isNaN(Vec3::one()) && isFinite(Vec4::one()) &&
              !isFinite(Vec4{0.0f, 0.0f, kInfF, 0.0f}) && !isFinite(Vec2{kNaNF, 0.0f}));
static_assert(nearlyEqual(Vec3{1.0f, 2.0f, 3.0f}, Vec3{1.0f, 2.0f, 3.000001f}) &&
              !nearlyEqual(Vec3{1.0f, 2.0f, 3.0f}, Vec3{1.0f, 2.0f, 3.1f}));
static_assert(nearlyZero(Vec4{1.0e-8f, 0.0f, -1.0e-8f, 0.0f}) && !nearlyZero(Vec2{0.0f, 0.1f}) &&
              nearlyEqual(DVec2{1.0, 2.0}, DVec2{1.0, 2.0}));
static_assert(Vec3{0.0f, 0.0f, 0.0f} == Vec3{-0.0f, 0.0f, -0.0f} &&
              !(Vec3{kNaNF, 0.0f, 0.0f} == Vec3{kNaNF, 0.0f, 0.0f}) && Vec2{1.0f, 2.0f} != Vec2{1.0f, 3.0f});

// Geometry helpers.
static_assert(perpendicular(Vec2{1.0f, 0.0f}) == Vec2{0.0f, 1.0f} && perpendicular(IVec2{3, 4}) == IVec2{-4, 3});
static_assert(reflect(Vec3{1.0f, 0.0f, -1.0f}, Vec3::up()) == Vec3{1.0f, 0.0f, 1.0f} &&
              reflect(Vec2{1.0f, -1.0f}, Vec2::unitY()) == Vec2{1.0f, 1.0f});
static_assert(project(Vec3{2.0f, 3.0f, 4.0f}, Vec3{0.0f, 0.0f, 2.0f}) == Vec3{0.0f, 0.0f, 4.0f} &&
              reject(Vec3{2.0f, 3.0f, 4.0f}, Vec3::up()) == Vec3{2.0f, 3.0f, 0.0f});
static_assert(project(Vec2{3.0f, 4.0f}, Vec2::unitX()) == Vec2{3.0f, 0.0f} &&
              reject(Vec2{3.0f, 4.0f}, Vec2::unitX()) == Vec2{0.0f, 4.0f});
static_assert(angleBetween(Vec3::forward(), Vec3::right()) == kHalfPi && angleBetween(Vec3::up(), Vec3::up()) == 0.0f &&
              angleBetween(Vec3::up(), Vec3::down()) == kPi);
static_assert(angleBetween(DVec3::forward(), DVec3{1.0, 1.0, 0.0}) == Constants<f64>::quarterPi);
static_assert(angle(Vec2::unitY()) == kHalfPi && angle(Vec2{-1.0f, 0.0f}) == kPi && fromAngle(0.0f) == Vec2::unitX());
static_assert(dot(anyPerpendicular(Vec3{1.0f, 2.0f, 3.0f}), Vec3{1.0f, 2.0f, 3.0f}) == 0.0f &&
              dot(anyPerpendicular(Vec3::up()), Vec3::up()) == 0.0f);
static_assert(anyPerpendicular(Vec3::forward()) != Vec3::zero() && anyPerpendicular(Vec3::up()) != Vec3::zero() &&
              anyPerpendicular(Vec3::right()) != Vec3::zero());

// Hashing (constexpr, consistent with ==) and stable type names.
static_assert(Vec3{1.0f, 2.0f, 3.0f}.hash() == Vec3{1.0f, 2.0f, 3.0f}.hash() &&
              Vec3{0.0f, 0.0f, 0.0f}.hash() == Vec3{-0.0f, -0.0f, 0.0f}.hash());
static_assert(Vec3{1.0f, 2.0f, 3.0f}.hash() != Vec3{3.0f, 2.0f, 1.0f}.hash() &&
              IVec2{1, 2}.hash() != IVec2{2, 1}.hash());
static_assert(cysokl::hashOf(Vec4{1.0f, 2.0f, 3.0f, 4.0f}) == Vec4{1.0f, 2.0f, 3.0f, 4.0f}.hash() &&
              cysokl::Hashable<DVec3> && cysokl::Hashable<IVec4>);
static_assert(cysokl::typeName<Vec2>() == "CySkalyr.Vec2" && cysokl::typeName<Vec3>() == "CySkalyr.Vec3" &&
              cysokl::typeName<Vec4>() == "CySkalyr.Vec4");
static_assert(cysokl::typeName<DVec2>() == "CySkalyr.DVec2" && cysokl::typeName<DVec3>() == "CySkalyr.DVec3" &&
              cysokl::typeName<DVec4>() == "CySkalyr.DVec4");
static_assert(cysokl::typeName<IVec2>() == "CySkalyr.IVec2" && cysokl::typeName<IVec3>() == "CySkalyr.IVec3" &&
              cysokl::typeName<IVec4>() == "CySkalyr.IVec4");
static_assert(cysokl::typeId<Vec3>() == cysokl::TypeId::fromName("CySkalyr.Vec3") &&
              cysokl::typeId<Vec3>() != cysokl::typeId<DVec3>());

// ===================================================================================================
// Vec4 (f32): the SIMD path equals the compile-time path
// ===================================================================================================
namespace {

constexpr usize kCaseCount = 96;

constexpr f32 caseComponent(cysokl::Pcg32& rng) {
    // Moderate magnitudes, exactly representable: nothing overflows and nothing is NaN.
    return static_cast<f32>(rng.rangeInt(-4000, 4000)) * 0.03125f;
}

constexpr std::array<Vec4, kCaseCount> makeCases(u64 seed) {
    cysokl::Pcg32 rng(seed);
    std::array<Vec4, kCaseCount> cases{};
    for (Vec4& v : cases) {
        v = Vec4{caseComponent(rng), caseComponent(rng), caseComponent(rng), caseComponent(rng)};
    }
    return cases;
}

constexpr std::array<Vec4, kCaseCount> kCasesA = makeCases(1001);
constexpr std::array<Vec4, kCaseCount> kCasesB = makeCases(2002);

template <typename R, typename Fn> constexpr std::array<R, kCaseCount> evaluate(Fn fn) {
    std::array<R, kCaseCount> results{};
    for (usize i = 0; i < kCaseCount; ++i) {
        results[i] = fn(kCasesA[i], kCasesB[i]);
    }
    return results;
}

/// The case components are multiples of 1/32: adding 1/64 leaves no zero component.
constexpr Vec4 nonZero(const Vec4& v) {
    return v + Vec4(0.015625f);
}

// Evaluated by the compiler: scalar path.
constexpr auto kSum = evaluate<Vec4>([](const Vec4& a, const Vec4& b) { return a + b; });
constexpr auto kDifference = evaluate<Vec4>([](const Vec4& a, const Vec4& b) { return a - b; });
constexpr auto kProduct = evaluate<Vec4>([](const Vec4& a, const Vec4& b) { return a * b; });
constexpr auto kQuotient = evaluate<Vec4>([](const Vec4& a, const Vec4& b) { return a / nonZero(abs(b)); });
constexpr auto kNegated = evaluate<Vec4>([](const Vec4& a, const Vec4&) { return -a; });
constexpr auto kScaled = evaluate<Vec4>([](const Vec4& a, const Vec4& b) { return a * b.x; });
constexpr auto kScaledLeft = evaluate<Vec4>([](const Vec4& a, const Vec4& b) { return b.y * a; });
constexpr auto kDivided = evaluate<Vec4>([](const Vec4& a, const Vec4& b) { return a / (abs(b.z) + 0.5f); });
constexpr auto kDot = evaluate<f32>([](const Vec4& a, const Vec4& b) { return dot(a, b); });
constexpr auto kLengthSquared = evaluate<f32>([](const Vec4& a, const Vec4&) { return lengthSquared(a); });
constexpr auto kLength = evaluate<f32>([](const Vec4& a, const Vec4&) { return length(a); });
constexpr auto kDistance = evaluate<f32>([](const Vec4& a, const Vec4& b) { return distance(a, b); });
constexpr auto kNormalized = evaluate<Vec4>([](const Vec4& a, const Vec4&) { return normalize(nonZero(a)); });
constexpr auto kMin = evaluate<Vec4>([](const Vec4& a, const Vec4& b) { return (min)(a, b); });
constexpr auto kMax = evaluate<Vec4>([](const Vec4& a, const Vec4& b) { return (max)(a, b); });
constexpr auto kClamped =
    evaluate<Vec4>([](const Vec4& a, const Vec4& b) { return clamp(a, (min)(b, -b), (max)(b, -b)); });
constexpr auto kAbs = evaluate<Vec4>([](const Vec4& a, const Vec4&) { return abs(a); });
constexpr auto kSaturated = evaluate<Vec4>([](const Vec4& a, const Vec4&) { return saturate(a * 0.01f); });
constexpr auto kLerped = evaluate<Vec4>([](const Vec4& a, const Vec4& b) { return lerp(a, b, 0.3f); });
constexpr auto kCompound = evaluate<Vec4>([](const Vec4& a, const Vec4& b) {
    Vec4 v = a;
    v += b;
    v *= 0.75f;
    v -= Vec4::one();
    v *= b;
    v /= 3.0f;
    return v;
});

template <typename R, typename Fn>
void expectRuntimeMatches(const std::array<R, kCaseCount>& compileTime, Fn fn, const char* name) {
    int failures = 0;
    for (usize i = 0; i < kCaseCount; ++i) {
        const R runtime = fn(opaqueVec(kCasesA[i]), opaqueVec(kCasesB[i]));
        if (!sameBits(runtime, compileTime[i])) {
            ++failures;
        }
    }
    if (failures != 0) {
        reportFailure(__FILE__, __LINE__, std::string(name) + ": run-time result differs from the compile-time result");
    }
    ++stats().checks;
}

} // namespace

CYSKALYR_TEST(Vec4RuntimeEqualsCompileTime) {
    expectRuntimeMatches(kSum, [](const Vec4& a, const Vec4& b) { return a + b; }, "a + b");
    expectRuntimeMatches(kDifference, [](const Vec4& a, const Vec4& b) { return a - b; }, "a - b");
    expectRuntimeMatches(kProduct, [](const Vec4& a, const Vec4& b) { return a * b; }, "a * b");
    expectRuntimeMatches(kQuotient, [](const Vec4& a, const Vec4& b) { return a / nonZero(abs(b)); }, "a / b");
    expectRuntimeMatches(kNegated, [](const Vec4& a, const Vec4&) { return -a; }, "-a");
    expectRuntimeMatches(kScaled, [](const Vec4& a, const Vec4& b) { return a * b.x; }, "a * s");
    expectRuntimeMatches(kScaledLeft, [](const Vec4& a, const Vec4& b) { return b.y * a; }, "s * a");
    expectRuntimeMatches(kDivided, [](const Vec4& a, const Vec4& b) { return a / (abs(b.z) + 0.5f); }, "a / s");
    expectRuntimeMatches(kDot, [](const Vec4& a, const Vec4& b) { return dot(a, b); }, "dot");
    expectRuntimeMatches(kLengthSquared, [](const Vec4& a, const Vec4&) { return lengthSquared(a); }, "lengthSquared");
    expectRuntimeMatches(kLength, [](const Vec4& a, const Vec4&) { return length(a); }, "length");
    expectRuntimeMatches(kDistance, [](const Vec4& a, const Vec4& b) { return distance(a, b); }, "distance");
    expectRuntimeMatches(kNormalized, [](const Vec4& a, const Vec4&) { return normalize(nonZero(a)); }, "normalize");
    expectRuntimeMatches(kMin, [](const Vec4& a, const Vec4& b) { return (min)(a, b); }, "min");
    expectRuntimeMatches(kMax, [](const Vec4& a, const Vec4& b) { return (max)(a, b); }, "max");
    expectRuntimeMatches(
        kClamped, [](const Vec4& a, const Vec4& b) { return clamp(a, (min)(b, -b), (max)(b, -b)); }, "clamp");
    expectRuntimeMatches(kAbs, [](const Vec4& a, const Vec4&) { return abs(a); }, "abs");
    expectRuntimeMatches(kSaturated, [](const Vec4& a, const Vec4&) { return saturate(a * 0.01f); }, "saturate");
    expectRuntimeMatches(kLerped, [](const Vec4& a, const Vec4& b) { return lerp(a, b, 0.3f); }, "lerp");
    expectRuntimeMatches(
        kCompound,
        [](const Vec4& a, const Vec4& b) {
            Vec4 v = a;
            v += b;
            v *= 0.75f;
            v -= Vec4::one();
            v *= b;
            v /= 3.0f;
            return v;
        },
        "compound assignment");
}

CYSKALYR_TEST(Vec4MatchesScalarReference) {
    // Any bit pattern, special values included: each lane must be the one IEEE operation.
    cysokl::Pcg32 rng(0x4444ull);
    const auto component = [&rng]() -> f32 {
        constexpr f32 kSpecial[] = {0.0f, -0.0f, 1.0f, -1.0f, kInfF, -kInfF, kNaNF, 3.0e38f, 1.0e-45f, -1.0e-38f};
        switch (rng.nextBounded(4)) {
        case 0: return randomBitsF32(rng);
        case 1: return kSpecial[rng.nextBounded(10)];
        case 2: return static_cast<f32>(randomRange(rng, -100.0, 100.0));
        default: return static_cast<f32>(randomLogUniform(rng, -30, 30));
        }
    };
    const int count = 200000 / kWorkDivisor;
    int failures = 0;
    for (int i = 0; i < count; ++i) {
        const Vec4 a{component(), component(), component(), component()};
        const Vec4 b{component(), component(), component(), component()};
        const f32 s = component();
        bool ok = true;
        ok = ok && sameBits(a + b, Vec4{exact(a.x + b.x), exact(a.y + b.y), exact(a.z + b.z), exact(a.w + b.w)});
        ok = ok && sameBits(a - b, Vec4{exact(a.x - b.x), exact(a.y - b.y), exact(a.z - b.z), exact(a.w - b.w)});
        ok = ok && sameBits(a * b, Vec4{exact(a.x * b.x), exact(a.y * b.y), exact(a.z * b.z), exact(a.w * b.w)});
        ok = ok && sameBits(a / b, Vec4{exact(a.x / b.x), exact(a.y / b.y), exact(a.z / b.z), exact(a.w / b.w)});
        ok = ok && sameBits(a * s, Vec4{exact(a.x * s), exact(a.y * s), exact(a.z * s), exact(a.w * s)});
        ok = ok && sameBits(s * a, Vec4{exact(s * a.x), exact(s * a.y), exact(s * a.z), exact(s * a.w)});
        ok = ok && sameBits(a / s, Vec4{exact(a.x / s), exact(a.y / s), exact(a.z / s), exact(a.w / s)});
        ok = ok && sameBits(-a, Vec4{-a.x, -a.y, -a.z, -a.w});
        ok = ok && sameBits(abs(a), Vec4{std::fabs(a.x), std::fabs(a.y), std::fabs(a.z), std::fabs(a.w)});
        ok = ok && sameBits((min)(a, b), Vec4{(min)(a.x, b.x), (min)(a.y, b.y), (min)(a.z, b.z), (min)(a.w, b.w)});
        ok = ok && sameBits((max)(a, b), Vec4{(max)(a.x, b.x), (max)(a.y, b.y), (max)(a.z, b.z), (max)(a.w, b.w)});
        const f32 expectedDot =
            exact(exact(exact(a.x * b.x) + exact(a.y * b.y)) + exact(exact(a.z * b.z) + exact(a.w * b.w)));
        ok = ok && sameBits(dot(a, b), expectedDot);
        ok = ok && sameBits(length(a), std::sqrt(dot(a, a)));
        if (!ok) {
            ++failures;
        }
    }
    CHECK_EQ(failures, 0);
}

// ===================================================================================================
// Properties
// ===================================================================================================
CYSKALYR_TEST(DotAndCrossProperties) {
    cysokl::Pcg32 rng(0x33ull);
    for (int i = 0; i < 20000; ++i) {
        const Vec3 a{static_cast<f32>(randomRange(rng, -50.0, 50.0)), static_cast<f32>(randomRange(rng, -50.0, 50.0)),
                     static_cast<f32>(randomRange(rng, -50.0, 50.0))};
        const Vec3 b{static_cast<f32>(randomRange(rng, -50.0, 50.0)), static_cast<f32>(randomRange(rng, -50.0, 50.0)),
                     static_cast<f32>(randomRange(rng, -50.0, 50.0))};
        // Exact identities (the same products are formed in the same order).
        CHECK_BITS(dot(a, b), dot(b, a));
        CHECK(cross(a, b) == -cross(b, a));
        CHECK(cross(a, a) == Vec3::zero());
        CHECK_BITS(lengthSquared(a), dot(a, a));
        CHECK_BITS(dot(a, b), exact(exact(exact(a.x * b.x) + exact(a.y * b.y)) + exact(a.z * b.z)));
        // Approximate identities.
        const Vec3 c = cross(a, b);
        const f32 scale = length(a) * length(b) * (length(a) + length(b)) + 1.0f;
        CHECK(abs(dot(c, a)) <= 1.0e-5f * scale && abs(dot(c, b)) <= 1.0e-5f * scale);
        const DVec3 da(a);
        const DVec3 db(b);
        // Lagrange: |a x b|^2 + (a . b)^2 == |a|^2 |b|^2
        const f64 lhs = lengthSquared(cross(da, db)) + square(dot(da, db));
        CHECK(nearlyEqual(lhs, lengthSquared(da) * lengthSquared(db), 1.0e-9, 1.0e-12));

        const Vec2 p{a.x, a.y};
        const Vec2 q{b.x, b.y};
        CHECK(cross(p, q) == -cross(q, p));
        CHECK_BITS(dot(perpendicular(p), p), 0.0f);
        CHECK_BITS(dot(anyPerpendicular(a), a), 0.0f);
    }
}

CYSKALYR_TEST(NormalizationIsAccurate) {
    cysokl::Pcg32 rng(0x77ull);
    f64 worst2 = 0.0;
    f64 worst3 = 0.0;
    f64 worst4 = 0.0;
    for (int i = 0; i < 50000; ++i) {
        const Vec4 v{static_cast<f32>(randomLogUniform(rng, -15, 15)), static_cast<f32>(randomLogUniform(rng, -15, 15)),
                     static_cast<f32>(randomLogUniform(rng, -15, 15)),
                     static_cast<f32>(randomLogUniform(rng, -15, 15))};
        // Length of the normalised vector, measured in f64.
        worst4 = (max)(worst4, abs(length(DVec4(normalize(v))) - 1.0));
        worst3 = (max)(worst3, abs(length(DVec3(normalize(v.xyz()))) - 1.0));
        worst2 = (max)(worst2, abs(length(DVec2(normalize(v.xy()))) - 1.0));
        CHECK(isNormalized(normalize(v)) && isNormalized(normalize(v.xyz())) && isNormalized(normalize(v.xy())));
        const DVec3 d(v.xyz());
        CHECK(abs(length(normalize(d)) - 1.0) <= 4.0 * Constants<f64>::epsilon);
        // Same direction: normalize(v) * length(v) gives v back within a few ulps.
        CHECK(nearlyEqual(normalize(v) * length(v), v, 0.0f, 4.0f * kEpsilon));
    }
    std::printf("       |normalize(v)| - 1: Vec2 %.2e, Vec3 %.2e, Vec4 %.2e (f32 epsilon is %.2e)\n", worst2, worst3,
                worst4, static_cast<f64>(kEpsilon));
    CHECK(worst2 <= 2.0 * static_cast<f64>(kEpsilon));
    CHECK(worst3 <= 2.0 * static_cast<f64>(kEpsilon));
    CHECK(worst4 <= 2.0 * static_cast<f64>(kEpsilon));

    // normalizeOr: every degenerate input falls back.
    const Vec3 fallback = Vec3::up();
    CHECK(normalizeOr(opaqueVec(Vec3::zero()), fallback) == fallback);
    CHECK(normalizeOr(opaqueVec(Vec3{1.0e-25f, 0.0f, 0.0f}), fallback) == fallback);   // squared length underflows
    CHECK(normalizeOr(opaqueVec(Vec3{3.0e38f, 3.0e38f, 0.0f}), fallback) == fallback); // squared length overflows
    CHECK(normalizeOr(opaqueVec(Vec3{kNaNF, 1.0f, 0.0f}), fallback) == fallback);
    CHECK(normalizeOr(opaqueVec(Vec3{kInfF, 1.0f, 0.0f}), fallback) == fallback);
    CHECK(normalizeOr(opaqueVec(Vec3{0.0f, 0.0f, -2.0f}), fallback) == Vec3::down());
    CHECK(normalizeOr(opaqueVec(Vec4{0.0f, 0.0f, 0.0f, 0.0f}), Vec4::unitW()) == Vec4::unitW());
    CHECK(normalizeOr(opaqueVec(Vec2{0.0f, -3.0f}), Vec2::unitX()) == Vec2(0.0f, -1.0f));
    CHECK(normalizeOr(opaqueVec(DVec3{1.0e-200, 0.0, 0.0}), DVec3::up()) == DVec3::up());
    CHECK(normalizeOr(opaqueVec(DVec3{0.0, 0x1.0p-300, 0.0}), DVec3::up()) == DVec3::right());
    CHECK(!isNormalized(opaqueVec(Vec2{kNaNF, 0.0f})) && !isNormalized(opaqueVec(Vec3{kInfF, 0.0f, 0.0f})));
}

CYSKALYR_TEST(GeometryHelpers) {
    cysokl::Pcg32 rng(0x99ull);
    for (int i = 0; i < 20000; ++i) {
        const DVec3 a{randomRange(rng, -10.0, 10.0), randomRange(rng, -10.0, 10.0), randomRange(rng, -10.0, 10.0)};
        const DVec3 b{randomRange(rng, -10.0, 10.0), randomRange(rng, -10.0, 10.0), randomRange(rng, -10.0, 10.0)};
        if (lengthSquared(a) < 1.0e-6 || lengthSquared(b) < 1.0e-6) {
            continue;
        }
        // project + reject == v, and the rejection is perpendicular to `onto`.
        CHECK(nearlyEqual(project(a, b) + reject(a, b), a, 1.0e-12, 1.0e-12));
        CHECK(abs(dot(reject(a, b), b)) <= 1.0e-10 * (lengthSquared(a) + lengthSquared(b)));
        // Reflection keeps the length and flips the normal component.
        const DVec3 n = normalize(b);
        const DVec3 r = reflect(a, n);
        CHECK(nearlyEqual(length(r), length(a), 1.0e-12, 1.0e-12));
        CHECK(nearlyEqual(dot(r, n), -dot(a, n), 1.0e-11, 1.0e-11));
        // angleBetween agrees with acos on well-conditioned inputs and is symmetric.
        const f64 theta = angleBetween(a, b);
        CHECK(theta >= 0.0 && theta <= Constants<f64>::pi);
        CHECK_BITS(theta, angleBetween(b, a));
        CHECK(nearlyEqual(cos(theta), dot(a, b) / (length(a) * length(b)), 1.0e-12, 1.0e-12));
        // Scale invariance.
        CHECK(nearlyEqual(angleBetween(a * 1000.0, b * 0.001), theta, 1.0e-12, 1.0e-12));

        const f32 turn = static_cast<f32>(randomRange(rng, -6.0, 6.0));
        const Vec2 v{static_cast<f32>(a.x), static_cast<f32>(a.y)};
        const Vec2 rotated = rotate(v, turn);
        CHECK(nearlyEqual(length(rotated), length(v), 1.0e-5f, 1.0e-5f));
        CHECK(nearlyEqual(rotate(rotated, -turn), v, 1.0e-4f, 1.0e-5f));
        CHECK(nearlyEqual(fromAngle(turn), Vec2{cos(turn), sin(turn)}, 0.0f, 0.0f));
        CHECK(nearlyEqual(angle(fromAngle(turn)), wrapAngle(turn), 1.0e-6f, 1.0e-6f) ||
              nearlyEqual(abs(angle(fromAngle(turn)) - wrapAngle(turn)), kTwoPi, 1.0e-5f, 0.0f));
    }
    // Nearly parallel vectors: atan2 keeps the precision that acos would lose.
    const DVec3 x = DVec3::forward();
    const DVec3 almost{1.0, 1.0e-9, 0.0};
    CHECK(nearlyEqual(angleBetween(x, almost), 1.0e-9, 0.0, 1.0e-9));
    // A quarter turn maps +X onto +Y and +Y onto -X.
    CHECK(nearlyEqual(rotate(Vec2::unitX(), kHalfPi), Vec2::unitY(), 1.0e-7f, 0.0f));
    CHECK(nearlyEqual(rotate(Vec2::unitY(), kHalfPi), Vec2{-1.0f, 0.0f}, 1.0e-7f, 0.0f));
    CHECK(rotate(Vec2{3.0f, 4.0f}, 0.0f) == Vec2(3.0f, 4.0f));
}

CYSKALYR_TEST(ComponentWiseFunctionsMatchScalar) {
    cysokl::Pcg32 rng(0x55ull);
    for (int i = 0; i < 20000; ++i) {
        const Vec3 a{randomBitsF32(rng), static_cast<f32>(randomRange(rng, -9.0, 9.0)), randomBitsF32(rng)};
        const Vec3 b{static_cast<f32>(randomRange(rng, -9.0, 9.0)), randomBitsF32(rng), randomBitsF32(rng)};
        CHECK(sameBits((min)(a, b), Vec3{(min)(a.x, b.x), (min)(a.y, b.y), (min)(a.z, b.z)}));
        CHECK(sameBits((max)(a, b), Vec3{(max)(a.x, b.x), (max)(a.y, b.y), (max)(a.z, b.z)}));
        CHECK(sameBits(abs(a), Vec3{abs(a.x), abs(a.y), abs(a.z)}));
        CHECK(sameBits(floor(a), Vec3{std::floor(a.x), std::floor(a.y), std::floor(a.z)}));
        CHECK(sameBits(ceil(a), Vec3{std::ceil(a.x), std::ceil(a.y), std::ceil(a.z)}));
        CHECK(sameBits(round(a), Vec3{std::round(a.x), std::round(a.y), std::round(a.z)}));
        CHECK(sameBits(trunc(a), Vec3{std::trunc(a.x), std::trunc(a.y), std::trunc(a.z)}));
        const Vec4 v{a.x, a.y, a.z, b.x};
        CHECK(sameBits(floor(v), Vec4{std::floor(v.x), std::floor(v.y), std::floor(v.z), std::floor(v.w)}));
        CHECK(sameBits(trunc(v), Vec4{std::trunc(v.x), std::trunc(v.y), std::trunc(v.z), std::trunc(v.w)}));
        CHECK(test::sameBits(minComponent(v), (min)((min)(v.x, v.y), (min)(v.z, v.w))));
        CHECK(isNaN(a) == (std::isnan(a.x) || std::isnan(a.y) || std::isnan(a.z)));
        CHECK(isFinite(a) == (std::isfinite(a.x) && std::isfinite(a.y) && std::isfinite(a.z)));
    }
}

CYSKALYR_TEST(IntegerAndDoubleVectors) {
    IVec3 cell{3, -4, 5};
    cell += IVec3{1, 1, 1};
    cell *= 2;
    CHECK(cell == IVec3(8, -6, 12));
    CHECK(cell / 4 == IVec3(2, -1, 3)); // integer division truncates toward zero
    CHECK(dot(cell, IVec3::one()) == 14);
    CHECK((max)(cell, IVec3::zero()) == IVec3(8, 0, 12));
    CHECK(IVec3(Vec3{7.9f, -7.9f, 0.0f}) == IVec3(7, -7, 0));
    CHECK(IVec3(floor(Vec3{7.9f, -7.9f, 0.0f})) == IVec3(7, -8, 0)); // floor first for cell coordinates

    // World positions are f64: one centimetre is resolved 10 million kilometres from the origin.
    const DVec3 far{1.0e12, -1.0e12, 5.0e11};
    const DVec3 step{1.0, 0.25, -0.5};
    CHECK((far + step) - far == step);
    CHECK(Vec3((far + step) - far) == Vec3(step));
    // The same subtraction in f32 loses everything: this is why world space is f64.
    CHECK(Vec3(far + step) - Vec3(far) != Vec3(step));
    CHECK(length(DVec3{0x1.8p501, 0x1.0p502, 0.0}) == 0x1.4p502); // (3, 4, 0) * 2^500: no rescaling needed
    CHECK(distance(DVec3{1.0e12, 0.0, 0.0}, DVec3{1.0e12 + 3.0, 4.0, 0.0}) == 5.0);
}

CYSKALYR_TEST(HashingAndIdentity) {
    cysokl::HashMap<IVec3, int> cells;
    for (int x = -8; x < 8; ++x) {
        for (int y = -8; y < 8; ++y) {
            for (int z = -2; z < 2; ++z) {
                cells.insert(IVec3{x, y, z}, x * 1000 + y * 10 + z);
            }
        }
    }
    CHECK_EQ(cells.size(), static_cast<usize>(16 * 16 * 4));
    const int* found = cells.find(IVec3{3, -5, 1});
    CHECK(found != nullptr && *found == 3 * 1000 - 5 * 10 + 1);
    CHECK(cells.find(IVec3{99, 0, 0}) == nullptr);

    cysokl::HashMap<Vec3, int> points;
    points.insert(Vec3{0.0f, 0.0f, 0.0f}, 1);
    CHECK(points.find(Vec3{-0.0f, 0.0f, -0.0f}) != nullptr); // equal keys hash alike
    CHECK(cysokl::hashOf(opaqueVec(Vec4{1.0f, 2.0f, 3.0f, 4.0f})) == (Vec4{1.0f, 2.0f, 3.0f, 4.0f}).hash());
    CHECK(cysokl::hashOfAll(Vec2{1.0f, 2.0f}, DVec3{1.0, 2.0, 3.0}) !=
          cysokl::hashOfAll(Vec2{2.0f, 1.0f}, DVec3{1.0, 2.0, 3.0}));

    // Few collisions on a regular grid of positions.
    cysokl::HashSet<u64> hashes;
    int total = 0;
    for (int x = 0; x < 40; ++x) {
        for (int y = 0; y < 40; ++y) {
            hashes.insert(Vec2{static_cast<f32>(x) * 0.5f, static_cast<f32>(y) * 0.5f}.hash());
            ++total;
        }
    }
    CHECK_EQ(hashes.size(), static_cast<usize>(total));

    CHECK(cysokl::typeInfo<Vec4>().size == 16 && cysokl::typeInfo<Vec4>().alignment == 16);
    CHECK(cysokl::typeInfo<DVec3>().size == 24 && cysokl::typeInfo<DVec3>().trivialCopy);
    CHECK(cysokl::typeId<IVec2>() == cysokl::TypeId::fromName("CySkalyr.IVec2"));
}

} // namespace cyskalyr::tests

int main(int argc, char** argv) {
    return cyskalyr::test::runAll("cyskalyr_linear_algebra_regression", argc, argv);
}
