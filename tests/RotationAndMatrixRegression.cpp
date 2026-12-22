// CySkalyr - RotationAndMatrixRegression.cpp
// Jalon 2: Quat, Rotator, Mat3, Mat4, Mat3x4, Transform.
//
// - The conventions, checked literally: sense of positive rotation, order of products
//   (a * b applies b first), column vectors, Rotator signs and order.
// - f32 types at run time go through the SIMD layer: results are compared bit for bit with the
//   compile-time results (scalar path) and with scalar reference formulas written here.
// - Algebraic properties: inverses, orthonormality, round trips between representations.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/conventions/CoordinateSystems.h"
#include "cyskalyr/core/Angle.h"
#include "cyskalyr/geom/Aabb.h"
#include "cyskalyr/geom/Obb.h"
#include "cyskalyr/geom/Sphere.h"
#include "cyskalyr/linear/Mat3.h"
#include "cyskalyr/linear/Mat3x4.h"
#include "cyskalyr/linear/Mat4.h"
#include "cyskalyr/linear/Quat.h"
#include "cyskalyr/linear/RigidTransform.h"
#include "cyskalyr/linear/Rotator.h"
#include "cyskalyr/linear/Transform.h"

#include "cysokl/containers/HashMap.h"
#include "cysokl/types/TypeId.h"

#include <array>
#include <cmath>
#include <limits>
#include <type_traits>

namespace cyskalyr::tests {

using namespace cyskalyr::test;

namespace {

// --- bit-exact comparisons ---------------------------------------------------------------------------
bool sameBits(f32 a, f32 b) {
    return test::sameBits(a, b);
}
template <Real T> bool sameBits(const TVec3<T>& a, const TVec3<T>& b) {
    return test::sameBits(a.x, b.x) && test::sameBits(a.y, b.y) && test::sameBits(a.z, b.z);
}
template <Real T> bool sameBits(const TVec4<T>& a, const TVec4<T>& b) {
    return test::sameBits(a.x, b.x) && test::sameBits(a.y, b.y) && test::sameBits(a.z, b.z) && test::sameBits(a.w, b.w);
}
template <Real T> bool sameBits(const TQuat<T>& a, const TQuat<T>& b) {
    return test::sameBits(a.x, b.x) && test::sameBits(a.y, b.y) && test::sameBits(a.z, b.z) && test::sameBits(a.w, b.w);
}
template <Real T> bool sameBits(const TMat3<T>& a, const TMat3<T>& b) {
    return sameBits(a.c0, b.c0) && sameBits(a.c1, b.c1) && sameBits(a.c2, b.c2);
}
template <Real T> bool sameBits(const TMat4<T>& a, const TMat4<T>& b) {
    return sameBits(a.c0, b.c0) && sameBits(a.c1, b.c1) && sameBits(a.c2, b.c2) && sameBits(a.c3, b.c3);
}
template <Real T> bool sameBits(const TMat3x4<T>& a, const TMat3x4<T>& b) {
    return sameBits(a.r0, b.r0) && sameBits(a.r1, b.r1) && sameBits(a.r2, b.r2);
}

// --- values the optimiser cannot see through ---------------------------------------------------------
template <Real T> TVec3<T> hidden(const TVec3<T>& v) {
    return {opaque(v.x), opaque(v.y), opaque(v.z)};
}
template <Real T> TVec4<T> hidden(const TVec4<T>& v) {
    return {opaque(v.x), opaque(v.y), opaque(v.z), opaque(v.w)};
}
template <Real T> TQuat<T> hidden(const TQuat<T>& q) {
    return {opaque(q.x), opaque(q.y), opaque(q.z), opaque(q.w)};
}
template <Real T> TMat4<T> hidden(const TMat4<T>& m) {
    return {hidden(m.c0), hidden(m.c1), hidden(m.c2), hidden(m.c3)};
}
template <Real T> TMat3x4<T> hidden(const TMat3x4<T>& m) {
    return {hidden(m.r0), hidden(m.r1), hidden(m.r2)};
}

/// One individually rounded f32 operation.
f32 exact(f32 value) {
    return opaque(value);
}

// --- random inputs -------------------------------------------------------------------------------------
template <Real T> TVec3<T> randomVec3(cysokl::Pcg32& rng, f64 range) {
    return {static_cast<T>(randomRange(rng, -range, range)), static_cast<T>(randomRange(rng, -range, range)),
            static_cast<T>(randomRange(rng, -range, range))};
}
template <Real T> TQuat<T> randomUnitQuat(cysokl::Pcg32& rng) {
    for (;;) {
        const TQuat<T> q{static_cast<T>(randomRange(rng, -1.0, 1.0)), static_cast<T>(randomRange(rng, -1.0, 1.0)),
                         static_cast<T>(randomRange(rng, -1.0, 1.0)), static_cast<T>(randomRange(rng, -1.0, 1.0))};
        const T squared = lengthSquared(q);
        if (squared > T(0.01) && T(1) >= squared) {
            return normalize(q);
        }
    }
}
template <Real T> TVec3<T> randomUnitVec3(cysokl::Pcg32& rng) {
    for (;;) {
        const TVec3<T> v = randomVec3<T>(rng, 1.0);
        const T squared = lengthSquared(v);
        if (squared > T(0.01) && T(1) >= squared) {
            return normalize(v);
        }
    }
}
template <Real T> TMat4<T> randomMat4(cysokl::Pcg32& rng, f64 range) {
    TMat4<T> m;
    for (usize c = 0; c < 4; ++c) {
        for (usize r = 0; r < 4; ++r) {
            m.at(r, c) = static_cast<T>(randomRange(rng, -range, range));
        }
    }
    return m;
}
template <Real T> TVec3<T> randomScale(cysokl::Pcg32& rng) {
    return {static_cast<T>(randomRange(rng, 0.25, 4.0)), static_cast<T>(randomRange(rng, 0.25, 4.0)),
            static_cast<T>(randomRange(rng, 0.25, 4.0))};
}

/// Largest absolute difference between two matrices.
template <Real T> T maxDifference(const TMat4<T>& a, const TMat4<T>& b) {
    T worst = T(0);
    for (usize c = 0; c < 4; ++c) {
        for (usize r = 0; r < 4; ++r) {
            worst = (max)(worst, abs(a.at(r, c) - b.at(r, c)));
        }
    }
    return worst;
}
template <Real T> T maxDifference(const TMat3<T>& a, const TMat3<T>& b) {
    T worst = T(0);
    for (usize c = 0; c < 3; ++c) {
        for (usize r = 0; r < 3; ++r) {
            worst = (max)(worst, abs(a.at(r, c) - b.at(r, c)));
        }
    }
    return worst;
}

constexpr f32 kTight = 2.0e-6f; // a few f32 ulps on values of magnitude 1

/// Same angles up to whole turns (179.99999 and -180 degrees are the same yaw).
bool sameAngles(const Rotator& a, const Rotator& b, f32 toleranceDegrees) {
    return toleranceDegrees >= abs(wrapDegrees(a.pitch - b.pitch)) &&
           toleranceDegrees >= abs(wrapDegrees(a.yaw - b.yaw)) && toleranceDegrees >= abs(wrapDegrees(a.roll - b.roll));
}

} // namespace

// ===================================================================================================
// Compile-time contracts
// ===================================================================================================
static_assert(sizeof(Quat) == 16 && alignof(Quat) == 16 && sizeof(DQuat) == 32 && sizeof(Rotator) == 12);
static_assert(sizeof(Mat3) == 36 && sizeof(Mat4) == 64 && alignof(Mat4) == 16 && sizeof(Mat3x4) == 48 &&
              alignof(Mat3x4) == 16);
static_assert(sizeof(DMat3) == 72 && sizeof(DMat4) == 128 && sizeof(DMat3x4) == 96);
static_assert(sizeof(Transform) == 48 && alignof(Transform) == 16 && sizeof(DTransform) == 80 &&
              alignof(DTransform) == 8);
static_assert(std::is_trivially_copyable_v<Quat> && std::is_trivially_copyable_v<Mat4> &&
              std::is_trivially_copyable_v<Mat3x4>);
static_assert(std::is_trivially_copyable_v<Transform> && std::is_trivially_copyable_v<DTransform> &&
              std::is_trivially_copyable_v<Rotator>);
// Memory layout: translation of a Mat4 in floats 12, 13, 14; rows of a Mat3x4 one after the other.
static_assert(offsetof(Mat4, c3) == 48 && offsetof(Mat3x4, r1) == 16 && offsetof(Mat3x4, r2) == 32);
static_assert(offsetof(Transform, rotation) == 0 && offsetof(Transform, translation) == 16 &&
              offsetof(Transform, scale) == 28);

// Defaults are identities.
static_assert(Quat{} == Quat::identity() && Quat{}.w == 1.0f && Quat{}.x == 0.0f &&
              DQuat{} == DQuat{0.0, 0.0, 0.0, 1.0});
static_assert(Mat3{} == Mat3::identity() && Mat4{} == Mat4::identity() && Mat3x4{} == Mat3x4::identity());
static_assert(Mat4{}.c0 == Vec4::unitX() && Mat4{}.c3 == Vec4::unitW() && Mat3x4{}.r2 == Vec4::unitZ());
static_assert(Transform{}.rotation == Quat::identity() && Transform{}.translation == Vec3::zero() &&
              Transform{}.scale == Vec3::one());
static_assert(Rotator{}.pitch == 0.0f && Rotator{} == Rotator::zero());

// Accessors: at(row, column), columns, rows.
constexpr Mat4 kCounting = Mat4::fromRows({1.0f, 2.0f, 3.0f, 4.0f}, {5.0f, 6.0f, 7.0f, 8.0f},
                                          {9.0f, 10.0f, 11.0f, 12.0f}, {13.0f, 14.0f, 15.0f, 16.0f});
static_assert(kCounting.at(0, 3) == 4.0f && kCounting.at(3, 0) == 13.0f &&
              kCounting[1] == Vec4{2.0f, 6.0f, 10.0f, 14.0f});
static_assert(kCounting.row(2) == Vec4{9.0f, 10.0f, 11.0f, 12.0f} &&
              kCounting.translation() == Vec3{4.0f, 8.0f, 12.0f});
static_assert(transpose(kCounting).at(0, 3) == 13.0f && transpose(transpose(kCounting)) == kCounting &&
              !kCounting.isAffine());
static_assert(kCounting.linear() == Mat3::fromRows({1.0f, 2.0f, 3.0f}, {5.0f, 6.0f, 7.0f}, {9.0f, 10.0f, 11.0f}));
constexpr Mat3 kCounting3 = Mat3::fromRows({1.0f, 2.0f, 3.0f}, {4.0f, 5.0f, 6.0f}, {7.0f, 8.0f, 10.0f});
static_assert(kCounting3.at(0, 2) == 3.0f && kCounting3[0] == Vec3{1.0f, 4.0f, 7.0f} &&
              kCounting3.row(1) == Vec3{4.0f, 5.0f, 6.0f});
static_assert(determinant(kCounting3) == -3.0f && determinant(Mat3::identity()) == 1.0f &&
              transpose(kCounting3).at(2, 0) == 3.0f);

// Column vectors: M * v, and the rightmost matrix applies first.
static_assert(kCounting * Vec4{1.0f, 0.0f, 0.0f, 0.0f} == Vec4{1.0f, 5.0f, 9.0f, 13.0f});
static_assert(kCounting * Vec4{1.0f, 1.0f, 1.0f, 1.0f} == Vec4{10.0f, 26.0f, 42.0f, 58.0f});
static_assert(Mat4::fromTranslation({1.0f, 2.0f, 3.0f}) * Vec4{0.0f, 0.0f, 0.0f, 1.0f} == Vec4{1.0f, 2.0f, 3.0f, 1.0f});
static_assert(transformPoint(Mat4::fromTranslation({1.0f, 2.0f, 3.0f}) * Mat4::fromScale({2.0f, 2.0f, 2.0f}),
                             Vec3{1.0f, 1.0f, 1.0f}) == Vec3{3.0f, 4.0f, 5.0f}); // scale first
static_assert(transformPoint(Mat4::fromScale({2.0f, 2.0f, 2.0f}) * Mat4::fromTranslation({1.0f, 2.0f, 3.0f}),
                             Vec3{1.0f, 1.0f, 1.0f}) == Vec3{4.0f, 6.0f, 8.0f}); // translation first
static_assert(transformVector(Mat4::fromTranslation({1.0f, 2.0f, 3.0f}), Vec3{4.0f, 5.0f, 6.0f}) ==
              Vec3{4.0f, 5.0f, 6.0f});
static_assert(Mat4::identity() * kCounting == kCounting && kCounting * Mat4::identity() == kCounting);
static_assert(kCounting3 * Vec3{1.0f, 1.0f, 1.0f} == Vec3{6.0f, 15.0f, 25.0f} &&
              Mat3::identity() * kCounting3 == kCounting3);

// Inverses of exactly invertible matrices.
static_assert(inverse(Mat4::fromTranslation({1.0f, 2.0f, 3.0f})) == Mat4::fromTranslation({-1.0f, -2.0f, -3.0f}));
static_assert(inverse(Mat4::fromScale({2.0f, 4.0f, 8.0f})) == Mat4::fromScale({0.5f, 0.25f, 0.125f}));
static_assert(inverseAffine(Mat4::fromTranslation({1.0f, 2.0f, 3.0f}) * Mat4::fromScale({2.0f, 4.0f, 8.0f})) ==
              Mat4::fromScale({0.5f, 0.25f, 0.125f}) * Mat4::fromTranslation({-1.0f, -2.0f, -3.0f}));
static_assert(inverse(Mat3::fromScale({2.0f, 4.0f, 8.0f})) == Mat3::fromScale({0.5f, 0.25f, 0.125f}) &&
              determinant(Mat4::fromScale({2.0f, 3.0f, 4.0f})) == 24.0f);
static_assert(inverse(Mat3x4::fromTranslation({1.0f, 2.0f, 3.0f})) == Mat3x4::fromTranslation({-1.0f, -2.0f, -3.0f}));

// Mat3x4 is the top three rows of the Mat4.
constexpr Mat4 kAffine = Mat4::fromRows({1.0f, 2.0f, 3.0f, 4.0f}, {5.0f, 6.0f, 7.0f, 8.0f}, {9.0f, 10.0f, 11.0f, 12.0f},
                                        {0.0f, 0.0f, 0.0f, 1.0f});
static_assert(Mat3x4(kAffine).toMat4() == kAffine && Mat3x4(kAffine).translation() == Vec3{4.0f, 8.0f, 12.0f});
static_assert(Mat3x4(kAffine).column(1) == Vec3{2.0f, 6.0f, 10.0f} && Mat3x4(kAffine).at(2, 3) == 12.0f &&
              Mat3x4(kAffine).linear() == kAffine.linear());
static_assert(transformPoint(Mat3x4(kAffine), Vec3{1.0f, 1.0f, 1.0f}) ==
              transformPoint(kAffine, Vec3{1.0f, 1.0f, 1.0f}));
static_assert((Mat3x4(kAffine) * Mat3x4(kAffine)).toMat4() == kAffine * kAffine);

// Quaternions: Hamilton product, exact half turns.
constexpr Quat kHalfTurnX{1.0f, 0.0f, 0.0f, 0.0f};
constexpr Quat kHalfTurnY{0.0f, 1.0f, 0.0f, 0.0f};
constexpr Quat kHalfTurnZ{0.0f, 0.0f, 1.0f, 0.0f};
static_assert(kHalfTurnX * kHalfTurnY == kHalfTurnZ && kHalfTurnY * kHalfTurnZ == kHalfTurnX &&
              kHalfTurnZ * kHalfTurnX == kHalfTurnY); // i j = k
static_assert(kHalfTurnY * kHalfTurnX == -kHalfTurnZ &&
              kHalfTurnX * kHalfTurnX == Quat{0.0f, 0.0f, 0.0f, -1.0f}); // j i = -k, i^2 = -1
static_assert(Quat::identity() * kHalfTurnZ == kHalfTurnZ && conjugate(kHalfTurnZ) == Quat{0.0f, 0.0f, -1.0f, 0.0f});
static_assert(rotate(kHalfTurnZ, Vec3::forward()) == Vec3::backward() && rotate(kHalfTurnZ, Vec3::up()) == Vec3::up());
static_assert(rotate(kHalfTurnX, Vec3::up()) == Vec3::down() &&
              rotate(Quat::identity(), Vec3{1.0f, 2.0f, 3.0f}) == Vec3{1.0f, 2.0f, 3.0f});
static_assert(Mat3::fromQuat(kHalfTurnZ) == Mat3::fromScale({-1.0f, -1.0f, 1.0f}) &&
              Mat3::fromQuat(Quat::identity()) == Mat3::identity());
static_assert(forwardVector(kHalfTurnZ) == Vec3::backward() && rightVector(kHalfTurnZ) == Vec3::left() &&
              upVector(kHalfTurnZ) == Vec3::up());
static_assert(dot(kHalfTurnX, kHalfTurnY) == 0.0f && length(Quat{0.0f, 3.0f, 0.0f, 4.0f}) == 5.0f &&
              normalize(Quat{0.0f, 3.0f, 0.0f, 4.0f}) == Quat{0.0f, 0.6f, 0.0f, 0.8f});
static_assert(inverse(Quat{0.0f, 0.0f, 0.0f, 2.0f}) == Quat{-0.0f, -0.0f, -0.0f, 0.5f} &&
              normalizeOr(Quat{0.0f, 0.0f, 0.0f, 0.0f}) == Quat::identity());
static_assert(rotationAngle(kHalfTurnZ) == kPi && rotationAngle(Quat::identity()) == 0.0f &&
              rotationAxis(kHalfTurnZ) == Vec3::up());
static_assert(rotationAxis(Quat::identity(), Vec3::right()) == Vec3::right() && sameRotation(kHalfTurnZ, -kHalfTurnZ) &&
              !sameRotation(kHalfTurnZ, kHalfTurnX));
static_assert(nlerp(kHalfTurnZ, kHalfTurnZ, 0.5f) == kHalfTurnZ &&
              slerp(Quat::identity(), Quat::identity(), 0.7f) == Quat::identity());

// THE SENSE OF ROTATION: a positive angle about +Z (up) takes +X (forward) toward +Y (right).
constexpr Quat kQuarterYaw = Quat::fromAxisAngle(Vec3::up(), kHalfPi);
static_assert(nearlyEqual(rotate(kQuarterYaw, Vec3::forward()), Vec3::right(), kTight, 0.0f));
static_assert(nearlyEqual(rotate(kQuarterYaw, Vec3::right()), Vec3::backward(), kTight, 0.0f));
static_assert(nearlyEqual(Mat3::rotationZ(kHalfPi) * Vec3::forward(), Vec3::right(), kTight, 0.0f));
static_assert(nearlyEqual(Mat3::rotationX(kHalfPi) * Vec3::right(), Vec3::up(), kTight, 0.0f));
static_assert(nearlyEqual(Mat3::rotationY(kHalfPi) * Vec3::up(), Vec3::forward(), kTight, 0.0f));
static_assert(nearlyEqual(rotate(Quat::fromAxisAngle(Vec3::forward(), kHalfPi), Vec3::right()), Vec3::up(), kTight,
                          0.0f));
static_assert(nearlyEqual(rotate(Quat::fromAxisAngle(Vec3::right(), kHalfPi), Vec3::up()), Vec3::forward(), kTight,
                          0.0f));
// a * b applies b first: yaw a quarter turn AFTER a half turn about the forward axis.
static_assert(nearlyEqual(rotate(kQuarterYaw * kHalfTurnX, Vec3::up()),
                          rotate(kQuarterYaw, rotate(kHalfTurnX, Vec3::up())), kTight, 0.0f));
static_assert(nearlyEqual(rotate(kQuarterYaw * kHalfTurnX, Vec3::right()), Vec3::forward(), kTight,
                          0.0f)); // right -> left -> forward

// Rotator: degrees, exact cardinal angles, Unreal's signs.
static_assert(toQuat(Rotator::zero()) == Quat::identity() &&
              toQuat(Rotator::fromDegrees(0.0f, 180.0f, 0.0f)) == kHalfTurnZ);
static_assert(toQuat(Rotator::fromDegrees(0.0f, 0.0f, 180.0f)) == Quat{-1.0f, 0.0f, 0.0f, 0.0f} &&
              toQuat(Rotator::fromDegrees(180.0f, 0.0f, 0.0f)) == Quat{0.0f, -1.0f, 0.0f, 0.0f});
static_assert(toQuat(Rotator::fromDegrees(0.0f, 360.0f, 0.0f)) ==
              Quat{0.0f, 0.0f, 0.0f, -1.0f}); // one full turn: the same rotation as the identity
static_assert(forwardVector(Rotator::fromDegrees(0.0f, 90.0f, 0.0f)) == Vec3::right()); // yaw > 0 turns right
static_assert(forwardVector(Rotator::fromDegrees(90.0f, 0.0f, 0.0f)) == Vec3::up());    // pitch > 0 raises the nose
static_assert(forwardVector(Rotator::fromDegrees(0.0f, 180.0f, 0.0f)) == Vec3::backward() &&
              forwardVector(Rotator::fromDegrees(0.0f, -90.0f, 0.0f)) == Vec3::left());
static_assert(forwardVector(Rotator::fromDegrees(0.0f, 0.0f, 90.0f)) == Vec3::forward()); // roll does not move forward
static_assert(nearlyEqual(rightVector(toQuat(Rotator::fromDegrees(0.0f, 0.0f, 90.0f))), Vec3::down(), kTight,
                          0.0f)); // roll > 0: right side goes down
static_assert(nearlyEqual(upVector(toQuat(Rotator::fromDegrees(90.0f, 0.0f, 0.0f))), Vec3::backward(), kTight, 0.0f));
static_assert(Rotator::fromDegrees(540.0f, -190.0f, 720.0f).normalized() == Rotator::fromDegrees(180.0f, 170.0f, 0.0f));
static_assert(Rotator::fromDegrees(1.0f, 2.0f, 3.0f) + Rotator::fromDegrees(10.0f, 20.0f, 30.0f) ==
              Rotator::fromDegrees(11.0f, 22.0f, 33.0f));
static_assert(Rotator::fromDegrees(10.0f, 20.0f, 30.0f) * 0.5f == Rotator::fromDegrees(5.0f, 10.0f, 15.0f) &&
              -Rotator::fromDegrees(1.0f, 2.0f, 3.0f) == Rotator::fromDegrees(-1.0f, -2.0f, -3.0f));
static_assert(nearlyEqual(Rotator::fromRadians(kPi, kHalfPi, 0.0f), Rotator::fromDegrees(180.0f, 90.0f, 0.0f)) &&
              Rotator::fromDegrees(0.0f, 180.0f, 0.0f).yawRadians() == kPi);
static_assert(nearlyEqual(toRotator(toQuat(Rotator::fromDegrees(30.0f, 45.0f, 60.0f))),
                          Rotator::fromDegrees(30.0f, 45.0f, 60.0f)));
static_assert(toRotator(Quat::identity()) == Rotator::zero() &&
              toRotator(kHalfTurnZ) == Rotator::fromDegrees(0.0f, 180.0f, 0.0f));

// sinCosDegrees is exact on the multiples of 90 degrees.
static_assert(sinCosDegrees(0.0f).sin == 0.0f && sinCosDegrees(0.0f).cos == 1.0f && sinCosDegrees(90.0f).sin == 1.0f &&
              sinCosDegrees(90.0f).cos == 0.0f);
static_assert(sinCosDegrees(180.0).sin == 0.0 && sinCosDegrees(180.0).cos == -1.0 &&
              sinCosDegrees(270.0f).sin == -1.0f && sinCosDegrees(-90.0).sin == -1.0);
static_assert(sinCosDegrees(360.0f).cos == 1.0f && sinCosDegrees(720.0).sin == 0.0 &&
              sinCosDegrees(1.0e6f).cos == sinCosDegrees(280.0f).cos); // 1e6 = 2777 * 360 + 280
static_assert(sinCosDegrees(30.0).sin == sin(radians(30.0)) || nearlyEqualUlps(sinCosDegrees(30.0).sin, 0.5, 1));
static_assert(isNaN(sinCosDegrees(std::numeric_limits<f32>::infinity()).sin) &&
              isNaN(sinCosDegrees(std::numeric_limits<f64>::quiet_NaN()).cos));

// Transform: scale, then rotation, then translation; parent * local.
constexpr Transform kMove{Vec3{10.0f, 0.0f, 0.0f}, Quat::identity(), Vec3{2.0f, 2.0f, 2.0f}};
static_assert(transformPoint(kMove, Vec3{1.0f, 1.0f, 1.0f}) == Vec3{12.0f, 2.0f, 2.0f} &&
              transformVector(kMove, Vec3{1.0f, 0.0f, 0.0f}) == Vec3{2.0f, 0.0f, 0.0f});
static_assert(transformDirection(kMove, Vec3::up()) == Vec3::up() &&
              inverseTransformPoint(kMove, Vec3{12.0f, 2.0f, 2.0f}) == Vec3{1.0f, 1.0f, 1.0f});
static_assert(transformPoint(Transform{Vec3::zero(), kHalfTurnZ}, Vec3{1.0f, 2.0f, 3.0f}) == Vec3{-1.0f, -2.0f, 3.0f});
static_assert((kMove * Transform::fromTranslation({1.0f, 0.0f, 0.0f})).translation ==
              Vec3{12.0f, 0.0f, 0.0f}); // the local offset is scaled by the parent
static_assert((Transform::fromTranslation({1.0f, 0.0f, 0.0f}) * kMove).translation == Vec3{11.0f, 0.0f, 0.0f});
static_assert(inverse(kMove) ==
              Transform{Vec3{-5.0f, -0.0f, -0.0f}, Quat{-0.0f, -0.0f, -0.0f, 1.0f}, Vec3{0.5f, 0.5f, 0.5f}});
static_assert(transformPoint(inverse(kMove) * kMove, Vec3{3.0f, 4.0f, 5.0f}) == Vec3{3.0f, 4.0f, 5.0f} &&
              kMove * Transform::identity() == kMove);
static_assert(kMove.toMat4() == Mat4::fromTranslation({10.0f, 0.0f, 0.0f}) * Mat4::fromScale({2.0f, 2.0f, 2.0f}) &&
              kMove.toMat3x4().toMat4() == kMove.toMat4());
static_assert(lerp(Transform::identity(), kMove, 0.5f).translation == Vec3{5.0f, 0.0f, 0.0f} &&
              lerp(Transform::identity(), kMove, 0.5f).scale == Vec3{1.5f, 1.5f, 1.5f});
static_assert(DTransform(kMove).translation == DVec3{10.0, 0.0, 0.0} && Transform(DTransform(kMove)) == kMove);

// RigidTransform: rotation, then translation; no scale; parent * local.
static_assert(sizeof(RigidTransform) == 32 && alignof(RigidTransform) == 16 && sizeof(DRigidTransform) == 56 &&
              alignof(DRigidTransform) == 8);
static_assert(offsetof(RigidTransform, rotation) == 0 && offsetof(RigidTransform, translation) == 16);
static_assert(std::is_trivially_copyable_v<RigidTransform> && std::is_trivially_copyable_v<DRigidTransform> &&
              std::is_standard_layout_v<DRigidTransform>);
static_assert(RigidTransform{}.rotation == Quat::identity() && RigidTransform{}.translation == Vec3::zero() &&
              RigidTransform{} == RigidTransform::identity());
constexpr RigidTransform kTurnAndMove{Vec3{10.0f, 0.0f, 0.0f}, kHalfTurnZ};
static_assert(transformPoint(kTurnAndMove, Vec3{1.0f, 2.0f, 3.0f}) == Vec3{9.0f, -2.0f, 3.0f} &&
              transformDirection(kTurnAndMove, Vec3{1.0f, 2.0f, 3.0f}) == Vec3{-1.0f, -2.0f, 3.0f});
static_assert(inverseTransformPoint(kTurnAndMove, Vec3{9.0f, -2.0f, 3.0f}) == Vec3{1.0f, 2.0f, 3.0f} &&
              inverseTransformDirection(kTurnAndMove, Vec3{-1.0f, -2.0f, 3.0f}) == Vec3{1.0f, 2.0f, 3.0f});
static_assert((kTurnAndMove * RigidTransform::fromTranslation({1.0f, 0.0f, 0.0f})).translation ==
                  Vec3{9.0f, 0.0f, 0.0f} && // the local offset is turned by the parent
              (RigidTransform::fromTranslation({1.0f, 0.0f, 0.0f}) * kTurnAndMove).translation ==
                  Vec3{11.0f, 0.0f, 0.0f});
static_assert(transformPoint(inverse(kTurnAndMove) * kTurnAndMove, Vec3{3.0f, 4.0f, 5.0f}) == Vec3{3.0f, 4.0f, 5.0f} &&
              kTurnAndMove * RigidTransform::identity() == kTurnAndMove &&
              RigidTransform::identity() * kTurnAndMove == kTurnAndMove);
static_assert(relativeTo(kTurnAndMove * RigidTransform::fromTranslation({1.0f, 2.0f, 3.0f}), kTurnAndMove) ==
              RigidTransform::fromTranslation({1.0f, 2.0f, 3.0f}));
static_assert(kTurnAndMove.toMat4() == Mat4::fromTranslation({10.0f, 0.0f, 0.0f}) * Mat4::fromQuat(kHalfTurnZ) &&
              kTurnAndMove.toMat3x4().toMat4() == kTurnAndMove.toMat4() &&
              kTurnAndMove.toTransform().toMat4() == kTurnAndMove.toMat4());
static_assert(rigidPart(kMove) == RigidTransform::fromTranslation({10.0f, 0.0f, 0.0f}) &&
              rigidPart(kTurnAndMove.toTransform()) == kTurnAndMove);
static_assert(lerp(RigidTransform::identity(), RigidTransform::fromTranslation({10.0f, 0.0f, 0.0f}), 0.5f).translation ==
              Vec3{5.0f, 0.0f, 0.0f});
static_assert(DRigidTransform(kTurnAndMove).translation == DVec3{10.0, 0.0, 0.0} &&
              RigidTransform(DRigidTransform(kTurnAndMove)) == kTurnAndMove);
static_assert(normalized(RigidTransform{Vec3::zero(), Quat{0.0f, 0.0f, 0.0f, 2.0f}}) == RigidTransform::identity() &&
              isFinite(kTurnAndMove) && !isNaN(kTurnAndMove) && nearlyEqual(kTurnAndMove, kTurnAndMove));
// A rotation without a direction (data) gets the fallback; a valid one is normalised.
static_assert(normalizedOr(RigidTransform{Vec3{1.0f, 2.0f, 3.0f}, Quat{0.0f, 0.0f, 0.0f, 0.0f}}) ==
                  RigidTransform::fromTranslation({1.0f, 2.0f, 3.0f}) &&
              normalizedOr(RigidTransform{Vec3::zero(), Quat{0.0f, 0.0f, 0.0f, 0.0f}}, kHalfTurnZ).rotation == kHalfTurnZ &&
              normalizedOr(RigidTransform{Vec3::zero(), Quat{0.0f, 0.0f, 0.0f, 2.0f}}) == RigidTransform::identity());
static_assert(normalizedOr(RigidTransform{Vec3::zero(), Quat{0.0f, 0.0f, 0.0f, 1.0e-4f}}, kHalfTurnZ, 1.0e-3f).rotation ==
                  kHalfTurnZ &&
              normalizedOr(DRigidTransform{DVec3::zero(), DQuat{0.0, 0.0, 0.0, 0.0}}) == DRigidTransform::identity() &&
              normalizedOr(kTurnAndMove) == kTurnAndMove);
// Shapes moved by a rigid transform.
static_assert(transformed(kTurnAndMove, Aabb{Vec3{1.0f, 2.0f, 3.0f}, Vec3{2.0f, 4.0f, 6.0f}}) ==
              Aabb{Vec3{8.0f, -4.0f, 3.0f}, Vec3{9.0f, -2.0f, 6.0f}});
static_assert(transformed(kTurnAndMove, Sphere{Vec3{1.0f, 2.0f, 3.0f}, 2.0f}) == Sphere{Vec3{9.0f, -2.0f, 3.0f}, 2.0f});
static_assert(transformToFrame(kOpenXrFrame, kTurnAndMove).translation ==
                  pointToFrame(kOpenXrFrame, kTurnAndMove.translation) &&
              transformToFrame(kOpenXrFrame, kTurnAndMove).rotation ==
                  rotationToFrame(kOpenXrFrame, kTurnAndMove.rotation));

// Hashing and stable type names.
static_assert(Quat{1.0f, 2.0f, 3.0f, 4.0f}.hash() == cysokl::hashOf(Quat{1.0f, 2.0f, 3.0f, 4.0f}) &&
              Quat::identity().hash() != kHalfTurnZ.hash());
static_assert(Mat4::identity().hash() != kCounting.hash() && Mat3::identity().hash() == Mat3{}.hash() &&
              Mat3x4(kAffine).hash() != Mat3x4{}.hash());
static_assert(kMove.hash() != Transform{}.hash() &&
              Rotator::fromDegrees(1.0f, 2.0f, 3.0f).hash() != Rotator::fromDegrees(3.0f, 2.0f, 1.0f).hash());
static_assert(cysokl::typeName<Quat>() == "CySkalyr.Quat" && cysokl::typeName<DQuat>() == "CySkalyr.DQuat" &&
              cysokl::typeName<Rotator>() == "CySkalyr.Rotator");
static_assert(cysokl::typeName<Mat3>() == "CySkalyr.Mat3" && cysokl::typeName<Mat4>() == "CySkalyr.Mat4" &&
              cysokl::typeName<Mat3x4>() == "CySkalyr.Mat3x4");
static_assert(cysokl::typeName<DMat3>() == "CySkalyr.DMat3" && cysokl::typeName<DMat4>() == "CySkalyr.DMat4" &&
              cysokl::typeName<DMat3x4>() == "CySkalyr.DMat3x4");
static_assert(cysokl::typeName<Transform>() == "CySkalyr.Transform" &&
              cysokl::typeName<DTransform>() == "CySkalyr.DTransform");
static_assert(cysokl::typeName<RigidTransform>() == "CySkalyr.RigidTransform" &&
              cysokl::typeName<DRigidTransform>() == "CySkalyr.DRigidTransform" &&
              kTurnAndMove.hash() != RigidTransform{}.hash());

// ===================================================================================================
// f32 types: the SIMD path equals the compile-time path
// ===================================================================================================
namespace {

constexpr usize kCaseCount = 48;

constexpr f32 caseValue(cysokl::Pcg32& rng) {
    return static_cast<f32>(rng.rangeInt(-2000, 2000)) * 0.015625f; // multiples of 1/64 in [-31.25, 31.25]
}

struct Case {
    Quat a;
    Quat b;
    Vec3 v;
    Vec4 w;
    Mat4 m;
    Mat4 n;
    Mat3x4 p;
    Mat3x4 q;
};

constexpr std::array<Case, kCaseCount> makeCases() {
    cysokl::Pcg32 rng(0xCA5E5ull);
    std::array<Case, kCaseCount> cases{};
    for (Case& c : cases) {
        // Unit quaternions through the constexpr path (integer square root).
        c.a = normalize(Quat{caseValue(rng) + 0.0078125f, caseValue(rng), caseValue(rng), caseValue(rng)});
        c.b = normalize(Quat{caseValue(rng), caseValue(rng) + 0.0078125f, caseValue(rng), caseValue(rng)});
        c.v = Vec3{caseValue(rng), caseValue(rng), caseValue(rng)};
        c.w = Vec4{caseValue(rng), caseValue(rng), caseValue(rng), caseValue(rng)};
        for (usize column = 0; column < 4; ++column) {
            c.m[column] = Vec4{caseValue(rng), caseValue(rng), caseValue(rng), caseValue(rng)};
            c.n[column] = Vec4{caseValue(rng), caseValue(rng), caseValue(rng), caseValue(rng)};
        }
        c.p = Mat3x4{c.m.row(0), c.m.row(1), c.m.row(2)};
        c.q = Mat3x4{c.n.row(0), c.n.row(1), c.n.row(2)};
    }
    return cases;
}

constexpr std::array<Case, kCaseCount> kCases = makeCases();

template <typename R, typename Fn> constexpr std::array<R, kCaseCount> evaluate(Fn fn) {
    std::array<R, kCaseCount> results{};
    for (usize i = 0; i < kCaseCount; ++i) {
        results[i] = fn(kCases[i]);
    }
    return results;
}

Case hidden(const Case& c) {
    return {hidden(c.a), hidden(c.b), hidden(c.v), hidden(c.w), hidden(c.m), hidden(c.n), hidden(c.p), hidden(c.q)};
}

// Evaluated by the compiler: scalar path.
constexpr auto kQuatProduct = evaluate<Quat>([](const Case& c) { return c.a * c.b; });
constexpr auto kQuatRotate = evaluate<Vec3>([](const Case& c) { return rotate(c.a, c.v); });
constexpr auto kQuatInverseRotate = evaluate<Vec3>([](const Case& c) { return inverseRotate(c.b, c.v); });
constexpr auto kQuatDot = evaluate<f32>([](const Case& c) { return dot(c.a, c.b); });
constexpr auto kQuatNormalize = evaluate<Quat>([](const Case& c) { return normalize(c.a * 3.0f + c.b); });
constexpr auto kQuatNlerp = evaluate<Quat>([](const Case& c) { return nlerp(c.a, c.b, 0.25f); });
constexpr auto kQuatSlerp = evaluate<Quat>([](const Case& c) { return slerp(c.a, c.b, 0.25f); });
// slerp(Quat) at run time computes its three sines in SIMD lanes (Jalon 18): every t of [0, 1],
// the other hemisphere (negative dot), and t outside [0, 1] (scalar code).
constexpr Quat slerpAt(const Case& c, f32 t) {
    return slerp(c.a, c.b, t);
}
constexpr auto kQuatSlerpStart = evaluate<Quat>([](const Case& c) { return slerpAt(c, 0.0f); });
constexpr auto kQuatSlerpMiddle = evaluate<Quat>([](const Case& c) { return slerpAt(c, 0.5f); });
constexpr auto kQuatSlerpLate = evaluate<Quat>([](const Case& c) { return slerpAt(c, 0.9375f); });
constexpr auto kQuatSlerpEnd = evaluate<Quat>([](const Case& c) { return slerpAt(c, 1.0f); });
constexpr auto kQuatSlerpBeyond = evaluate<Quat>([](const Case& c) { return slerpAt(c, 1.25f); });
constexpr auto kQuatSlerpFlipped = evaluate<Quat>([](const Case& c) { return slerp(c.a, -c.b, 0.375f); });
constexpr auto kQuatSlerpSelf = evaluate<Quat>([](const Case& c) { return slerp(c.a, c.a, 0.375f); });
constexpr auto kMatVec = evaluate<Vec4>([](const Case& c) { return c.m * c.w; });
constexpr auto kMatMat = evaluate<Mat4>([](const Case& c) { return c.m * c.n; });
constexpr auto kMatPoint = evaluate<Vec3>([](const Case& c) { return transformPoint(c.m, c.v); });
constexpr auto kMatVector = evaluate<Vec3>([](const Case& c) { return transformVector(c.m, c.v); });
constexpr auto kMatTranspose = evaluate<Mat4>([](const Case& c) { return transpose(c.m); });
constexpr auto kMatDeterminant = evaluate<f32>([](const Case& c) { return determinant(c.m); });
constexpr auto kAffineProduct = evaluate<Mat3x4>([](const Case& c) { return c.p * c.q; });
constexpr auto kAffinePoint = evaluate<Vec3>([](const Case& c) { return transformPoint(c.p, c.v); });
constexpr auto kAffineVector = evaluate<Vec3>([](const Case& c) { return transformVector(c.p, c.v); });
constexpr auto kTransformPoint = evaluate<Vec3>(
    [](const Case& c) { return transformPoint(Transform{c.v, c.a, Vec3{2.0f, 0.5f, 1.5f}}, c.w.xyz()); });
constexpr auto kTransformProduct = evaluate<Quat>([](const Case& c) {
    return (Transform{c.v, c.a, Vec3{2.0f, 2.0f, 2.0f}} * Transform{c.w.xyz(), c.b, Vec3{0.5f, 3.0f, 1.0f}}).rotation;
});
constexpr auto kTransformProductTranslation = evaluate<Vec3>([](const Case& c) {
    return (Transform{c.v, c.a, Vec3{2.0f, 2.0f, 2.0f}} * Transform{c.w.xyz(), c.b, Vec3{0.5f, 3.0f, 1.0f}})
        .translation;
});
constexpr auto kTrs = evaluate<Mat4>([](const Case& c) { return Mat4::fromTRS(c.v, c.a, Vec3{2.0f, 0.5f, 1.5f}); });

// A rigid transform, on the same cases.
constexpr auto rigidPoint = [](const Case& c) { return transformPoint(RigidTransform{c.v, c.a}, c.w.xyz()); };
constexpr auto rigidInversePoint = [](const Case& c) {
    return inverseTransformPoint(RigidTransform{c.v, c.b}, c.w.xyz());
};
constexpr auto rigidProductRotation = [](const Case& c) {
    return (RigidTransform{c.v, c.a} * RigidTransform{c.w.xyz(), c.b}).rotation;
};
constexpr auto rigidProductTranslation = [](const Case& c) {
    return (RigidTransform{c.v, c.a} * RigidTransform{c.w.xyz(), c.b}).translation;
};
constexpr auto rigidInverse = [](const Case& c) { return inverse(RigidTransform{c.v, c.a}).translation; };
constexpr auto rigidRelative = [](const Case& c) {
    return relativeTo(RigidTransform{c.w.xyz(), c.b}, RigidTransform{c.v, c.a}).translation;
};
constexpr auto kRigidPoint = evaluate<Vec3>(rigidPoint);
constexpr auto kRigidInversePoint = evaluate<Vec3>(rigidInversePoint);
constexpr auto kRigidProductRotation = evaluate<Quat>(rigidProductRotation);
constexpr auto kRigidProductTranslation = evaluate<Vec3>(rigidProductTranslation);
constexpr auto kRigidInverse = evaluate<Vec3>(rigidInverse);
constexpr auto kRigidRelative = evaluate<Vec3>(rigidRelative);

template <typename R, typename Fn>
void expectRuntimeMatches(const std::array<R, kCaseCount>& compileTime, Fn fn, const char* name) {
    int failures = 0;
    for (usize i = 0; i < kCaseCount; ++i) {
        if (!sameBits(fn(hidden(kCases[i])), compileTime[i])) {
            ++failures;
        }
    }
    if (failures != 0) {
        reportFailure(__FILE__, __LINE__, std::string(name) + ": run-time result differs from the compile-time result");
    }
    ++stats().checks;
}

} // namespace

CYSKALYR_TEST(RuntimeEqualsCompileTime) {
    expectRuntimeMatches(kQuatProduct, [](const Case& c) { return c.a * c.b; }, "Quat * Quat");
    expectRuntimeMatches(kQuatRotate, [](const Case& c) { return rotate(c.a, c.v); }, "rotate");
    expectRuntimeMatches(kQuatInverseRotate, [](const Case& c) { return inverseRotate(c.b, c.v); }, "inverseRotate");
    expectRuntimeMatches(kQuatDot, [](const Case& c) { return dot(c.a, c.b); }, "dot(Quat)");
    expectRuntimeMatches(kQuatNormalize, [](const Case& c) { return normalize(c.a * 3.0f + c.b); }, "normalize(Quat)");
    expectRuntimeMatches(kQuatNlerp, [](const Case& c) { return nlerp(c.a, c.b, 0.25f); }, "nlerp");
    expectRuntimeMatches(kQuatSlerp, [](const Case& c) { return slerp(c.a, c.b, 0.25f); }, "slerp");
    expectRuntimeMatches(kQuatSlerpStart, [](const Case& c) { return slerpAt(c, 0.0f); }, "slerp, t = 0");
    expectRuntimeMatches(kQuatSlerpMiddle, [](const Case& c) { return slerpAt(c, 0.5f); }, "slerp, t = 1/2");
    expectRuntimeMatches(kQuatSlerpLate, [](const Case& c) { return slerpAt(c, 0.9375f); }, "slerp, t = 15/16");
    expectRuntimeMatches(kQuatSlerpEnd, [](const Case& c) { return slerpAt(c, 1.0f); }, "slerp, t = 1");
    expectRuntimeMatches(kQuatSlerpBeyond, [](const Case& c) { return slerpAt(c, 1.25f); }, "slerp, t = 5/4");
    expectRuntimeMatches(
        kQuatSlerpFlipped, [](const Case& c) { return slerp(c.a, -c.b, 0.375f); }, "slerp, negative dot");
    expectRuntimeMatches(kQuatSlerpSelf, [](const Case& c) { return slerp(c.a, c.a, 0.375f); }, "slerp(q, q)");
    expectRuntimeMatches(kMatVec, [](const Case& c) { return c.m * c.w; }, "Mat4 * Vec4");
    expectRuntimeMatches(kMatMat, [](const Case& c) { return c.m * c.n; }, "Mat4 * Mat4");
    expectRuntimeMatches(kMatPoint, [](const Case& c) { return transformPoint(c.m, c.v); }, "transformPoint(Mat4)");
    expectRuntimeMatches(kMatVector, [](const Case& c) { return transformVector(c.m, c.v); }, "transformVector(Mat4)");
    expectRuntimeMatches(kMatTranspose, [](const Case& c) { return transpose(c.m); }, "transpose");
    expectRuntimeMatches(kMatDeterminant, [](const Case& c) { return determinant(c.m); }, "determinant");
    expectRuntimeMatches(kAffineProduct, [](const Case& c) { return c.p * c.q; }, "Mat3x4 * Mat3x4");
    expectRuntimeMatches(
        kAffinePoint, [](const Case& c) { return transformPoint(c.p, c.v); }, "transformPoint(Mat3x4)");
    expectRuntimeMatches(
        kAffineVector, [](const Case& c) { return transformVector(c.p, c.v); }, "transformVector(Mat3x4)");
    expectRuntimeMatches(
        kTransformPoint,
        [](const Case& c) { return transformPoint(Transform{c.v, c.a, Vec3{2.0f, 0.5f, 1.5f}}, c.w.xyz()); },
        "transformPoint(Transform)");
    expectRuntimeMatches(
        kTransformProduct,
        [](const Case& c) {
            return (Transform{c.v, c.a, Vec3{2.0f, 2.0f, 2.0f}} * Transform{c.w.xyz(), c.b, Vec3{0.5f, 3.0f, 1.0f}})
                .rotation;
        },
        "Transform * Transform (rotation)");
    expectRuntimeMatches(
        kTransformProductTranslation,
        [](const Case& c) {
            return (Transform{c.v, c.a, Vec3{2.0f, 2.0f, 2.0f}} * Transform{c.w.xyz(), c.b, Vec3{0.5f, 3.0f, 1.0f}})
                .translation;
        },
        "Transform * Transform (translation)");
    expectRuntimeMatches(
        kTrs, [](const Case& c) { return Mat4::fromTRS(c.v, c.a, Vec3{2.0f, 0.5f, 1.5f}); }, "fromTRS");
}

CYSKALYR_TEST(SimdPathsMatchScalarReferenceFormulas) {
    // The documented order of operations, written out with one rounded operation at a time.
    cysokl::Pcg32 rng(0x5CA1A7ull);
    const int count = 100000 / kWorkDivisor;
    int failures = 0;
    const auto mul = [](f32 x, f32 y) { return exact(x * y); };
    const auto add = [](f32 x, f32 y) { return exact(x + y); };
    const auto sub = [](f32 x, f32 y) { return exact(x - y); };
    for (int i = 0; i < count; ++i) {
        const Quat a{randomBitsF32(rng), static_cast<f32>(randomRange(rng, -2.0, 2.0)),
                     static_cast<f32>(randomRange(rng, -2.0, 2.0)), static_cast<f32>(randomRange(rng, -2.0, 2.0))};
        const Quat b{static_cast<f32>(randomRange(rng, -2.0, 2.0)), static_cast<f32>(randomRange(rng, -2.0, 2.0)),
                     i % 7 == 0 ? randomBitsF32(rng) : static_cast<f32>(randomRange(rng, -2.0, 2.0)),
                     static_cast<f32>(randomRange(rng, -2.0, 2.0))};
        // (a * b): see Quat.h
        const Quat expectedProduct{add(add(mul(a.w, b.x), mul(a.x, b.w)), sub(mul(a.y, b.z), mul(a.z, b.y))),
                                   add(sub(mul(a.w, b.y), mul(a.x, b.z)), add(mul(a.y, b.w), mul(a.z, b.x))),
                                   add(add(mul(a.w, b.z), mul(a.x, b.y)), sub(mul(a.z, b.w), mul(a.y, b.x))),
                                   add(sub(mul(a.w, b.w), mul(a.x, b.x)), sub(-mul(a.y, b.y), mul(a.z, b.z)))};
        bool ok = sameBits(a * b, expectedProduct);

        // rotate(q, v) = v + (t * w + cross(u, t)), t = c + c, c = cross(u, v)
        const Quat q = randomUnitQuat<f32>(rng);
        const Vec3 v = randomVec3<f32>(rng, 100.0);
        const auto crossExact = [&](const Vec3& p, const Vec3& r) {
            return Vec3{sub(mul(p.y, r.z), mul(p.z, r.y)), sub(mul(p.z, r.x), mul(p.x, r.z)),
                        sub(mul(p.x, r.y), mul(p.y, r.x))};
        };
        const Vec3 u = q.xyz();
        const Vec3 c = crossExact(u, v);
        const Vec3 t{add(c.x, c.x), add(c.y, c.y), add(c.z, c.z)};
        const Vec3 ut = crossExact(u, t);
        const Vec3 expectedRotated{add(v.x, add(mul(t.x, q.w), ut.x)), add(v.y, add(mul(t.y, q.w), ut.y)),
                                   add(v.z, add(mul(t.z, q.w), ut.z))};
        ok = ok && sameBits(rotate(q, v), expectedRotated) && sameBits(q * v, expectedRotated);

        // Mat4 * Vec4 = (c0*x + c1*y) + (c2*z + c3*w), lane by lane.
        const Mat4 m = randomMat4<f32>(rng, 50.0);
        const Vec4 w{static_cast<f32>(randomRange(rng, -9.0, 9.0)), static_cast<f32>(randomRange(rng, -9.0, 9.0)),
                     static_cast<f32>(randomRange(rng, -9.0, 9.0)), static_cast<f32>(randomRange(rng, -9.0, 9.0))};
        Vec4 expectedVector;
        Vec3 expectedPoint;
        Vec3 expectedDirection;
        for (usize row = 0; row < 4; ++row) {
            const f32 first = add(mul(m.at(row, 0), w.x), mul(m.at(row, 1), w.y));
            expectedVector[row] = add(first, add(mul(m.at(row, 2), w.z), mul(m.at(row, 3), w.w)));
            if (row < 3) {
                expectedPoint[row] = add(first, add(mul(m.at(row, 2), w.z), m.at(row, 3)));
                expectedDirection[row] = add(first, mul(m.at(row, 2), w.z));
            }
        }
        ok = ok && sameBits(m * w, expectedVector) && sameBits(transformPoint(m, w.xyz()), expectedPoint) &&
             sameBits(transformVector(m, w.xyz()), expectedDirection);
        // The point transform is the full product with w = 1.
        ok = ok && sameBits(transformPoint(m, w.xyz()), (m * Vec4{w.xyz(), 1.0f}).xyz());

        // Mat4 * Mat4: column c of the product is M * N[c].
        const Mat4 n = randomMat4<f32>(rng, 50.0);
        const Mat4 product = m * n;
        ok = ok && sameBits(product.c0, m * n.c0) && sameBits(product.c1, m * n.c1) && sameBits(product.c2, m * n.c2) &&
             sameBits(product.c3, m * n.c3);

        // Mat3x4: same results as the Mat4 it stands for.
        Mat4 affineM = m;
        Mat4 affineN = n;
        affineM.c0.w = affineM.c1.w = affineM.c2.w = affineN.c0.w = affineN.c1.w = affineN.c2.w = 0.0f;
        affineM.c3.w = affineN.c3.w = 1.0f;
        const Mat3x4 p(affineM);
        const Mat3x4 r(affineN);
        ok = ok && sameBits(transformPoint(p, w.xyz()), transformPoint(affineM, w.xyz())) &&
             sameBits(transformVector(p, w.xyz()), transformVector(affineM, w.xyz()));
        ok = ok && (p * r).toMat4() == affineM * affineN; // == : the two differ at most by the sign of a zero
        Mat3x4 expectedAffine;
        for (usize row = 0; row < 3; ++row) {
            for (usize column = 0; column < 3; ++column) {
                expectedAffine.at(row, column) =
                    add(add(mul(p.at(row, 0), r.at(0, column)), mul(p.at(row, 1), r.at(1, column))),
                        mul(p.at(row, 2), r.at(2, column)));
            }
            expectedAffine.at(row, 3) = add(add(mul(p.at(row, 0), r.at(0, 3)), mul(p.at(row, 1), r.at(1, 3))),
                                            add(mul(p.at(row, 2), r.at(2, 3)), p.at(row, 3)));
        }
        ok = ok && sameBits(p * r, expectedAffine);

        // Mat3::fromQuat (computed in SIMD lanes at run time): the formula of Mat3.h, also for a
        // quaternion that is not unit (random bit patterns included).
        const Quat g{a.x, b.y, b.z, i % 5 == 0 ? randomBitsF32(rng) : q.w};
        const f32 x2 = add(g.x, g.x);
        const f32 y2 = add(g.y, g.y);
        const f32 z2 = add(g.z, g.z);
        const f32 xx = mul(g.x, x2), xy = mul(g.x, y2), xz = mul(g.x, z2), yy = mul(g.y, y2), yz = mul(g.y, z2);
        const f32 zz = mul(g.z, z2), wx = mul(g.w, x2), wy = mul(g.w, y2), wz = mul(g.w, z2);
        const Mat3 expectedRotation{{sub(1.0f, add(yy, zz)), add(xy, wz), sub(xz, wy)},
                                    {sub(xy, wz), sub(1.0f, add(xx, zz)), add(yz, wx)},
                                    {add(xz, wy), sub(yz, wx), sub(1.0f, add(xx, yy))}};
        ok = ok && sameBits(Mat3::fromQuat(g), expectedRotation);
        if (!ok) {
            ++failures;
        }
    }
    CHECK_EQ(failures, 0);
}

// ===================================================================================================
// Quaternions
// ===================================================================================================
CYSKALYR_TEST(QuaternionRotationProperties) {
    cysokl::Pcg32 rng(0x0A7ull);
    for (int i = 0; i < 20000; ++i) {
        const DQuat a = randomUnitQuat<f64>(rng);
        const DQuat b = randomUnitQuat<f64>(rng);
        const DVec3 v = randomVec3<f64>(rng, 100.0);
        // a * b applies b first, and matches the matrices.
        CHECK(nearlyEqual(rotate(a * b, v), rotate(a, rotate(b, v)), 1.0e-11, 1.0e-12));
        CHECK(maxDifference(DMat3::fromQuat(a * b), DMat3::fromQuat(a) * DMat3::fromQuat(b)) <= 1.0e-14);
        CHECK(nearlyEqual(rotate(a, v), DMat3::fromQuat(a) * v, 1.0e-11, 1.0e-12));
        // A rotation keeps lengths and angles, and the conjugate undoes it.
        CHECK(nearlyEqual(length(rotate(a, v)), length(v), 1.0e-11, 1.0e-13));
        CHECK(nearlyEqual(inverseRotate(a, rotate(a, v)), v, 1.0e-11, 1.0e-12));
        CHECK(sameRotation(a * conjugate(a), DQuat::identity(), 1.0e-14));
        CHECK(nearlyEqual(inverse(a), conjugate(a), 1.0e-14, 0.0));
        CHECK(isNormalized(a * b, 1.0e-14));
        // The axis vectors are the columns of the matrix.
        const DMat3 m = DMat3::fromQuat(a);
        CHECK(forwardVector(a) == m.c0 && rightVector(a) == m.c1 && upVector(a) == m.c2);
        CHECK(nearlyEqual(forwardVector(a), rotate(a, DVec3::forward()), 1.0e-14, 0.0));
        CHECK(isRotation(m, 1.0e-13) && nearlyEqual(determinant(m), 1.0, 1.0e-13, 0.0));
        CHECK(maxDifference(transpose(m) * m, DMat3::identity()) <= 1.0e-14);
        // Matrix -> quaternion gives the same rotation back (every branch of the conversion).
        CHECK(sameRotation(toQuat(m), a, 1.0e-14));
        CHECK(isNormalized(toQuat(m), 1.0e-13));

        const Quat fa = randomUnitQuat<f32>(rng);
        const Vec3 fv = randomVec3<f32>(rng, 100.0);
        CHECK(nearlyEqual(rotate(fa, fv), Mat3::fromQuat(fa) * fv, 1.0e-3f, 1.0e-5f));
        CHECK(sameRotation(toQuat(Mat3::fromQuat(fa)), fa, 1.0e-5f));
    }
    // Each branch of toQuat: the largest of w, x, y, z in turn.
    for (const DQuat& q :
         {DQuat{0.0, 0.0, 0.0, 1.0}, DQuat{1.0, 0.0, 0.0, 0.0}, DQuat{0.0, 1.0, 0.0, 0.0}, DQuat{0.0, 0.0, 1.0, 0.0},
          normalize(DQuat{0.9, 0.1, 0.1, 0.01}), normalize(DQuat{0.1, 0.9, 0.1, -0.01}),
          normalize(DQuat{0.1, 0.1, 0.9, 0.0}), normalize(DQuat{0.5, 0.5, 0.5, 0.5})}) {
        CHECK(sameRotation(toQuat(DMat3::fromQuat(q)), q, 1.0e-14));
    }
}

CYSKALYR_TEST(AxisAngleAndShortestArc) {
    cysokl::Pcg32 rng(0xA815ull);
    for (int i = 0; i < 20000; ++i) {
        const DVec3 axis = randomUnitVec3<f64>(rng);
        const f64 angle = randomRange(rng, 0.001, Constants<f64>::pi - 0.001);
        const DQuat q = DQuat::fromAxisAngle(axis, angle);
        CHECK(isNormalized(q, 1.0e-14));
        CHECK(nearlyEqual(rotationAngle(q), angle, 1.0e-12, 1.0e-12));
        CHECK(nearlyEqual(rotationAxis(q), axis, 1.0e-10, 0.0));
        // The axis is unchanged by the rotation; a perpendicular vector turns by `angle`.
        CHECK(nearlyEqual(rotate(q, axis), axis, 1.0e-14, 0.0));
        const DVec3 side = normalize(anyPerpendicular(axis));
        CHECK(nearlyEqual(angleBetween(side, rotate(q, side)), angle, 1.0e-12, 1.0e-12));
        // Left-hand rule: (side, rotate(side), axis) has the handedness of (forward, right, up).
        CHECK(dot(cross(side, rotate(q, side)), axis) > 0.0);
        // The opposite angle is the inverse rotation, and -q is the same rotation.
        CHECK(sameRotation(DQuat::fromAxisAngle(axis, -angle), conjugate(q), 1.0e-14));
        CHECK(nearlyEqual(rotationAngle(-q), angle, 1.0e-12, 1.0e-12) &&
              nearlyEqual(rotationAxis(-q), axis, 1.0e-10, 0.0));
        CHECK(maxDifference(DMat3::fromAxisAngle(axis, angle), DMat3::fromQuat(q)) == 0.0);

        // Shortest arc between two directions.
        const DVec3 from = randomUnitVec3<f64>(rng);
        const DVec3 to = randomUnitVec3<f64>(rng);
        const DQuat arc = DQuat::fromTo(from, to);
        CHECK(isNormalized(arc, 1.0e-13));
        CHECK(nearlyEqual(rotate(arc, from), to, 1.0e-12, 0.0));
        CHECK(nearlyEqual(rotationAngle(arc), angleBetween(from, to), 1.0e-11, 1.0e-11));
    }
    CHECK(DQuat::fromTo(DVec3::up(), DVec3::up()) == DQuat::identity());
    // Opposite vectors: a half turn about some perpendicular axis.
    for (const DVec3& d : {DVec3::forward(), DVec3::right(), DVec3::up(), normalize(DVec3{1.0, 2.0, 3.0})}) {
        const DQuat half = DQuat::fromTo(d, -d);
        CHECK(isNormalized(half, 1.0e-14) && nearlyEqual(rotate(half, d), -d, 1.0e-14, 0.0));
        CHECK(nearlyEqual(rotationAngle(half), Constants<f64>::pi, 1.0e-14, 0.0));
    }
    // Rotation matrices about the axes agree with the quaternions.
    const f64 angle = 0.7;
    CHECK(maxDifference(DMat3::rotationX(angle), DMat3::fromAxisAngle(DVec3::forward(), angle)) <= 1.0e-15);
    CHECK(maxDifference(DMat3::rotationY(angle), DMat3::fromAxisAngle(DVec3::right(), angle)) <= 1.0e-15);
    CHECK(maxDifference(DMat3::rotationZ(angle), DMat3::fromAxisAngle(DVec3::up(), angle)) <= 1.0e-15);
}

template <Real T> void checkNearlyOpposite(u64 seed, f64 tolerance) {
    // `to` is `angle` away from the opposite of `from`, down to nothing.
    cysokl::Pcg32 rng(seed);
    f64 worst = 0.0;
    f64 worstAngle = 0.0;
    f64 worstLength = 0.0;
    for (int i = 0; i < 40000; ++i) {
        const DVec3 from = randomUnitVec3<f64>(rng);
        const DVec3 aside = normalize(cross(from, randomUnitVec3<f64>(rng)));
        const f64 angle = std::pow(10.0, randomRange(rng, sizeof(T) == 4 ? -8.0 : -17.0, 0.4));
        const DVec3 to = -from * std::cos(angle) + aside * std::sin(angle);
        const TVec3<T> a = normalize(TVec3<T>(from));
        const TVec3<T> b = normalize(TVec3<T>(to));
        const DQuat q(TQuat<T>::fromTo(a, b));
        worstLength = (max)(worstLength, std::fabs(length(q) - 1.0));
        const f64 error = length(rotate(normalize(q), normalize(DVec3(a))) - normalize(DVec3(b)));
        if (error > worst) {
            worst = error;
            worstAngle = angle;
        }
        // The shortest way: about an axis perpendicular to both.
        CHECK(4.0 * tolerance >= std::fabs(dot(q.xyz(), DVec3(a))));
    }
    std::printf("       fromTo, up to the opposite direction (%s): misses by %.2g radian at most (%.2g from the opposite)\n",
                sizeof(T) == 4 ? "f32" : "f64", worst, worstAngle);
    CHECK(tolerance >= worst);
    CHECK(tolerance >= worstLength);
}
CYSKALYR_TEST(ArcsToNearlyOppositeDirections) {
    checkNearlyOpposite<f32>(0x4236ull, 1.0e-6);
    checkNearlyOpposite<f64>(0x4237ull, 2.0e-15);
}

CYSKALYR_TEST(QuaternionInterpolation) {
    cysokl::Pcg32 rng(0x51E2ull);
    for (int i = 0; i < 20000; ++i) {
        const DQuat a = randomUnitQuat<f64>(rng);
        const DQuat b = randomUnitQuat<f64>(rng);
        const f64 t = rng.nextDouble();
        const f64 total = angleBetween(a, b);
        CHECK(sameRotation(slerp(a, b, 0.0), a, 1.0e-13) && sameRotation(slerp(a, b, 1.0), b, 1.0e-13));
        CHECK(sameRotation(nlerp(a, b, 0.0), a, 1.0e-13) && sameRotation(nlerp(a, b, 1.0), b, 1.0e-13));
        const DQuat s = slerp(a, b, t);
        CHECK(isNormalized(s, 1.0e-12) && isNormalized(nlerp(a, b, t), 1.0e-13));
        // Constant angular speed along the shortest arc.
        CHECK(nearlyEqual(angleBetween(a, s), t * total, 1.0e-9, 1.0e-9));
        CHECK(nearlyEqual(angleBetween(s, b), (1.0 - t) * total, 1.0e-9, 1.0e-9));
        // -b is the same rotation: the interpolation must not take the long way round.
        CHECK(sameRotation(slerp(a, -b, t), s, 1.0e-12));
        CHECK(sameRotation(nlerp(a, -b, t), nlerp(a, b, t), 1.0e-13));
        // nlerp follows the same arc: at the midpoint it is exactly on it.
        CHECK(sameRotation(nlerp(a, b, 0.5), slerp(a, b, 0.5), 1.0e-12));
    }
    // Nearly identical rotations use the linear branch without losing the unit length.
    const DQuat a = DQuat::fromAxisAngle(DVec3::up(), 0.3);
    const DQuat b = DQuat::fromAxisAngle(DVec3::up(), 0.3 + 1.0e-6);
    CHECK(isNormalized(slerp(a, b, 0.5), 1.0e-14) &&
          nearlyEqual(rotationAngle(slerp(a, b, 0.5)), 0.3 + 0.5e-6, 1.0e-12, 0.0));
}

CYSKALYR_TEST(SlerpKeepsItsPrecisionOnSmallAngles) {
    // slerp(a, a * turn(angle), t) is a * turn(angle * t), for angles from 1e-14 to 3 radians.
    cysokl::Pcg32 rng(0x4234ull);
    f64 worst = 0.0;
    f64 worstAngle = 0.0;
    f64 worstSingle = 0.0;
    for (int i = 0; i < 40000; ++i) {
        const DQuat a = randomUnitQuat<f64>(rng);
        const DVec3 axis = randomUnitVec3<f64>(rng);
        const f64 angle = std::pow(10.0, randomRange(rng, -14.0, 0.47));
        const f64 t = rng.nextDouble();
        const DQuat b = a * DQuat::fromAxisAngle(axis, angle);
        const DQuat expected = a * DQuat::fromAxisAngle(axis, angle * t);
        const f64 error = length(slerp(a, b, t) + -expected);
        if (error > worst) {
            worst = error;
            worstAngle = angle;
        }
        const Quat single = slerp(Quat(a), Quat(b), static_cast<f32>(t));
        worstSingle = (max)(worstSingle, length(DQuat(single) +
                                                 -slerp(DQuat(Quat(a)), DQuat(Quat(b)), static_cast<f64>(static_cast<f32>(t)))));
    }
    std::printf("       slerp: f64 off by %.2g at most (for an angle of %.2g), f32 by %.2g\n", worst, worstAngle,
                worstSingle);
    CHECK(2.0e-15 >= worst);
    CHECK(1.0e-6 >= worstSingle);
}

// ===================================================================================================
// Rotator
// ===================================================================================================
CYSKALYR_TEST(RotatorMatchesItsDefinition) {
    cysokl::Pcg32 rng(0x207A7ull);
    for (int i = 0; i < 20000; ++i) {
        const f32 pitch = static_cast<f32>(randomRange(rng, -89.0, 89.0));
        const f32 yaw = static_cast<f32>(randomRange(rng, -180.0, 180.0));
        const f32 roll = static_cast<f32>(randomRange(rng, -180.0, 180.0));
        const Rotator r = Rotator::fromDegrees(pitch, yaw, roll);
        const DQuat q = toDQuat(r);
        // Definition: R = Rz(yaw) * Ry(-pitch) * Rx(-roll).
        const DMat3 expected = DMat3::rotationZ(radians(static_cast<f64>(yaw))) *
                               DMat3::rotationY(-radians(static_cast<f64>(pitch))) *
                               DMat3::rotationX(-radians(static_cast<f64>(roll)));
        CHECK(maxDifference(DMat3::fromQuat(q), expected) <= 1.0e-14);
        CHECK(isNormalized(q, 1.0e-14));
        // The closed form used by Unreal's FRotator::Quaternion(), from the C library.
        const f64 hp = radians(static_cast<f64>(pitch)) * 0.5;
        const f64 hy = radians(static_cast<f64>(yaw)) * 0.5;
        const f64 hr = radians(static_cast<f64>(roll)) * 0.5;
        const f64 sp = std::sin(hp), cp = std::cos(hp), sy = std::sin(hy), cy = std::cos(hy), sr = std::sin(hr),
                  cr = std::cos(hr);
        const DQuat unreal{cr * sp * sy - sr * cp * cy, -cr * sp * cy - sr * cp * sy, cr * cp * sy - sr * sp * cy,
                           cr * cp * cy + sr * sp * sy};
        CHECK(nearlyEqual(q, unreal, 1.0e-14, 0.0));
        // f32 version, and the forward vector.
        CHECK(nearlyEqual(DQuat(toQuat(r)), q, 5.0e-7, 0.0));
        CHECK(nearlyEqual(DVec3(forwardVector(r)), forwardVector(q), 5.0e-7, 0.0));
        CHECK(maxDifference(DMat3(toMat3(r)), expected) <= 1.0e-6);
        // Round trips.
        CHECK(sameAngles(toRotator(q), r, 2.0e-4f));
        CHECK(sameRotation(toDQuat(toRotator(q)), q, 1.0e-10));
        const DQuat any = randomUnitQuat<f64>(rng);
        const Rotator fromAny = toRotator(any);
        CHECK(fromAny.pitch >= -90.0f && 90.0f >= fromAny.pitch && fromAny.yaw > -180.0f && 180.0f >= fromAny.yaw);
        CHECK(sameRotation(toDQuat(fromAny), any, 1.0e-12));
    }
    // Signs, on small angles: yaw to the right, pitch up, roll clockwise seen from behind.
    CHECK(forwardVector(toQuat(Rotator::fromDegrees(0.0f, 10.0f, 0.0f))).y > 0.0f);
    CHECK(forwardVector(toQuat(Rotator::fromDegrees(10.0f, 0.0f, 0.0f))).z > 0.0f);
    CHECK(rightVector(toQuat(Rotator::fromDegrees(0.0f, 0.0f, 10.0f))).z < 0.0f &&
          upVector(toQuat(Rotator::fromDegrees(0.0f, 0.0f, 10.0f))).y > 0.0f);
    // Order: roll, then pitch, then yaw (yaw is applied in world space, last).
    const Quat combined = toQuat(Rotator::fromDegrees(20.0f, 30.0f, 40.0f));
    const Quat sequence = toQuat(Rotator::fromDegrees(0.0f, 30.0f, 0.0f)) *
                          toQuat(Rotator::fromDegrees(20.0f, 0.0f, 0.0f)) *
                          toQuat(Rotator::fromDegrees(0.0f, 0.0f, 40.0f));
    CHECK(nearlyEqual(combined, sequence, 1.0e-6f, 0.0f));
    // Gimbal lock: the rotation survives, roll is reported as 0.
    for (const f32 pole : {90.0f, -90.0f}) {
        for (int i = 0; i < 200; ++i) {
            const Rotator r = Rotator::fromDegrees(pole, static_cast<f32>(randomRange(rng, -180.0, 180.0)),
                                                   static_cast<f32>(randomRange(rng, -180.0, 180.0)));
            const Rotator back = toRotator(toDQuat(r));
            CHECK(back.pitch == pole && back.roll == 0.0f);
            CHECK(sameRotation(toDQuat(back), toDQuat(r), 1.0e-9));
        }
    }
    CHECK(Rotator::fromDegrees(725.0f, -725.0f, 180.0f).normalized() == Rotator::fromDegrees(5.0f, -5.0f, 180.0f));
    CHECK(nearlyEqual(Rotator::fromRadians(0.5f, -1.0f, 2.0f).pitchRadians(), 0.5f, 1.0e-6f, 0.0f));
}

/// Angle between two rotations, in degrees, precise down to 1e-14.
template <Real T> [[nodiscard]] f64 degreesBetween(const TQuat<T>& a, const DQuat& b) {
    const DQuat difference = conjugate(normalize(DQuat(a))) * normalize(b);
    return degrees(2.0 * std::atan2(length(difference.xyz()), std::fabs(difference.w)));
}

CYSKALYR_TEST(RotatorKeepsItsContractEverywhere) {
    const auto inRange = [](const Rotator& r) {
        return r.pitch >= -90.0f && 90.0f >= r.pitch && r.yaw > -180.0f && 180.0f >= r.yaw && r.roll > -180.0f &&
               180.0f >= r.roll;
    };
    // Every rotation whose quaternion has components -1, 0 and 1 (then normalised), with zeros of
    // both signs: the half turns, the quarter turns and the turns by 120 degrees.
    int checked = 0;
    const f64 values[] = {-1.0, -0.0, 0.0, 1.0};
    for (const f64 x : values) {
        for (const f64 y : values) {
            for (const f64 z : values) {
                for (const f64 w : values) {
                    if (!(x * x + y * y + z * z + w * w > 0.0)) {
                        continue;
                    }
                    const DQuat q = normalize(DQuat{x, y, z, w});
                    const Rotator r = toRotator(q);
                    const Rotator single = toRotator(Quat(q));
                    CHECK(inRange(r) && inRange(single));
                    CHECK(2.0e-5 >= degreesBetween(q, toDQuat(r)) && 3.0e-5 >= degreesBetween(Quat(q), toDQuat(single)));
                    ++checked;
                }
            }
        }
    }
    CHECK_EQ(checked, 256 - 16);
    // Round trips up to the poles: no more than the f32 rounding of the three angles.
    cysokl::Pcg32 rng(0x4235ull);
    f64 worst = 0.0;
    f64 worstSingle = 0.0;
    f64 worstPitch = 0.0;
    for (int i = 0; i < 40000; ++i) {
        const f64 fromPole = std::pow(10.0, randomRange(rng, -9.0, 1.9));
        const bool south = rng.nextDouble() > 0.5;
        const f64 pitch = (south ? -1.0 : 1.0) * (90.0 - fromPole);
        const f64 yaw = randomRange(rng, -180.0, 180.0);
        const f64 roll = randomRange(rng, -180.0, 180.0);
        const DQuat q = DQuat::fromAxisAngle(DVec3::unitZ(), radians(yaw)) *
                        (DQuat::fromAxisAngle(DVec3::unitY(), -radians(pitch)) *
                         DQuat::fromAxisAngle(DVec3::unitX(), -radians(roll)));
        const Rotator r = toRotator(q);
        CHECK(inRange(r));
        worst = (max)(worst, degreesBetween(q, toDQuat(r)));
        worstPitch = (max)(worstPitch, std::fabs(static_cast<f64>(r.pitch) - pitch));
        const Quat narrow(q);
        const Rotator single = toRotator(narrow);
        CHECK(inRange(single));
        worstSingle = (max)(worstSingle, degreesBetween(narrow, toDQuat(single)));
    }
    std::printf("       toRotator and back: off by %.2g degree at most (f64), %.2g (f32); pitch off by %.2g\n", worst,
                worstSingle, worstPitch);
    CHECK(3.0e-5 >= worst);
    CHECK(1.0e-4 >= worstSingle);
    CHECK(1.0e-5 >= worstPitch);
    // An f32 quaternion made at a pole is still reported there, with no roll.
    for (const f32 pole : {90.0f, -90.0f}) {
        for (int i = 0; i < 20000; ++i) {
            const f32 yaw = static_cast<f32>(randomRange(rng, -180.0, 180.0));
            const f32 roll = static_cast<f32>(randomRange(rng, -180.0, 180.0));
            const Rotator back = toRotator(toQuat(Rotator::fromDegrees(pole, yaw, roll)));
            CHECK(back.pitch == pole && back.roll == 0.0f);
        }
    }
    // The angles are those of the rotation: the length of the quaternion does not count.
    const DQuat some = toDQuat(Rotator::fromDegrees(35.0f, -120.0f, 75.0f));
    CHECK(nearlyEqual(toRotator(some * 1.001), toRotator(some), 1.0e-5f));
}

CYSKALYR_TEST(SinCosDegrees) {
    cysokl::Pcg32 rng(0xDE6ull);
    f64 worst = 0.0;
    for (int i = 0; i < 100000; ++i) {
        const f64 d = i % 2 == 0 ? randomRange(rng, -720.0, 720.0) : randomRange(rng, -1.0e7, 1.0e7);
        const SinCos<f64> sc = sinCosDegrees(d);
        // Reference: exact reduction with the C library, then its sin / cos.
        const f64 wrapped = std::fmod(d, 360.0);
        worst = (max)(worst, abs(sc.sin - std::sin(radians(wrapped))));
        worst = (max)(worst, abs(sc.cos - std::cos(radians(wrapped))));
        CHECK(nearlyEqual(sc.sin * sc.sin + sc.cos * sc.cos, 1.0, 6.0e-16, 0.0));
        const SinCos<f32> scf = sinCosDegrees(static_cast<f32>(d));
        const SinCos<f64> reference = sinCosDegrees(static_cast<f64>(static_cast<f32>(d)));
        CHECK(nearlyEqualUlps(scf.sin, static_cast<f32>(reference.sin), 1) &&
              nearlyEqualUlps(scf.cos, static_cast<f32>(reference.cos), 1));
        // Odd / even symmetry, bit for bit.
        CHECK_BITS(sinCosDegrees(-d).cos, sc.cos);
        CHECK(sinCosDegrees(-d).sin == -sc.sin);
    }
    CHECK(worst <= 2.0e-15);          // the reference itself rounds the conversion to radians
    for (int k = -40; k <= 40; ++k) { // every multiple of 90 degrees is exact
        const SinCos<f64> sc = sinCosDegrees(90.0 * k);
        const int quadrant = ((k % 4) + 4) % 4;
        CHECK(sc.sin == (quadrant == 1 ? 1.0 : (quadrant == 3 ? -1.0 : 0.0)));
        CHECK(sc.cos == (quadrant == 0 ? 1.0 : (quadrant == 2 ? -1.0 : 0.0)));
        const SinCos<f32> scf = sinCosDegrees(90.0f * static_cast<f32>(k));
        CHECK(static_cast<f64>(scf.sin) == sc.sin && static_cast<f64>(scf.cos) == sc.cos);
    }
}

// ===================================================================================================
// Matrices
// ===================================================================================================
CYSKALYR_TEST(MatrixInverses) {
    cysokl::Pcg32 rng(0x1A7ull);
    for (int i = 0; i < 20000; ++i) {
        // Well-conditioned matrices: rotation * scale + translation, and general perturbations.
        const DQuat q = randomUnitQuat<f64>(rng);
        const DVec3 s = randomScale<f64>(rng);
        const DVec3 t = randomVec3<f64>(rng, 1000.0);
        const DMat4 trs = DMat4::fromTRS(t, q, s);
        CHECK(maxDifference(trs, DMat4::fromTranslation(t) * DMat4::fromQuat(q) * DMat4::fromScale(s)) <= 1.0e-12);
        CHECK(trs.isAffine() && nearlyEqual(determinant(trs), s.x * s.y * s.z, 1.0e-11, 1.0e-12));
        const DMat4 inv = inverse(trs);
        CHECK(maxDifference(inv * trs, DMat4::identity()) <= 1.0e-10);
        CHECK(maxDifference(trs * inv, DMat4::identity()) <= 1.0e-10);
        CHECK(maxDifference(inverseAffine(trs), inv) <= 1.0e-10);
        const DVec3 p = randomVec3<f64>(rng, 100.0);
        CHECK(nearlyEqual(transformPoint(inv, transformPoint(trs, p)), p, 1.0e-9, 1.0e-12));
        // The affine type and the Transform agree with the matrix.
        const DMat3x4 affine(trs);
        CHECK(affine.toMat4() == trs && DMat3x4::fromTRS(t, q, s) == affine);
        CHECK(maxDifference(inverse(affine).toMat4(), inv) <= 1.0e-10);
        const DMat3x4 rigid = DMat3x4::fromTRS(t, q, DVec3::one());
        CHECK(maxDifference(inverseRigid(rigid).toMat4(), inverse(rigid.toMat4())) <= 1.0e-10);
        const DTransform transform{t, q, s};
        CHECK(transform.toMat4() == trs);
        CHECK(nearlyEqual(transformPoint(transform, p), transformPoint(trs, p), 1.0e-10, 1.0e-12));
        CHECK(nearlyEqual(transformVector(transform, p), transformVector(trs, p), 1.0e-10, 1.0e-12));
        CHECK(nearlyEqual(inverseTransformPoint(transform, transformPoint(transform, p)), p, 1.0e-9, 1.0e-12));

        // A general (projective) matrix: diagonally dominant, hence invertible.
        DMat4 general = randomMat4<f64>(rng, 1.0);
        for (usize d = 0; d < 4; ++d) {
            general.at(d, d) += 5.0;
        }
        const cysokl::Result<DMat4> generalInverse = tryInverse(general);
        CHECK(generalInverse.ok());
        CHECK(maxDifference(*generalInverse * general, DMat4::identity()) <= 1.0e-13);
        CHECK(nearlyEqual(determinant(transpose(general)), determinant(general), 1.0e-9, 1.0e-12));
        // det(A B) = det(A) det(B)
        CHECK(nearlyEqual(determinant(general * trs), determinant(general) * determinant(trs), 1.0e-6, 1.0e-10));
        const DMat3 linear = general.linear();
        CHECK(maxDifference(inverse(linear) * linear, DMat3::identity()) <= 1.0e-13);
        CHECK(tryInverse(linear).ok());
    }
    // Singular matrices are reported, not inverted.
    DMat4 singular = DMat4::identity();
    singular.c2 = singular.c1;
    CHECK(tryInverse(singular).code() == toErrorCode(MathError::SingularMatrix));
    CHECK(tryInverse(DMat3::zero()).code() == toErrorCode(MathError::SingularMatrix));
    CHECK(tryInverse(DMat3x4(DMat4::fromScale({1.0, 0.0, 1.0}))).code() == toErrorCode(MathError::SingularMatrix));
    Mat4 notFinite = Mat4::identity();
    notFinite.c0.x = std::numeric_limits<f32>::infinity();
    CHECK(!tryInverse(notFinite).ok() && !isFinite(notFinite) && isFinite(Mat4::identity()) && !isNaN(notFinite));
    CHECK(tryInverse(Mat4::fromScale({2.0f, 4.0f, 8.0f})).value() == Mat4::fromScale({0.5f, 0.25f, 0.125f}));
    // Perspective divide.
    Mat4 projective = Mat4::identity();
    projective.c3 = Vec4{0.0f, 0.0f, 0.0f, 0.0f};
    projective.c0.w = 1.0f; // w' = x
    CHECK(projectPoint(projective, Vec3{2.0f, 4.0f, 6.0f}) == Vec3(1.0f, 2.0f, 3.0f));
    // Gram-Schmidt.
    const DMat3 skewed{{1.0, 0.1, 0.0}, {0.2, 2.0, 0.1}, {0.0, 0.3, 5.0}};
    const DMat3 fixed = orthonormalize(skewed);
    CHECK(isRotation(fixed, 1.0e-14) && nearlyEqual(fixed.c0, normalize(skewed.c0), 1.0e-15, 0.0));
    CHECK(!isOrthonormal(skewed) && !isRotation(DMat3::fromScale({1.0, 1.0, -1.0})) &&
          isOrthonormal(DMat3::fromScale({1.0, 1.0, -1.0})));
}

CYSKALYR_TEST(RelativeTransformFindsTheLocalBack) {
    // parent * relativeTo(parent * local, parent) == parent * local, whatever the parent's scale.
    cysokl::Pcg32 rng(0x4233ull);
    f64 worstLocal = 0.0;
    for (int i = 0; i < 20000; ++i) {
        const DVec3 parentTranslation = randomVec3<f64>(rng, 1000.0);
        const DQuat parentRotation = randomUnitQuat<f64>(rng);
        const DVec3 parentScale = randomScale<f64>(rng);
        const DVec3 localTranslation = randomVec3<f64>(rng, 100.0);
        const DQuat localRotation = randomUnitQuat<f64>(rng);
        const DVec3 localScale = randomScale<f64>(rng);
        const DTransform parent{parentTranslation, parentRotation, parentScale};
        const DTransform local{localTranslation, localRotation, localScale};
        const DTransform relative = relativeTo(parent * local, parent);
        worstLocal = (max)(worstLocal, length(relative.translation - local.translation));
        CHECK(sameRotation(relative.rotation, local.rotation, 1.0e-13));
        CHECK(nearlyEqual(relative.scale, local.scale, 1.0e-13, 1.0e-13));
    }
    CHECK(1.0e-9 >= worstLocal);
    // f32, a parent up to 1 km away and a child 2 m from it: no more than the rounding of the
    // translations themselves (0.004 cm at 1 km), brought back through the scale.
    f64 worstFar = 0.0;
    for (int i = 0; i < 20000; ++i) {
        const DVec3 parentTranslation = randomVec3<f64>(rng, 100000.0);
        const Quat parentRotation = randomUnitQuat<f32>(rng);
        const f64 parentScale = randomRange(rng, 0.5, 2.0);
        const DVec3 localTranslation = randomVec3<f64>(rng, 200.0);
        const Transform parent{Vec3(parentTranslation), parentRotation, Vec3(static_cast<f32>(parentScale))};
        const Transform world = parent * Transform::fromTranslation(Vec3(localTranslation));
        const DTransform reference = relativeTo(DTransform(world), DTransform(parent));
        const Transform relative = relativeTo(world, parent);
        worstFar = (max)(worstFar, length(DVec3(relative.translation) - reference.translation));
    }
    std::printf("       relativeTo(Transform): local translation within %.2g (f64, stretched parents); f32, 1 km from the "
                "origin: off by %.2g cm\n",
                worstLocal, worstFar);
    CHECK(1.0e-3 >= worstFar);
}

CYSKALYR_TEST(TransformComposition) {
    cysokl::Pcg32 rng(0x7245ull);
    for (int i = 0; i < 20000; ++i) {
        const f64 uniform = randomRange(rng, 0.25, 4.0);
        const DTransform parent{randomVec3<f64>(rng, 1000.0), randomUnitQuat<f64>(rng), DVec3(uniform)};
        const DTransform local{randomVec3<f64>(rng, 100.0), randomUnitQuat<f64>(rng), randomScale<f64>(rng)};
        const DVec3 p = randomVec3<f64>(rng, 50.0);
        // parent * local applies local first, and equals the matrix product for a uniform parent scale.
        const DTransform world = parent * local;
        CHECK(nearlyEqual(transformPoint(world, p), transformPoint(parent, transformPoint(local, p)), 1.0e-9, 1.0e-12));
        CHECK(maxDifference(world.toMat4(), parent.toMat4() * local.toMat4()) <= 1.0e-9);
        CHECK(isNormalized(world.rotation, 1.0e-13));
        // Inverse and relative transforms (uniform scale).
        const DTransform back = inverse(parent) * parent;
        CHECK(nearlyEqual(back.translation, DVec3::zero(), 1.0e-9, 0.0) &&
              sameRotation(back.rotation, DQuat::identity(), 1.0e-13) &&
              nearlyEqual(back.scale, DVec3::one(), 1.0e-14, 0.0));
        const DTransform relative = relativeTo(world, parent);
        CHECK(nearlyEqual(relative.translation, local.translation, 1.0e-9, 1.0e-12) &&
              sameRotation(relative.rotation, local.rotation, 1.0e-13) &&
              nearlyEqual(relative.scale, local.scale, 1.0e-13, 1.0e-13));
        // Always-exact point inverse, non-uniform scale included.
        CHECK(nearlyEqual(inverseTransformPoint(local, transformPoint(local, p)), p, 1.0e-10, 1.0e-12));
        CHECK(nearlyEqual(inverseTransformVector(local, transformVector(local, p)), p, 1.0e-10, 1.0e-12));
        CHECK(nearlyEqual(inverseTransformDirection(local, transformDirection(local, p)), p, 1.0e-10, 1.0e-12));
        CHECK(nearlyEqual(length(transformDirection(local, p)), length(p), 1.0e-11, 1.0e-13));
        // Interpolation.
        const DTransform mid = lerp(parent, local, 0.5);
        CHECK(nearlyEqual(mid.translation, (parent.translation + local.translation) * 0.5, 1.0e-9, 1.0e-12) &&
              isNormalized(mid.rotation, 1.0e-13));
        CHECK(nearlyEqual(lerp(parent, local, 0.0).translation, parent.translation, 0.0, 0.0));
    }
    // Large world coordinates: a world transform 10 million km from the origin still resolves
    // a tenth of a millimetre.
    const DTransform farAway{DVec3{1.0e12, -2.0e12, 5.0e11}, DQuat::fromAxisAngle(DVec3::up(), 1.0), DVec3::one()};
    const DVec3 local{123.456, -78.9, 0.01};
    const DVec3 world = transformPoint(farAway, local);
    CHECK(nearlyEqual(inverseTransformPoint(farAway, world), local, 1.0e-3, 0.0));
    CHECK(abs(distance(world, farAway.translation) - length(local)) <= 1.0e-3);
    // The same in f32 loses the local offset entirely (one f32 ulp is 655 m out there): world
    // space must be f64.
    const Transform narrowed(farAway);
    CHECK(abs(distance(transformPoint(narrowed, Vec3(local)), narrowed.translation) - length(Vec3(local))) > 100.0f);
    // Non-uniform parent scale with a rotated child: documented as not representable.
    const DTransform stretched{DVec3::zero(), DQuat::identity(), DVec3{4.0, 1.0, 1.0}};
    const DTransform turned{DVec3::zero(), DQuat::fromAxisAngle(DVec3::up(), 0.5), DVec3::one()};
    CHECK(maxDifference((stretched * turned).toMat4(), stretched.toMat4() * turned.toMat4()) > 0.1);
    CHECK(maxDifference((stretched.toMat3x4() * turned.toMat3x4()).toMat4(), stretched.toMat4() * turned.toMat4()) ==
          0.0);
}

CYSKALYR_TEST(RigidTransforms) {
    // The SIMD path equals the compile-time path.
    expectRuntimeMatches(kRigidPoint, rigidPoint, "transformPoint(RigidTransform)");
    expectRuntimeMatches(kRigidInversePoint, rigidInversePoint, "inverseTransformPoint(RigidTransform)");
    expectRuntimeMatches(kRigidProductRotation, rigidProductRotation, "RigidTransform * RigidTransform (rotation)");
    expectRuntimeMatches(
        kRigidProductTranslation, rigidProductTranslation, "RigidTransform * RigidTransform (translation)");
    expectRuntimeMatches(kRigidInverse, rigidInverse, "inverse(RigidTransform)");
    expectRuntimeMatches(kRigidRelative, rigidRelative, "relativeTo(RigidTransform)");

    // f32: a rigid transform is a Transform whose scale is one, bit for bit.
    cysokl::Pcg32 rng(0x51D1Dull);
    for (int i = 0; i < 20000; ++i) {
        const RigidTransform a{randomVec3<f32>(rng, 1000.0), randomUnitQuat<f32>(rng)};
        const RigidTransform b{randomVec3<f32>(rng, 100.0), randomUnitQuat<f32>(rng)};
        const Vec3 p = randomVec3<f32>(rng, 50.0);
        const Transform ta = a.toTransform();
        const Transform tb = b.toTransform();
        bool ok = ta.scale == Vec3::one() && rigidPart(ta) == a;
        ok = ok && sameBits(transformPoint(a, p), transformPoint(ta, p)) &&
             sameBits(transformDirection(a, p), transformDirection(ta, p)) &&
             sameBits(inverseTransformPoint(a, p), inverseTransformPoint(ta, p)) &&
             sameBits(inverseTransformDirection(a, p), inverseTransformDirection(ta, p));
        const RigidTransform product = a * b;
        const Transform productReference = ta * tb;
        ok = ok && sameBits(product.rotation, productReference.rotation) &&
             sameBits(product.translation, productReference.translation);
        const RigidTransform inverted = inverse(a);
        const Transform invertedReference = inverse(ta);
        ok = ok && sameBits(inverted.rotation, invertedReference.rotation) &&
             sameBits(inverted.translation, invertedReference.translation);
        ok = ok && sameBits(a.toMat3x4(), ta.toMat3x4()) && sameBits(a.toMat4(), ta.toMat4());
        const RigidTransform mid = lerp(a, b, 0.25f);
        const Transform midReference = lerp(ta, tb, 0.25f);
        ok = ok && sameBits(mid.rotation, midReference.rotation) && sameBits(mid.translation, midReference.translation);
        // Shapes and frames.
        const Vec3 boxCenter = randomVec3<f32>(rng, 20.0); // one draw per statement: the same boxes on every compiler
        const Vec3 boxExtents = abs(randomVec3<f32>(rng, 10.0));
        const Aabb box = Aabb::fromCenterExtents(boxCenter, boxExtents);
        ok = ok && transformed(a, box) == transformed(ta, box) &&
             transformed(a, Sphere{p, 3.0f}) == transformed(ta, Sphere{p, 3.0f}) &&
             Obb::fromAabb(box, a) == Obb::fromAabb(box, ta);
        const RigidTransform inOpenXr = transformToFrame(kOpenXrFrame, a);
        const Transform inOpenXrReference = transformToFrame(kOpenXrFrame, ta);
        ok = ok && sameBits(inOpenXr.rotation, inOpenXrReference.rotation) &&
             sameBits(inOpenXr.translation, inOpenXrReference.translation);
        const RigidTransform fromOpenXr = transformFromFrame(kOpenXrFrame, a);
        const Transform fromOpenXrReference = transformFromFrame(kOpenXrFrame, ta);
        ok = ok && sameBits(fromOpenXr.rotation, fromOpenXrReference.rotation) &&
             sameBits(fromOpenXr.translation, fromOpenXrReference.translation);
        CHECK(ok);
    }

    // f64: against the matrices, and the algebra of a group.
    for (int i = 0; i < 20000; ++i) {
        const DRigidTransform parent{randomVec3<f64>(rng, 1000.0), randomUnitQuat<f64>(rng)};
        const DRigidTransform local{randomVec3<f64>(rng, 100.0), randomUnitQuat<f64>(rng)};
        const DRigidTransform third{randomVec3<f64>(rng, 100.0), randomUnitQuat<f64>(rng)};
        const DVec3 p = randomVec3<f64>(rng, 50.0);
        // parent * local applies local first, and is the matrix product.
        const DRigidTransform world = parent * local;
        CHECK(nearlyEqual(transformPoint(world, p), transformPoint(parent, transformPoint(local, p)), 1.0e-9, 1.0e-12));
        CHECK(maxDifference(world.toMat4(), parent.toMat4() * local.toMat4()) <= 1.0e-9);
        CHECK(nearlyEqual(transformPoint(world, p), transformPoint(world.toMat3x4(), p), 1.0e-9, 1.0e-12));
        CHECK(isNormalized(world.rotation, 1.0e-13));
        CHECK(nearlyEqual(transformPoint((parent * local) * third, p), transformPoint(parent * (local * third), p),
                          1.0e-9, 1.0e-12));
        // The inverse is the inverse of the matrix, on both sides.
        const DRigidTransform inverted = inverse(parent);
        CHECK(maxDifference(inverted.toMat4(), inverse(parent.toMat4())) <= 1.0e-9);
        const DRigidTransform left = inverted * parent;
        const DRigidTransform right = parent * inverted;
        CHECK(nearlyEqual(left.translation, DVec3::zero(), 1.0e-9, 0.0) &&
              sameRotation(left.rotation, DQuat::identity(), 1.0e-13) &&
              nearlyEqual(right.translation, DVec3::zero(), 1.0e-9, 0.0) &&
              sameRotation(right.rotation, DQuat::identity(), 1.0e-13));
        const DRigidTransform relative = relativeTo(world, parent);
        CHECK(nearlyEqual(relative.translation, local.translation, 1.0e-9, 1.0e-12) &&
              sameRotation(relative.rotation, local.rotation, 1.0e-13));
        CHECK(nearlyEqual(inverseTransformPoint(local, transformPoint(local, p)), p, 1.0e-10, 1.0e-12));
        CHECK(nearlyEqual(inverseTransformDirection(local, transformDirection(local, p)), p, 1.0e-10, 1.0e-12));
        CHECK(nearlyEqual(length(transformDirection(local, p)), length(p), 1.0e-11, 1.0e-13));
        const DRigidTransform mid = lerp(parent, local, 0.5);
        CHECK(nearlyEqual(mid.translation, (parent.translation + local.translation) * 0.5, 1.0e-9, 1.0e-12) &&
              isNormalized(mid.rotation, 1.0e-13));
        // Products are not renormalised; normalized() brings a drifted rotation back.
        const DRigidTransform drifted{parent.translation, parent.rotation * 1.5};
        CHECK(isNormalized(normalized(drifted).rotation, 1.0e-15) &&
              sameRotation(normalized(drifted).rotation, parent.rotation, 1.0e-13));
    }

    // relativeTo subtracts the translations first: two f32 poses a metre apart, 10 km from the
    // origin, keep the precision of their difference. inverse(parent) * world does not.
    f64 worstDirect = 0.0;
    f64 worstThroughInverse = 0.0;
    for (int i = 0; i < 20000; ++i) {
        const DVec3 far = randomUnitVec3<f64>(rng) * 1.0e6;
        const DRigidTransform exactParent{far + randomVec3<f64>(rng, 100.0), randomUnitQuat<f64>(rng)};
        const DRigidTransform exactLocal{randomVec3<f64>(rng, 100.0), randomUnitQuat<f64>(rng)};
        const RigidTransform parent(exactParent);
        const RigidTransform world(exactParent * exactLocal);
        // The reference is computed in f64 from the f32 poses themselves.
        const DVec3 reference = relativeTo(DRigidTransform(world), DRigidTransform(parent)).translation;
        worstDirect = (max)(worstDirect, length(DVec3(relativeTo(world, parent).translation) - reference));
        worstThroughInverse =
            (max)(worstThroughInverse, length(DVec3((inverse(parent) * world).translation) - reference));
    }
    std::printf("       relativeTo, f32 poses 1 m apart and 10 km from the origin: off by %.2g cm; through "
                "inverse(parent) * world: %.2g cm\n",
                worstDirect, worstThroughInverse);
    CHECK(worstDirect <= 2.0e-3 && worstThroughInverse > 10.0 * worstDirect);
}

CYSKALYR_TEST(HashingAndIdentity) {
    cysokl::HashMap<Quat, int> rotations;
    rotations.insert(Quat::identity(), 1);
    rotations.insert(kHalfTurnZ, 2);
    const int* halfTurn = rotations.find(kHalfTurnZ);
    CHECK(rotations.size() == 2 && halfTurn != nullptr && rotations.find(kHalfTurnX) == nullptr);
    CHECK(halfTurn != nullptr && *halfTurn == 2);
    CHECK(cysokl::hashOf(hidden(kCounting)) == kCounting.hash() &&
          cysokl::hashOf(hidden(Mat3x4(kAffine))) == Mat3x4(kAffine).hash());
    CHECK(cysokl::hashOf(kMove) == kMove.hash() &&
          cysokl::hashOf(Rotator::fromDegrees(1.0f, 2.0f, 3.0f)) == Rotator::fromDegrees(1.0f, 2.0f, 3.0f).hash());
    CHECK(cysokl::typeInfo<Mat4>().size == 64 && cysokl::typeInfo<Mat4>().alignment == 16 &&
          cysokl::typeInfo<Transform>().size == 48);
    CHECK(cysokl::typeInfo<DTransform>().size == 80 && cysokl::typeId<Quat>() != cysokl::typeId<Vec4>());
    CHECK(cysokl::hashOf(kTurnAndMove) == kTurnAndMove.hash() && cysokl::typeInfo<RigidTransform>().size == 32 &&
          cysokl::typeInfo<DRigidTransform>().size == 56 &&
          cysokl::typeId<RigidTransform>() != cysokl::typeId<Transform>());
}

// ===================================================================================================
// cyskalyr::fast for rotations and matrices (Jalon 18): an accuracy, not bits
// ===================================================================================================
CYSKALYR_TEST(FastRotationsAndInverseAccuracy) {
    cysokl::Pcg32 rng(0xFA5718ull);
    const auto relative = [](f32 value, f32 reference) {
        const f64 difference = std::fabs(static_cast<f64>(value) - static_cast<f64>(reference));
        return reference == 0.0f ? difference : difference / std::fabs(static_cast<f64>(reference));
    };
    const auto ulps = [](f32 a, f32 b) {
        const auto ordered = [](f32 v) {
            const u32 bits = detail::toBits(v);
            const i64 magnitude = static_cast<i64>(bits & 0x7fffffffu);
            return (bits & 0x80000000u) != 0 ? -magnitude : magnitude;
        };
        const i64 difference = ordered(a) - ordered(b);
        return 0 > difference ? -difference : difference;
    };
    f64 worstVec3 = 0.0;
    f64 worstQuat = 0.0;
    f64 worstSlerp = 0.0;
    f64 worstProduct = 0.0;
    f64 worstRotate = 0.0;
    f64 worstMulVec4 = 0.0;
    f64 worstInverse = 0.0;
    i64 worstInverseUlps = 0;
    for (int i = 0; i < 100000 / kWorkDivisor; ++i) {
        // Every scale whose squared length stays a normal f32.
        const f32 scale = std::ldexp(1.0f, rng.rangeInt(-55, 55));
        const Vec3 v = randomVec3<f32>(rng, 1.0) * scale;
        const Quat q{static_cast<f32>(randomRange(rng, -1.0, 1.0)) * scale,
                     static_cast<f32>(randomRange(rng, -1.0, 1.0)) * scale,
                     static_cast<f32>(randomRange(rng, -1.0, 1.0)) * scale,
                     static_cast<f32>(randomRange(rng, -1.0, 1.0)) * scale};
        if (lengthSquared(v) >= Constants<f32>::minPositive) {
            const Vec3 exactV = normalize(v);
            const Vec3 fastV = fast::normalize(v);
            for (usize k = 0; k < 3; ++k) {
                const f64 e = exactV[k] != 0.0f ? relative(fastV[k], exactV[k]) : 0.0;
                worstVec3 = e > worstVec3 ? e : worstVec3;
            }
        }
        if (lengthSquared(q) >= Constants<f32>::minPositive) {
            const Quat exactQ = normalize(q);
            const Quat fastQ = fast::normalize(q);
            const f32 exactLanes[4] = {exactQ.x, exactQ.y, exactQ.z, exactQ.w};
            const f32 fastLanes[4] = {fastQ.x, fastQ.y, fastQ.z, fastQ.w};
            for (usize k = 0; k < 4; ++k) {
                const f64 e = exactLanes[k] != 0.0f ? relative(fastLanes[k], exactLanes[k]) : 0.0;
                worstQuat = e > worstQuat ? e : worstQuat;
            }
        }
        // slerp: unit quaternions, both hemispheres, t in [0, 1].
        const Quat a = randomUnitQuat<f32>(rng);
        const Quat b = randomUnitQuat<f32>(rng);
        const f32 t = static_cast<f32>(rng.nextDouble());
        const Quat exactS = slerp(a, b, t);
        const Quat fastS = fast::slerp(a, b, t);
        const f64 slerpError = static_cast<f64>((max)((max)(abs(fastS.x - exactS.x), abs(fastS.y - exactS.y)),
                                                      (max)(abs(fastS.z - exactS.z), abs(fastS.w - exactS.w))));
        worstSlerp = slerpError > worstSlerp ? slerpError : worstSlerp;
        // Products and rotation by fused multiply-adds (unit quaternions).
        const Quat exactP = a * b;
        const Quat fastP = fast::multiply(a, b);
        const f64 productError = static_cast<f64>((max)((max)(abs(fastP.x - exactP.x), abs(fastP.y - exactP.y)),
                                                        (max)(abs(fastP.z - exactP.z), abs(fastP.w - exactP.w))));
        worstProduct = productError > worstProduct ? productError : worstProduct;
        const Vec3 exactR = rotate(a, v);
        const Vec3 fastR = fast::rotate(a, v);
        const f64 rotateError =
            static_cast<f64>((max)((max)(abs(fastR.x - exactR.x), abs(fastR.y - exactR.y)), abs(fastR.z - exactR.z)));
        const f64 vx = static_cast<f64>(v.x);
        const f64 vy = static_cast<f64>(v.y);
        const f64 vz = static_cast<f64>(v.z);
        const f64 vLength = std::sqrt(vx * vx + vy * vy + vz * vz);
        if (vLength > 0.0) {
            worstRotate = rotateError / vLength > worstRotate ? rotateError / vLength : worstRotate;
        }
        const Mat4 m = randomMat4<f32>(rng, 4.0);
        const Vec4 w{static_cast<f32>(randomRange(rng, -1.0, 1.0)), static_cast<f32>(randomRange(rng, -1.0, 1.0)),
                     static_cast<f32>(randomRange(rng, -1.0, 1.0)), static_cast<f32>(randomRange(rng, -1.0, 1.0))};
        const Vec4 exactM = m * w;
        const Vec4 fastM = fast::multiply(m, w);
        for (usize r = 0; r < 4; ++r) {
            f64 terms = 0.0;
            for (usize c = 0; c < 4; ++c) {
                terms += std::fabs(static_cast<f64>(m.at(r, c)) * static_cast<f64>(w[c]));
            }
            const f64 e = std::fabs(static_cast<f64>(fastM[r]) - static_cast<f64>(exactM[r])) / terms;
            worstMulVec4 = e > worstMulVec4 ? e : worstMulVec4;
        }
        // inverse: fused multiply-adds, one reciprocal and sixteen multiplications. Measured against
        // the f64 inverse, relative to the condition number (infinity norm) and the largest element.
        if (std::fabs(determinant(m)) > 1.0e-3f) {
            const Mat4 exactInverse = inverse(m);
            const Mat4 fastInverse = fast::inverse(m);
            DMat4 wide;
            for (usize c = 0; c < 4; ++c) {
                for (usize r = 0; r < 4; ++r) {
                    wide.at(r, c) = static_cast<f64>(m.at(r, c));
                }
            }
            const DMat4 reference = inverse(wide);
            f64 normM = 0.0;
            f64 normInverse = 0.0;
            f64 largest = 0.0;
            for (usize r = 0; r < 4; ++r) {
                f64 rowM = 0.0;
                f64 rowInverse = 0.0;
                for (usize c = 0; c < 4; ++c) {
                    rowM += std::fabs(static_cast<f64>(m.at(r, c)));
                    rowInverse += std::fabs(reference.at(r, c));
                    largest = (max)(largest, std::fabs(reference.at(r, c)));
                }
                normM = (max)(normM, rowM);
                normInverse = (max)(normInverse, rowInverse);
            }
            for (usize c = 0; c < 4; ++c) {
                for (usize r = 0; r < 4; ++r) {
                    const f64 e = std::fabs(static_cast<f64>(fastInverse.at(r, c)) - reference.at(r, c)) /
                                  (normM * normInverse * largest);
                    worstInverse = e > worstInverse ? e : worstInverse;
                    const i64 d = ulps(fastInverse.at(r, c), exactInverse.at(r, c));
                    worstInverseUlps = d > worstInverseUlps ? d : worstInverseUlps;
                }
            }
        }
    }
    std::printf("       fast::normalize: %.2f (Vec3) and %.2f (Quat) x 2^-23 relative; fast::slerp: %.2f x 2^-24; "
                "fast::multiply: %.2f (Quat), %.2f (Mat4 Vec4) x 2^-24; fast::rotate: %.2f x 2^-24 |v|; "
                "fast::inverse: %.2f x 2^-24 k max|inverse| (%lld ulp from inverse)\n",
                worstVec3 / 0x1.0p-23, worstQuat / 0x1.0p-23, worstSlerp / 0x1.0p-24, worstProduct / 0x1.0p-24,
                worstMulVec4 / 0x1.0p-24, worstRotate / 0x1.0p-24, worstInverse / 0x1.0p-24,
                static_cast<long long>(worstInverseUlps));
    CHECK(5.0 * 0x1.0p-23 >= worstVec3);
    CHECK(5.0 * 0x1.0p-23 >= worstQuat);
    CHECK(6.0 * 0x1.0p-24 >= worstSlerp);
    CHECK(6.0 * 0x1.0p-24 >= worstProduct);
    CHECK(6.0 * 0x1.0p-24 >= worstMulVec4);
    CHECK(12.0 * 0x1.0p-24 >= worstRotate);
    CHECK(8.0 * 0x1.0p-24 >= worstInverse);
#if !CYSKALYR_SCALAR_FMA
    // Without the fused instruction: the same terms as inverse(m), only the scaling differs.
    CHECK(2 >= worstInverseUlps);
#endif
    // Outside the fast domain: the exact functions, to the bit.
    const Quat a = Quat::fromAxisAngle(Vec3::up(), 0.3f);
    const Quat b = Quat::fromAxisAngle(Vec3::up(), 0.3001f);
    CHECK(sameBits(fast::slerp(hidden(a), hidden(b), 0.5f), slerp(a, b, 0.5f)));
    CHECK(sameBits(fast::slerp(hidden(a), hidden(-b), 1.5f), slerp(a, -b, 1.5f)));
    // In a constant expression the fast functions are the exact ones.
    static_assert(fast::normalize(Vec3{3.0f, 0.0f, 4.0f}) == normalize(Vec3{3.0f, 0.0f, 4.0f}));
    static_assert(fast::normalize(Quat{0.0f, 0.0f, 0.0f, 2.0f}) == Quat::identity());
    static_assert(fast::inverse(Mat4::identity()) == Mat4::identity());
    static_assert(fast::multiply(Quat::identity(), Quat::identity()) == Quat::identity());
    static_assert(fast::rotate(Quat::identity(), Vec3::up()) == Vec3::up());
    static_assert(fast::multiply(Mat4::identity(), Vec4{1.0f, 2.0f, 3.0f, 4.0f}) == Vec4{1.0f, 2.0f, 3.0f, 4.0f});
}

} // namespace cyskalyr::tests

int main(int argc, char** argv) {
    return cyskalyr::test::runAll("cyskalyr_rotation_and_matrix_regression", argc, argv);
}
