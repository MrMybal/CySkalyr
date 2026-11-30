// CySkalyr - linear/Quat.h
// Rotation quaternion: Quat (f32), DQuat (f64).
//
//   Quat yaw = Quat::fromAxisAngle(Vec3::up(), radians(90.0f));
//   Vec3 v = rotate(yaw, Vec3::forward());          // Vec3::right(): a positive yaw turns right
//   Quat both = yaw * pitch;                         // applies pitch first, then yaw
//
// Conventions (docs/Conventions.md):
// - Components (x, y, z, w), w last: the memory order of glTF, Unreal, DirectXMath. The default
//   value is the identity (0, 0, 0, 1).
// - Hamilton product: a * b applies b first, then a, exactly like the matrices
//   (toMat3(a * b) == toMat3(a) * toMat3(b)) and the transforms (parent * local).
// - fromAxisAngle uses the usual formula q = (axis * sin(angle/2), cos(angle/2)). In Cyngine's
//   left-handed frame a positive angle is therefore a rotation that looks CLOCKWISE when the axis
//   points toward the viewer: +90 degrees about +Z (up) takes +X (forward) to +Y (right).
// - Functions that rotate expect a unit quaternion (checked in debug builds where it is cheap).
//
// Quat is 16 bytes aligned on 16 and goes through simd/Float4.h at run time; the order of the
// operations is fixed and identical in constant expressions:
//     (a * b).x = (a.w*b.x + a.x*b.w) + (a.y*b.z - a.z*b.y)
//     (a * b).y = (a.w*b.y - a.x*b.z) + (a.y*b.w + a.z*b.x)
//     (a * b).z = (a.w*b.z + a.x*b.y) + (a.z*b.w - a.y*b.x)
//     (a * b).w = (a.w*b.w - a.x*b.x) + (-(a.y*b.y) - a.z*b.z)
//     rotate(q, v) = v + (t * q.w + cross(q.xyz, t)),  t = 2 * cross(q.xyz, v)
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include "cyskalyr/core/Approx.h"
#include "cyskalyr/core/Config.h"
#include "cyskalyr/core/Constants.h"
#include "cyskalyr/core/Math.h"
#include "cyskalyr/core/Scalar.h"
#include "cyskalyr/linear/Forward.h"
#include "cyskalyr/linear/Vec3.h"
#include "cyskalyr/linear/Vec4.h"
#include "cyskalyr/simd/Float4.h"

#include "cysokl/diag/Assert.h"
#include "cysokl/hash/Hasher.h"
#include "cysokl/types/TypeId.h"

#include <concepts>
#include <type_traits>

namespace cyskalyr {

template <Real T> struct alignas(detail::kVec4Alignment<T>) TQuat {
    using Component = T;

    T x{};
    T y{};
    T z{};
    T w{T(1)};

    /// The identity rotation.
    constexpr TQuat() noexcept = default;
    constexpr TQuat(T xValue, T yValue, T zValue, T wValue) noexcept : x(xValue), y(yValue), z(zValue), w(wValue) {}
    constexpr TQuat(const TVec3<T>& vectorPart, T scalarPart) noexcept
        : x(vectorPart.x), y(vectorPart.y), z(vectorPart.z), w(scalarPart) {}
    /// Precision conversion (f32 <-> f64). Renormalise after narrowing if exact unit length matters.
    template <Real U>
    constexpr explicit TQuat(const TQuat<U>& other) noexcept
        : x(static_cast<T>(other.x)), y(static_cast<T>(other.y)), z(static_cast<T>(other.z)),
          w(static_cast<T>(other.w)) {}

    [[nodiscard]] static constexpr TQuat identity() noexcept { return {T(0), T(0), T(0), T(1)}; }

    /// Rotation of `angle` radians about the unit vector `axis` (see the sign convention above).
    [[nodiscard]] static constexpr TQuat fromAxisAngle(const TVec3<T>& axis, T angle) noexcept {
        CY_ASSERT_MSG(isNormalized(axis), "fromAxisAngle: the axis must be a unit vector");
        const SinCos<T> half = sinCos(angle * T(0.5));
        return {axis.x * half.sin, axis.y * half.sin, axis.z * half.sin, half.cos};
    }

    /// Shortest rotation that takes the unit vector `from` onto the unit vector `to`. For opposite
    /// vectors (no unique answer) the half turn is about anyPerpendicular(from).
    [[nodiscard]] static constexpr TQuat fromTo(const TVec3<T>& from, const TVec3<T>& to) noexcept {
        CY_ASSERT_MSG(isNormalized(from) && isNormalized(to), "fromTo: unit vectors required");
        const T cosine = dot(from, to);
        if (!(cosine > T(-1) + T(64) * Constants<T>::epsilon)) {
            const TVec3<T> axis = normalize(anyPerpendicular(from));
            return {axis.x, axis.y, axis.z, T(0)};
        }
        // (from x to, 1 + from . to) is the rotation of twice the half angle, un-normalised.
        const TVec3<T> c = cross(from, to);
        const T scalar = T(1) + cosine;
        const T inverseLength = T(1) / sqrt((c.x * c.x + c.y * c.y) + (c.z * c.z + scalar * scalar));
        return {c.x * inverseLength, c.y * inverseLength, c.z * inverseLength, scalar * inverseLength};
    }

    [[nodiscard]] constexpr TVec3<T> xyz() const noexcept { return {x, y, z}; }

    [[nodiscard]] constexpr T& operator[](usize index) noexcept {
        CY_ASSERT_MSG(index < 4, "Quat index out of range");
        return index == 0 ? x : (index == 1 ? y : (index == 2 ? z : w));
    }
    [[nodiscard]] constexpr const T& operator[](usize index) const noexcept {
        CY_ASSERT_MSG(index < 4, "Quat index out of range");
        return index == 0 ? x : (index == 1 ? y : (index == 2 ? z : w));
    }

    /// For cysokl::hashOf / HashMap keys. q and -q (the same rotation) hash differently, as they
    /// compare different.
    [[nodiscard]] constexpr u64 hash() const noexcept { return cysokl::hashOfAll(x, y, z, w); }

    /// Exact component-wise equality. q and -q describe the same rotation but are not equal: see
    /// sameRotation().
    friend constexpr bool operator==(const TQuat& a, const TQuat& b) noexcept {
        return a.x == b.x && a.y == b.y && a.z == b.z && a.w == b.w;
    }

    constexpr TQuat& operator*=(const TQuat& other) noexcept { return *this = *this * other; }
};

static_assert(sizeof(TQuat<f32>) == 16 && alignof(TQuat<f32>) == 16 && sizeof(TQuat<f64>) == 32 &&
              alignof(TQuat<f64>) == 8);
static_assert(std::is_trivially_copyable_v<TQuat<f32>> && std::is_standard_layout_v<TQuat<f32>>);

namespace detail {

[[nodiscard]] CY_FORCEINLINE simd::Float4 toFloat4(const TQuat<f32>& q) noexcept {
    return simd::load4a(reinterpret_cast<const f32*>(&q));
}
[[nodiscard]] CY_FORCEINLINE TQuat<f32> toQuat(simd::Float4 lanes) noexcept {
    TQuat<f32> result;
    simd::store4a(reinterpret_cast<f32*>(&result), lanes);
    return result;
}

} // namespace detail

// ---------------------------------------------------------------------------------------------------
// Component-wise operations (interpolation building blocks; the results are not unit quaternions)
// ---------------------------------------------------------------------------------------------------
template <Real T> [[nodiscard]] constexpr TQuat<T> operator-(const TQuat<T>& q) noexcept {
    return {-q.x, -q.y, -q.z, -q.w};
}
template <Real T> [[nodiscard]] constexpr TQuat<T> operator+(const TQuat<T>& a, const TQuat<T>& b) noexcept {
    return {a.x + b.x, a.y + b.y, a.z + b.z, a.w + b.w};
}
template <Real T> [[nodiscard]] constexpr TQuat<T> operator*(const TQuat<T>& q, T scalar) noexcept {
    return {q.x * scalar, q.y * scalar, q.z * scalar, q.w * scalar};
}

/// (a.x*b.x + a.y*b.y) + (a.z*b.z + a.w*b.w): the cosine of half the angle between two unit
/// quaternions.
template <Real T> [[nodiscard]] constexpr T dot(const TQuat<T>& a, const TQuat<T>& b) noexcept {
    if constexpr (std::same_as<T, f32>) {
        if (!std::is_constant_evaluated()) {
            return simd::dot4(detail::toFloat4(a), detail::toFloat4(b));
        }
    }
    return (a.x * b.x + a.y * b.y) + (a.z * b.z + a.w * b.w);
}
template <Real T> [[nodiscard]] constexpr T lengthSquared(const TQuat<T>& q) noexcept {
    return dot(q, q);
}
template <Real T> [[nodiscard]] constexpr T length(const TQuat<T>& q) noexcept {
    return sqrt(lengthSquared(q));
}
/// q / length(q), one division per component. Requires a non-zero, finite quaternion.
template <Real T> [[nodiscard]] constexpr TQuat<T> normalize(const TQuat<T>& q) noexcept {
    const T l = length(q);
    CY_ASSERT_MSG(l > T(0), "normalize: zero-length or NaN quaternion");
    if constexpr (std::same_as<T, f32>) {
        if (!std::is_constant_evaluated()) {
            return detail::toQuat(detail::toFloat4(q) / simd::splat(l));
        }
    }
    return {q.x / l, q.y / l, q.z / l, q.w / l};
}
/// normalize(q), or `fallback` (the identity by default) when the squared length is zero,
/// subnormal, infinite or NaN.
template <Real T>
[[nodiscard]] constexpr TQuat<T> normalizeOr(const TQuat<T>& q,
                                             const TQuat<T>& fallback = TQuat<T>::identity()) noexcept {
    const T squared = lengthSquared(q);
    if (!(squared >= Constants<T>::minPositive) || !isFinite(squared)) {
        return fallback;
    }
    const T l = sqrt(squared);
    return {q.x / l, q.y / l, q.z / l, q.w / l};
}
/// normalize(q), or `fallback` when the length of `q` is not greater than `minLength` (or is not
/// finite): the form for code that has a tolerance of its own, such as the blend of several
/// rotations whose weights may cancel. The fallback is explicit here: with three arguments there
/// is no default to guess.
template <Real T>
[[nodiscard]] constexpr TQuat<T> normalizeOr(const TQuat<T>& q, const TQuat<T>& fallback, T minLength) noexcept {
    const T squared = lengthSquared(q);
    if (!isFinite(squared)) {
        return fallback;
    }
    const T l = sqrt(squared);
    if (!(l > minLength)) {
        return fallback;
    }
    return {q.x / l, q.y / l, q.z / l, q.w / l};
}
/// True when |q|^2 is within `tolerance` of 1.
template <Real T>
[[nodiscard]] constexpr bool isNormalized(const TQuat<T>& q, T tolerance = Constants<T>::unitTolerance) noexcept {
    return tolerance >= abs(lengthSquared(q) - T(1));
}
template <Real T> [[nodiscard]] constexpr bool isNaN(const TQuat<T>& q) noexcept {
    return isNaN(q.x) || isNaN(q.y) || isNaN(q.z) || isNaN(q.w);
}
template <Real T> [[nodiscard]] constexpr bool isFinite(const TQuat<T>& q) noexcept {
    return isFinite(q.x) && isFinite(q.y) && isFinite(q.z) && isFinite(q.w);
}
/// nearlyEqual() of every pair of components (q and -q are NOT nearly equal: see sameRotation()).
template <Real T>
[[nodiscard]] constexpr bool nearlyEqual(const TQuat<T>& a, const TQuat<T>& b,
                                         T absTolerance = Constants<T>::absTolerance,
                                         T relTolerance = Constants<T>::relTolerance) noexcept {
    return nearlyEqual(a.x, b.x, absTolerance, relTolerance) && nearlyEqual(a.y, b.y, absTolerance, relTolerance) &&
           nearlyEqual(a.z, b.z, absTolerance, relTolerance) && nearlyEqual(a.w, b.w, absTolerance, relTolerance);
}
/// True when the unit quaternions a and b describe the same rotation up to `tolerance`
/// (|dot(a, b)| >= 1 - tolerance), whatever their signs.
template <Real T>
[[nodiscard]] constexpr bool sameRotation(const TQuat<T>& a, const TQuat<T>& b,
                                          T tolerance = Constants<T>::unitTolerance) noexcept {
    return abs(dot(a, b)) >= T(1) - tolerance;
}

// ---------------------------------------------------------------------------------------------------
// Rotation algebra
// ---------------------------------------------------------------------------------------------------
/// Hamilton product: the rotation b followed by the rotation a.
template <Real T> [[nodiscard]] constexpr TQuat<T> operator*(const TQuat<T>& a, const TQuat<T>& b) noexcept {
    if constexpr (std::same_as<T, f32>) {
        if (!std::is_constant_evaluated()) {
            using namespace simd;
            const Float4 fb = detail::toFloat4(b);
            // Sign patterns of the four products (lane order x, y, z, w).
            const Float4 signX = set(0.0f, -0.0f, 0.0f, -0.0f); // a.x * (b.w, -b.z,  b.y, -b.x)
            const Float4 signY = set(0.0f, 0.0f, -0.0f, -0.0f); // a.y * (b.z,  b.w, -b.x, -b.y)
            const Float4 signZ = set(-0.0f, 0.0f, 0.0f, -0.0f); // a.z * (-b.y, b.x,  b.w, -b.z)
            const Float4 t0 = splat(a.w) * fb;
            const Float4 t1 = bitXor(splat(a.x) * swizzle<3, 2, 1, 0>(fb), signX);
            const Float4 t2 = bitXor(splat(a.y) * swizzle<2, 3, 0, 1>(fb), signY);
            const Float4 t3 = bitXor(splat(a.z) * swizzle<1, 0, 3, 2>(fb), signZ);
            return detail::toQuat((t0 + t1) + (t2 + t3));
        }
    }
    return {(a.w * b.x + a.x * b.w) + (a.y * b.z - a.z * b.y), (a.w * b.y - a.x * b.z) + (a.y * b.w + a.z * b.x),
            (a.w * b.z + a.x * b.y) + (a.z * b.w - a.y * b.x), (a.w * b.w - a.x * b.x) + (-(a.y * b.y) - a.z * b.z)};
}

/// (-x, -y, -z, w): the inverse rotation of a unit quaternion.
template <Real T> [[nodiscard]] constexpr TQuat<T> conjugate(const TQuat<T>& q) noexcept {
    return {-q.x, -q.y, -q.z, q.w};
}
/// conjugate(q) / |q|^2: the inverse of any non-zero quaternion. For a unit quaternion use
/// conjugate(), which is exact.
template <Real T> [[nodiscard]] constexpr TQuat<T> inverse(const TQuat<T>& q) noexcept {
    const T squared = lengthSquared(q);
    CY_ASSERT_MSG(squared > T(0), "inverse: zero-length or NaN quaternion");
    return {-q.x / squared, -q.y / squared, -q.z / squared, q.w / squared};
}

/// The vector v rotated by the unit quaternion q.
template <Real T> [[nodiscard]] constexpr TVec3<T> rotate(const TQuat<T>& q, const TVec3<T>& v) noexcept {
    if constexpr (std::same_as<T, f32>) {
        if (!std::is_constant_evaluated()) {
            using namespace simd;
            const Float4 u = detail::toFloat4(q); // lane w (q.w) does not reach the x, y, z results
            const Float4 fv = load3(&v.x);
            const Float4 c = cross3(u, fv);
            const Float4 t = c + c;
            const Float4 r = fv + (t * splat(q.w) + cross3(u, t));
            TVec3<f32> result;
            store3(&result.x, r);
            return result;
        }
    }
    const TVec3<T> u{q.x, q.y, q.z};
    const TVec3<T> c = cross(u, v);
    const TVec3<T> t = c + c;
    return v + (t * q.w + cross(u, t));
}
/// rotate(q, v).
template <Real T> [[nodiscard]] constexpr TVec3<T> operator*(const TQuat<T>& q, const TVec3<T>& v) noexcept {
    return rotate(q, v);
}
/// The vector v rotated by the inverse of the unit quaternion q.
template <Real T> [[nodiscard]] constexpr TVec3<T> inverseRotate(const TQuat<T>& q, const TVec3<T>& v) noexcept {
    return rotate(conjugate(q), v);
}

/// Where the rotation takes +X (forward): the first column of its matrix.
template <Real T> [[nodiscard]] constexpr TVec3<T> forwardVector(const TQuat<T>& q) noexcept {
    return {T(1) - T(2) * (q.y * q.y + q.z * q.z), T(2) * (q.x * q.y + q.w * q.z), T(2) * (q.x * q.z - q.w * q.y)};
}
/// Where the rotation takes +Y (right): the second column of its matrix.
template <Real T> [[nodiscard]] constexpr TVec3<T> rightVector(const TQuat<T>& q) noexcept {
    return {T(2) * (q.x * q.y - q.w * q.z), T(1) - T(2) * (q.x * q.x + q.z * q.z), T(2) * (q.y * q.z + q.w * q.x)};
}
/// Where the rotation takes +Z (up): the third column of its matrix.
template <Real T> [[nodiscard]] constexpr TVec3<T> upVector(const TQuat<T>& q) noexcept {
    return {T(2) * (q.x * q.z + q.w * q.y), T(2) * (q.y * q.z - q.w * q.x), T(1) - T(2) * (q.x * q.x + q.y * q.y)};
}

/// Angle of the rotation, in [0, pi] (the shortest way round): 2 * atan2(|xyz|, |w|).
template <Real T> [[nodiscard]] constexpr T rotationAngle(const TQuat<T>& q) noexcept {
    return T(2) * atan2(length(q.xyz()), abs(q.w));
}
/// Unit axis of the rotation, oriented so that rotationAngle() about it reproduces q;
/// `fallback` when the rotation is the identity (no axis).
template <Real T>
[[nodiscard]] constexpr TVec3<T> rotationAxis(const TQuat<T>& q,
                                              const TVec3<T>& fallback = TVec3<T>::unitX()) noexcept {
    const TVec3<T> axis = normalizeOr(q.xyz(), TVec3<T>::zero());
    if (axis == TVec3<T>::zero()) {
        return fallback;
    }
    return signBit(q.w) ? -axis : axis;
}
/// Angle between two rotations, in [0, pi]: the angle of a * conjugate(b).
template <Real T> [[nodiscard]] constexpr T angleBetween(const TQuat<T>& a, const TQuat<T>& b) noexcept {
    return rotationAngle(a * conjugate(b));
}

// ---------------------------------------------------------------------------------------------------
// Swing and twist, angular velocity
// ---------------------------------------------------------------------------------------------------
/// A rotation split in two: `twist` turns about a chosen axis, `swing` about an axis
/// perpendicular to it, and rotation == swing * twist (the twist is applied first).
template <Real T> struct TSwingTwist {
    TQuat<T> swing{};
    TQuat<T> twist{};
};
using SwingTwist = TSwingTwist<f32>;
using DSwingTwist = TSwingTwist<f64>;

/// Splits the unit quaternion `q` into a twist about `unitTwistAxis` and a swing that tilts that
/// axis: q == swing * twist. What a joint needs to limit the roll of a limb (the twist) apart from
/// the cone its direction may sweep (the swing).
///
/// twist = (unitTwistAxis * d, q.w) / sqrt(d*d + q.w*q.w), with d = dot(q.xyz, unitTwistAxis), and
/// swing = q * conjugate(twist). The swing always has w >= 0 (it never goes the long way round).
/// The twist keeps the sign of q: pass a quaternion with w >= 0 (negate it otherwise: q and -q
/// are the same rotation) to read a twist angle in [-pi, pi] as
/// 2 * atan2(dot(twist.xyz, unitTwistAxis), twist.w).
///
/// When q is a half turn about an axis perpendicular to `unitTwistAxis` every twist fits (d and
/// q.w are both zero): the twist returned is the identity and the swing is q.
template <Real T>
[[nodiscard]] constexpr TSwingTwist<T> swingTwist(const TQuat<T>& q, const TVec3<T>& unitTwistAxis) noexcept {
    CY_ASSERT_MSG(isNormalized(unitTwistAxis), "swingTwist: the twist axis must be a unit vector");
    const T along = dot(q.xyz(), unitTwistAxis);
    const T squared = along * along + q.w * q.w;
    if (!(squared > Constants<T>::epsilon * Constants<T>::epsilon)) {
        return {q, TQuat<T>::identity()};
    }
    const T norm = sqrt(squared);
    const T scale = along / norm;
    const TQuat<T> twist{unitTwistAxis.x * scale, unitTwistAxis.y * scale, unitTwistAxis.z * scale, q.w / norm};
    return {q * conjugate(twist), twist};
}

/// The rotation vector of the unit quaternion `q`: its axis times its angle, by the shortest way
/// round (length in [0, pi]; q and -q give the same vector). Twice the logarithm of q. What an
/// inertialisation, a PD controller or an angular velocity is made of: the difference of two
/// orientations as a vector, rotationVector(target * conjugate(current)).
template <Real T> [[nodiscard]] constexpr TVec3<T> rotationVector(const TQuat<T>& q) noexcept {
    const TVec3<T> v = signBit(q.w) ? -q.xyz() : q.xyz();
    const T sine = length(v); // sin(angle / 2)
    if (!(sine > T(0))) {
        return TVec3<T>::zero();
    }
    const T angle = T(2) * atan2(sine, abs(q.w));
    return v * (angle / sine);
}
/// The rotation of |v| radians about v (the sense of fromAxisAngle): the inverse of
/// rotationVector, the exponential of v / 2. A vector too short to have a direction gives the
/// identity plus its first-order term.
template <Real T> [[nodiscard]] constexpr TQuat<T> fromRotationVector(const TVec3<T>& v) noexcept {
    const T angleSquared = lengthSquared(v);
    if (!(angleSquared >= Constants<T>::minPositive) || !isFinite(angleSquared)) {
        return isFinite(angleSquared) ? TQuat<T>{v.x * T(0.5), v.y * T(0.5), v.z * T(0.5), T(1)}
                                      : TQuat<T>::identity();
    }
    const T angle = sqrt(angleSquared);
    const SinCos<T> half = sinCos(angle * T(0.5));
    const T scale = half.sin / angle;
    return {v.x * scale, v.y * scale, v.z * scale, half.cos};
}

/// The orientation `q` after turning for `dt` at the angular velocity `angularVelocity`: a vector
/// along the axis of rotation, in the frame `q` rotates into (world space for a body), whose
/// length is the rate in radians per unit of time, with the sense of fromAxisAngle.
///
/// Exact for a constant velocity (the exponential map, not its first-order approximation):
/// normalize(delta * q), delta being the rotation of |angularVelocity| * dt about its direction.
/// A turn too small to have a direction (squared angle below the smallest normal number) returns
/// q unchanged. For a velocity given in the body's own frame, pass rotate(q, bodyVelocity).
template <Real T>
[[nodiscard]] constexpr TQuat<T> integrateRotation(const TQuat<T>& q, const TVec3<T>& angularVelocity, T dt) noexcept {
    const TVec3<T> turn = angularVelocity * dt;
    const T angleSquared = lengthSquared(turn);
    if (!(angleSquared >= Constants<T>::minPositive) || !isFinite(angleSquared)) {
        return q;
    }
    const T angle = sqrt(angleSquared);
    const SinCos<T> half = sinCos(angle * T(0.5));
    const T scale = half.sin / angle;
    const TQuat<T> delta{turn.x * scale, turn.y * scale, turn.z * scale, half.cos};
    return normalize(delta * q);
}

// ---------------------------------------------------------------------------------------------------
// Interpolation
// ---------------------------------------------------------------------------------------------------
/// Normalised linear interpolation along the shortest arc: cheap, commutative, not constant
/// angular speed. The result is a unit quaternion.
template <Real T> [[nodiscard]] constexpr TQuat<T> nlerp(const TQuat<T>& a, const TQuat<T>& b, T t) noexcept {
    const TQuat<T> target = T(0) > dot(a, b) ? -b : b;
    return normalizeOr(a * (T(1) - t) + target * t, a);
}
/// Spherical linear interpolation along the shortest arc: constant angular speed.
template <Real T> [[nodiscard]] constexpr TQuat<T> slerp(const TQuat<T>& a, const TQuat<T>& b, T t) noexcept {
    T cosine = dot(a, b);
    TQuat<T> target = b;
    if (T(0) > cosine) {
        target = -b;
        cosine = -cosine;
    }
    if (cosine > T(0.9995)) {
        return normalizeOr(a * (T(1) - t) + target * t, a); // nearly parallel: the sine ratio is ill-conditioned
    }
    const T theta = acos(cosine);
    const T sine = sin(theta);
    const T weightA = sin((T(1) - t) * theta) / sine;
    const T weightB = sin(t * theta) / sine;
    return a * weightA + target * weightB;
}

} // namespace cyskalyr

CY_STABLE_TYPE_NAME(cyskalyr::Quat, "CySkalyr.Quat");
CY_STABLE_TYPE_NAME(cyskalyr::DQuat, "CySkalyr.DQuat");
