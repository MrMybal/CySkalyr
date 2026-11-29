// CySkalyr - geom/Ray.h
// Ray and segment: Ray / DRay, Segment / DSegment.
//
//   Ray ray = Ray::fromTo(eye, target);              // unit direction
//   Vec3 p = ray.pointAt(250.0f);                    // 2.5 m along the ray
//   Segment edge{a, b};
//
// A ray starts at `origin` and goes along the UNIT vector `direction`: the parameter t of
// pointAt(t) is a distance, in world units. A segment is the set of points between `a` and `b`,
// both included; its parameter runs from 0 at `a` to 1 at `b`.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include "cyskalyr/core/Approx.h"
#include "cyskalyr/core/Config.h"
#include "cyskalyr/core/Constants.h"
#include "cyskalyr/core/Scalar.h"
#include "cyskalyr/linear/Forward.h"
#include "cyskalyr/linear/Vec3.h"

#include "cysokl/diag/Assert.h"
#include "cysokl/hash/Hasher.h"
#include "cysokl/types/TypeId.h"

#include <type_traits>

namespace cyskalyr {

template <Real T> struct TRay {
    using Component = T;

    TVec3<T> origin{};
    TVec3<T> direction{T(1), T(0), T(0)};

    /// From the origin, pointing forward (+X).
    constexpr TRay() noexcept = default;
    /// `unitDirection` must be a unit vector (checked in debug builds).
    constexpr TRay(const TVec3<T>& originPoint, const TVec3<T>& unitDirection) noexcept
        : origin(originPoint), direction(unitDirection) {
        CY_ASSERT_MSG(isNormalized(unitDirection), "Ray: the direction must be a unit vector");
    }
    template <Real U>
    constexpr explicit TRay(const TRay<U>& other) noexcept
        : origin(TVec3<T>(other.origin)), direction(TVec3<T>(other.direction)) {}

    /// The ray from `from` toward `to` (two distinct points).
    [[nodiscard]] static constexpr TRay fromTo(const TVec3<T>& from, const TVec3<T>& to) noexcept {
        return {from, normalize(to - from)};
    }

    /// origin + direction * distance.
    [[nodiscard]] constexpr TVec3<T> pointAt(T distance) const noexcept { return origin + direction * distance; }

    [[nodiscard]] constexpr u64 hash() const noexcept { return cysokl::hashOfAll(origin, direction); }

    friend constexpr bool operator==(const TRay& a, const TRay& b) noexcept {
        return a.origin == b.origin && a.direction == b.direction;
    }
};

template <Real T> struct TSegment {
    using Component = T;

    TVec3<T> a{};
    TVec3<T> b{};

    constexpr TSegment() noexcept = default;
    constexpr TSegment(const TVec3<T>& start, const TVec3<T>& end) noexcept : a(start), b(end) {}
    template <Real U>
    constexpr explicit TSegment(const TSegment<U>& other) noexcept : a(TVec3<T>(other.a)), b(TVec3<T>(other.b)) {}

    /// a + (b - a) * t: `a` at t = 0, `b` at t = 1.
    [[nodiscard]] constexpr TVec3<T> pointAt(T t) const noexcept { return a + (b - a) * t; }
    [[nodiscard]] constexpr TVec3<T> midpoint() const noexcept { return (a + b) * T(0.5); }
    /// b - a (not normalised).
    [[nodiscard]] constexpr TVec3<T> delta() const noexcept { return b - a; }
    [[nodiscard]] constexpr T lengthSquared() const noexcept { return distanceSquared(a, b); }
    [[nodiscard]] constexpr T length() const noexcept { return distance(a, b); }

    [[nodiscard]] constexpr u64 hash() const noexcept { return cysokl::hashOfAll(a, b); }

    friend constexpr bool operator==(const TSegment& p, const TSegment& q) noexcept { return p.a == q.a && p.b == q.b; }
};

static_assert(sizeof(TRay<f32>) == 24 && sizeof(TSegment<f32>) == 24 && std::is_trivially_copyable_v<TRay<f32>>);

/// Parameter in [0, 1] of the point of the segment nearest to `point`.
template <Real T>
[[nodiscard]] constexpr T closestParameter(const TSegment<T>& segment, const TVec3<T>& point) noexcept {
    const TVec3<T> delta = segment.b - segment.a;
    const T squared = lengthSquared(delta);
    if (!(squared > T(0))) {
        return T(0); // degenerate segment: a single point
    }
    return saturate(dot(point - segment.a, delta) / squared);
}
/// The point of the segment nearest to `point`.
template <Real T>
[[nodiscard]] constexpr TVec3<T> closestPoint(const TSegment<T>& segment, const TVec3<T>& point) noexcept {
    return segment.pointAt(closestParameter(segment, point));
}
template <Real T>
[[nodiscard]] constexpr T distanceSquared(const TSegment<T>& segment, const TVec3<T>& point) noexcept {
    return distanceSquared(closestPoint(segment, point), point);
}

/// Distance along the ray (>= 0) of its point nearest to `point`.
template <Real T> [[nodiscard]] constexpr T closestParameter(const TRay<T>& ray, const TVec3<T>& point) noexcept {
    return (max)(dot(point - ray.origin, ray.direction), T(0));
}
template <Real T> [[nodiscard]] constexpr TVec3<T> closestPoint(const TRay<T>& ray, const TVec3<T>& point) noexcept {
    return ray.pointAt(closestParameter(ray, point));
}
template <Real T> [[nodiscard]] constexpr T distanceSquared(const TRay<T>& ray, const TVec3<T>& point) noexcept {
    return distanceSquared(closestPoint(ray, point), point);
}

} // namespace cyskalyr

CY_STABLE_TYPE_NAME(cyskalyr::Ray, "CySkalyr.Ray");
CY_STABLE_TYPE_NAME(cyskalyr::DRay, "CySkalyr.DRay");
CY_STABLE_TYPE_NAME(cyskalyr::Segment, "CySkalyr.Segment");
CY_STABLE_TYPE_NAME(cyskalyr::DSegment, "CySkalyr.DSegment");
