// CySkalyr - geom/Intersections.h
// Ray casts and plane classification.
//
//   if (const RayHit hit = intersect(ray, ground)) { Vec3 p = ray.pointAt(hit.distance); }
//   const RayInterval span = intersect(ray, box);            // where the ray is inside the box
//   const TriangleHit hit = intersect(ray, triangle);        // distance + barycentric coordinates
//
// Every distance is measured along the ray from its origin, in world units, and is >= 0: a ray
// does not see what is behind its origin. Shapes are closed sets (a ray grazing a face hits).
// The boolean overlap tests between shapes live with the shapes (overlaps() in Aabb.h, Sphere.h,
// Obb.h, Triangle.h, Frustum.h).
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include "cyskalyr/core/Config.h"
#include "cyskalyr/core/Constants.h"
#include "cyskalyr/core/Math.h"
#include "cyskalyr/core/Scalar.h"
#include "cyskalyr/geom/Aabb.h"
#include "cyskalyr/geom/Obb.h"
#include "cyskalyr/geom/Plane.h"
#include "cyskalyr/geom/Ray.h"
#include "cyskalyr/geom/Sphere.h"
#include "cyskalyr/geom/Triangle.h"
#include "cyskalyr/linear/Forward.h"
#include "cyskalyr/linear/Vec3.h"

namespace cyskalyr {

/// Result of a ray cast against a surface.
template <Real T> struct TRayHit {
    bool hit = false;
    T distance{}; ///< along the ray, >= 0; meaningful only when `hit`

    [[nodiscard]] constexpr explicit operator bool() const noexcept { return hit; }
};

/// Result of a ray cast against a convex volume: the part of the ray inside it.
template <Real T> struct TRayInterval {
    bool hit = false;
    T entry{}; ///< where the ray enters, 0 when the origin is inside
    T exit{};  ///< where the ray leaves (>= entry); +infinity is possible for unbounded volumes

    [[nodiscard]] constexpr explicit operator bool() const noexcept { return hit; }
};

/// Result of a ray cast against a triangle.
template <Real T> struct TTriangleHit {
    bool hit = false;
    T distance{};
    T u{};                  ///< barycentric weight of vertex b
    T v{};                  ///< barycentric weight of vertex c (vertex a weighs 1 - u - v)
    bool frontFace = false; ///< the ray hit the side the normal points to

    [[nodiscard]] constexpr explicit operator bool() const noexcept { return hit; }
};

using RayHit = TRayHit<f32>;
using RayInterval = TRayInterval<f32>;
using TriangleHit = TTriangleHit<f32>;

/// Which side of a plane a shape is on.
enum class PlaneSide : u8 {
    Back = 0,         ///< entirely on the negative side
    Intersecting = 1, ///< crosses or touches the plane
    Front = 2,        ///< entirely on the positive side (the side of the normal)
};

// ---------------------------------------------------------------------------------------------------
// Ray casts
// ---------------------------------------------------------------------------------------------------
/// The point where the ray crosses the plane, from either side. No hit when the ray is parallel
/// to the plane (even if it lies in it) or points away from it.
template <Real T> [[nodiscard]] constexpr TRayHit<T> intersect(const TRay<T>& ray, const TPlane<T>& plane) noexcept {
    const T approach = dot(plane.normal, ray.direction);
    if (approach == T(0)) {
        return {};
    }
    const T distance = -signedDistance(plane, ray.origin) / approach;
    if (!(distance >= T(0))) {
        return {};
    }
    return {true, distance};
}

/// The part of the ray inside the sphere.
template <Real T>
[[nodiscard]] constexpr TRayInterval<T> intersect(const TRay<T>& ray, const TSphere<T>& sphere) noexcept {
    const TVec3<T> offset = ray.origin - sphere.center;
    const T b = dot(offset, ray.direction);
    const T c = lengthSquared(offset) - sphere.radius * sphere.radius;
    if (c > T(0) && b > T(0)) {
        return {}; // the origin is outside and the ray points away
    }
    const T discriminant = b * b - c;
    if (!(discriminant >= T(0))) {
        return {};
    }
    const T root = sqrt(discriminant);
    return {true, (max)(-b - root, T(0)), -b + root};
}

namespace detail {

/// Slab test of the ray origin + t * direction against the box [lower, upper], t >= 0.
template <Real T>
[[nodiscard]] constexpr TRayInterval<T> intersectSlabs(const TVec3<T>& origin, const TVec3<T>& direction,
                                                       const TVec3<T>& lower, const TVec3<T>& upper) noexcept {
    T entry = T(0);
    T exit = Constants<T>::infinity;
    for (usize axis = 0; axis < 3; ++axis) {
        const T o = origin[axis];
        const T d = direction[axis];
        if (d == T(0)) {
            // Parallel to this pair of faces: inside the slab or never.
            if (!(o >= lower[axis] && upper[axis] >= o)) {
                return {};
            }
            continue;
        }
        const T inverse = T(1) / d;
        T nearer = (lower[axis] - o) * inverse;
        T farther = (upper[axis] - o) * inverse;
        if (nearer > farther) {
            const T swap = nearer;
            nearer = farther;
            farther = swap;
        }
        entry = (max)(entry, nearer);
        exit = (min)(exit, farther);
        if (entry > exit) {
            return {};
        }
    }
    return {true, entry, exit};
}

} // namespace detail

/// The part of the ray inside the box. An empty box is never hit.
template <Real T> [[nodiscard]] constexpr TRayInterval<T> intersect(const TRay<T>& ray, const TAabb<T>& box) noexcept {
    if (box.isEmpty()) {
        return {};
    }
    return detail::intersectSlabs(ray.origin, ray.direction, box.lower, box.upper);
}
/// The part of the ray inside the oriented box (the ray is brought into the box's frame).
template <Real T> [[nodiscard]] constexpr TRayInterval<T> intersect(const TRay<T>& ray, const TObb<T>& box) noexcept {
    return detail::intersectSlabs(toLocal(box, ray.origin), inverseRotate(box.rotation, ray.direction),
                                  -box.halfExtents, box.halfExtents);
}

/// Ray against triangle (Moeller-Trumbore), both faces. No hit when the ray is parallel to the
/// triangle or the triangle is degenerate.
template <Real T>
[[nodiscard]] constexpr TTriangleHit<T> intersect(const TRay<T>& ray, const TTriangle<T>& triangle) noexcept {
    const TVec3<T> edge1 = triangle.b - triangle.a;
    const TVec3<T> edge2 = triangle.c - triangle.a;
    const TVec3<T> p = cross(ray.direction, edge2);
    const T determinant = dot(edge1, p);
    // |determinant| = |edge1| |edge2| sin(triangle angle) |cos(incidence)|: reject grazing rays
    // and degenerate triangles relative to the size of the triangle.
    const T tolerance = T(64) * Constants<T>::epsilon;
    if (!(determinant * determinant > (tolerance * tolerance) * (lengthSquared(edge1) * lengthSquared(edge2)))) {
        return {};
    }
    const T inverse = T(1) / determinant;
    const TVec3<T> s = ray.origin - triangle.a;
    const T u = dot(s, p) * inverse;
    if (!(u >= T(0) && T(1) >= u)) {
        return {};
    }
    const TVec3<T> q = cross(s, edge1);
    const T v = dot(ray.direction, q) * inverse;
    if (!(v >= T(0) && T(1) >= u + v)) {
        return {};
    }
    const T distance = dot(edge2, q) * inverse;
    if (!(distance >= T(0))) {
        return {};
    }
    // determinant == -dot(direction, cross(edge1, edge2)): positive when the ray faces the normal.
    return {true, distance, u, v, determinant > T(0)};
}

namespace detail {

// The functions below follow a point that starts at `origin` and moves by `motion` per unit of
// time (`motion` need not be a unit vector, and may be zero). They return the first time t >= 0
// at which the point is inside the shape, 0 when it starts inside, or -1 when it never enters.

/// The earlier of two times, where a negative value means "never".
template <Real T> [[nodiscard]] constexpr T earliest(T a, T b) noexcept {
    return T(0) > a ? b : (T(0) > b ? a : (min)(a, b));
}

/// Into the ball of radius `radius` centred on the origin, for a point starting at `offset`.
/// Also the entry into a disc when `offset` and `motion` are the parts perpendicular to an axis.
template <Real T>
[[nodiscard]] constexpr T entryIntoBall(const TVec3<T>& offset, const TVec3<T>& motion, T radius) noexcept {
    const T c = lengthSquared(offset) - radius * radius;
    if (T(0) >= c) {
        return T(0);
    }
    const T b = dot(offset, motion);
    if (!(T(0) > b)) {
        return T(-1); // moving away, or not moving
    }
    const T discriminant = b * b - lengthSquared(motion) * c;
    if (!(discriminant >= T(0))) {
        return T(-1);
    }
    // The smaller root (-b - root) / a, written without the cancellation of -b - root.
    return c / (sqrt(discriminant) - b);
}

/// Through the side of the cylinder of axis [start, end] and radius `radius`, without its two
/// end discs: -1 when the point enters elsewhere, or when the axis has no length.
template <Real T>
[[nodiscard]] constexpr T entryIntoCylinder(const TVec3<T>& origin, const TVec3<T>& motion, const TVec3<T>& start,
                                            const TVec3<T>& end, T radius) noexcept {
    const TVec3<T> axis = end - start;
    const T axisSquared = lengthSquared(axis);
    if (!(axisSquared > T(0))) {
        return T(-1);
    }
    // The same question as for a ball, in the plane perpendicular to the axis, kept only when the
    // entry point is between the two ends.
    const TVec3<T> offset = origin - start;
    const T offsetAlong = dot(offset, axis) / axisSquared;
    const T motionAlong = dot(motion, axis) / axisSquared;
    const T side = entryIntoBall(offset - axis * offsetAlong, motion - axis * motionAlong, radius);
    if (side >= T(0)) {
        const T along = offsetAlong + side * motionAlong;
        if (along >= T(0) && T(1) >= along) {
            return side;
        }
    }
    return T(-1);
}

/// Into the capsule of axis [start, end] and radius `radius`: a ball at each end and the cylinder
/// between them.
template <Real T>
[[nodiscard]] constexpr T entryIntoCapsule(const TVec3<T>& origin, const TVec3<T>& motion, const TVec3<T>& start,
                                           const TVec3<T>& end, T radius) noexcept {
    const T ends = earliest(entryIntoBall(origin - start, motion, radius), entryIntoBall(origin - end, motion, radius));
    return earliest(ends, entryIntoCylinder(origin, motion, start, end, radius));
}

} // namespace detail

/// The first point of the ray inside the capsule: distance 0 when the origin is inside.
template <Real T> [[nodiscard]] constexpr TRayHit<T> intersect(const TRay<T>& ray, const TCapsule<T>& capsule) noexcept {
    const T distance = detail::entryIntoCapsule(ray.origin, ray.direction, capsule.a, capsule.b, capsule.radius);
    if (!(distance >= T(0))) {
        return {};
    }
    return {true, distance};
}

// ---------------------------------------------------------------------------------------------------
// Plane classification
// ---------------------------------------------------------------------------------------------------
template <Real T>
[[nodiscard]] constexpr PlaneSide classify(const TPlane<T>& plane, const TSphere<T>& sphere) noexcept {
    const T distance = signedDistance(plane, sphere.center);
    if (distance > sphere.radius) {
        return PlaneSide::Front;
    }
    return -sphere.radius > distance ? PlaneSide::Back : PlaneSide::Intersecting;
}
/// A non-empty box against a plane.
template <Real T> [[nodiscard]] constexpr PlaneSide classify(const TPlane<T>& plane, const TAabb<T>& box) noexcept {
    const TVec3<T> extents = box.extents();
    const T reach =
        (abs(plane.normal.x) * extents.x + abs(plane.normal.y) * extents.y) + abs(plane.normal.z) * extents.z;
    const T distance = signedDistance(plane, box.center());
    if (distance > reach) {
        return PlaneSide::Front;
    }
    return -reach > distance ? PlaneSide::Back : PlaneSide::Intersecting;
}

} // namespace cyskalyr
