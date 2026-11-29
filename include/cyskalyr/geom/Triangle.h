// CySkalyr - geom/Triangle.h
// Triangle and capsule: Triangle / DTriangle, Capsule / DCapsule.
//
//   Triangle tri{a, b, c};
//   Vec3 n = tri.normal();                           // toward the viewer who sees a, b, c clockwise
//   Vec3 nearest = closestPoint(tri, point);
//   Capsule body{feet, head, 35.0f};                 // a segment and a radius
//
// Winding: the normal is normalize(cross(b - a, c - a)); in Cyngine's left-handed frame it points
// toward the viewer who sees the vertices in CLOCKWISE order (see geom/Plane.h).
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include "cyskalyr/core/Approx.h"
#include "cyskalyr/core/Config.h"
#include "cyskalyr/core/Constants.h"
#include "cyskalyr/core/Scalar.h"
#include "cyskalyr/geom/Aabb.h"
#include "cyskalyr/geom/Plane.h"
#include "cyskalyr/geom/Ray.h"
#include "cyskalyr/geom/Sphere.h"
#include "cyskalyr/linear/Forward.h"
#include "cyskalyr/linear/Vec3.h"

#include "cysokl/diag/Assert.h"
#include "cysokl/hash/Hasher.h"
#include "cysokl/types/TypeId.h"

#include <type_traits>

namespace cyskalyr {

template <Real T> struct TTriangle {
    using Component = T;

    TVec3<T> a{};
    TVec3<T> b{};
    TVec3<T> c{};

    constexpr TTriangle() noexcept = default;
    constexpr TTriangle(const TVec3<T>& vertexA, const TVec3<T>& vertexB, const TVec3<T>& vertexC) noexcept
        : a(vertexA), b(vertexB), c(vertexC) {}
    template <Real U>
    constexpr explicit TTriangle(const TTriangle<U>& other) noexcept
        : a(TVec3<T>(other.a)), b(TVec3<T>(other.b)), c(TVec3<T>(other.c)) {}

    /// cross(b - a, c - a): twice the area, along the normal. Zero for a degenerate triangle.
    [[nodiscard]] constexpr TVec3<T> scaledNormal() const noexcept { return cross(b - a, c - a); }
    /// Unit normal. Requires a non-degenerate triangle.
    [[nodiscard]] constexpr TVec3<T> normal() const noexcept { return normalize(scaledNormal()); }
    [[nodiscard]] constexpr T area() const noexcept { return length(scaledNormal()) * T(0.5); }
    [[nodiscard]] constexpr TVec3<T> centroid() const noexcept { return ((a + b) + c) / T(3); }
    /// The plane of the triangle, facing like normal().
    [[nodiscard]] constexpr TPlane<T> plane() const noexcept { return TPlane<T>::fromPoints(a, b, c); }
    [[nodiscard]] constexpr TAabb<T> toAabb() const noexcept { return {(min)((min)(a, b), c), (max)((max)(a, b), c)}; }
    /// a + (b - a) * u + (c - a) * v: the point of barycentric coordinates (1 - u - v, u, v).
    [[nodiscard]] constexpr TVec3<T> pointAt(T u, T v) const noexcept { return (a + (b - a) * u) + (c - a) * v; }

    [[nodiscard]] constexpr u64 hash() const noexcept { return cysokl::hashOfAll(a, b, c); }

    friend constexpr bool operator==(const TTriangle& p, const TTriangle& q) noexcept {
        return p.a == q.a && p.b == q.b && p.c == q.c;
    }
};

template <Real T> struct TCapsule {
    using Component = T;

    TVec3<T> a{};
    TVec3<T> b{};
    T radius{};

    constexpr TCapsule() noexcept = default;
    /// All the points within `radiusValue` of the segment [start, end].
    constexpr TCapsule(const TVec3<T>& start, const TVec3<T>& end, T radiusValue) noexcept
        : a(start), b(end), radius(radiusValue) {}
    template <Real U>
    constexpr explicit TCapsule(const TCapsule<U>& other) noexcept
        : a(TVec3<T>(other.a)), b(TVec3<T>(other.b)), radius(static_cast<T>(other.radius)) {}

    [[nodiscard]] constexpr TSegment<T> axis() const noexcept { return {a, b}; }
    [[nodiscard]] constexpr TAabb<T> toAabb() const noexcept {
        return inflated(TAabb<T>{(min)(a, b), (max)(a, b)}, radius);
    }

    [[nodiscard]] constexpr u64 hash() const noexcept { return cysokl::hashOfAll(a, b, radius); }

    friend constexpr bool operator==(const TCapsule& p, const TCapsule& q) noexcept {
        return p.a == q.a && p.b == q.b && p.radius == q.radius;
    }
};

static_assert(sizeof(TTriangle<f32>) == 36 && sizeof(TCapsule<f32>) == 28 &&
              std::is_trivially_copyable_v<TTriangle<f32>>);

/// The point of the triangle (edges and vertices included) nearest to `point`, by classifying
/// `point` against the Voronoi regions of the vertices, the edges and the face.
template <Real T>
[[nodiscard]] constexpr TVec3<T> closestPoint(const TTriangle<T>& triangle, const TVec3<T>& point) noexcept {
    const TVec3<T> ab = triangle.b - triangle.a;
    const TVec3<T> ac = triangle.c - triangle.a;
    const TVec3<T> ap = point - triangle.a;
    const T d1 = dot(ab, ap);
    const T d2 = dot(ac, ap);
    if (T(0) >= d1 && T(0) >= d2) {
        return triangle.a; // vertex region A
    }
    const TVec3<T> bp = point - triangle.b;
    const T d3 = dot(ab, bp);
    const T d4 = dot(ac, bp);
    if (d3 >= T(0) && d3 >= d4) {
        return triangle.b; // vertex region B
    }
    const T vc = d1 * d4 - d3 * d2;
    if (T(0) >= vc && d1 >= T(0) && T(0) >= d3) {
        return triangle.a + ab * (d1 / (d1 - d3)); // edge AB
    }
    const TVec3<T> cp = point - triangle.c;
    const T d5 = dot(ab, cp);
    const T d6 = dot(ac, cp);
    if (d6 >= T(0) && d6 >= d5) {
        return triangle.c; // vertex region C
    }
    const T vb = d5 * d2 - d1 * d6;
    if (T(0) >= vb && d2 >= T(0) && T(0) >= d6) {
        return triangle.a + ac * (d2 / (d2 - d6)); // edge AC
    }
    const T va = d3 * d6 - d5 * d4;
    if (T(0) >= va && (d4 - d3) >= T(0) && (d5 - d6) >= T(0)) {
        return triangle.b + (triangle.c - triangle.b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6))); // edge BC
    }
    const T denominator = T(1) / ((va + vb) + vc); // inside the face
    return (triangle.a + ab * (vb * denominator)) + ac * (vc * denominator);
}
template <Real T>
[[nodiscard]] constexpr T distanceSquared(const TTriangle<T>& triangle, const TVec3<T>& point) noexcept {
    return distanceSquared(closestPoint(triangle, point), point);
}

/// The closest points of two segments, and their parameters in [0, 1].
template <Real T> struct SegmentPair {
    TVec3<T> pointOnFirst{};
    TVec3<T> pointOnSecond{};
    T parameterOnFirst{};
    T parameterOnSecond{};
};

template <Real T>
[[nodiscard]] constexpr SegmentPair<T> closestPoints(const TSegment<T>& first, const TSegment<T>& second) noexcept {
    const TVec3<T> d1 = first.b - first.a;
    const TVec3<T> d2 = second.b - second.a;
    const TVec3<T> r = first.a - second.a;
    const T a = dot(d1, d1);
    const T e = dot(d2, d2);
    const T f = dot(d2, r);
    T s = T(0);
    T t = T(0);
    if (!(a > T(0)) && !(e > T(0))) {
        // Both segments are points.
    } else if (!(a > T(0))) {
        t = saturate(f / e);
    } else {
        const T c = dot(d1, r);
        if (!(e > T(0))) {
            s = saturate(-c / a);
        } else {
            const T b = dot(d1, d2);
            const T denominator = a * e - b * b; // >= 0; 0 for parallel segments
            s = denominator > T(0) ? saturate((b * f - c * e) / denominator) : T(0);
            t = (b * s + f) / e;
            if (T(0) > t) {
                t = T(0);
                s = saturate(-c / a);
            } else if (t > T(1)) {
                t = T(1);
                s = saturate((b - c) / a);
            }
        }
    }
    return {first.a + d1 * s, second.a + d2 * t, s, t};
}
template <Real T>
[[nodiscard]] constexpr T distanceSquared(const TSegment<T>& first, const TSegment<T>& second) noexcept {
    const SegmentPair<T> pair = closestPoints(first, second);
    return distanceSquared(pair.pointOnFirst, pair.pointOnSecond);
}

// ---------------------------------------------------------------------------------------------------
// Capsule queries
// ---------------------------------------------------------------------------------------------------
template <Real T> [[nodiscard]] constexpr bool contains(const TCapsule<T>& capsule, const TVec3<T>& point) noexcept {
    return capsule.radius * capsule.radius >= distanceSquared(capsule.axis(), point);
}
template <Real T> [[nodiscard]] constexpr bool overlaps(const TCapsule<T>& capsule, const TSphere<T>& sphere) noexcept {
    const T reach = capsule.radius + sphere.radius;
    return reach * reach >= distanceSquared(capsule.axis(), sphere.center);
}
template <Real T> [[nodiscard]] constexpr bool overlaps(const TSphere<T>& sphere, const TCapsule<T>& capsule) noexcept {
    return overlaps(capsule, sphere);
}
template <Real T> [[nodiscard]] constexpr bool overlaps(const TCapsule<T>& first, const TCapsule<T>& second) noexcept {
    const T reach = first.radius + second.radius;
    return reach * reach >= distanceSquared(first.axis(), second.axis());
}

} // namespace cyskalyr

CY_STABLE_TYPE_NAME(cyskalyr::Triangle, "CySkalyr.Triangle");
CY_STABLE_TYPE_NAME(cyskalyr::DTriangle, "CySkalyr.DTriangle");
CY_STABLE_TYPE_NAME(cyskalyr::Capsule, "CySkalyr.Capsule");
CY_STABLE_TYPE_NAME(cyskalyr::DCapsule, "CySkalyr.DCapsule");
