// CySkalyr - GeometryRegression.cpp
// Jalon 3: Aabb, Sphere, Plane, Ray, Segment, Triangle, Capsule, Obb, Frustum, ray casts and
// closest-point queries.
//
// Besides the compile-time contracts, every query is compared with an INDEPENDENT reference on
// random inputs: brute-force sampling, a different algorithm, or the optimality conditions that
// characterise the answer (a closest point is closest; a separating plane separates).
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/conventions/Projection.h"
#include "cyskalyr/core/Angle.h"
#include "cyskalyr/geom/Aabb.h"
#include "cyskalyr/geom/Frustum.h"
#include "cyskalyr/geom/Intersections.h"
#include "cyskalyr/geom/Obb.h"
#include "cyskalyr/geom/Plane.h"
#include "cyskalyr/geom/Ray.h"
#include "cyskalyr/geom/Sphere.h"
#include "cyskalyr/geom/Triangle.h"

#include "cysokl/types/TypeId.h"

#include <cmath>
#include <limits>
#include <type_traits>
#include <vector>

namespace cyskalyr::tests {

using namespace cyskalyr::test;

namespace {

DVec3 randomVec3(cysokl::Pcg32& rng, f64 range) {
    return {randomRange(rng, -range, range), randomRange(rng, -range, range), randomRange(rng, -range, range)};
}
DVec3 randomUnit(cysokl::Pcg32& rng) {
    for (;;) {
        const DVec3 v = randomVec3(rng, 1.0);
        const f64 squared = lengthSquared(v);
        if (squared > 0.01 && 1.0 >= squared) {
            return normalize(v);
        }
    }
}
DQuat randomRotation(cysokl::Pcg32& rng) {
    for (;;) {
        const DQuat q{randomRange(rng, -1.0, 1.0), randomRange(rng, -1.0, 1.0), randomRange(rng, -1.0, 1.0),
                      randomRange(rng, -1.0, 1.0)};
        const f64 squared = lengthSquared(q);
        if (squared > 0.01 && 1.0 >= squared) {
            return normalize(q);
        }
    }
}
DAabb randomBox(cysokl::Pcg32& rng, f64 range) {
    const DVec3 center = randomVec3(rng, range);
    const DVec3 extents{randomRange(rng, 0.1, range * 0.3), randomRange(rng, 0.1, range * 0.3),
                        randomRange(rng, 0.1, range * 0.3)};
    return DAabb::fromCenterExtents(center, extents);
}

/// True when an edge of `a` meets the box `b`.
bool anyEdgeMeets(const DObb& a, const DObb& b) {
    for (usize corner = 0; corner < 8; ++corner) {
        for (usize axis = 0; axis < 3; ++axis) {
            const usize bit = usize{1} << axis;
            if ((corner & bit) != 0) {
                continue; // each edge once, from its lower corner
            }
            const DVec3 start = a.corner(corner);
            const DVec3 end = a.corner(corner | bit);
            const TRayInterval<f64> span = intersect(DRay::fromTo(start, end), b);
            if (span.hit && distance(start, end) >= span.entry) {
                return true;
            }
        }
    }
    return false;
}

/// Independent reference for the overlap of two boxes, both grown by `margin` (shrunk when it is
/// negative): two boxes share a point exactly when an edge of one meets the other (a box inside
/// the other has all its edges inside it).
bool boxesOverlapReference(const DObb& a, const DObb& b, f64 margin) {
    const DObb grownA{a.center, a.halfExtents + DVec3(margin), a.rotation};
    const DObb grownB{b.center, b.halfExtents + DVec3(margin), b.rotation};
    return anyEdgeMeets(grownA, grownB) || anyEdgeMeets(grownB, grownA);
}

constexpr f32 kInfF = std::numeric_limits<f32>::infinity();

} // namespace

// ===================================================================================================
// Compile-time contracts
// ===================================================================================================
static_assert(sizeof(Aabb) == 24 && sizeof(DAabb) == 48 && sizeof(Sphere) == 16 && sizeof(Plane) == 16 &&
              sizeof(Ray) == 24);
static_assert(sizeof(Segment) == 24 && sizeof(Triangle) == 36 && sizeof(Capsule) == 28 && sizeof(Obb) == 48 &&
              sizeof(Frustum) == 96);
static_assert(std::is_trivially_copyable_v<Aabb> && std::is_trivially_copyable_v<Obb> &&
              std::is_trivially_copyable_v<Frustum> && std::is_trivially_copyable_v<DSphere>);

// Aabb: empty by default, closed set.
static_assert(Aabb{}.isEmpty() && Aabb::empty().volume() == 0.0f && Aabb{}.lower.x == kInfF &&
              Aabb{}.upper.x == -kInfF);
constexpr Aabb kUnitBox{Vec3{0.0f, 0.0f, 0.0f}, Vec3{1.0f, 2.0f, 4.0f}};
static_assert(!kUnitBox.isEmpty() && kUnitBox.center() == Vec3{0.5f, 1.0f, 2.0f} &&
              kUnitBox.extents() == Vec3{0.5f, 1.0f, 2.0f});
static_assert(kUnitBox.size() == Vec3{1.0f, 2.0f, 4.0f} && kUnitBox.volume() == 8.0f &&
              kUnitBox.surfaceArea() == 28.0f);
static_assert(kUnitBox.corner(0) == kUnitBox.lower && kUnitBox.corner(7) == kUnitBox.upper &&
              kUnitBox.corner(5) == Vec3{1.0f, 0.0f, 4.0f});
static_assert(contains(kUnitBox, Vec3{1.0f, 2.0f, 4.0f}) && contains(kUnitBox, Vec3{0.0f, 0.0f, 0.0f}) &&
              !contains(kUnitBox, Vec3{1.5f, 1.0f, 1.0f}));
static_assert(overlaps(kUnitBox, Aabb{Vec3{1.0f, 2.0f, 4.0f}, Vec3{2.0f, 3.0f, 5.0f}})); // sharing a corner
static_assert(!overlaps(kUnitBox, Aabb{Vec3{1.5f, 0.0f, 0.0f}, Vec3{2.0f, 1.0f, 1.0f}}) &&
              !overlaps(kUnitBox, Aabb{}) && !overlaps(Aabb{}, Aabb{}));
static_assert(merged(kUnitBox, Aabb{}) == kUnitBox && merged(Aabb{}, kUnitBox) == kUnitBox &&
              merged(Aabb{}, Aabb{}).isEmpty());
static_assert(merged(kUnitBox, Aabb::fromPoint({-1.0f, 5.0f, 2.0f})) ==
              Aabb{Vec3{-1.0f, 0.0f, 0.0f}, Vec3{1.0f, 5.0f, 4.0f}});
static_assert(intersection(kUnitBox, Aabb{Vec3{0.5f, 1.0f, 3.0f}, Vec3{9.0f, 9.0f, 9.0f}}) ==
              Aabb{Vec3{0.5f, 1.0f, 3.0f}, Vec3{1.0f, 2.0f, 4.0f}});
static_assert(intersection(kUnitBox, Aabb{Vec3{5.0f, 5.0f, 5.0f}, Vec3{9.0f, 9.0f, 9.0f}}).isEmpty());
static_assert(contains(kUnitBox, Aabb{Vec3{0.25f, 0.5f, 1.0f}, Vec3{0.5f, 1.0f, 2.0f}}) && contains(kUnitBox, Aabb{}) &&
              !contains(Aabb{}, Aabb{}));
static_assert(closestPoint(kUnitBox, Vec3{5.0f, 1.0f, -3.0f}) == Vec3{1.0f, 1.0f, 0.0f} &&
              distanceSquared(kUnitBox, Vec3{5.0f, 1.0f, -3.0f}) == 25.0f);
static_assert(distanceSquared(kUnitBox, Vec3{0.5f, 0.5f, 0.5f}) == 0.0f &&
              inflated(kUnitBox, 1.0f) == Aabb{Vec3{-1.0f, -1.0f, -1.0f}, Vec3{2.0f, 3.0f, 5.0f}});
static_assert(translated(kUnitBox, Vec3{10.0f, 0.0f, 0.0f}).lower.x == 10.0f &&
              Aabb::fromCenterExtents({1.0f, 1.0f, 1.0f}, {1.0f, 1.0f, 1.0f}).upper == Vec3{2.0f, 2.0f, 2.0f});
static_assert(transformed(Mat4::fromTranslation({1.0f, 2.0f, 3.0f}), kUnitBox) ==
              Aabb{Vec3{1.0f, 2.0f, 3.0f}, Vec3{2.0f, 4.0f, 7.0f}});
static_assert(transformed(Mat3x4::fromScale({2.0f, 2.0f, 2.0f}), kUnitBox) ==
                  Aabb{Vec3{0.0f, 0.0f, 0.0f}, Vec3{2.0f, 4.0f, 8.0f}} &&
              transformed(Mat4::identity(), Aabb{}).isEmpty());

// Sphere.
constexpr Sphere kBall{Vec3{0.0f, 0.0f, 0.0f}, 2.0f};
static_assert(contains(kBall, Vec3{2.0f, 0.0f, 0.0f}) && !contains(kBall, Vec3{2.0f, 1.0f, 0.0f}) &&
              contains(kBall, Sphere{Vec3{1.0f, 0.0f, 0.0f}, 1.0f}));
static_assert(overlaps(kBall, Sphere{Vec3{5.0f, 0.0f, 0.0f}, 3.0f}) &&
              !overlaps(kBall, Sphere{Vec3{5.0f, 0.0f, 0.0f}, 2.5f})); // touching spheres overlap
static_assert(overlaps(kBall, kUnitBox) && !overlaps(Sphere{Vec3{4.0f, 0.0f, 0.0f}, 2.0f}, kUnitBox) &&
              !overlaps(kBall, Aabb{}));
static_assert(merged(kBall, Sphere{Vec3{6.0f, 0.0f, 0.0f}, 2.0f}) == Sphere{Vec3{3.0f, 0.0f, 0.0f}, 5.0f} &&
              merged(kBall, Sphere{Vec3{0.5f, 0.0f, 0.0f}, 1.0f}) == kBall);
static_assert(kBall.toAabb() == Aabb{Vec3{-2.0f, -2.0f, -2.0f}, Vec3{2.0f, 2.0f, 2.0f}} &&
              Sphere::fromAabb(Aabb{Vec3{-3.0f, 0.0f, -4.0f}, Vec3{3.0f, 0.0f, 4.0f}}).radius == 5.0f);
static_assert(closestPoint(kBall, Vec3{10.0f, 0.0f, 0.0f}) == Vec3{2.0f, 0.0f, 0.0f} &&
              closestPoint(kBall, Vec3{1.0f, 0.0f, 0.0f}) == Vec3{1.0f, 0.0f, 0.0f});

// Plane: positive side is the side of the normal; clockwise winding seen from the front.
constexpr Plane kGround{};
static_assert(kGround.normal == Vec3::up() && signedDistance(kGround, Vec3{5.0f, 5.0f, 3.0f}) == 3.0f &&
              signedDistance(kGround, Vec3{0.0f, 0.0f, -2.0f}) == -2.0f);
static_assert(Plane::fromPointNormal(Vec3{0.0f, 0.0f, 10.0f}, Vec3::up()).d == -10.0f &&
              closestPoint(kGround, Vec3{1.0f, 2.0f, 3.0f}) == Vec3{1.0f, 2.0f, 0.0f});
static_assert(Plane::fromPoints(Vec3::zero(), Vec3::forward(), Vec3::right()).normal ==
              Vec3::up()); // forward then right: clockwise from above
static_assert(Plane::fromPoints(Vec3::zero(), Vec3::right(), Vec3::forward()).normal == Vec3::down());
static_assert(Triangle{Vec3::zero(), Vec3::forward(), Vec3::right()}.normal() == Vec3::up() &&
              Triangle{Vec3::zero(), Vec3::forward(), Vec3::right()}.area() == 0.5f);
static_assert(flipped(kGround).normal == Vec3::down() &&
              Plane::fromCoefficients({0.0f, 0.0f, 2.0f, -6.0f}) == Plane{Vec3::up(), -3.0f});
static_assert(kGround.coefficients() == Vec4{0.0f, 0.0f, 1.0f, 0.0f});

// Ray, segment, triangle, capsule.
static_assert(Ray{}.direction == Vec3::forward() &&
              Ray{Vec3{1.0f, 2.0f, 3.0f}, Vec3::up()}.pointAt(5.0f) == Vec3{1.0f, 2.0f, 8.0f});
static_assert(Ray::fromTo(Vec3{0.0f, 0.0f, 0.0f}, Vec3{0.0f, 10.0f, 0.0f}).direction == Vec3::right());
constexpr Segment kEdge{Vec3{0.0f, 0.0f, 0.0f}, Vec3{10.0f, 0.0f, 0.0f}};
static_assert(kEdge.length() == 10.0f && kEdge.midpoint() == Vec3{5.0f, 0.0f, 0.0f} &&
              kEdge.pointAt(0.25f) == Vec3{2.5f, 0.0f, 0.0f});
static_assert(closestPoint(kEdge, Vec3{3.0f, 4.0f, 0.0f}) == Vec3{3.0f, 0.0f, 0.0f} &&
              closestPoint(kEdge, Vec3{-5.0f, 1.0f, 0.0f}) == kEdge.a &&
              closestPoint(kEdge, Vec3{50.0f, 1.0f, 0.0f}) == kEdge.b);
static_assert(distanceSquared(kEdge, Vec3{3.0f, 4.0f, 0.0f}) == 16.0f &&
              closestParameter(Segment{Vec3::one(), Vec3::one()}, Vec3::zero()) == 0.0f);
static_assert(closestPoint(Ray{}, Vec3{-5.0f, 3.0f, 0.0f}) == Vec3::zero() &&
              closestPoint(Ray{}, Vec3{5.0f, 3.0f, 0.0f}) == Vec3{5.0f, 0.0f, 0.0f});
constexpr Triangle kTriangle{Vec3{0.0f, 0.0f, 0.0f}, Vec3{4.0f, 0.0f, 0.0f}, Vec3{0.0f, 4.0f, 0.0f}};
static_assert(closestPoint(kTriangle, Vec3{1.0f, 1.0f, 5.0f}) == Vec3{1.0f, 1.0f, 0.0f}); // face
static_assert(closestPoint(kTriangle, Vec3{-1.0f, -1.0f, 0.0f}) == kTriangle.a &&
              closestPoint(kTriangle, Vec3{9.0f, -1.0f, 0.0f}) == kTriangle.b &&
              closestPoint(kTriangle, Vec3{-1.0f, 9.0f, 0.0f}) == kTriangle.c);
static_assert(closestPoint(kTriangle, Vec3{2.0f, -3.0f, 1.0f}) == Vec3{2.0f, 0.0f, 0.0f} &&
              closestPoint(kTriangle, Vec3{-3.0f, 2.0f, 0.0f}) == Vec3{0.0f, 2.0f, 0.0f}); // edges AB, AC
static_assert(closestPoint(kTriangle, Vec3{4.0f, 4.0f, 0.0f}) == Vec3{2.0f, 2.0f, 0.0f});  // edge BC
static_assert(kTriangle.centroid() == Vec3{4.0f / 3.0f, 4.0f / 3.0f, 0.0f} &&
              kTriangle.pointAt(0.25f, 0.5f) == Vec3{1.0f, 2.0f, 0.0f} &&
              kTriangle.toAabb().upper == Vec3{4.0f, 4.0f, 0.0f});
constexpr Capsule kCapsule{Vec3{0.0f, 0.0f, 0.0f}, Vec3{0.0f, 0.0f, 10.0f}, 2.0f};
static_assert(contains(kCapsule, Vec3{2.0f, 0.0f, 5.0f}) && contains(kCapsule, Vec3{0.0f, 0.0f, 12.0f}) &&
              !contains(kCapsule, Vec3{0.0f, 0.0f, 12.5f}));
static_assert(overlaps(kCapsule, Sphere{Vec3{5.0f, 0.0f, 5.0f}, 3.0f}) &&
              !overlaps(kCapsule, Sphere{Vec3{5.0f, 0.0f, 5.0f}, 2.5f}));
static_assert(overlaps(kCapsule, Capsule{Vec3{4.0f, -5.0f, 5.0f}, Vec3{4.0f, 5.0f, 5.0f}, 2.0f}) &&
              kCapsule.toAabb() == Aabb{Vec3{-2.0f, -2.0f, -2.0f}, Vec3{2.0f, 2.0f, 12.0f}});

// Obb.
constexpr Obb kAlignedObb{Vec3{0.0f, 0.0f, 0.0f}, Vec3{1.0f, 2.0f, 3.0f}};
static_assert(contains(kAlignedObb, Vec3{1.0f, -2.0f, 3.0f}) && !contains(kAlignedObb, Vec3{1.5f, 0.0f, 0.0f}) &&
              kAlignedObb.corner(7) == Vec3{1.0f, 2.0f, 3.0f});
static_assert(kAlignedObb.toAabb() == Aabb{Vec3{-1.0f, -2.0f, -3.0f}, Vec3{1.0f, 2.0f, 3.0f}} &&
              Obb::fromAabb(kUnitBox).center == Vec3{0.5f, 1.0f, 2.0f});
static_assert(closestPoint(kAlignedObb, Vec3{5.0f, 0.0f, 0.0f}) == Vec3{1.0f, 0.0f, 0.0f} &&
              overlaps(kAlignedObb, Obb{Vec3{2.0f, 0.0f, 0.0f}, Vec3{1.0f, 1.0f, 1.0f}}));
static_assert(!overlaps(kAlignedObb, Obb{Vec3{2.5f, 0.0f, 0.0f}, Vec3{1.0f, 1.0f, 1.0f}}) &&
              overlaps(kAlignedObb, kUnitBox) && !overlaps(kAlignedObb, Aabb{}));

// Ray casts.
static_assert(intersect(Ray{Vec3{0.0f, 0.0f, 10.0f}, Vec3::down()}, kGround).hit &&
              intersect(Ray{Vec3{0.0f, 0.0f, 10.0f}, Vec3::down()}, kGround).distance == 10.0f);
static_assert(!intersect(Ray{Vec3{0.0f, 0.0f, 10.0f}, Vec3::up()}, kGround) &&
              !intersect(Ray{Vec3{0.0f, 0.0f, 10.0f}, Vec3::forward()}, kGround)); // away, parallel
static_assert(intersect(Ray{Vec3{-10.0f, 0.0f, 0.0f}, Vec3::forward()}, kBall).entry == 8.0f &&
              intersect(Ray{Vec3{-10.0f, 0.0f, 0.0f}, Vec3::forward()}, kBall).exit == 12.0f);
static_assert(intersect(Ray{}, kBall).entry == 0.0f && intersect(Ray{}, kBall).exit == 2.0f &&
              !intersect(Ray{Vec3{-10.0f, 0.0f, 0.0f}, Vec3::backward()}, kBall));
static_assert(!intersect(Ray{Vec3{-10.0f, 3.0f, 0.0f}, Vec3::forward()}, kBall) &&
              intersect(Ray{Vec3{-10.0f, 2.0f, 0.0f}, Vec3::forward()}, kBall).hit); // grazing ray hits
static_assert(intersect(Ray{Vec3{-5.0f, 1.0f, 2.0f}, Vec3::forward()}, kUnitBox).entry == 5.0f &&
              intersect(Ray{Vec3{-5.0f, 1.0f, 2.0f}, Vec3::forward()}, kUnitBox).exit == 6.0f);
static_assert(intersect(Ray{Vec3{0.5f, 1.0f, 2.0f}, Vec3::up()}, kUnitBox).entry == 0.0f &&
              intersect(Ray{Vec3{0.5f, 1.0f, 2.0f}, Vec3::up()}, kUnitBox).exit == 2.0f);
static_assert(!intersect(Ray{Vec3{-5.0f, 5.0f, 2.0f}, Vec3::forward()}, kUnitBox) &&
              !intersect(Ray{Vec3{5.0f, 1.0f, 2.0f}, Vec3::forward()}, kUnitBox) && !intersect(Ray{}, Aabb{}));
static_assert(intersect(Ray{Vec3{-5.0f, 2.0f, 4.0f}, Vec3::forward()}, kUnitBox).hit); // along an edge of the box
static_assert(intersect(Ray{Vec3{-5.0f, 0.0f, 0.0f}, Vec3::forward()}, kAlignedObb).entry == 4.0f &&
              intersect(Ray{Vec3{-5.0f, 0.0f, 0.0f}, Vec3::forward()}, kAlignedObb).exit == 6.0f);
constexpr TriangleHit kHit = intersect(Ray{Vec3{1.0f, 1.0f, 5.0f}, Vec3::down()}, kTriangle);
static_assert(kHit.hit && kHit.distance == 5.0f && kHit.u == 0.25f && kHit.v == 0.25f &&
              kHit.frontFace); // the normal of kTriangle is +Z
static_assert(intersect(Ray{Vec3{1.0f, 1.0f, -5.0f}, Vec3::up()}, kTriangle).hit &&
              !intersect(Ray{Vec3{1.0f, 1.0f, -5.0f}, Vec3::up()}, kTriangle).frontFace);
static_assert(!intersect(Ray{Vec3{3.0f, 3.0f, 5.0f}, Vec3::down()}, kTriangle) &&
              !intersect(Ray{Vec3{1.0f, 1.0f, 5.0f}, Vec3::up()}, kTriangle) &&
              !intersect(Ray{Vec3{1.0f, 1.0f, 5.0f}, Vec3::forward()}, kTriangle));
static_assert(classify(kGround, Sphere{Vec3{0.0f, 0.0f, 5.0f}, 2.0f}) == PlaneSide::Front &&
              classify(kGround, Sphere{Vec3{0.0f, 0.0f, 1.0f}, 2.0f}) == PlaneSide::Intersecting);
static_assert(classify(kGround, Sphere{Vec3{0.0f, 0.0f, -5.0f}, 2.0f}) == PlaneSide::Back &&
              classify(kGround, kUnitBox) == PlaneSide::Intersecting);
static_assert(classify(kGround, translated(kUnitBox, Vec3{0.0f, 0.0f, 1.0f})) == PlaneSide::Front &&
              classify(kGround, translated(kUnitBox, Vec3{0.0f, 0.0f, -9.0f})) == PlaneSide::Back);

// Frustum: the default contains everything; planes face inward.
static_assert(contains(Frustum{}, Vec3{1.0e30f, -1.0e30f, 0.0f}) && overlaps(Frustum{}, kUnitBox) &&
              overlaps(Frustum{}, kBall) && !overlaps(Frustum{}, Aabb{}));
constexpr Frustum kViewFrustum =
    Frustum::fromViewProjection(perspectiveReversedZ(kHalfPi, 1.0f, 10.0f, ClipSpaceY::Up));
static_assert(contains(kViewFrustum, Vec3{100.0f, 0.0f, 0.0f}) && !contains(kViewFrustum, Vec3{5.0f, 0.0f, 0.0f}) &&
              !contains(kViewFrustum, Vec3{-100.0f, 0.0f, 0.0f}));
static_assert(contains(kViewFrustum, Vec3{100.0f, 90.0f, 0.0f}) &&
              !contains(kViewFrustum, Vec3{100.0f, 110.0f, 0.0f}) &&
              contains(kViewFrustum, Vec3{1.0e20f, 0.0f, 0.0f})); // no far plane
static_assert(kViewFrustum.plane(FrustumPlane::Near).normal == Vec3::forward() &&
              kViewFrustum.plane(FrustumPlane::Near).d == -10.0f);
static_assert(kViewFrustum.plane(FrustumPlane::Far).normal == Vec3::zero() &&
              kViewFrustum.plane(FrustumPlane::Far).d > 0.0f);
static_assert(overlaps(kViewFrustum, Sphere{Vec3{5.0f, 0.0f, 0.0f}, 6.0f}) &&
              !overlaps(kViewFrustum, Sphere{Vec3{5.0f, 0.0f, 0.0f}, 4.0f}));
static_assert(overlaps(kViewFrustum, Aabb{Vec3{0.0f, -1.0f, -1.0f}, Vec3{20.0f, 1.0f, 1.0f}}) &&
              !overlaps(kViewFrustum, Aabb{Vec3{-20.0f, -1.0f, -1.0f}, Vec3{5.0f, 1.0f, 1.0f}}));

// Hashing and stable names.
static_assert(kUnitBox.hash() == cysokl::hashOf(kUnitBox) && kBall.hash() != kUnitBox.hash() &&
              kGround.hash() != flipped(kGround).hash());
static_assert(cysokl::typeName<Aabb>() == "CySkalyr.Aabb" && cysokl::typeName<DAabb>() == "CySkalyr.DAabb" &&
              cysokl::typeName<Sphere>() == "CySkalyr.Sphere");
static_assert(cysokl::typeName<Plane>() == "CySkalyr.Plane" && cysokl::typeName<Ray>() == "CySkalyr.Ray" &&
              cysokl::typeName<Segment>() == "CySkalyr.Segment");
static_assert(cysokl::typeName<Triangle>() == "CySkalyr.Triangle" &&
              cysokl::typeName<Capsule>() == "CySkalyr.Capsule" && cysokl::typeName<Obb>() == "CySkalyr.Obb");
static_assert(cysokl::typeName<Frustum>() == "CySkalyr.Frustum" &&
              cysokl::typeName<DFrustum>() == "CySkalyr.DFrustum" && cysokl::typeName<DObb>() == "CySkalyr.DObb");

// ===================================================================================================
// Boxes and spheres
// ===================================================================================================
CYSKALYR_TEST(AabbOperations) {
    cysokl::Pcg32 rng(0xAABBull);
    for (int i = 0; i < 20000; ++i) {
        std::vector<DVec3> points(rng.nextBounded(12) + 1);
        for (DVec3& p : points) {
            p = randomVec3(rng, 100.0);
        }
        const DAabb box = DAabb::fromPoints(points.data(), points.size());
        // Smallest box: it contains every point, and every face is touched by one of them.
        bool touched[6] = {};
        for (const DVec3& p : points) {
            CHECK(contains(box, p));
            touched[0] = touched[0] || p.x == box.lower.x;
            touched[1] = touched[1] || p.x == box.upper.x;
            touched[2] = touched[2] || p.y == box.lower.y;
            touched[3] = touched[3] || p.y == box.upper.y;
            touched[4] = touched[4] || p.z == box.lower.z;
            touched[5] = touched[5] || p.z == box.upper.z;
        }
        CHECK(touched[0] && touched[1] && touched[2] && touched[3] && touched[4] && touched[5]);

        const DAabb a = randomBox(rng, 50.0);
        const DAabb b = randomBox(rng, 50.0);
        const DAabb both = merged(a, b);
        const DAabb common = intersection(a, b);
        CHECK(contains(both, a) && contains(both, b));
        CHECK(overlaps(a, b) == !common.isEmpty() && overlaps(a, b) == overlaps(b, a));
        if (!common.isEmpty()) {
            CHECK(contains(a, common) && contains(b, common) && contains(a, common.center()) &&
                  contains(b, common.center()));
        }
        // Closest point: inside the box, and no corner or random point of the box is closer.
        const DVec3 p = randomVec3(rng, 120.0);
        const DVec3 nearest = closestPoint(a, p);
        CHECK(contains(a, nearest) && contains(a, p) == (nearest == p));
        const DVec3 inside{randomRange(rng, a.lower.x, a.upper.x), randomRange(rng, a.lower.y, a.upper.y),
                           randomRange(rng, a.lower.z, a.upper.z)};
        CHECK(distanceSquared(inside, p) >= distanceSquared(a, p));

        // Transformed bounds: they contain the 8 transformed corners and are tight.
        const DTransform t{randomVec3(rng, 100.0), randomRotation(rng),
                           DVec3{randomRange(rng, 0.5, 2.0), randomRange(rng, 0.5, 2.0), randomRange(rng, 0.5, 2.0)}};
        const DAabb moved = transformed(t, a);
        DAabb fromCorners;
        for (usize corner = 0; corner < 8; ++corner) {
            fromCorners.expand(transformPoint(t, a.corner(corner)));
        }
        CHECK(nearlyEqual(moved, fromCorners, 1.0e-9, 1.0e-12));
        CHECK(nearlyEqual(transformed(t.toMat4(), a), moved, 1.0e-9, 1.0e-12) &&
              nearlyEqual(transformed(t.toMat3x4(), a), moved, 1.0e-9, 1.0e-12));
    }
    DAabb grown;
    grown.expand(DVec3{1.0, 2.0, 3.0});
    CHECK(grown == DAabb::fromPoint(DVec3{1.0, 2.0, 3.0}) && !grown.isEmpty() && grown.volume() == 0.0);
    grown.expand(DAabb{}).expand(DAabb{DVec3{0.0, 0.0, 0.0}, DVec3{1.0, 1.0, 1.0}});
    CHECK(grown == DAabb(DVec3{0.0, 0.0, 0.0}, DVec3{1.0, 2.0, 3.0}));
    CHECK(DAabb::fromPoints(nullptr, 0).isEmpty());
}

namespace {

/// Boxes around the origin or up to 1 km away, transforms up to 1 km away: the bounds must contain
/// every point of the box, moved by the transform or by its matrices.
template <Real T> void checkGrownBounds(u64 seed) {
    cysokl::Pcg32 rng(seed);
    int plainMisses = 0;
    int cases = 0;
    f64 worstGrowth = 0.0; // of the grown box, in roundings of its largest coordinate
    for (int i = 0; i < 20000 ; ++i) {
        const f64 boxAt = std::pow(10.0, randomRange(rng, 0.0, 5.0));
        const f64 placedAt = std::pow(10.0, randomRange(rng, 0.0, 5.0));
        const TVec3<T> middle(randomVec3(rng, boxAt));
        const TVec3<T> half(DVec3{randomRange(rng, 0.0, 200.0), randomRange(rng, 0.0, 200.0), randomRange(rng, 0.0, 200.0)});
        const TAabb<T> box{middle - half, middle + half};
        const TVec3<T> scale(DVec3{randomRange(rng, -3.0, 3.0), randomRange(rng, 0.01, 3.0), randomRange(rng, 0.01, 3.0)});
        const TQuat<T> rotation = i % 4 == 0 ? TQuat<T>::identity() : normalize(TQuat<T>(randomRotation(rng)));
        const TTransform<T> t{TVec3<T>(randomVec3(rng, placedAt)), rotation, i % 8 == 0 ? TVec3<T>::one() : scale};
        const TRigidTransform<T> rigid{t.translation, t.rotation};
        const TMat3x4<T> m = t.toMat3x4();
        const TMat4<T> m4 = t.toMat4();
        const TAabb<T> grown = transformedBounds(t, box);
        const TAabb<T> grownRigid = transformedBounds(rigid, box);
        const TAabb<T> grownMatrix = transformedBounds(m, box);
        const TAabb<T> grownMatrix4 = transformedBounds(m4, box);
        const TAabb<T> plain = transformed(t, box);
        bool missed = false;
        for (usize k = 0; k < 24; ++k) {
            // The corners, then points of the faces and of the inside.
            TVec3<T> p = box.corner(k % 8);
            if (k >= 8) {
                const TVec3<T> other = box.corner(rng.nextU32() % 8u);
                p = lerp(p, other, static_cast<T>(rng.nextDouble()));
                p = (min)((max)(p, box.lower), box.upper);
            }
            CHECK(contains(grown, transformPoint(t, p)) && contains(grown, transformPoint(m, p)) &&
                  contains(grown, transformPoint(m4, p)));
            CHECK(contains(grownMatrix, transformPoint(m, p)) && contains(grownMatrix, transformPoint(t, p)));
            CHECK(contains(grownMatrix4, transformPoint(m4, p)) && contains(grownMatrix4, transformPoint(t, p)));
            CHECK(contains(grownRigid, transformPoint(rigid, p)));
            missed = missed || !contains(plain, transformPoint(t, p));
        }
        plainMisses += missed ? 1 : 0;
        ++cases;
        const f64 size = static_cast<f64>(maxComponent(abs(t.translation)) +
                                          maxComponent(abs(t.scale)) * dot((max)(abs(box.lower), abs(box.upper)), TVec3<T>::one()));
        const f64 growth = static_cast<f64>((max)(maxComponent(plain.lower - grown.lower), maxComponent(grown.upper - plain.upper)));
        worstGrowth = (max)(worstGrowth, growth / (size * static_cast<f64>(Constants<T>::epsilon)));
        CHECK(contains(grown, plain) && contains(grownRigid, transformed(rigid, box)));
        // The sphere around the box contains it, by the test contains() makes.
        const TSphere<T> ball = TSphere<T>::fromAabb(box);
        for (usize corner = 0; corner < 8; ++corner) {
            CHECK(contains(ball, box.corner(corner)));
        }
        CHECK(static_cast<f64>(length(box.extents())) * (1.0 + 1.0e-4) + 0.05 * (sizeof(T) == 4) >=
              static_cast<f64>(ball.radius));
    }
    std::printf("       bounds (%s): a point out of transformed() for %d boxes of %d, out of transformedBounds() for 0; "
                "grown by %.1f roundings at most\n",
                sizeof(T) == 4 ? "f32" : "f64", plainMisses, cases, worstGrowth);
    CHECK(20.0 >= worstGrowth);
    CHECK(transformedBounds(TTransform<T>::identity(), TAabb<T>{}).isEmpty() &&
          transformedBounds(TMat4<T>::identity(), TAabb<T>{}).isEmpty());
}

} // namespace

CYSKALYR_TEST(GrownBoundsContainEveryPoint) {
    checkGrownBounds<f32>(0x4238ull);
    checkGrownBounds<f64>(0x4239ull);
}

CYSKALYR_TEST(SphereOperations) {
    cysokl::Pcg32 rng(0x5F3Eull);
    f64 worstRatio = 0.0;
    for (int i = 0; i < 20000 / kWorkDivisor; ++i) {
        std::vector<DVec3> points(rng.nextBounded(30) + 1);
        for (DVec3& p : points) {
            p = randomVec3(rng, 100.0);
        }
        const DSphere bound = DSphere::fromPoints(points.data(), points.size());
        f64 diameter = 0.0;
        for (const DVec3& p : points) {
            CHECK(contains(bound, p));
            for (const DVec3& q : points) {
                diameter = (max)(diameter, distance(p, q));
            }
        }
        // The smallest enclosing sphere has a radius between diameter / 2 and
        // diameter * sqrt(3/8) (Jung's theorem): Ritter's sphere must stay close to that range.
        CHECK(bound.radius >= diameter * 0.5 - 1.0e-9);
        if (diameter > 0.0) {
            worstRatio = (max)(worstRatio, bound.radius / (diameter * 0.5));
        }

        const DSphere a{randomVec3(rng, 50.0), randomRange(rng, 0.0, 30.0)};
        const DSphere b{randomVec3(rng, 50.0), randomRange(rng, 0.0, 30.0)};
        const f64 d = distance(a.center, b.center);
        CHECK(overlaps(a, b) == (a.radius + b.radius >= d) || nearlyEqual(a.radius + b.radius, d, 0.0, 1.0e-12));
        // merged: contains both, and no smaller sphere can (its diameter is the farthest pair).
        const DSphere both = merged(a, b);
        const DVec3 axis = d > 0.0 ? (b.center - a.center) / d : DVec3::forward();
        CHECK(contains(DSphere{both.center, both.radius * (1.0 + 1.0e-12) + 1.0e-12}, a.center - axis * a.radius));
        CHECK(contains(DSphere{both.center, both.radius * (1.0 + 1.0e-12) + 1.0e-12}, b.center + axis * b.radius));
        const f64 smallest =
            (contains(a, b) || contains(b, a)) ? (max)(a.radius, b.radius) : (d + a.radius + b.radius) * 0.5;
        CHECK(nearlyEqual(both.radius, smallest, 1.0e-12, 1.0e-12));
        // Sphere against box, by the definition (distance from the centre to the box).
        const DAabb box = randomBox(rng, 50.0);
        const f64 gap = distance(closestPoint(box, a.center), a.center);
        CHECK(overlaps(a, box) == (a.radius >= gap) || nearlyEqual(a.radius, gap, 0.0, 1.0e-12));
        CHECK(overlaps(box, a) == overlaps(a, box));
        // Closest point of the ball.
        const DVec3 p = randomVec3(rng, 100.0);
        const DVec3 nearest = closestPoint(a, p);
        CHECK(distance(nearest, a.center) <= a.radius * (1.0 + 1.0e-14) + 1.0e-14);
        CHECK(nearlyEqual(distance(nearest, p), (max)(distance(p, a.center) - a.radius, 0.0), 1.0e-11, 1.0e-12));
        const DTransform t{randomVec3(rng, 100.0), randomRotation(rng), DVec3(randomRange(rng, 0.5, 2.0))};
        const DSphere moved = transformed(t, a);
        CHECK(nearlyEqual(moved.radius, a.radius * t.scale.x, 0.0, 1.0e-14) &&
              nearlyEqual(moved.center, transformPoint(t, a.center), 0.0, 0.0));
    }
    std::printf("       Sphere::fromPoints: radius at most %.3f x (diameter / 2); the optimum is between 1 and 1.225\n",
                worstRatio);
    CHECK(worstRatio <= 1.5);
    CHECK(DSphere::fromPoints(nullptr, 0) == DSphere{});
}

// ===================================================================================================
// Planes, segments, triangles
// ===================================================================================================
namespace {

/// The nearest point of a triangle, flat ones included: the best of its three edges and of the
/// foot of the point on its face, all of them points of the triangle.
DVec3 referenceClosestPoint(const DTriangle& triangle, const DVec3& point) {
    const DVec3 corners[] = {triangle.a, triangle.b, triangle.c};
    DVec3 best = triangle.a;
    const auto consider = [&](const DVec3& candidate) {
        if (lengthSquared(best - point) > lengthSquared(candidate - point)) {
            best = candidate;
        }
    };
    for (int i = 0; i < 3; ++i) {
        const DVec3 from = corners[i];
        const DVec3 along = corners[(i + 1) % 3] - from;
        const f64 squared = dot(along, along);
        consider(from + along * (squared > 0.0 ? std::fmin(std::fmax(dot(point - from, along) / squared, 0.0), 1.0) : 0.0));
    }
    const DVec3 normal = cross(triangle.b - triangle.a, triangle.c - triangle.a);
    const f64 weights[] = {dot(normal, cross(triangle.b - point, triangle.c - point)),
                           dot(normal, cross(triangle.c - point, triangle.a - point)),
                           dot(normal, cross(triangle.a - point, triangle.b - point))};
    if (weights[0] > 0.0 && weights[1] > 0.0 && weights[2] > 0.0) {
        const f64 sum = weights[0] + weights[1] + weights[2];
        consider(triangle.a + (triangle.b - triangle.a) * (weights[1] / sum) + (triangle.c - triangle.a) * (weights[2] / sum));
    }
    return best;
}

/// Triangles of 1 m, from aligned vertices to regular ones: the answer is a point of the triangle,
/// and none is nearer, within half the square root of the precision of the type.
template <Real T> void checkThinTriangles(u64 seed) {
    cysokl::Pcg32 rng(seed);
    const f64 tolerance = 100.0 * 0.5 * std::sqrt(static_cast<f64>(Constants<T>::epsilon));
    f64 worst = 0.0;
    f64 worstRatio = 0.0;
    int notNumbers = 0;
    for (int i = 0; i < 120000 / kWorkDivisor; ++i) {
        const DVec3 along = normalize(randomVec3(rng, 1.0));
        const DVec3 aside = normalize(cross(along, randomVec3(rng, 1.0)));
        const DVec3 middle = i % 2 == 0 ? DVec3::zero() : randomVec3(rng, 100.0);
        const f64 ratio = i % 4 == 0 ? 0.0 : std::pow(10.0, randomRange(rng, sizeof(T) == 4 ? -8.0 : -17.0, 0.0));
        DVec3 corners[] = {middle - along * 50.0, middle + along * 50.0,
                           middle + along * randomRange(rng, -60.0, 60.0) + aside * (100.0 * ratio)};
        const DVec3 swap = corners[i % 3];
        corners[i % 3] = corners[2];
        corners[2] = swap;
        const TTriangle<T> triangle{TVec3<T>(corners[0]), TVec3<T>(corners[1]), TVec3<T>(corners[2])};
        const f64 reach = std::pow(10.0, randomRange(rng, -1.0, 2.0));
        const TVec3<T> point(middle + along * randomRange(rng, -60.0, 60.0) + randomVec3(rng, reach));
        const TVec3<T> nearest = closestPoint(triangle, point);
        if (isNaN(nearest)) {
            ++notNumbers;
            continue;
        }
        const DTriangle exact(triangle);
        const DVec3 answer(nearest);
        const f64 excess = distance(answer, DVec3(point)) - distance(referenceClosestPoint(exact, DVec3(point)), DVec3(point));
        const f64 error = (max)(excess, distance(referenceClosestPoint(exact, answer), answer));
        if (error > worst) {
            worst = error;
            worstRatio = ratio;
        }
    }
    std::printf("       closestPoint on thin triangles of 100 cm (%s): off by %.2g cm at most (height %.1g cm), %d NaN\n",
                sizeof(T) == 4 ? "f32" : "f64", worst, 100.0 * worstRatio, notNumbers);
    CHECK_EQ(notNumbers, 0);
    CHECK(tolerance >= worst);
}

} // namespace

CYSKALYR_TEST(ClosestPointOnThinTriangles) {
    checkThinTriangles<f32>(0x423Aull);
    checkThinTriangles<f64>(0x423Bull);
    // Three equal vertices, or two.
    const Vec3 p{1.0f, 2.0f, 3.0f};
    CHECK(closestPoint(Triangle{p, p, p}, Vec3{9.0f, -1.0f, 4.0f}) == p);
    CHECK((closestPoint(Triangle{p, p, Vec3{1.0f, 2.0f, 13.0f}}, Vec3{4.0f, 2.0f, 8.0f}) == Vec3{1.0f, 2.0f, 8.0f}));
}

namespace {

/// Segments of 1 m to 100 m that make an angle down to nothing: no pair of points is nearer than the
/// answer by more than the rounding of the coordinates.
template <Real T> void checkNearlyParallelSegments(u64 seed) {
    cysokl::Pcg32 rng(seed);
    f64 worst = 0.0;
    f64 worstAngle = 0.0;
    f64 worstLength = 0.0;
    for (int i = 0; i < 120000 / kWorkDivisor; ++i) {
        const f64 size = std::pow(10.0, randomRange(rng, 2.0, 4.0));
        const f64 angle = i % 8 == 0 ? 0.0 : std::pow(10.0, randomRange(rng, sizeof(T) == 4 ? -8.0 : -17.0, 0.4));
        const DVec3 along = normalize(randomVec3(rng, 1.0));
        const DVec3 aside = normalize(cross(along, randomVec3(rng, 1.0)));
        const DVec3 turned = along * std::cos(angle) + aside * std::sin(angle);
        const DVec3 middle = randomVec3(rng, size);
        const DVec3 gap = normalize(cross(along, randomVec3(rng, 1.0))) * (size * randomRange(rng, 0.0, 0.1));
        const DVec3 other = middle + gap + along * (size * randomRange(rng, -0.6, 0.6));
        const f64 half = (i % 2 == 0 ? 0.5 : -0.5) * size;
        const TSegment<T> first{TVec3<T>(middle - along * (0.5 * size)), TVec3<T>(middle + along * (0.5 * size))};
        const TSegment<T> second{TVec3<T>(other - turned * half), TVec3<T>(other + turned * half)};
        const SegmentPair<T> pair = closestPoints(first, second);
        const DSegment p(first);
        const DSegment q(second);
        // The ends of each segment against the other one, then the two lines.
        f64 nearest = std::fmin(std::fmin(distance(closestPoint(q, p.a), p.a), distance(closestPoint(q, p.b), p.b)),
                                std::fmin(distance(closestPoint(p, q.a), q.a), distance(closestPoint(p, q.b), q.b)));
        const DVec3 u = p.b - p.a;
        const DVec3 v = q.b - q.a;
        const DVec3 normal = cross(u, v);
        const f64 squared = lengthSquared(normal);
        if (squared > 0.0) {
            const f64 s = dot(cross(q.a - p.a, v), normal) / squared;
            const f64 t = dot(cross(q.a - p.a, u), normal) / squared;
            if (s >= 0.0 && 1.0 >= s && t >= 0.0 && 1.0 >= t) {
                nearest = std::fmin(nearest, distance(p.pointAt(s), q.pointAt(t)));
            }
        }
        const f64 excess = (distance(DVec3(pair.pointOnFirst), DVec3(pair.pointOnSecond)) - nearest) / size;
        if (excess > worst) {
            worst = excess;
            worstAngle = angle;
            worstLength = size;
        }
        CHECK(pair.parameterOnFirst >= T(0) && T(1) >= pair.parameterOnFirst && pair.parameterOnSecond >= T(0) &&
              T(1) >= pair.parameterOnSecond);
    }
    const f64 rounding = static_cast<f64>(Constants<T>::epsilon);
    std::printf("       closestPoints on nearly parallel segments (%s): too far by %.2g cm at most (angle %.2g, %.0f cm), "
                "%.1f roundings\n",
                sizeof(T) == 4 ? "f32" : "f64", worst * worstLength, worstAngle, worstLength, worst / rounding);
    CHECK(8.0 * rounding >= worst);
}

} // namespace

CYSKALYR_TEST(ClosestPointsOfNearlyParallelSegments) {
    checkNearlyParallelSegments<f32>(0x423Cull);
    checkNearlyParallelSegments<f64>(0x423Dull);
}

CYSKALYR_TEST(PlanesAndClosestPoints) {
    cysokl::Pcg32 rng(0x91A2Eull);
    for (int i = 0; i < 20000; ++i) {
        const DVec3 a = randomVec3(rng, 50.0);
        const DVec3 b = randomVec3(rng, 50.0);
        const DVec3 c = randomVec3(rng, 50.0);
        const DTriangle triangle{a, b, c};
        if (triangle.area() < 1.0) {
            continue;
        }
        // The plane through three points: they are on it, and its normal follows the winding.
        const DPlane plane = DPlane::fromPoints(a, b, c);
        CHECK(isNormalized(plane.normal, 1.0e-13));
        CHECK(abs(signedDistance(plane, a)) <= 1.0e-10 && abs(signedDistance(plane, b)) <= 1.0e-10 &&
              abs(signedDistance(plane, c)) <= 1.0e-10);
        CHECK(nearlyEqual(plane.normal, triangle.normal(), 0.0, 0.0) &&
              nearlyEqual(DPlane::fromPoints(a, c, b).normal, -plane.normal, 1.0e-14, 0.0));
        const DVec3 p = randomVec3(rng, 80.0);
        const DVec3 projected = closestPoint(plane, p);
        CHECK(abs(signedDistance(plane, projected)) <= 1.0e-10 &&
              nearlyEqual(distance(projected, p), abs(signedDistance(plane, p)), 1.0e-11, 1.0e-12));
        CHECK(nearlyEqual(signedDistance(flipped(plane), p), -signedDistance(plane, p), 0.0, 0.0));
        // A rigid transform moves the plane with its points.
        const DQuat rigidRotation = randomRotation(rng);
        const DVec3 rigidTranslation = randomVec3(rng, 100.0);
        const DMat3x4 rigid = DMat3x4::fromTRS(rigidTranslation, rigidRotation, DVec3::one());
        CHECK(nearlyEqual(signedDistance(transformedRigid(rigid, plane), transformPoint(rigid, p)),
                          signedDistance(plane, p), 1.0e-9, 1.0e-11));

        // Segment: the closest point is on the segment and no sampled point is closer.
        const DSegment segment{a, b};
        const f64 parameter = closestParameter(segment, p);
        const DVec3 onSegment = closestPoint(segment, p);
        CHECK(parameter >= 0.0 && 1.0 >= parameter && nearlyEqual(onSegment, segment.pointAt(parameter), 0.0, 0.0));
        for (int s = 0; s <= 20; ++s) {
            CHECK(distanceSquared(segment.pointAt(s / 20.0), p) >=
                  distanceSquared(segment, p) * (1.0 - 1.0e-12) - 1.0e-12);
        }
        // Interior case: the offset is perpendicular to the segment.
        if (parameter > 0.0 && 1.0 > parameter) {
            CHECK(abs(dot(p - onSegment, segment.delta())) <= 1.0e-9 * (1.0 + lengthSquared(segment.delta())));
        }
        const DRay ray = DRay::fromTo(a, b);
        CHECK(closestParameter(ray, p) >= 0.0 &&
              distanceSquared(ray, p) <= distanceSquared(a, p) * (1.0 + 1.0e-12) + 1.0e-12);

        // Triangle: independent reference = the projection on the plane when it falls inside,
        // otherwise the best of the three edges.
        const DVec3 onTriangle = closestPoint(triangle, p);
        const DVec3 n = triangle.normal();
        const bool inside = dot(cross(b - a, projected - a), n) >= 0.0 && dot(cross(c - b, projected - b), n) >= 0.0 &&
                            dot(cross(a - c, projected - c), n) >= 0.0;
        f64 reference = (min)(distanceSquared(DSegment{a, b}, p), distanceSquared(DSegment{b, c}, p),
                              distanceSquared(DSegment{c, a}, p));
        if (inside) {
            reference = (min)(reference, distanceSquared(projected, p));
        }
        CHECK(nearlyEqual(distanceSquared(onTriangle, p), reference, 1.0e-9, 1.0e-10));
        CHECK(abs(signedDistance(plane, onTriangle)) <= 1.0e-9); // the answer is in the plane of the triangle
        CHECK(nearlyEqual(distanceSquared(triangle, p), distanceSquared(onTriangle, p), 0.0, 0.0));

        // Two segments: each closest point is the closest point of its segment to the other.
        const DSegment other{c, randomVec3(rng, 50.0)};
        const SegmentPair<f64> pair = closestPoints(segment, other);
        CHECK(pair.parameterOnFirst >= 0.0 && 1.0 >= pair.parameterOnFirst && pair.parameterOnSecond >= 0.0 &&
              1.0 >= pair.parameterOnSecond);
        const f64 best = distanceSquared(pair.pointOnFirst, pair.pointOnSecond);
        CHECK(nearlyEqual(distanceSquared(segment, pair.pointOnSecond), best, 1.0e-6, 1.0e-7));
        CHECK(nearlyEqual(distanceSquared(other, pair.pointOnFirst), best, 1.0e-6, 1.0e-7));
        for (int s = 0; s <= 8; ++s) {
            for (int u = 0; u <= 8; ++u) {
                CHECK(distanceSquared(segment.pointAt(s / 8.0), other.pointAt(u / 8.0)) >=
                      best * (1.0 - 1.0e-9) - 1.0e-9);
            }
        }
        CHECK(nearlyEqual(distanceSquared(segment, other), best, 0.0, 0.0));
    }
    // Degenerate segments (points) and parallel segments.
    const DSegment point{DVec3{1.0, 2.0, 3.0}, DVec3{1.0, 2.0, 3.0}};
    const DSegment line{DVec3{0.0, 0.0, 0.0}, DVec3{10.0, 0.0, 0.0}};
    CHECK(distanceSquared(point, point) == 0.0 && distanceSquared(point, line) == 13.0 &&
          distanceSquared(line, point) == 13.0);
    CHECK(distanceSquared(line, DSegment{DVec3{2.0, 3.0, 0.0}, DVec3{8.0, 3.0, 0.0}}) == 9.0);   // parallel
    CHECK(distanceSquared(line, DSegment{DVec3{12.0, 0.0, 0.0}, DVec3{20.0, 0.0, 0.0}}) == 4.0); // collinear, apart
    CHECK(distanceSquared(line, DSegment{DVec3{5.0, -1.0, 2.0}, DVec3{5.0, 1.0, 2.0}}) == 4.0);  // crossing above
}

// ===================================================================================================
// Oriented boxes
// ===================================================================================================
CYSKALYR_TEST(ObbQueriesAndSeparatingAxes) {
    cysokl::Pcg32 rng(0x0BBull);
    int separated = 0;
    int overlapping = 0;
    for (int i = 0; i < 20000; ++i) {
        const DObb a{randomVec3(rng, 20.0),
                     DVec3{randomRange(rng, 0.5, 8.0), randomRange(rng, 0.5, 8.0), randomRange(rng, 0.5, 8.0)},
                     randomRotation(rng)};
        const DObb b{randomVec3(rng, 20.0),
                     DVec3{randomRange(rng, 0.5, 8.0), randomRange(rng, 0.5, 8.0), randomRange(rng, 0.5, 8.0)},
                     randomRotation(rng)};
        // Corners are in the box and on the bounds; the bounds are tight.
        DAabb fromCorners;
        for (usize corner = 0; corner < 8; ++corner) {
            const DVec3 c = a.corner(corner);
            fromCorners.expand(c);
            CHECK(distanceSquared(a, c) <= 1.0e-20 && nearlyEqual(abs(toLocal(a, c)), a.halfExtents, 1.0e-12, 0.0));
        }
        CHECK(nearlyEqual(a.toAabb(), fromCorners, 1.0e-11, 0.0));
        const DVec3 p = randomVec3(rng, 40.0);
        const DVec3 nearest = closestPoint(a, p);
        CHECK(distanceSquared(a, nearest) <= 1.0e-20 &&
              contains(a, p) == (distanceSquared(nearest, p) == 0.0 || contains(a, p)));
        for (usize corner = 0; corner < 8; ++corner) {
            CHECK(distanceSquared(a.corner(corner), p) >= distanceSquared(a, p) * (1.0 - 1.0e-12) - 1.0e-12);
        }
        // Separating axes against the independent reference. The reference is evaluated on
        // slightly grown and slightly shrunk boxes: when both agree the answer is unambiguous.
        const bool result = overlaps(a, b);
        CHECK(result == overlaps(b, a));
        const bool grown = boxesOverlapReference(a, b, 1.0e-6);
        const bool shrunk = boxesOverlapReference(a, b, -1.0e-6);
        if (grown == shrunk) {
            CHECK(result == grown);
            separated += grown ? 0 : 1;
            overlapping += grown ? 1 : 0;
        }
        // A box built from an Aabb and a transform is exactly the transformed box.
        const DAabb local = randomBox(rng, 10.0);
        const DTransform t{randomVec3(rng, 30.0), randomRotation(rng),
                           DVec3{randomRange(rng, 0.5, 2.0), randomRange(rng, 0.5, 2.0), randomRange(rng, 0.5, 2.0)}};
        const DObb moved = DObb::fromAabb(local, t);
        for (usize corner = 0; corner < 8; ++corner) {
            CHECK(distanceSquared(moved, transformPoint(t, local.corner(corner))) <= 1.0e-18);
        }
        CHECK(overlaps(moved, transformed(t, local)) && overlaps(a, a.toAabb()));
    }
    CHECK(separated > 5000 && overlapping > 500); // both outcomes are exercised
    // Edge-edge separation: no face normal separates these two, only a cross product does.
    const DObb first{DVec3{0.0, 0.0, 0.0}, DVec3{1.0, 1.0, 1.0}, DQuat::fromAxisAngle(DVec3::up(), radians(45.0))};
    const DObb second{DVec3{2.3, 0.0, 2.3}, DVec3{1.0, 1.0, 1.0},
                      DQuat::fromAxisAngle(DVec3::forward(), radians(45.0))};
    CHECK(overlaps(first, second) == boxesOverlapReference(first, second, 0.0));
}

// ===================================================================================================
// Ray casts
// ===================================================================================================
CYSKALYR_TEST(RayCasts) {
    cysokl::Pcg32 rng(0x2A7ull);
    int boxHits = 0;
    int triangleHits = 0;
    for (int i = 0; i < 30000; ++i) {
        const DRay ray{randomVec3(rng, 60.0), randomUnit(rng)};
        // Plane.
        const DVec3 planeNormal = randomUnit(rng);
        const DVec3 planePoint = randomVec3(rng, 30.0);
        const DPlane plane = DPlane::fromPointNormal(planePoint, planeNormal);
        const TRayHit<f64> onPlane = intersect(ray, plane);
        const bool towardPlane = signedDistance(plane, ray.origin) * dot(plane.normal, ray.direction) < 0.0;
        CHECK(onPlane.hit == towardPlane || abs(signedDistance(plane, ray.origin)) <= 1.0e-12);
        if (onPlane.hit) {
            CHECK(onPlane.distance >= 0.0 &&
                  abs(signedDistance(plane, ray.pointAt(onPlane.distance))) <= 1.0e-8 * (1.0 + onPlane.distance));
        }
        // Sphere: the entry and exit points are on the surface; a miss means the ray stays outside.
        const DSphere sphere{randomVec3(rng, 30.0), randomRange(rng, 1.0, 25.0)};
        const TRayInterval<f64> inSphere = intersect(ray, sphere);
        const f64 closestApproach = sqrt(distanceSquared(ray, sphere.center));
        if (abs(closestApproach - sphere.radius) > 1.0e-9) {
            CHECK(inSphere.hit == (sphere.radius > closestApproach));
        }
        if (inSphere.hit) {
            CHECK(inSphere.entry >= 0.0 && inSphere.exit >= inSphere.entry);
            CHECK(nearlyEqual(distance(ray.pointAt(inSphere.exit), sphere.center), sphere.radius, 1.0e-8, 1.0e-10));
            if (inSphere.entry > 0.0) {
                CHECK(
                    nearlyEqual(distance(ray.pointAt(inSphere.entry), sphere.center), sphere.radius, 1.0e-8, 1.0e-10));
            } else {
                CHECK(contains(DSphere{sphere.center, sphere.radius * (1.0 + 1.0e-12)}, ray.origin));
            }
            CHECK(contains(sphere, ray.pointAt((inSphere.entry + inSphere.exit) * 0.5)));
        }
        // Box: reference by sampling the ray.
        const DAabb box = randomBox(rng, 40.0);
        const TRayInterval<f64> inBox = intersect(ray, box);
        boxHits += inBox.hit ? 1 : 0;
        for (int s = 0; s <= 200; ++s) {
            const f64 t = s * 1.5;
            if (contains(box, ray.pointAt(t))) {
                CHECK(inBox.hit && t >= inBox.entry - 1.0e-9 && inBox.exit + 1.0e-9 >= t);
            }
        }
        if (inBox.hit) {
            CHECK(inBox.entry >= 0.0 && inBox.exit >= inBox.entry);
            CHECK(contains(inflated(box, 1.0e-9), ray.pointAt(inBox.entry)) &&
                  contains(inflated(box, 1.0e-9), ray.pointAt(inBox.exit)));
            CHECK(!contains(inflated(box, -1.0e-9), ray.pointAt(inBox.exit + 1.0e-6)));
            CHECK((inBox.entry == 0.0) == contains(box, ray.origin) || inBox.entry <= 1.0e-12);
        }
        // Oriented box: the same test in the frame of the box.
        const DObb obb{box.center(), box.extents(), randomRotation(rng)};
        const TRayInterval<f64> inObb = intersect(ray, obb);
        const TRayInterval<f64> localResult =
            intersect(DRay{toLocal(obb, ray.origin), inverseRotate(obb.rotation, ray.direction)},
                      DAabb::fromCenterExtents(DVec3::zero(), obb.halfExtents));
        CHECK(inObb.hit == localResult.hit && inObb.entry == localResult.entry && inObb.exit == localResult.exit);
        if (inObb.hit) {
            CHECK(distanceSquared(obb, ray.pointAt(inObb.entry)) <= 1.0e-16 &&
                  distanceSquared(obb, ray.pointAt(inObb.exit)) <= 1.0e-16);
        }
        // Triangle: reference = intersection with its plane, then "is that point in the triangle".
        const DTriangle triangle{randomVec3(rng, 40.0), randomVec3(rng, 40.0), randomVec3(rng, 40.0)};
        if (triangle.area() < 5.0) {
            continue;
        }
        const TTriangleHit<f64> onTriangle = intersect(ray, triangle);
        const DPlane support = triangle.plane();
        const TRayHit<f64> onSupport = intersect(ray, support);
        triangleHits += onTriangle.hit ? 1 : 0;
        if (onSupport.hit) {
            const DVec3 crossing = ray.pointAt(onSupport.distance);
            const f64 offPlane = sqrt(distanceSquared(triangle, crossing));
            if (offPlane > 1.0e-6) {
                CHECK(!onTriangle.hit); // the plane is crossed outside the triangle
            } else if (1.0e-10 > offPlane && abs(dot(support.normal, ray.direction)) > 1.0e-3) {
                // Strictly inside (not within rounding of an edge): must hit.
                const DVec3 n = support.normal;
                const f64 margin = (min)(dot(cross(triangle.b - triangle.a, crossing - triangle.a), n),
                                         dot(cross(triangle.c - triangle.b, crossing - triangle.b), n),
                                         dot(cross(triangle.a - triangle.c, crossing - triangle.c), n));
                if (margin > 1.0e-6) {
                    CHECK(onTriangle.hit);
                }
            }
        } else if (abs(dot(support.normal, ray.direction)) > 1.0e-3) {
            CHECK(!onTriangle.hit);
        }
        if (onTriangle.hit) {
            CHECK(onTriangle.distance >= 0.0 && onTriangle.u >= 0.0 && onTriangle.v >= 0.0 &&
                  1.0 >= onTriangle.u + onTriangle.v);
            const DVec3 hitPoint = ray.pointAt(onTriangle.distance);
            CHECK(nearlyEqual(triangle.pointAt(onTriangle.u, onTriangle.v), hitPoint, 1.0e-7, 1.0e-9));
            CHECK(onTriangle.frontFace == (0.0 > dot(ray.direction, triangle.normal())));
            CHECK(nearlyEqual(onTriangle.distance, onSupport.distance, 1.0e-7, 1.0e-9));
        }
    }
    std::printf("       ray casts: %d box hits, %d triangle hits\n", boxHits, triangleHits);
    CHECK(boxHits > 100 && triangleHits > 20);
    // Rays parallel to the faces of a box, starting inside, on and outside the slab.
    const DAabb box{DVec3{0.0, 0.0, 0.0}, DVec3{10.0, 10.0, 10.0}};
    CHECK(intersect(DRay{DVec3{-5.0, 5.0, 5.0}, DVec3::forward()}, box).entry == 5.0);
    CHECK(intersect(DRay{DVec3{-5.0, 10.0, 0.0}, DVec3::forward()}, box).hit); // along an edge
    CHECK(!intersect(DRay{DVec3{-5.0, 10.000001, 5.0}, DVec3::forward()}, box).hit);
    CHECK(intersect(DRay{DVec3{5.0, 5.0, 5.0}, DVec3::down()}, box).exit == 5.0 &&
          intersect(DRay{DVec3{5.0, 5.0, 5.0}, DVec3::down()}, box).entry == 0.0);
    CHECK(!intersect(DRay{DVec3{15.0, 5.0, 5.0}, DVec3::forward()}, box).hit); // behind the origin
    // Plane classification against the corners of a box.
    for (int i = 0; i < 5000; ++i) {
        const DVec3 planeNormal = randomUnit(rng);
        const DVec3 planePoint = randomVec3(rng, 30.0);
        const DPlane plane = DPlane::fromPointNormal(planePoint, planeNormal);
        const DAabb volume = randomBox(rng, 40.0);
        int front = 0;
        int back = 0;
        for (usize corner = 0; corner < 8; ++corner) {
            const f64 d = signedDistance(plane, volume.corner(corner));
            front += d > 1.0e-9 ? 1 : 0;
            back += -1.0e-9 > d ? 1 : 0;
        }
        const PlaneSide side = classify(plane, volume);
        if (front == 8) {
            CHECK(side == PlaneSide::Front);
        } else if (back == 8) {
            CHECK(side == PlaneSide::Back);
        } else if (front > 0 && back > 0) {
            CHECK(side == PlaneSide::Intersecting);
        }
    }
}

// ===================================================================================================
// Frustum
// ===================================================================================================
CYSKALYR_TEST(FrustumFromViewProjection) {
    cysokl::Pcg32 rng(0xF205ull);
    int insideCount = 0;
    int culled = 0;
    for (int i = 0; i < 4000; ++i) {
        const DVec3 eye = randomVec3(rng, 500.0);
        const DQuat rotation = randomRotation(rng);
        const f64 nearPlane = randomRange(rng, 1.0, 20.0);
        const f64 farPlane = nearPlane + randomRange(rng, 200.0, 5000.0);
        const bool infinite = rng.nextBool();
        const ClipSpaceY clipY = rng.nextBool() ? ClipSpaceY::Up : ClipSpaceY::Down;
        const f64 fov = randomRange(rng, radians(30.0), radians(110.0));
        const f64 aspect = randomRange(rng, 0.6, 2.4);
        const DMat4 projection = infinite ? perspectiveReversedZ(fov, aspect, nearPlane, clipY)
                                          : perspectiveReversedZ(fov, aspect, nearPlane, farPlane, clipY);
        const DMat4 viewProjection = projection * viewMatrix(eye, rotation);
        const DFrustum frustum = DFrustum::fromViewProjection(viewProjection);
        for (const DPlane& plane : frustum.planes) {
            CHECK(isNormalized(plane.normal, 1.0e-12) || plane.normal == DVec3::zero());
        }
        CHECK((frustum.plane(FrustumPlane::Far).normal == DVec3::zero()) == infinite);
        // The near plane faces along the camera's forward vector, at the near distance.
        CHECK(nearlyEqual(frustum.plane(FrustumPlane::Near).normal, forwardVector(rotation), 1.0e-12, 0.0));
        CHECK(nearlyEqual(signedDistance(frustum.plane(FrustumPlane::Near), eye), -nearPlane, 1.0e-9, 1.0e-12));
        // The side planes pass through the eye.
        for (const FrustumPlane side :
             {FrustumPlane::Left, FrustumPlane::Right, FrustumPlane::Bottom, FrustumPlane::Top}) {
            CHECK(abs(signedDistance(frustum.plane(side), eye)) <= 1.0e-9);
        }

        for (int k = 0; k < 20; ++k) {
            // A point is in the frustum exactly when it projects inside the clip volume.
            const DVec3 p =
                eye + rotate(rotation, DVec3{randomRange(rng, -100.0, 3000.0), randomRange(rng, -3000.0, 3000.0),
                                             randomRange(rng, -3000.0, 3000.0)});
            const DVec4 clip = viewProjection * DVec4{p, 1.0};
            const f64 margin = (min)((min)(clip.w - abs(clip.x), clip.w - abs(clip.y)), (min)(clip.w - clip.z, clip.z));
            if (abs(margin) > 1.0e-6 * (1.0 + abs(clip.w))) {
                CHECK(contains(frustum, p) == (margin > 0.0));
                insideCount += margin > 0.0 ? 1 : 0;
            }
            // Conservative volume tests: a volume holding a visible point is never rejected, and
            // a rejected volume is entirely behind one plane.
            const DSphere sphere{p, randomRange(rng, 0.0, 300.0)};
            const DAabb box = DAabb::fromCenterExtents(
                p, DVec3{randomRange(rng, 0.0, 300.0), randomRange(rng, 0.0, 300.0), randomRange(rng, 0.0, 300.0)});
            if (contains(frustum, p)) {
                CHECK(overlaps(frustum, sphere) && overlaps(frustum, box));
            }
            if (!overlaps(frustum, box)) {
                ++culled;
                bool behindOnePlane = false;
                for (const DPlane& plane : frustum.planes) {
                    bool allBehind = true;
                    for (usize corner = 0; corner < 8; ++corner) {
                        allBehind = allBehind && (1.0e-9 > signedDistance(plane, box.corner(corner)));
                    }
                    behindOnePlane = behindOnePlane || allBehind;
                }
                CHECK(behindOnePlane);
            }
            if (!overlaps(frustum, sphere)) {
                bool behindOnePlane = false;
                for (const DPlane& plane : frustum.planes) {
                    behindOnePlane = behindOnePlane || (1.0e-9 > signedDistance(plane, sphere.center) + sphere.radius);
                }
                CHECK(behindOnePlane);
            }
            CHECK(overlaps(frustum, box) == overlapsBox(frustum, box.center(), box.extents()));
        }
    }
    CHECK(insideCount > 2000 && culled > 2000);
}

} // namespace cyskalyr::tests

int main(int argc, char** argv) {
    return cyskalyr::test::runAll("cyskalyr_geometry_regression", argc, argv);
}
