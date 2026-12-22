// CySkalyr - EngineToolsRegression.cpp
// Jalon 7: screen <-> scene (conventions/Screen.h), matrix decomposition (linear/Decomposition.h),
// segment against triangle / box, ray against capsule, and the swept tests (geom/Sweeps.h).
//
// References are independent of the code under test:
// - screen: a point projected to a pixel must come back, and lie on the ray of that pixel;
// - decomposition: the decomposed transform must rebuild the matrix;
// - distances: minimisation over the segment of the point-to-shape distance (convex in the
//   segment parameter, hence a ternary search), in f64;
// - sweeps: the gap between the two shapes is a convex function of time; its first zero is found
//   by a ternary search for the minimum followed by a bisection, in f64, from the static distance
//   functions only. The closed-form sweeps must agree with it.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/conventions/Projection.h"
#include "cyskalyr/conventions/Screen.h"
#include "cyskalyr/core/Errors.h"
#include "cyskalyr/geom/Aabb.h"
#include "cyskalyr/geom/Intersections.h"
#include "cyskalyr/geom/Plane.h"
#include "cyskalyr/geom/Ray.h"
#include "cyskalyr/geom/Sphere.h"
#include "cyskalyr/geom/Sweeps.h"
#include "cyskalyr/geom/Triangle.h"
#include "cyskalyr/linear/Decomposition.h"
#include "cyskalyr/linear/Transform.h"
#include "cyskalyr/lwc/WorldCoords.h"

#include <cmath>
#include <cstdio>
#include <vector>

namespace cyskalyr::tests {

using namespace cyskalyr::test;

namespace {

// ---------------------------------------------------------------------------------------------------
// Random inputs (one draw per statement, or a braced list, whose order is defined)
// ---------------------------------------------------------------------------------------------------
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

DSphere randomSphere(cysokl::Pcg32& rng, const DVec3& center) {
    return {center, randomRange(rng, 1.0, 8.0)};
}
DCapsule randomCapsule(cysokl::Pcg32& rng, const DVec3& center) {
    const DVec3 direction = randomUnit(rng);
    // One capsule in sixteen is a sphere (zero-length axis).
    const bool flat = rng.rangeInt(0, 15) == 0;
    const f64 halfLength = randomRange(rng, 0.5, 15.0);
    const DVec3 half = direction * (flat ? 0.0 : halfLength);
    return {center - half, center + half, randomRange(rng, 1.0, 6.0)};
}
DPlane randomPlane(cysokl::Pcg32& rng, const DVec3& center) {
    return DPlane::fromPointNormal(center, randomUnit(rng));
}
DAabb randomBox(cysokl::Pcg32& rng, const DVec3& center) {
    const DVec3 extents{randomRange(rng, 1.0, 15.0), randomRange(rng, 1.0, 15.0), randomRange(rng, 1.0, 15.0)};
    return DAabb::fromCenterExtents(center, extents);
}
DTriangle randomTriangle(cysokl::Pcg32& rng, const DVec3& center) {
    const DVec3 a = center + randomVec3(rng, 25.0);
    const DVec3 b = center + randomVec3(rng, 25.0);
    const DVec3 c = center + randomVec3(rng, 25.0);
    return {a, b, c};
}

template <Real T> [[nodiscard]] f64 maxAbsDifference(const TMat3x4<T>& a, const TMat3x4<T>& b) {
    f64 worst = 0.0;
    for (usize k = 0; k < 4; ++k) {
        worst = (max)(worst, std::fabs(static_cast<f64>(a.r0[k]) - static_cast<f64>(b.r0[k])));
        worst = (max)(worst, std::fabs(static_cast<f64>(a.r1[k]) - static_cast<f64>(b.r1[k])));
        worst = (max)(worst, std::fabs(static_cast<f64>(a.r2[k]) - static_cast<f64>(b.r2[k])));
    }
    return worst;
}

// ---------------------------------------------------------------------------------------------------
// Compile-time contracts
// ---------------------------------------------------------------------------------------------------
constexpr Viewport kViewport{100.0f, 50.0f, 800.0f, 600.0f};
static_assert(kViewport.aspect() == 800.0f / 600.0f && kViewport.center() == Vec2{500.0f, 350.0f});
static_assert(kViewport.contains(Vec2{100.0f, 50.0f}) && !kViewport.contains(Vec2{900.0f, 50.0f}) &&
              !kViewport.contains(Vec2{99.0f, 60.0f}));
// The centre of the viewport is the centre of clip space; the top-left pixel corner is (-1, +1)
// when +Y is up in clip space and (-1, -1) when it is down.
static_assert(pixelToNdc(kViewport, ClipSpaceY::Up, Vec2{500.0f, 350.0f}) == Vec2{0.0f, 0.0f});
static_assert(pixelToNdc(kViewport, ClipSpaceY::Up, Vec2{100.0f, 50.0f}) == Vec2{-1.0f, 1.0f});
static_assert(pixelToNdc(kViewport, ClipSpaceY::Down, Vec2{100.0f, 50.0f}) == Vec2{-1.0f, -1.0f});
static_assert(ndcToPixel(kViewport, ClipSpaceY::Up, Vec2{1.0f, -1.0f}) == Vec2{900.0f, 650.0f});
static_assert(ndcToPixel(kViewport, ClipSpaceY::Down, Vec2{1.0f, -1.0f}) == Vec2{900.0f, 50.0f});

// A camera at the origin looking along +X: a point straight ahead lands on the centre pixel, with
// the depth near / distance.
constexpr Mat4 kProjection = perspectiveReversedZ(1.0f, 800.0f / 600.0f, 10.0f, ClipSpaceY::Up);
constexpr ScreenPoint kAhead = worldToScreen(kProjection, kViewport, ClipSpaceY::Up, Vec3{40.0f, 0.0f, 0.0f});
static_assert(kAhead.inFront && kAhead.pixel == Vec2{500.0f, 350.0f} && kAhead.depth == 0.25f);
static_assert(!worldToScreen(kProjection, kViewport, ClipSpaceY::Up, Vec3{-40.0f, 0.0f, 0.0f}).inFront);
constexpr Ray kCenterRay = screenRay(inverse(kProjection), kViewport, ClipSpaceY::Up, Vec2{500.0f, 350.0f});
static_assert(1.0e-10f >= distanceSquared(kCenterRay.origin, Vec3{10.0f, 0.0f, 0.0f}) &&
              1.0e-12f >= distanceSquared(kCenterRay.direction, Vec3{1.0f, 0.0f, 0.0f}));

// Decomposition at compile time: exact for an axis-aligned scale and a translation.
constexpr Decomposition kScaled = decompose(Mat3x4::fromTRS({1.0f, 2.0f, 3.0f}, Quat::identity(), {2.0f, 4.0f, 8.0f}));
static_assert(kScaled.transform.translation == Vec3{1.0f, 2.0f, 3.0f} && kScaled.transform.scale == Vec3{2.0f, 4.0f, 8.0f});
static_assert(kScaled.transform.rotation == Quat::identity() && kScaled.shear == 0.0f && !kScaled.mirrored);
constexpr Decomposition kMirror = decompose(Mat3::fromScale({1.0f, -1.0f, 1.0f}));
static_assert(kMirror.mirrored && 0.0f > kMirror.transform.scale.x && kMirror.transform.scale.y > 0.0f);

// Sweeps at compile time. A ball of radius 2 dropped from height 10 by 16: touches the floor after
// half the way, at the origin.
constexpr SweepHit kFloor =
    sweep(Sphere{{0.0f, 0.0f, 10.0f}, 2.0f}, Vec3{0.0f, 0.0f, -16.0f}, Plane{{0.0f, 0.0f, 1.0f}, 0.0f});
static_assert(kFloor.hit && kFloor.time == 0.5f && kFloor.point == Vec3{0.0f, 0.0f, 0.0f} &&
              kFloor.normal == Vec3{0.0f, 0.0f, 1.0f});
static_assert(!sweep(Sphere{{0.0f, 0.0f, 10.0f}, 2.0f}, Vec3{0.0f, 0.0f, -7.0f}, Plane{{0.0f, 0.0f, 1.0f}, 0.0f}).hit);
static_assert(!sweep(Sphere{{0.0f, 0.0f, 10.0f}, 2.0f}, Vec3{0.0f, 0.0f, 16.0f}, Plane{{0.0f, 0.0f, 1.0f}, 0.0f}).hit);
// The same ball under the floor rises against it: the normal follows the side of the ball.
static_assert(sweep(Sphere{{0.0f, 0.0f, -10.0f}, 2.0f}, Vec3{0.0f, 0.0f, 16.0f}, Plane{{0.0f, 0.0f, 1.0f}, 0.0f}).normal ==
              Vec3{0.0f, 0.0f, -1.0f});
// A unit box pushed by 4 along +X against a box starting at x = 3: stops after half the way.
constexpr SweepHit kBoxes = sweep(Aabb{{0.0f, 0.0f, 0.0f}, {1.0f, 1.0f, 1.0f}}, Vec3{4.0f, 0.0f, 0.0f},
                                  Aabb{{3.0f, 0.0f, 0.0f}, {5.0f, 1.0f, 1.0f}});
static_assert(kBoxes.hit && kBoxes.time == 0.5f && kBoxes.normal == Vec3{-1.0f, 0.0f, 0.0f});
// Already overlapping: time 0 without motion (the sweep is then an overlap test).
static_assert(sweep(Sphere{{0.0f, 0.0f, 1.0f}, 2.0f}, Vec3{}, Sphere{{0.0f, 0.0f, 0.0f}, 1.0f}).time == 0.0f &&
              sweep(Sphere{{0.0f, 0.0f, 1.0f}, 2.0f}, Vec3{}, Sphere{{0.0f, 0.0f, 0.0f}, 1.0f}).hit);
static_assert(!sweep(Sphere{{0.0f, 0.0f, 9.0f}, 2.0f}, Vec3{}, Sphere{{0.0f, 0.0f, 0.0f}, 1.0f}).hit);
// A vertical capsule sliding sideways into a wall triangle.
constexpr SweepHit kWall = sweep(Capsule{{0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 10.0f}, 1.0f}, Vec3{8.0f, 0.0f, 0.0f},
                                 Triangle{{5.0f, -50.0f, -50.0f}, {5.0f, 50.0f, -50.0f}, {5.0f, 0.0f, 80.0f}});
static_assert(kWall.hit && 1.0e-6f >= abs(kWall.time - 0.5f) && kWall.point.x == 5.0f &&
              1.0e-10f >= distanceSquared(kWall.normal, Vec3{-1.0f, 0.0f, 0.0f}));
// A ray along a capsule's axis enters through the cap.
static_assert(intersect(Ray{{-10.0f, 0.0f, 0.0f}, {1.0f, 0.0f, 0.0f}}, Capsule{{0.0f, 0.0f, 0.0f}, {5.0f, 0.0f, 0.0f}, 2.0f})
                  .distance == 8.0f);
static_assert(overlaps(Capsule{{0.0f, 0.0f, -5.0f}, {0.0f, 0.0f, 5.0f}, 0.5f},
                       Triangle{{-1.0f, -1.0f, 0.0f}, {3.0f, -1.0f, 0.0f}, {-1.0f, 3.0f, 0.0f}}) &&
              !overlaps(Capsule{{9.0f, 9.0f, -5.0f}, {9.0f, 9.0f, 5.0f}, 0.5f},
                        Triangle{{-1.0f, -1.0f, 0.0f}, {3.0f, -1.0f, 0.0f}, {-1.0f, 3.0f, 0.0f}}));

// ---------------------------------------------------------------------------------------------------
// Screen
// ---------------------------------------------------------------------------------------------------
/// Projects random points and brings them back, for the three projections and both clip-space Y
/// directions. `eyeRange` is how far the camera is from the origin (0 = camera-relative rendering).
template <Real T> void checkScreen(u64 seed, f64 eyeRange, f64 tolerance, f64 nearTolerance, const char* label) {
    cysokl::Pcg32 rng(seed);
    const TViewport<T> viewport{T(100), T(50), T(1280), T(720)};
    const ClipSpaceY clipYs[2] = {ClipSpaceY::Up, ClipSpaceY::Down};
    f64 worstPoint = 0.0;
    f64 worstRay = 0.0;
    f64 worstNear = 0.0;
    int orientationChecks = 0;
    for (int kind = 0; kind < 3; ++kind) {
        for (const ClipSpaceY clipY : clipYs) {
            for (int i = 0; i < 300; ++i) {
                const TVec3<T> eye(randomVec3(rng, eyeRange));
                const TQuat<T> rotation(randomRotation(rng));
                const T fieldOfView = static_cast<T>(randomRange(rng, 0.5, 1.8));
                const T nearPlane = static_cast<T>(randomRange(rng, 1.0, 20.0));
                const T farPlane = nearPlane + static_cast<T>(randomRange(rng, 2000.0, 9000.0));
                const TMat4<T> projection =
                    kind == 0   ? perspectiveReversedZ(fieldOfView, viewport.aspect(), nearPlane, clipY)
                    : kind == 1 ? perspectiveReversedZ(fieldOfView, viewport.aspect(), nearPlane, farPlane, clipY)
                                : orthographicReversedZ(T(800), T(450), nearPlane, farPlane, clipY);
                const TMat4<T> viewProjection = projection * viewMatrix(eye, rotation);
                const TMat4<T> inverseViewProjection = inverse(viewProjection);

                const T depth = static_cast<T>(randomRange(rng, 30.0, 1500.0));
                const T sideways = static_cast<T>(randomRange(rng, -0.3, 0.3));
                const T rise = static_cast<T>(randomRange(rng, -0.3, 0.3));
                const T spread = kind == 2 ? T(500) : depth;
                const TVec3<T> forward = forwardVector(rotation);
                const TVec3<T> point = ((eye + forward * depth) + rightVector(rotation) * (sideways * spread)) +
                                       upVector(rotation) * (rise * spread);

                const TScreenPoint<T> screen = worldToScreen(viewProjection, viewport, clipY, point);
                if (!CHECK(screen.inFront)) {
                    continue;
                }
                CHECK(screen.depth > T(0) && T(1) >= screen.depth);
                // To the right of the view axis = larger pixel x; above it = SMALLER pixel y,
                // whatever the direction of clip-space Y.
                const TVec2<T> center = viewport.center();
                if (abs(sideways) > T(0.02) && abs(rise) > T(0.02)) {
                    CHECK((screen.pixel.x > center.x) == (sideways > T(0)));
                    CHECK((center.y > screen.pixel.y) == (rise > T(0)));
                    ++orientationChecks;
                }

                const f64 scale = static_cast<f64>(depth) + eyeRange;
                const TVec3<T> back = screenToWorld(inverseViewProjection, viewport, clipY, screen.pixel, screen.depth);
                worstPoint = (max)(worstPoint, static_cast<f64>(distance(back, point)) / scale);

                const TRay<T> ray = screenRay(inverseViewProjection, viewport, clipY, screen.pixel);
                CHECK(isNormalized(ray.direction));
                const TVec3<T> toPoint = point - ray.origin;
                const T along = dot(toPoint, ray.direction);
                CHECK(along > T(0));
                worstRay = (max)(worstRay, static_cast<f64>(length(toPoint - ray.direction * along)) / scale);
                // The ray starts on the near plane.
                const f64 originDepth = static_cast<f64>(dot(ray.origin - eye, forward));
                worstNear = (max)(worstNear, std::fabs(originDepth - static_cast<f64>(nearPlane)) /
                                                 (static_cast<f64>(nearPlane) + eyeRange));

                // The centre pixel looks along the view axis; a point behind the camera is not drawn
                // by a perspective projection.
                const TRay<T> axis = screenRay(inverseViewProjection, viewport, clipY, center);
                worstRay = (max)(worstRay, static_cast<f64>(distance(axis.direction, forward)));
                if (kind != 2) {
                    CHECK(!worldToScreen(viewProjection, viewport, clipY, eye - forward * depth).inFront);
                }
            }
        }
    }
    std::printf("       screen %s: point %.3g, ray %.3g, near plane %.3g (relative), %d orientation checks\n", label,
                worstPoint, worstRay, worstNear, orientationChecks);
    CHECK(tolerance >= worstPoint);
    CHECK(tolerance >= worstRay);
    CHECK(nearTolerance >= worstNear);
    CHECK(orientationChecks > 1000);
}

CYSKALYR_TEST(ScreenPointsAndRaysRoundTrip) {
    checkScreen<f64>(701, 5000.0, 1.0e-9, 1.0e-9, "f64, camera 50 m from the origin");
    // In f32 the near plane of the orthographic projection is far - (far - near): with a far plane
    // thousands of times further than the near plane, that difference keeps about three digits.
    checkScreen<f32>(702, 0.0, 1.0e-4, 2.0e-3, "f32, camera-relative");
}

CYSKALYR_TEST(PickingRayGoesBackToWorldSpace) {
    // Camera 10 000 km from the origin: the ray is computed in camera-relative f32, then moved to
    // f64 world space.
    const DVec3 cameraOrigin{1.0e9, -2.0e9, 3.0e8};
    const Ray relative{{10.0f, 2.0f, -3.0f}, normalize(Vec3{1.0f, 2.0f, -2.0f})};
    const DRay world = toWorld(relative, cameraOrigin);
    CHECK((world.origin == DVec3{1.0e9 + 10.0, -2.0e9 + 2.0, 3.0e8 - 3.0}));
    CHECK(isNormalized(world.direction));
    CHECK(1.0e-7 >= distance(world.direction, DVec3(relative.direction)));
    // And back.
    const Ray again = toCameraRelative(world, cameraOrigin);
    CHECK(again.origin == relative.origin);
    CHECK(1.0e-6f >= distance(again.direction, relative.direction));
}

// ---------------------------------------------------------------------------------------------------
// Decomposition
// ---------------------------------------------------------------------------------------------------
template <Real T> void checkDecomposition(u64 seed, f64 tolerance, const char* label) {
    cysokl::Pcg32 rng(seed);
    f64 worstMatrix = 0.0;
    f64 worstShear = 0.0;
    int mirrors = 0;
    const int count = 20000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const TVec3<T> translation(randomVec3(rng, 500.0));
        const TQuat<T> rotation(randomRotation(rng));
        const f64 scaleX = std::fabs(randomLogUniform(rng, -3, 4));
        const f64 scaleY = std::fabs(randomLogUniform(rng, -3, 4));
        const f64 scaleZ = std::fabs(randomLogUniform(rng, -3, 4));
        const u32 signs = rng.nextU32();
        const bool positive = i % 2 == 0;
        const TVec3<T> scale{static_cast<T>(positive || (signs & 1u) == 0 ? scaleX : -scaleX),
                             static_cast<T>(positive || (signs & 2u) == 0 ? scaleY : -scaleY),
                             static_cast<T>(positive || (signs & 4u) == 0 ? scaleZ : -scaleZ)};
        const TMat3x4<T> matrix = TMat3x4<T>::fromTRS(translation, rotation, scale);
        const TDecomposition<T> result = decompose(matrix);

        const f64 magnitude = static_cast<f64>(maxComponent(abs(scale)));
        worstMatrix = (max)(worstMatrix, maxAbsDifference(result.transform.toMat3x4(), matrix) / magnitude);
        worstShear = (max)(worstShear, static_cast<f64>(result.shear));
        CHECK(isNormalized(result.transform.rotation));
        CHECK(result.transform.translation == translation);
        const bool mirrored = T(0) > (scale.x * scale.y) * scale.z;
        CHECK(result.mirrored == mirrored);
        CHECK((T(0) > result.transform.scale.x) == mirrored);
        CHECK(result.transform.scale.y > T(0) && result.transform.scale.z > T(0));
        mirrors += mirrored ? 1 : 0;
        if (positive) {
            // No mirror, no negative scale: the transform itself comes back.
            CHECK(sameRotation(result.transform.rotation, rotation, static_cast<T>(tolerance * 10.0)));
            CHECK(nearlyEqual(result.transform.scale, scale, T(0), static_cast<T>(tolerance * 10.0)));
        }
        // The Mat4 and Mat3 overloads see the same matrix.
        const TDecomposition<T> fromMat4 = decompose(matrix.toMat4());
        CHECK(fromMat4.transform == result.transform && fromMat4.mirrored == result.mirrored);
        const TDecomposition<T> fromMat3 = decompose(matrix.linear());
        CHECK(fromMat3.transform.rotation == result.transform.rotation &&
              fromMat3.transform.scale == result.transform.scale && fromMat3.transform.translation == TVec3<T>::zero());
        // The strict variant accepts it.
        const cysokl::Result<TTransform<T>> strict = tryDecompose(matrix);
        CHECK(strict.ok());
    }
    std::printf("       decomposition %s: rebuilt matrix %.3g (relative), shear of pure TRS %.3g, %d mirrors of %d\n",
                label, worstMatrix, worstShear, mirrors, count);
    CHECK(tolerance >= worstMatrix);
    CHECK(tolerance >= worstShear);
    CHECK(mirrors > count / 8);
}

CYSKALYR_TEST(DecompositionRebuildsTheMatrix) {
    checkDecomposition<f64>(711, 1.0e-12, "f64");
    checkDecomposition<f32>(712, 2.0e-5, "f32");
}

CYSKALYR_TEST(DecompositionIsTotal) {
    // Every combination of zero scales: finite result, unit rotation, same matrix.
    cysokl::Pcg32 rng(713);
    for (int i = 0; i < 400; ++i) {
        const DQuat rotation = randomRotation(rng);
        const DVec3 translation = randomVec3(rng, 100.0);
        const DVec3 full{randomRange(rng, 0.5, 4.0), randomRange(rng, 0.5, 4.0), randomRange(rng, 0.5, 4.0)};
        for (u32 zeroMask = 1; zeroMask < 8; ++zeroMask) {
            const DVec3 scale{(zeroMask & 1u) != 0 ? 0.0 : full.x, (zeroMask & 2u) != 0 ? 0.0 : full.y,
                              (zeroMask & 4u) != 0 ? 0.0 : full.z};
            const DMat3x4 matrix = DMat3x4::fromTRS(translation, rotation, scale);
            const DDecomposition result = decompose(matrix);
            CHECK(isFinite(result.transform));
            CHECK(isNormalized(result.transform.rotation));
            CHECK(!result.mirrored);
            CHECK(1.0e-12 >= maxAbsDifference(result.transform.toMat3x4(), matrix));
            const Decomposition single = decompose(Mat3x4(matrix));
            CHECK(isFinite(single.transform) && isNormalized(single.transform.rotation));
            CHECK(2.0e-5 >= maxAbsDifference(single.transform.toMat3x4(), Mat3x4(matrix)));
        }
    }
    // The zero matrix.
    const Decomposition nothing = decompose(Mat3x4::fromScale(Vec3::zero()));
    CHECK(nothing.transform.rotation == Quat::identity() && nothing.transform.scale == Vec3::zero());
}

/// The mirror of a matrix does not depend on its magnitude, within the range decompose() announces:
/// the square root of the range of the type.
template <Real T> void checkMirrorAtEveryScale(u64 seed, f64 decades) {
    cysokl::Pcg32 rng(seed);
    int wrong = 0;
    int mirrors = 0;
    for (int i = 0; i < 20000 / kWorkDivisor; ++i) {
        const f64 magnitude = std::pow(10.0, randomRange(rng, -decades, decades));
        const DVec3 shape{randomRange(rng, 0.5, 4.0), randomRange(rng, 0.5, 4.0), randomRange(rng, 0.5, 4.0)};
        const u32 signs = rng.nextU32();
        const DVec3 scale = shape * magnitude * DVec3{(signs & 1u) != 0 ? 1.0 : -1.0, (signs & 2u) != 0 ? 1.0 : -1.0,
                                                      (signs & 4u) != 0 ? 1.0 : -1.0};
        const bool mirrored = ((signs ^ (signs >> 1) ^ (signs >> 2)) & 1u) == 0;
        const TMat3<T> matrix = TMat3<T>::fromQuat(TQuat<T>(randomRotation(rng))) * TMat3<T>::fromScale(TVec3<T>(scale));
        const TDecomposition<T> result = decompose(matrix);
        wrong += result.mirrored != mirrored ? 1 : 0;
        mirrors += mirrored ? 1 : 0;
        CHECK(isNormalized(result.transform.rotation));
        CHECK(1.0e-5 * magnitude >= maxAbsDifference(TMat3x4<T>::fromMat3(result.transform.toMat3x4().linear(), {}),
                                                     TMat3x4<T>::fromMat3(matrix, {})));
    }
    std::printf("       mirrors from 1e-%g to 1e%g (%s): %d wrong of %d\n", decades, decades,
                sizeof(T) == 4 ? "f32" : "f64", wrong, mirrors);
    CHECK_EQ(wrong, 0);
}

CYSKALYR_TEST(DecompositionFindsTheMirrorAtEveryScale) {
    checkMirrorAtEveryScale<f32>(0x4240ull, 17.5);
    checkMirrorAtEveryScale<f64>(0x4241ull, 150.0);
    static_assert(decompose(Mat3::fromScale(Vec3{1.0e-16f, -1.0e-16f, 1.0e-16f})).mirrored);
}

CYSKALYR_TEST(DecompositionReportsShear) {
    cysokl::Pcg32 rng(714);
    int sheared = 0;
    for (int i = 0; i < 2000; ++i) {
        // A rotated child under a non-uniformly scaled parent: the product has shear.
        const DVec3 parentScale{randomRange(rng, 0.2, 5.0), randomRange(rng, 0.2, 5.0), randomRange(rng, 0.2, 5.0)};
        const DQuat childRotation = randomRotation(rng);
        const DQuat parentRotation = randomRotation(rng);
        const DMat3x4 matrix = DMat3x4::fromTRS(DVec3::zero(), parentRotation, parentScale) *
                               DMat3x4::fromTRS({1.0, 2.0, 3.0}, childRotation, DVec3::one());
        const DDecomposition result = decompose(matrix);
        CHECK(isFinite(result.transform) && isNormalized(result.transform.rotation));
        CHECK(result.shear >= 0.0 && 1.0 >= result.shear);
        // The X axis of the matrix keeps its direction, and the translation is untouched.
        const DVec3 axis = normalize(matrix.column(0));
        CHECK(1.0e-12 >= distance(forwardVector(result.transform.rotation), axis));
        CHECK(result.transform.translation == matrix.translation());
        const cysokl::Result<DTransform> strict = tryDecompose(matrix, 1.0e-3);
        if (result.shear > 1.0e-3) {
            ++sheared;
            CHECK(!strict.ok() && strict.code() == toErrorCode(MathError::DegenerateInput));
        } else {
            CHECK(strict.ok());
        }
    }
    CHECK(sheared > 1500);

    Mat3x4 broken = Mat3x4::identity();
    broken.r1.y = Constants<f32>::infinity;
    CHECK(tryDecompose(broken).code() == toErrorCode(MathError::NonFiniteInput));
    Mat4 projective = Mat4::identity();
    projective.c0.w = 1.0f;
    CHECK(tryDecompose(projective).code() == toErrorCode(MathError::DegenerateInput));
    CHECK(tryDecompose(Mat4::fromTRS({1.0f, 2.0f, 3.0f}, Quat::identity(), {2.0f, 2.0f, 2.0f})).ok());
}

// ---------------------------------------------------------------------------------------------------
// Segment against triangle / box
// ---------------------------------------------------------------------------------------------------
/// Minimum over the segment of the distance from its points to `shape` (a convex function of the
/// parameter): ternary search.
template <typename Shape> [[nodiscard]] f64 referenceSegmentDistance(const DSegment& segment, const Shape& shape) {
    f64 low = 0.0;
    f64 high = 1.0;
    for (int i = 0; i < 90; ++i) {
        const f64 first = low + (high - low) / 3.0;
        const f64 second = high - (high - low) / 3.0;
        if (distanceSquared(shape, segment.pointAt(first)) > distanceSquared(shape, segment.pointAt(second))) {
            low = first;
        } else {
            high = second;
        }
    }
    return std::sqrt(distanceSquared(shape, segment.pointAt((low + high) * 0.5)));
}

[[nodiscard]] Triangle narrowed(const DTriangle& shape) {
    return Triangle(shape);
}
[[nodiscard]] Aabb narrowed(const DAabb& shape) {
    return Aabb(shape);
}

template <typename Shape, typename MakeShape>
void checkSegmentDistance(const char* label, u64 seed, MakeShape&& makeShape) {
    cysokl::Pcg32 rng(seed);
    f64 worst = 0.0;
    f64 worstOnShapes = 0.0;
    f64 worstSingle = 0.0;
    int crossing = 0;
    int apart = 0;
    const int count = 40000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const Shape shape = makeShape(rng);
        const DVec3 start = randomVec3(rng, 60.0);
        const DVec3 end = randomVec3(rng, 60.0);
        const DSegment segment{start, end};
        const f64 reference = referenceSegmentDistance(segment, shape);

        const DPointPair pair = closestPoints(segment, shape);
        const f64 found = std::sqrt(pair.distanceSquared());
        worst = (max)(worst, std::fabs(found - reference));
        CHECK(std::sqrt(distanceSquared(segment, shape)) == found);
        // The two points are on their shapes.
        worstOnShapes = (max)(worstOnShapes, std::sqrt(distanceSquared(segment, pair.onFirst)));
        worstOnShapes = (max)(worstOnShapes, std::sqrt(distanceSquared(shape, pair.onSecond)));
        (reference > 1.0e-9 ? apart : crossing) += 1;

        using SingleShape = decltype(narrowed(shape));
        const SingleShape singleShape = narrowed(shape);
        const f32 single = cyskalyr::sqrt(distanceSquared(Segment(segment), singleShape));
        worstSingle = (max)(worstSingle, std::fabs(static_cast<f64>(single) - reference));
    }
    std::printf("       segment / %s: %d crossing, %d apart; distance error %.3g (f64), %.3g (f32); points off their "
                "shapes by %.3g\n",
                label, crossing, apart, worst, worstSingle, worstOnShapes);
    CHECK(1.0e-8 >= worst);
    CHECK(1.0e-9 >= worstOnShapes);
    CHECK(2.0e-3 >= worstSingle);
    CHECK(crossing > count / 100 && apart > count / 4);
}

CYSKALYR_TEST(SegmentDistancesMatchAMinimisation) {
    checkSegmentDistance<DTriangle>("triangle", 721, [](cysokl::Pcg32& rng) {
        const DVec3 center = randomVec3(rng, 20.0);
        return randomTriangle(rng, center);
    });
    checkSegmentDistance<DAabb>("box", 722, [](cysokl::Pcg32& rng) {
        const DVec3 center = randomVec3(rng, 20.0);
        return randomBox(rng, center);
    });
}

CYSKALYR_TEST(SegmentDistanceSpecialCases) {
    const Triangle triangle{{0.0f, 0.0f, 0.0f}, {4.0f, 0.0f, 0.0f}, {0.0f, 4.0f, 0.0f}};
    // Through the face: the crossing point, twice.
    const PointPair through = closestPoints(Segment{{1.0f, 1.0f, -2.0f}, {1.0f, 1.0f, 2.0f}}, triangle);
    CHECK((through.onFirst == Vec3{1.0f, 1.0f, 0.0f}) && through.onSecond == through.onFirst);
    // Parallel above the face: distance 3, whichever point of the segment is reported.
    CHECK_EQ(distanceSquared(Segment{{0.5f, 0.5f, 3.0f}, {1.5f, 0.5f, 3.0f}}, triangle), 9.0f);
    // In the plane of the triangle, across it: distance 0 (through an edge).
    CHECK_EQ(distanceSquared(Segment{{-1.0f, 1.0f, 0.0f}, {5.0f, 1.0f, 0.0f}}, triangle), 0.0f);
    // A segment reduced to a point, and a degenerate triangle (a segment).
    CHECK_EQ(distanceSquared(Segment{{1.0f, 1.0f, 5.0f}, {1.0f, 1.0f, 5.0f}}, triangle), 25.0f);
    const Triangle flat{{0.0f, 0.0f, 0.0f}, {2.0f, 0.0f, 0.0f}, {4.0f, 0.0f, 0.0f}};
    CHECK_EQ(distanceSquared(Segment{{1.0f, 3.0f, 0.0f}, {3.0f, 3.0f, 0.0f}}, flat), 9.0f);

    const Aabb box{{0.0f, 0.0f, 0.0f}, {2.0f, 2.0f, 2.0f}};
    CHECK_EQ(distanceSquared(Segment{{-3.0f, 1.0f, 1.0f}, {5.0f, 1.0f, 1.0f}}, box), 0.0f);      // through
    CHECK_EQ(distanceSquared(Segment{{0.5f, 0.5f, 0.5f}, {1.0f, 1.0f, 1.0f}}, box), 0.0f);       // inside
    CHECK_EQ(distanceSquared(Segment{{-1.0f, 5.0f, 1.0f}, {3.0f, 5.0f, 1.0f}}, box), 9.0f);      // above a face
    CHECK_EQ(distanceSquared(Segment{{3.0f, 5.0f, -1.0f}, {5.0f, 3.0f, -1.0f}}, box), 9.0f);     // nearest to a corner
    CHECK(overlaps(Capsule{{-1.0f, 5.0f, 1.0f}, {3.0f, 5.0f, 1.0f}, 3.0f}, box));
    CHECK(!overlaps(box, Capsule{{-1.0f, 5.0f, 1.0f}, {3.0f, 5.0f, 1.0f}, 2.9f}));
    CHECK(overlaps(Sphere{{1.0f, 1.0f, 2.0f}, 2.0f}, triangle) && !overlaps(triangle, Sphere{{1.0f, 1.0f, 2.1f}, 2.0f}));
}

// ---------------------------------------------------------------------------------------------------
// Sweeps: reference by root finding on the gap between the shapes
// ---------------------------------------------------------------------------------------------------
// Distance between the "cores" of two shapes (centre of a sphere, axis of a capsule, the box, the
// triangle or the plane themselves), from the static queries only.
[[nodiscard]] f64 coreDistance(const DVec3& point, const DPlane& obstacle) {
    return std::fabs(signedDistance(obstacle, point));
}
[[nodiscard]] f64 coreDistance(const DVec3& point, const DSphere& obstacle) {
    return distance(point, obstacle.center);
}
[[nodiscard]] f64 coreDistance(const DVec3& point, const DCapsule& obstacle) {
    return std::sqrt(distanceSquared(obstacle.axis(), point));
}
[[nodiscard]] f64 coreDistance(const DVec3& point, const DAabb& obstacle) {
    return std::sqrt(distanceSquared(obstacle, point));
}
[[nodiscard]] f64 coreDistance(const DVec3& point, const DTriangle& obstacle) {
    return std::sqrt(distanceSquared(obstacle, point));
}
[[nodiscard]] f64 coreDistance(const DSegment& axis, const DPlane& obstacle) {
    const f64 first = signedDistance(obstacle, axis.a);
    const f64 second = signedDistance(obstacle, axis.b);
    return first * second > 0.0 ? (min)(std::fabs(first), std::fabs(second)) : 0.0;
}
[[nodiscard]] f64 coreDistance(const DSegment& axis, const DSphere& obstacle) {
    return std::sqrt(distanceSquared(axis, obstacle.center));
}
[[nodiscard]] f64 coreDistance(const DSegment& axis, const DCapsule& obstacle) {
    return std::sqrt(distanceSquared(axis, obstacle.axis()));
}
[[nodiscard]] f64 coreDistance(const DSegment& axis, const DAabb& obstacle) {
    return std::sqrt(distanceSquared(axis, obstacle));
}
[[nodiscard]] f64 coreDistance(const DSegment& axis, const DTriangle& obstacle) {
    return std::sqrt(distanceSquared(axis, obstacle));
}
[[nodiscard]] f64 pointDistance(const DVec3& core, const DVec3& point) {
    return distance(core, point);
}
[[nodiscard]] f64 pointDistance(const DSegment& core, const DVec3& point) {
    return std::sqrt(distanceSquared(core, point));
}

[[nodiscard]] f64 radiusOf(const DPlane&) {
    return 0.0;
}
[[nodiscard]] f64 radiusOf(const DAabb&) {
    return 0.0;
}
[[nodiscard]] f64 radiusOf(const DTriangle&) {
    return 0.0;
}
[[nodiscard]] f64 radiusOf(const DSphere& shape) {
    return shape.radius;
}
[[nodiscard]] f64 radiusOf(const DCapsule& shape) {
    return shape.radius;
}
[[nodiscard]] DVec3 coreAt(const DSphere& moving, const DVec3& shift) {
    return moving.center + shift;
}
[[nodiscard]] DSegment coreAt(const DCapsule& moving, const DVec3& shift) {
    return {moving.a + shift, moving.b + shift};
}

struct Reference {
    bool hit = false;
    f64 time = 0.0;
    /// How far the case is from changing its answer: the gap at the start, the smallest gap of a
    /// miss, or the deepest overlap reached by a hit.
    f64 margin = 0.0;
};

/// First zero in [0, 1] of the convex function `gap` (negative = overlapping).
template <typename Gap> [[nodiscard]] Reference referenceSweep(const Gap& gap) {
    const f64 start = gap(0.0);
    if (0.0 >= start) {
        return {true, 0.0, -start};
    }
    f64 low = 0.0;
    f64 high = 1.0;
    for (int i = 0; i < 70; ++i) {
        const f64 first = low + (high - low) / 3.0;
        const f64 second = high - (high - low) / 3.0;
        if (gap(first) > gap(second)) {
            low = first;
        } else {
            high = second;
        }
    }
    const f64 lowest = (low + high) * 0.5;
    const f64 smallest = gap(lowest);
    if (smallest > 0.0) {
        return {false, 0.0, smallest};
    }
    f64 outside = 0.0;
    f64 inside = lowest;
    for (int i = 0; i < 60; ++i) {
        const f64 middle = (outside + inside) * 0.5;
        (gap(middle) > 0.0 ? outside : inside) = middle;
    }
    return {true, inside, (min)(start, -smallest)};
}

/// What a sweep must answer. As referenceSweep, except for shapes in contact from the start: they
/// hit only when the motion makes the gap smaller (which it then does from the first instant, the
/// gap being convex), or when nothing moves. `radii` is the sum of the radii: the gap is flat at
/// -radii while the cores intersect, and the sweep then reports a hit whatever the motion.
template <typename Gap> [[nodiscard]] Reference referenceMotion(const Gap& gap, f64 radii, bool still) {
    const f64 start = gap(0.0);
    if (start > 0.0 || still) {
        return referenceSweep(gap);
    }
    if (radii > 0.0 && -radii >= start) {
        return {true, 0.0, radii};
    }
    constexpr f64 kStep = 1.0e-5;
    const f64 slope = (gap(kStep) - start) / kStep;
    f64 margin = slope == 0.0 ? -start : (min)(-start, std::fabs(slope));
    if (radii > 0.0) {
        margin = (min)(margin, start + radii); // the distance between the cores
    }
    return {0.0 > slope, 0.0, margin};
}

template <typename Moving, typename Obstacle> struct SweepCase {
    Moving moving;
    DVec3 displacement;
    Obstacle obstacle;
};

/// Cases aimed roughly at the obstacle, so that hits and misses are both frequent.
template <typename Moving, typename Obstacle, typename MakeMoving, typename MakeObstacle>
[[nodiscard]] std::vector<SweepCase<Moving, Obstacle>> makeSweepCases(u64 seed, int count, MakeMoving&& makeMoving,
                                                                     MakeObstacle&& makeObstacle) {
    cysokl::Pcg32 rng(seed);
    std::vector<SweepCase<Moving, Obstacle>> cases;
    cases.reserve(static_cast<usize>(count));
    for (int i = 0; i < count; ++i) {
        const DVec3 from = randomVec3(rng, 70.0);
        const DVec3 target = randomVec3(rng, 30.0);
        const Moving moving = makeMoving(rng, from);
        const Obstacle obstacle = makeObstacle(rng, target);
        const f64 reach = randomRange(rng, 0.2, 1.6);
        const DVec3 scatter = randomVec3(rng, 25.0);
        // One case in thirty-two does not move at all.
        const bool still = rng.rangeInt(0, 31) == 0;
        cases.push_back({moving, still ? DVec3::zero() : (target - from) * reach + scatter, obstacle});
    }
    return cases;
}

struct SweepTolerances {
    f64 margin; ///< cases closer than this to changing their answer are not compared
    f64 time;
    f64 length;
};

// The same shape in the precision T. (Plain overloads: a template template parameter constrained
// by a concept crashes the Clang 18 of the Android NDK.)
template <Real T> [[nodiscard]] TSphere<T> inPrecision(const DSphere& shape) {
    return TSphere<T>(shape);
}
template <Real T> [[nodiscard]] TCapsule<T> inPrecision(const DCapsule& shape) {
    return TCapsule<T>(shape);
}
template <Real T> [[nodiscard]] TPlane<T> inPrecision(const DPlane& shape) {
    return TPlane<T>(shape);
}
template <Real T> [[nodiscard]] TAabb<T> inPrecision(const DAabb& shape) {
    return TAabb<T>(shape);
}
template <Real T> [[nodiscard]] TTriangle<T> inPrecision(const DTriangle& shape) {
    return TTriangle<T>(shape);
}

template <Real T, typename Moving, typename Obstacle>
void checkSweeps(const char* label, const std::vector<SweepCase<Moving, Obstacle>>& cases,
                 const SweepTolerances& tolerance) {
    int hits = 0;
    int misses = 0;
    int borderline = 0;
    int disagreements = 0;
    int pressed = 0; // in contact at the start, and moving into the obstacle
    int leaving = 0; // in contact at the start, and moving away or along the surface
    f64 worstTime = 0.0;
    f64 worstContact = 0.0;
    f64 worstNormal = 0.0;
    for (const auto& c : cases) {
        const f64 radii = radiusOf(c.moving) + radiusOf(c.obstacle);
        const auto gap = [&](f64 time) {
            return coreDistance(coreAt(c.moving, c.displacement * time), c.obstacle) - radii;
        };
        const Reference reference = referenceMotion(gap, radii, c.displacement == DVec3::zero());
        const TSweepHit<T> hit =
            sweep(inPrecision<T>(c.moving), TVec3<T>(c.displacement), inPrecision<T>(c.obstacle));
        if (tolerance.margin > reference.margin) {
            ++borderline;
            continue;
        }
        if (hit.hit != reference.hit) {
            if (disagreements++ == 0) {
                std::printf("       %s: first disagreement: sweep %d at %.9g, reference %d at %.9g (margin %.3g)\n", label,
                            hit.hit ? 1 : 0, static_cast<f64>(hit.time), reference.hit ? 1 : 0, reference.time,
                            reference.margin);
            }
            continue;
        }
        const f64 start = gap(0.0);
        if (!hit.hit) {
            ++misses;
            leaving += 0.0 >= start ? 1 : 0;
            CHECK(!hit.startedInContact && hit.depth == T(0));
            continue;
        }
        ++hits;
        const f64 time = static_cast<f64>(hit.time);
        worstTime = (max)(worstTime, std::fabs(time - reference.time));
        CHECK(hit.startedInContact == (0.0 >= start));
        worstContact = (max)(worstContact, std::fabs(static_cast<f64>(hit.depth) - (max)(-start, 0.0)));
        if (0.0 >= start) {
            ++pressed;
        } else {
            // At the reported time: the contact point is on the obstacle's surface and on the moving
            // shape's surface, and the normal leads from it to the moving shape's core.
            const DVec3 point(hit.point);
            const DVec3 normal(hit.normal);
            const auto core = coreAt(c.moving, c.displacement * time);
            worstContact = (max)(worstContact, std::fabs(coreDistance(point, c.obstacle) - radiusOf(c.obstacle)));
            worstContact = (max)(worstContact, std::fabs(pointDistance(core, point) - radiusOf(c.moving)));
            worstNormal = (max)(worstNormal, std::fabs(length(normal) - 1.0));
            worstNormal = (max)(worstNormal, pointDistance(core, point + normal * radiusOf(c.moving)) /
                                                 (max)(radiusOf(c.moving), 1.0));
            // A first contact is never reached while moving away from the obstacle.
            CHECK(tolerance.length * length(c.displacement) >= dot(normal, c.displacement));
        }
    }
    std::printf("       %-20s %s: %d hits (%d at the start), %d misses (%d leave a contact), %d borderline; time %.3g, "
                "contact %.3g, normal %.3g\n",
                label, sizeof(T) == 8 ? "f64" : "f32", hits, pressed, misses, leaving, borderline, worstTime, worstContact,
                worstNormal);
    CHECK(kWorkDivisor > 1 || (pressed > 0 && leaving > 0)); // too few cases in the reduced builds
    CHECK_EQ(disagreements, 0);
    CHECK(tolerance.time >= worstTime);
    CHECK(tolerance.length >= worstContact);
    CHECK(tolerance.length >= worstNormal);
    const int total = static_cast<int>(cases.size());
    CHECK(hits > total / 16 && misses > total / 8);
    CHECK(total / 4 > borderline);
}

constexpr SweepTolerances kDoubleTolerance{1.0e-3, 1.0e-9, 1.0e-9};
constexpr SweepTolerances kSingleTolerance{0.1, 2.0e-4, 1.0e-2};

template <typename Moving, typename Obstacle, typename MakeMoving, typename MakeObstacle>
void checkSweepPair(const char* label, u64 seed, int count, MakeMoving&& makeMoving, MakeObstacle&& makeObstacle) {
    const auto cases = makeSweepCases<Moving, Obstacle>(seed, count / kWorkDivisor, makeMoving, makeObstacle);
    checkSweeps<f64, Moving, Obstacle>(label, cases, kDoubleTolerance);
    checkSweeps<f32, Moving, Obstacle>(label, cases, kSingleTolerance);
}

CYSKALYR_TEST(SphereSweepsMatchTheGapFunction) {
    checkSweepPair<DSphere, DPlane>("sphere / plane", 731, 24000, randomSphere, randomPlane);
    checkSweepPair<DSphere, DSphere>("sphere / sphere", 732, 24000, randomSphere, randomSphere);
    checkSweepPair<DSphere, DCapsule>("sphere / capsule", 733, 24000, randomSphere, randomCapsule);
    checkSweepPair<DSphere, DAabb>("sphere / box", 734, 24000, randomSphere, randomBox);
    checkSweepPair<DSphere, DTriangle>("sphere / triangle", 735, 24000, randomSphere, randomTriangle);
}

CYSKALYR_TEST(CapsuleSweepsMatchTheGapFunction) {
    checkSweepPair<DCapsule, DPlane>("capsule / plane", 741, 24000, randomCapsule, randomPlane);
    checkSweepPair<DCapsule, DSphere>("capsule / sphere", 742, 24000, randomCapsule, randomSphere);
    checkSweepPair<DCapsule, DCapsule>("capsule / capsule", 743, 24000, randomCapsule, randomCapsule);
    checkSweepPair<DCapsule, DAabb>("capsule / box", 744, 12000, randomCapsule, randomBox);
    checkSweepPair<DCapsule, DTriangle>("capsule / triangle", 745, 16000, randomCapsule, randomTriangle);
}

CYSKALYR_TEST(BoxSweepMatchesTheGapFunction) {
    cysokl::Pcg32 rng(751);
    int hits = 0;
    int misses = 0;
    int borderline = 0;
    int pressed = 0;
    int leaving = 0;
    f64 worstTime = 0.0;
    const int count = 24000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const DVec3 from = randomVec3(rng, 70.0);
        const DVec3 target = randomVec3(rng, 30.0);
        const DAabb moving = randomBox(rng, from);
        const DAabb obstacle = randomBox(rng, target);
        const f64 reach = randomRange(rng, 0.2, 1.6);
        const DVec3 scatter = randomVec3(rng, 25.0);
        // One case in eight moves along a single axis.
        const usize axis = static_cast<usize>(rng.rangeInt(0, 23));
        DVec3 displacement = (target - from) * reach + scatter;
        if (3 > axis) {
            const f64 kept = displacement[axis];
            displacement = DVec3::zero();
            displacement[axis] = kept;
        }
        // Signed distance between two boxes: the gaps along the three axes combined when they are
        // apart, minus the depth of the shallowest overlap when they intersect.
        const auto gap = [&](f64 time) {
            const DAabb moved = translated(moving, displacement * time);
            f64 squared = 0.0;
            f64 deepest = -Constants<f64>::infinity;
            for (usize k = 0; k < 3; ++k) {
                const f64 apart = (max)(obstacle.lower[k] - moved.upper[k], moved.lower[k] - obstacle.upper[k]);
                deepest = (max)(deepest, apart);
                squared += apart > 0.0 ? apart * apart : 0.0;
            }
            return squared > 0.0 ? std::sqrt(squared) : deepest;
        };
        const Reference reference = referenceMotion(gap, 0.0, false);
        const DSweepHit hit = sweep(moving, displacement, obstacle);
        const SweepHit single = sweep(Aabb(moving), Vec3(displacement), Aabb(obstacle));
        if (0.05 > reference.margin) {
            ++borderline;
            continue;
        }
        CHECK(hit.hit == reference.hit);
        CHECK(single.hit == reference.hit);
        const f64 start = gap(0.0);
        if (!hit.hit || !reference.hit) {
            ++misses;
            leaving += 0.0 >= start ? 1 : 0;
            continue;
        }
        ++hits;
        worstTime = (max)(worstTime, std::fabs(hit.time - reference.time));
        CHECK(2.0e-3 >= std::fabs(static_cast<f64>(single.time) - reference.time));
        // The normal is an axis, against the motion.
        CHECK(lengthSquared(hit.normal) == 1.0 && 0.0 > dot(hit.normal, displacement));
        CHECK(hit.startedInContact == (0.0 >= start) && single.startedInContact == hit.startedInContact);
        if (0.0 >= start) {
            // Pushed out along the normal by the depth, the boxes only touch.
            ++pressed;
            CHECK(1.0e-9 >= std::fabs(hit.depth + start));
            CHECK(1.0e-4 >= std::fabs(static_cast<f64>(single.depth) + start) && DVec3(single.normal) == hit.normal);
            const DAabb out = translated(moving, hit.normal * hit.depth);
            CHECK(1.0e-18 >= distanceSquared(out, obstacle) && !overlapsInterior(inflated(out, -1.0e-9), obstacle));
        } else {
            // The contact point is on the obstacle and on the moving box at that time.
            CHECK(1.0e-9 >= std::sqrt(distanceSquared(obstacle, hit.point)));
            CHECK(1.0e-6 >= std::sqrt(distanceSquared(translated(moving, displacement * hit.time), hit.point)));
        }
    }
    std::printf("       box / box: %d hits (%d at the start), %d misses (%d leave a contact), %d borderline; time error %.3g\n",
                hits, pressed, misses, leaving, borderline, worstTime);
    CHECK(kWorkDivisor > 1 || (pressed > 0 && leaving > 0)); // too few cases in the reduced builds
    CHECK(1.0e-9 >= worstTime);
    CHECK(hits > count / 8 && misses > count / 8);
}

CYSKALYR_TEST(RayAgainstCapsuleMatchesTheGapFunction) {
    cysokl::Pcg32 rng(761);
    int hits = 0;
    int misses = 0;
    f64 worst = 0.0;
    f64 worstSingle = 0.0;
    const f64 range = 400.0; // the reference looks this far along the ray
    const int count = 24000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const DVec3 origin = randomVec3(rng, 70.0);
        const DVec3 target = randomVec3(rng, 30.0);
        const DCapsule capsule = randomCapsule(rng, target);
        const DVec3 scatter = randomVec3(rng, 12.0);
        const DRay ray = DRay::fromTo(origin, target + scatter);
        const Reference reference = referenceSweep([&](f64 time) {
            return std::sqrt(distanceSquared(capsule.axis(), ray.pointAt(time * range))) - capsule.radius;
        });
        const TRayHit<f64> hit = intersect(ray, capsule);
        const RayHit single = intersect(Ray(ray), Capsule(capsule));
        if (0.1 > reference.margin) {
            continue;
        }
        CHECK(hit.hit == reference.hit);
        CHECK(single.hit == reference.hit);
        if (!hit.hit || !reference.hit) {
            ++misses;
            continue;
        }
        ++hits;
        worst = (max)(worst, std::fabs(hit.distance - reference.time * range));
        worstSingle = (max)(worstSingle, std::fabs(static_cast<f64>(single.distance) - reference.time * range));
        CHECK(contains(DCapsule{capsule.a, capsule.b, capsule.radius + 1.0e-6}, ray.pointAt(hit.distance)));
    }
    std::printf("       ray / capsule: %d hits, %d misses; distance error %.3g (f64), %.3g (f32)\n", hits, misses, worst,
                worstSingle);
    CHECK(1.0e-6 >= worst);
    CHECK(5.0e-2 >= worstSingle);
    CHECK(hits > count / 8 && misses > count / 8);
}

// ---------------------------------------------------------------------------------------------------
// Far targets: f32 rays and sweeps that start up to a kilometre away
// ---------------------------------------------------------------------------------------------------
/// What an f32 query answered against what the same (already rounded) inputs give in f64. A path
/// that passes within `kFarMargin` cm of the surface is not compared: there the rounding of the
/// inputs themselves decides.
constexpr f64 kFarMargin = 0.25;
struct FarStats {
    int hits = 0;
    int misses = 0;
    int missedTargets = 0;
    int falseHits = 0;
    f64 worstError = 0.0; ///< of the distance travelled to the contact, in cm, away from grazing paths

    void add(bool hit, bool mustHit, bool mustMiss, bool frontal, f64 error) {
        missedTargets += mustHit && !hit ? 1 : 0;
        falseHits += mustMiss && hit ? 1 : 0;
        hits += mustHit && hit ? 1 : 0;
        misses += mustMiss && !hit ? 1 : 0;
        if (mustHit && hit && frontal) {
            worstError = (max)(worstError, std::fabs(error));
        }
    }
    void check(const char* label, f64 range) const {
        CHECK_EQ(missedTargets, 0);
        CHECK_EQ(falseHits, 0);
        CHECK(2.0e-6 * range >= worstError);
        CHECK(hits > 100 / kWorkDivisor && misses > 100 / kWorkDivisor);
        if (range == 1.0e5) {
            std::printf("       %-20s from 1 km: %d hits, %d misses, %d targets missed, %d false hits; error %.3g cm\n",
                        label, hits, misses, missedTargets, falseHits, worstError);
        }
    }
};

constexpr f64 kFarRanges[] = {5.0e3, 1.0e4, 5.0e4, 1.0e5}; // 50 m, 100 m, 500 m, 1 km

/// A path of length about `range` toward a point within `scatter` of `target`.
struct FarPath {
    DVec3 origin;
    DVec3 direction;
};
FarPath randomFarPath(cysokl::Pcg32& rng, const DVec3& target, f64 range, f64 scatter) {
    const DVec3 back = randomUnit(rng);
    const DVec3 aside = randomUnit(rng);
    const f64 offset = randomRange(rng, 0.0, scatter);
    const DVec3 origin = target + back * range;
    return {origin, normalize(target + aside * offset - origin)};
}

/// `makeTarget(radius)` is a shape around the origin; its core does not depend on the radius.
template <typename Target, typename MakeTarget>
void checkFarRays(const char* label, u64 seed, f64 radius, MakeTarget&& makeTarget) {
    cysokl::Pcg32 rng(seed);
    for (const f64 range : kFarRanges) {
        FarStats stats;
        for (int i = 0; i < 20000 / kWorkDivisor; ++i) {
            const auto target = inPrecision<f32>(Target(makeTarget(rng, radius)));
            const FarPath path = randomFarPath(rng, DVec3::zero(), range, 3.0 * radius);
            const Ray ray(Vec3(path.origin), Vec3(path.direction));
            const auto answer = intersect(ray, target);
            f64 travelled = 0.0;
            if constexpr (requires { answer.entry; }) {
                travelled = static_cast<f64>(answer.entry);
            } else {
                travelled = static_cast<f64>(answer.distance);
            }
            // The reference: how near the line passes to the core, from the static distance.
            const Target exact(target);
            const DVec3 origin(ray.origin);
            const DVec3 direction(ray.direction);
            const DSegment line{origin, origin + direction * (2.0 * range)};
            const f64 nearest = coreDistance(line, exact);
            const bool frontal = 0.5 * radius > nearest;
            f64 error = 0.0;
            if (answer.hit && frontal) {
                // On the surface at the reported distance.
                error = coreDistance(origin + direction * travelled, exact) - radiusOf(exact);
            }
            stats.add(answer.hit, radiusOf(exact) - kFarMargin > nearest, nearest > radiusOf(exact) + kFarMargin, frontal,
                      error);
        }
        stats.check(label, range);
    }
}

/// The f64 sweeps are the reference (compared with the gap function above): a path must hit when
/// it hits the shape shrunk by the margin, and must miss when it misses the shape grown by it.
template <typename Moving, typename Obstacle, typename MakeMoving, typename MakeObstacle>
void checkFarSweeps(const char* label, u64 seed, MakeMoving&& makeMoving, MakeObstacle&& makeObstacle) {
    cysokl::Pcg32 rng(seed);
    for (const f64 range : kFarRanges) {
        FarStats stats;
        for (int i = 0; i < 6000 / kWorkDivisor; ++i) {
            const auto obstacle = inPrecision<f32>(Obstacle(makeObstacle(rng, DVec3::zero())));
            const FarPath path = randomFarPath(rng, DVec3::zero(), range, 45.0);
            const auto moving = inPrecision<f32>(Moving(makeMoving(rng, path.origin)));
            const Vec3 displacement(path.direction * (range * 1.1));
            const SweepHit answer = sweep(moving, displacement, obstacle);

            const Moving exact(moving);
            Moving shrunk = exact;
            Moving grown = exact;
            shrunk.radius -= kFarMargin;
            grown.radius += kFarMargin;
            const DSweepHit reference = sweep(exact, DVec3(displacement), Obstacle(obstacle));
            const bool mustHit = sweep(shrunk, DVec3(displacement), Obstacle(obstacle)).hit;
            const bool mustMiss = !sweep(grown, DVec3(displacement), Obstacle(obstacle)).hit;
            const f64 travel = length(DVec3(displacement));
            const bool frontal = reference.hit && dot(reference.normal, DVec3(displacement)) / -travel > 0.7;
            stats.add(answer.hit, mustHit, mustMiss, frontal, (static_cast<f64>(answer.time) - reference.time) * travel);
        }
        stats.check(label, range);
    }
}

CYSKALYR_TEST(FarRaysHitWhatTheyAimAt) {
    checkFarRays<DSphere>("ray / sphere 5 cm", 781, 5.0, [](cysokl::Pcg32&, f64 r) { return DSphere{DVec3::zero(), r}; });
    checkFarRays<DSphere>("ray / sphere 10 cm", 782, 10.0, [](cysokl::Pcg32&, f64 r) { return DSphere{DVec3::zero(), r}; });
    checkFarRays<DCapsule>("ray / capsule 15 cm", 783, 15.0, [](cysokl::Pcg32& rng, f64 r) {
        const DVec3 half = randomUnit(rng) * 75.0;
        return DCapsule{-half, half, r};
    });
}

CYSKALYR_TEST(FarSweepsHitWhatTheyAimAt) {
    const auto ball = [](cysokl::Pcg32&, const DVec3& center) { return DSphere{center, 5.0}; };
    const auto body = [](cysokl::Pcg32& rng, const DVec3& center) {
        const DVec3 half = randomUnit(rng) * 10.0;
        return DCapsule{center - half, center + half, 5.0};
    };
    checkFarSweeps<DSphere, DSphere>("sphere / sphere", 791, ball, ball);
    checkFarSweeps<DSphere, DCapsule>("sphere / capsule", 792, ball, body);
    checkFarSweeps<DSphere, DAabb>("sphere / box", 793, ball, randomBox);
    checkFarSweeps<DSphere, DTriangle>("sphere / triangle", 794, ball, randomTriangle);
    checkFarSweeps<DCapsule, DSphere>("capsule / sphere", 795, body, ball);
    checkFarSweeps<DCapsule, DCapsule>("capsule / capsule", 796, body, body);
    checkFarSweeps<DCapsule, DAabb>("capsule / box", 797, body, randomBox);
    checkFarSweeps<DCapsule, DTriangle>("capsule / triangle", 798, body, randomTriangle);
}

// ---------------------------------------------------------------------------------------------------
// Shapes that touch at the start: a character on the ground
// ---------------------------------------------------------------------------------------------------
// Resting exactly on a floor: free to walk and to rise, stopped by gravity.
constexpr Capsule kStanding{{0.0f, 0.0f, 34.0f}, {0.0f, 0.0f, 146.0f}, 34.0f};
constexpr Aabb kCrate{{-30.0f, -30.0f, 0.0f}, {30.0f, 30.0f, 180.0f}};
constexpr Aabb kGround{{-1000.0f, -1000.0f, -10.0f}, {1000.0f, 1000.0f, 0.0f}};
constexpr Plane kGroundPlane{{0.0f, 0.0f, 1.0f}, 0.0f};
static_assert(!sweep(kStanding, Vec3{100.0f, 0.0f, 0.0f}, kGround).hit && !sweep(kStanding, Vec3{0.0f, 0.0f, 100.0f}, kGround).hit);
static_assert(!sweep(kStanding, Vec3{100.0f, 0.0f, 0.0f}, kGroundPlane).hit &&
              !sweep(kStanding, Vec3{0.0f, 0.0f, 100.0f}, kGroundPlane).hit);
static_assert(!sweep(kCrate, Vec3{100.0f, 0.0f, 0.0f}, kGround).hit && !sweep(kCrate, Vec3{0.0f, 0.0f, 100.0f}, kGround).hit);
constexpr SweepHit kPressed = sweep(kCrate, Vec3{5.0f, 0.0f, -0.25f}, kGround);
static_assert(kPressed.hit && kPressed.time == 0.0f && kPressed.normal == Vec3{0.0f, 0.0f, 1.0f} &&
              kPressed.startedInContact && kPressed.depth == 0.0f);
// Sunk by 2: the depth and the way out are those of the nearest face, not the opposite of the motion.
constexpr SweepHit kSunk = sweep(translated(kCrate, Vec3{0.0f, 0.0f, -2.0f}), Vec3{5.0f, 0.0f, -0.25f}, kGround);
static_assert(kSunk.hit && kSunk.normal == Vec3{0.0f, 0.0f, 1.0f} && kSunk.startedInContact && kSunk.depth == 2.0f);
constexpr SweepHit kSunkBall = sweep(Sphere{{0.0f, 0.0f, 8.0f}, 10.0f}, Vec3{0.0f, 0.0f, -1.0f}, kGround);
static_assert(kSunkBall.hit && kSunkBall.normal == Vec3{0.0f, 0.0f, 1.0f} && kSunkBall.depth == 2.0f);
// A contact found on the way is not a contact at the start.
static_assert(!kBoxes.startedInContact && kBoxes.depth == 0.0f && !kFloor.startedInContact);
// Boxes without thickness along an axis (a 2D game) still collide in their plane.
static_assert(sweep(Aabb{{0.0f, 0.0f, 0.0f}, {1.0f, 1.0f, 0.0f}}, Vec3{4.0f, 0.0f, 0.0f},
                    Aabb{{3.0f, 0.0f, 0.0f}, {5.0f, 1.0f, 0.0f}})
                  .time == 0.5f);
constexpr SweepHit kFlat = sweep(Aabb{{0.0f, 0.0f, 0.0f}, {4.0f, 4.0f, 0.0f}}, Vec3{4.0f, 0.0f, 0.0f},
                                 Aabb{{3.0f, 0.0f, 0.0f}, {9.0f, 4.0f, 0.0f}});
static_assert(kFlat.hit && kFlat.startedInContact && kFlat.normal == Vec3{-1.0f, 0.0f, 0.0f} && kFlat.depth == 1.0f);

[[nodiscard]] Sphere movedBy(const Sphere& shape, const Vec3& step) {
    return {shape.center + step, shape.radius};
}
[[nodiscard]] Capsule movedBy(const Capsule& shape, const Vec3& step) {
    return {shape.a + step, shape.b + step, shape.radius};
}
[[nodiscard]] Aabb movedBy(const Aabb& shape, const Vec3& step) {
    return translated(shape, step);
}
[[nodiscard]] Vec3 lowestPoint(const Sphere& shape) {
    return shape.center - Vec3{0.0f, 0.0f, shape.radius};
}
[[nodiscard]] Vec3 lowestPoint(const Capsule& shape) {
    return shape.a - Vec3{0.0f, 0.0f, shape.radius};
}
[[nodiscard]] Vec3 lowestPoint(const Aabb& shape) {
    return shape.lower;
}

/// The recipe of docs/ConsumerHandoff.md: move to the first contact, slide with what is left. The
/// depth takes back what rounding made the body sink.
template <typename Moving, typename Obstacle>
void moveAndSlide(Moving& body, Vec3 move, const std::vector<Obstacle>& obstacles) {
    for (int i = 0; i < 4 && lengthSquared(move) > 1.0e-8f; ++i) {
        SweepHit first;
        for (const Obstacle& obstacle : obstacles) {
            const SweepHit hit = sweep(body, move, obstacle);
            if (hit && (!first || first.time > hit.time)) {
                first = hit;
            }
        }
        const Vec3 step = move * (first ? first.time : 1.0f);
        body = movedBy(body, step + first.normal * first.depth);
        if (!first) {
            return;
        }
        move -= step;
        move -= first.normal * dot(move, first.normal);
    }
}

constexpr int kWalkTicks = kWorkDivisor == 1 ? 600 : 150;

/// Dropped from `lift` above a floor at `height`, then ticks of 5 cm with gravity: the body must cover
/// the whole distance and stay on the floor.
template <typename Moving, typename Obstacle>
void checkWalk(const char* label, const Moving& standing, const std::vector<Obstacle>& floor, f32 height) {
    f64 shortest = Constants<f64>::infinity;
    f64 worstGap = 0.0;
    int stuckTicks = 0;
    const Vec3 directions[] = {{5.0f, 0.0f, 0.0f}, {-3.0f, 4.0f, 0.0f}, {-1.3f, -4.8f, 0.0f}};
    for (const f32 lift : {0.0f, 0.1f, 3.7f}) {
        for (const Vec3& direction : directions) {
            Moving body = movedBy(standing, Vec3{0.0f, 0.0f, height + lift});
            const Vec3 start = lowestPoint(body);
            for (int tick = 0; tick < kWalkTicks; ++tick) {
                const Vec3 before = lowestPoint(body);
                moveAndSlide(body, direction - Vec3{0.0f, 0.0f, 0.3f}, floor);
                const Vec3 moved = lowestPoint(body) - before;
                stuckTicks += 0.5f * length(direction) > dot(moved, direction) / length(direction) ? 1 : 0;
            }
            const Vec3 travel = lowestPoint(body) - start;
            shortest = (min)(shortest, static_cast<f64>(dot(travel, direction)) / static_cast<f64>(length(direction)));
            worstGap = (max)(worstGap, std::fabs(static_cast<f64>(lowestPoint(body).z) - static_cast<f64>(height)));
            // And it can leave the floor.
            for (const Obstacle& obstacle : floor) {
                CHECK(!sweep(body, Vec3{0.0f, 0.0f, 100.0f}, obstacle).hit);
            }
        }
    }
    CHECK_EQ(stuckTicks, 0);
    CHECK(shortest >= 0.999 * 4.97 * kWalkTicks);
    CHECK(1.0e-3 >= worstGap);
    std::printf("       %-26s height %6.1f: at least %.1f cm of %d, %d ticks blocked, off the floor by %.2g cm\n", label,
                static_cast<f64>(height), shortest, 5 * kWalkTicks, stuckTicks, worstGap);
}

CYSKALYR_TEST(RestingShapesWalkAndLeave) {
    const Sphere ball{{0.0f, 0.0f, 34.0f}, 34.0f};
    for (const f32 height : {0.0f, 37.3f, 1234.5f}) {
        const std::vector<Plane> plane{Plane{{0.0f, 0.0f, 1.0f}, -height}};
        const std::vector<Aabb> slab{Aabb{{-9000.0f, -9000.0f, height - 10.0f}, {9000.0f, 9000.0f, height}}};
        const std::vector<Triangle> triangle{
            Triangle{{-10000.0f, -10000.0f, height}, {10000.0f, -10000.0f, height}, {0.0f, 20000.0f, height}}};
        // Floors made of pieces side by side: a seam is not a wall.
        std::vector<Aabb> tiles;
        std::vector<Triangle> mesh;
        for (int column = -11; column < 11; ++column) {
            for (int row = -11; row < 11; ++row) {
                const f32 x = static_cast<f32>(column) * 300.0f;
                const f32 y = static_cast<f32>(row) * 300.0f;
                tiles.push_back(Aabb{{x, y, height - 10.0f}, {x + 300.0f, y + 300.0f, height}});
                mesh.push_back(Triangle{{x, y, height}, {x + 300.0f, y, height}, {x, y + 300.0f, height}});
                mesh.push_back(Triangle{{x + 300.0f, y, height}, {x + 300.0f, y + 300.0f, height}, {x, y + 300.0f, height}});
            }
        }
        checkWalk("sphere on a plane", ball, plane, height);
        checkWalk("sphere on a box", ball, slab, height);
        checkWalk("sphere on a triangle", ball, triangle, height);
        checkWalk("capsule on a plane", kStanding, plane, height);
        checkWalk("capsule on a box", kStanding, slab, height);
        checkWalk("capsule on a triangle", kStanding, triangle, height);
        checkWalk("box on a box", kCrate, slab, height);
        checkWalk("capsule on tiles", kStanding, tiles, height);
        checkWalk("capsule on a mesh", kStanding, mesh, height);
        checkWalk("box on tiles", kCrate, tiles, height);
    }
}

/// Walking along a wall in a corner of the room: the wall and the floor still stop the body.
template <typename Moving> void checkRoom(const Moving& standing) {
    const std::vector<Aabb> room{Aabb{{-5000.0f, -5000.0f, -10.0f}, {5000.0f, 5000.0f, 0.0f}},
                                 Aabb{{200.0f, -5000.0f, 0.0f}, {220.0f, 5000.0f, 300.0f}}};
    Moving body = standing;
    for (int tick = 0; tick < 300; ++tick) {
        moveAndSlide(body, Vec3{3.0f, 4.0f, -0.3f}, room);
        for (const Aabb& piece : room) {
            // Never deeper than rounding.
            const SweepHit now = sweep(body, Vec3::zero(), piece);
            CHECK(!now.hit || (now.startedInContact && 1.0e-3f >= now.depth));
        }
    }
    const Vec3 travel = lowestPoint(body) - lowestPoint(standing);
    CHECK(static_cast<f64>(travel.y) >= 1199.0 && 200.0f > travel.x && travel.x > 160.0f);
    CHECK(1.0e-3f >= abs(travel.z));
}
CYSKALYR_TEST(WallsStillStopAndGuide) {
    checkRoom(kStanding);
    checkRoom(kCrate);
    checkRoom(Sphere{{0.0f, 0.0f, 34.0f}, 34.0f});
}

// ---------------------------------------------------------------------------------------------------
// Flat shapes from far away, and scenes far from the origin
// ---------------------------------------------------------------------------------------------------
[[nodiscard]] DObb randomOrientedBox(cysokl::Pcg32& rng, const DVec3& center) {
    const DQuat rotation = randomRotation(rng);
    const DVec3 extents{randomRange(rng, 1.0, 15.0), randomRange(rng, 1.0, 15.0), randomRange(rng, 1.0, 15.0)};
    return {center, extents, rotation};
}
[[nodiscard]] f64 edgeDistance(const DTriangle& triangle, const DVec3& point) {
    const f64 squared = (min)((min)(distanceSquared(DSegment{triangle.a, triangle.b}, point),
                                    distanceSquared(DSegment{triangle.b, triangle.c}, point)),
                              distanceSquared(DSegment{triangle.c, triangle.a}, point));
    return std::sqrt(squared);
}

/// Rays that start in the plane of a face, or next to it, with components too small to be inverted:
/// they are parallel to that face, as for the prepared rays.
template <Real T> void checkRaysAlongFaces(u64 seed) {
    cysokl::Pcg32 rng(seed);
    const TAabb<T> box{TVec3<T>{T(-1), T(-2), T(-3)}, TVec3<T>{T(4), T(5), T(6)}};
    const TObb<T> turned{box.center(), box.extents(), TQuat<T>::identity()};
    const T smallest = std::numeric_limits<T>::denorm_min();
    const T tiny[] = {T(0), -T(0), smallest, -smallest, smallest * T(4096), smallest * T(-4096),
                      Constants<T>::minPositive * T(0.125), Constants<T>::minPositive * T(-0.125)};
    int hits = 0;
    int notNumbers = 0;
    for (int i = 0; i < 40000 / kWorkDivisor; ++i) {
        TVec3<T> direction;
        TVec3<T> origin;
        const usize main = rng.nextU32() % 3u;
        for (usize axis = 0; axis < 3; ++axis) {
            const T step = static_cast<T>(static_cast<int>(rng.nextU32() % 5u) - 2) * T(0.5);
            direction[axis] = tiny[rng.nextU32() % 8u];
            const u32 place = rng.nextU32() % 4u;
            origin[axis] = place == 0 ? box.lower[axis] : (place == 1 ? box.upper[axis] : (place == 2 ? T(1) : box.upper[axis] + step));
        }
        direction[main] = (rng.nextU32() & 1u) != 0 ? T(1) : T(-1);
        const TRay<T> ray{origin, direction};
        const TRayInterval<T> answer = intersect(ray, box);
        const TRayInterval<T> prepared = intersect(raySlabs(ray), box);
        notNumbers += isNaN(answer.entry) || isNaN(answer.exit) ? 1 : 0;
        CHECK(answer.hit == prepared.hit && answer.entry == prepared.entry && answer.exit == prepared.exit);
        const TRayInterval<T> oriented = intersect(ray, turned);
        notNumbers += isNaN(oriented.entry) || isNaN(oriented.exit) ? 1 : 0;
        const TSegment<T> segment{origin, origin + direction * T(32)};
        const TRayInterval<T> part = intersect(segment, box);
        notNumbers += isNaN(part.entry) || isNaN(part.exit) ? 1 : 0;
        CHECK(part.hit == answer.hit);
        hits += answer.hit ? 1 : 0;
    }
    std::printf("       rays along the faces of a box (%s): %d hits, %d NaN\n", sizeof(T) == 4 ? "f32" : "f64", hits, notNumbers);
    CHECK_EQ(notNumbers, 0);
    CHECK(hits > 200);
}

CYSKALYR_TEST(RaysAlongTheFacesOfABox) {
    checkRaysAlongFaces<f32>(0x4242ull);
    checkRaysAlongFaces<f64>(0x4243ull);
    // The case of the audit, at compile time and at run time.
    constexpr Aabb box{Vec3{5.0f, 0.0f, -1.0f}, Vec3{9.0f, 2.0f, 1.0f}};
    constexpr RayInterval atCompileTime = intersect(Ray{Vec3::zero(), Vec3{1.0f, 1.0e-40f, 0.0f}}, box);
    static_assert(atCompileTime.hit && atCompileTime.entry == 5.0f && atCompileTime.exit == 9.0f);
    const RayInterval atRunTime = intersect(Ray{Vec3::zero(), Vec3{1.0f, opaque(1.0e-40f), 0.0f}}, box);
    CHECK(atRunTime.hit && atRunTime.entry == 5.0f && atRunTime.exit == 9.0f);
}

/// f32 rays against flat shapes around the origin, each answer against the f64 one for the same
/// inputs. A path within the margin of an edge of the target is not compared.
CYSKALYR_TEST(FarRaysAgainstFlatShapes) {
    cysokl::Pcg32 rng(801);
    for (const f64 range : kFarRanges) {
        FarStats plane;
        FarStats box;
        FarStats prepared;
        FarStats oriented;
        FarStats triangle;
        FarStats segmentBox;
        FarStats segmentTriangle;
        for (int i = 0; i < 20000 / kWorkDivisor; ++i) {
            const Plane flat(randomPlane(rng, DVec3::zero()));
            const Aabb crate(randomBox(rng, DVec3::zero()));
            const Obb turned(randomOrientedBox(rng, DVec3::zero()));
            const Triangle face(randomTriangle(rng, DVec3::zero()));
            const FarPath path = randomFarPath(rng, DVec3::zero(), range, 30.0);
            const Ray ray(Vec3(path.origin), Vec3(path.direction));
            const DRay exact(ray);
            const DSegment line{exact.origin, exact.origin + exact.direction * (2.0 * range)};
            const Segment part{ray.origin, ray.origin + ray.direction * static_cast<f32>(2.0 * range)};
            const DSegment exactPart{DVec3(part.a), DVec3(part.b)};

            // Toward the plane or away from it, never along it.
            const DPlane exactPlane(flat);
            const f64 incidence = std::fabs(dot(exactPlane.normal, exact.direction));
            if (incidence > 0.1) {
                const RayHit answer = intersect(ray, flat);
                const DRayHit reference = intersect(exact, exactPlane);
                plane.add(answer.hit, reference.hit, !reference.hit, true,
                          (static_cast<f64>(answer.distance) - reference.distance) * incidence);
                const Ray back(ray.origin, -ray.direction);
                plane.add(intersect(back, flat).hit, false, reference.hit, false, 0.0);
            }

            const auto againstBox = [&](FarStats& stats, const RayInterval& answer, const DRayInterval& reference,
                                        const DRayInterval& shrunk, f64 gap) {
                const bool frontal = reference.hit && shrunk.hit && shrunk.entry - reference.entry < 2.0 * kFarMargin;
                stats.add(answer.hit, shrunk.hit, gap > kFarMargin, frontal,
                          static_cast<f64>(answer.entry) - reference.entry);
            };
            const DAabb exactCrate(crate);
            const DAabb smallCrate = inflated(exactCrate, -kFarMargin);
            const f64 crateGap = coreDistance(line, exactCrate);
            againstBox(box, intersect(ray, crate), intersect(exact, exactCrate), intersect(exact, smallCrate), crateGap);
            againstBox(prepared, intersect(raySlabs(ray), crate, static_cast<f32>(2.0 * range)),
                       intersect(exact, exactCrate), intersect(exact, smallCrate), crateGap);
            const DObb exactTurned(turned);
            DObb smallTurned = exactTurned;
            smallTurned.halfExtents -= DVec3(kFarMargin);
            const DSegment localLine{toLocal(exactTurned, line.a), toLocal(exactTurned, line.b)};
            againstBox(oriented, intersect(ray, turned), intersect(exact, exactTurned), intersect(exact, smallTurned),
                       coreDistance(localLine, DAabb{-exactTurned.halfExtents, exactTurned.halfExtents}));

            const DTriangle exactFace(face);
            const DTriangleHit reference = intersect(exact, exactFace);
            const f64 slope = std::fabs(dot(normalize(cross(exactFace.b - exactFace.a, exactFace.c - exactFace.a)),
                                            exact.direction));
            const bool inside =
                reference.hit && slope > 0.1 &&
                edgeDistance(exactFace, exact.origin + exact.direction * reference.distance) > kFarMargin / slope;
            const bool outside = coreDistance(line, exactFace) > kFarMargin;
            const TriangleHit answer = intersect(ray, face);
            triangle.add(answer.hit, inside, outside, true,
                         (static_cast<f64>(answer.distance) - reference.distance) * slope);

            // The same with segments, whose hits are fractions of their length.
            const f64 whole = length(exactPart.b - exactPart.a);
            const DRayInterval partShrunk = intersect(exactPart, smallCrate);
            const DRayInterval partReference = intersect(exactPart, exactCrate);
            const RayInterval partAnswer = intersect(part, crate);
            segmentBox.add(partAnswer.hit, partShrunk.hit, coreDistance(exactPart, exactCrate) > kFarMargin, false, 0.0);
            if (partAnswer.hit && partReference.hit && partShrunk.hit &&
                2.0 * kFarMargin > (partShrunk.entry - partReference.entry) * whole) {
                segmentBox.worstError = (max)(segmentBox.worstError,
                                              std::fabs(static_cast<f64>(partAnswer.entry) - partReference.entry) * whole);
            }
            const DTriangleHit cut = intersect(exactPart, exactFace);
            const bool partInside =
                cut.hit && slope > 0.1 &&
                edgeDistance(exactFace, exactPart.a + (exactPart.b - exactPart.a) * cut.distance) > kFarMargin / slope;
            const TriangleHit partCut = intersect(part, face);
            segmentTriangle.add(partCut.hit, partInside, coreDistance(exactPart, exactFace) > kFarMargin, true,
                                (static_cast<f64>(partCut.distance) - cut.distance) * whole * slope);
        }
        plane.check("ray / plane", range);
        box.check("ray / box", range);
        prepared.check("ray slabs / box", range);
        oriented.check("ray / oriented box", range);
        triangle.check("ray / triangle", range);
        segmentBox.check("segment / box", range);
        segmentTriangle.check("segment / triangle", range);
    }
}

/// Shapes a few centimetres apart, all of them far from the origin: distances, closest points and
/// overlaps in f32 against f64 for the same inputs, within the rounding of the coordinates.
CYSKALYR_TEST(FarScenesKeepTheirDistances) {
    cysokl::Pcg32 rng(802);
    for (const f64 range : kFarRanges) {
        f64 worst[12] = {};
        static const char* const names[12] = {"plane",         "segment",          "triangle",       "box",
                                              "oriented box",  "ray",              "segment / segment", "segment / triangle",
                                              "segment / box", "box / box",        "sphere",         "closest point off"};
        int overlapErrors = 0;
        int overlapping = 0;
        int apart = 0;
        for (int i = 0; i < 20000 / kWorkDivisor; ++i) {
            const DVec3 place = randomUnit(rng) * range;
            const DVec3 pointPlace = place + randomVec3(rng, 40.0);
            const DVec3 otherPlace = place + randomVec3(rng, 40.0);
            const Vec3 point(pointPlace);
            const DVec3 exactPoint(point);
            const auto compare = [&](int row, f32 answerSquared, f64 referenceSquared) {
                worst[row] = (max)(worst[row],
                                   std::fabs(std::sqrt(static_cast<f64>(answerSquared)) - std::sqrt(referenceSquared)));
            };
            const auto compareClosest = [&](const Vec3& closest, f64 referenceSquared) {
                // As near as the nearest point, whichever it is.
                worst[11] = (max)(worst[11],
                                  std::fabs(length(DVec3(closest) - exactPoint) - std::sqrt(referenceSquared)));
            };
            const auto compareOverlap = [&](bool answer, f64 gap) {
                if (std::fabs(gap) > 1.0e-6 * range) {
                    overlapErrors += answer == (0.0 > gap) ? 0 : 1;
                    (0.0 > gap ? overlapping : apart) += 1;
                }
            };

            const Plane plane(randomPlane(rng, place));
            worst[0] = (max)(worst[0], std::fabs(static_cast<f64>(signedDistance(plane, point)) -
                                                 signedDistance(DPlane(plane), exactPoint)));
            const DCapsule capsulePlace = randomCapsule(rng, place);
            const Capsule capsule(capsulePlace);
            const Segment segment = capsule.axis();
            const DSegment exactSegment{DVec3(segment.a), DVec3(segment.b)};
            compare(1, distanceSquared(segment, point), distanceSquared(exactSegment, exactPoint));
            compareClosest(closestPoint(segment, point), distanceSquared(exactSegment, exactPoint));
            const Triangle triangle(randomTriangle(rng, place));
            const DTriangle exactTriangle(triangle);
            compare(2, distanceSquared(triangle, point), distanceSquared(exactTriangle, exactPoint));
            compareClosest(closestPoint(triangle, point), distanceSquared(exactTriangle, exactPoint));
            const Aabb box(randomBox(rng, place));
            const DAabb exactBox(box);
            compare(3, distanceSquared(box, point), distanceSquared(exactBox, exactPoint));
            compareClosest(closestPoint(box, point), distanceSquared(exactBox, exactPoint));
            const Obb turned(randomOrientedBox(rng, place));
            compare(4, distanceSquared(turned, point), distanceSquared(DObb(turned), exactPoint));
            compareClosest(closestPoint(turned, point), distanceSquared(DObb(turned), exactPoint));
            const Ray ray(Vec3(place), Vec3(randomUnit(rng)));
            compare(5, distanceSquared(ray, point), distanceSquared(DRay(ray), exactPoint));

            const DCapsule otherCapsulePlace = randomCapsule(rng, otherPlace);
            const Capsule other(otherCapsulePlace);
            const Segment second = other.axis();
            const DSegment exactSecond{DVec3(second.a), DVec3(second.b)};
            const f64 radii = static_cast<f64>(capsule.radius) + static_cast<f64>(other.radius);
            const f64 radius = static_cast<f64>(other.radius);
            compare(6, distanceSquared(segment, second), distanceSquared(exactSegment, exactSecond));
            compareOverlap(overlaps(capsule, other), std::sqrt(distanceSquared(exactSegment, exactSecond)) - radii);
            compare(7, distanceSquared(second, triangle), distanceSquared(exactSecond, exactTriangle));
            compareOverlap(overlaps(other, triangle), std::sqrt(distanceSquared(exactSecond, exactTriangle)) - radius);
            compare(8, distanceSquared(second, box), distanceSquared(exactSecond, exactBox));
            compareOverlap(overlaps(other, box), std::sqrt(distanceSquared(exactSecond, exactBox)) - radius);
            const Aabb otherBox(randomBox(rng, otherPlace));
            compare(9, distanceSquared(box, otherBox), distanceSquared(exactBox, DAabb(otherBox)));
            const Sphere sphere(randomSphere(rng, otherPlace));
            const DSphere exactSphere(sphere);
            const DVec3 onSphere(closestPoint(sphere, point));
            const f64 fromCenter = length(onSphere - exactSphere.center);
            worst[10] = (max)(worst[10],
                              fromCenter - (min)(exactSphere.radius, length(exactPoint - exactSphere.center)));
            compareOverlap(overlaps(sphere, capsule),
                           std::sqrt(distanceSquared(exactSegment, exactSphere.center)) -
                               (exactSphere.radius + static_cast<f64>(capsule.radius)));
            compareOverlap(overlaps(sphere, triangle),
                           std::sqrt(distanceSquared(exactTriangle, exactSphere.center)) - exactSphere.radius);
            compareOverlap(overlaps(sphere, box),
                           std::sqrt(distanceSquared(exactBox, exactSphere.center)) - exactSphere.radius);
        }
        // One f32 ulp at 1 km is 0.0078 cm: 4e-7 of the distance is five of them.
        for (int row = 0; row < 12; ++row) {
            CHECK(4.0e-7 * range >= worst[row]);
            if (range == 1.0e5 || !(4.0e-7 * range >= worst[row])) {
                std::printf("       at %4.0f m, %-20s off by %.2g cm\n", range / 100.0, names[row], worst[row]);
            }
        }
        CHECK_EQ(overlapErrors, 0);
        CHECK(overlapping > 1000 / kWorkDivisor && apart > 1000 / kWorkDivisor);
    }
}

/// Resting on a floor, flat or tilted, `range` away from the origin, then walking on it for 10 m
/// with gravity: no tick blocked, the body stays on the surface.
template <typename Moving, typename Obstacle>
void checkFarWalk(const char* label, f64 range, const DPlane& surface, const Moving& standing,
                  const std::vector<Obstacle>& floor) {
    Moving body = standing;
    const auto footing = [](const Moving& shape) {
        if constexpr (requires { shape.center; }) {
            return DVec3(shape.center);
        } else {
            return DVec3(shape.a);
        }
    };
    const f64 radius = static_cast<f64>(standing.radius);
    int stuckTicks = 0;
    f64 worstGap = 0.0;
    const Vec3 directions[] = {{5.0f, 0.0f, 0.0f}, {-3.0f, 4.0f, 0.0f}, {-2.0f, -4.0f, 0.0f}};
    const int ticks = kWorkDivisor == 1 ? 200 : 60;
    for (const Vec3& direction : directions) {
        for (int tick = 0; tick < ticks; ++tick) {
            const DVec3 before = footing(body);
            // Enough gravity to follow the slope downhill.
            moveAndSlide(body, direction - Vec3{0.0f, 0.0f, 3.0f}, floor);
            const DVec3 moved = footing(body) - before;
            const f64 wanted = static_cast<f64>(length(direction));
            stuckTicks += 0.5 * wanted > dot(moved, DVec3(direction)) / wanted ? 1 : 0;
            worstGap = (max)(worstGap, std::fabs(signedDistance(surface, footing(body)) - radius));
        }
        for (const Obstacle& obstacle : floor) {
            CHECK(!sweep(body, Vec3{0.0f, 0.0f, 100.0f}, obstacle).hit);
        }
    }
    CHECK_EQ(stuckTicks, 0);
    // A body sunk by a rounding error bumps on the inner edges of a mesh by a few thousandths of a cm.
    CHECK(1.0e-2 + 4.0e-7 * range >= worstGap);
    if (range == 1.0e5 || stuckTicks != 0 || !(1.0e-2 + 4.0e-7 * range >= worstGap)) {
        std::printf("       %-28s at %4.0f m: %d ticks blocked, off the surface by %.2g cm\n", label, range / 100.0,
                    stuckTicks, worstGap);
    }
}

CYSKALYR_TEST(FarShapesRestAndWalk) {
    for (const f64 range : kFarRanges) {
        for (const f64 tilt : {0.0, 0.35}) {
            // A floor through `place`, tilted around Y, and bodies that touch it there.
            const DVec3 place{range * 0.8, range * -0.6, 312.5};
            const DVec3 normal{std::sin(tilt), 0.0, std::cos(tilt)};
            const DVec3 along{std::cos(tilt), 0.0, -std::sin(tilt)};
            const std::vector<Plane> plane{Plane(DPlane::fromPointNormal(place, normal))};
            std::vector<Triangle> mesh;
            for (int column = -8; column < 8; ++column) {
                for (int row = -8; row < 8; ++row) {
                    const DVec3 corner = place + along * (column * 200.0) + DVec3::unitY() * (row * 200.0);
                    const Vec3 a(corner);
                    const Vec3 b(corner + along * 200.0);
                    const Vec3 c(corner + DVec3::unitY() * 200.0);
                    const Vec3 d(corner + along * 200.0 + DVec3::unitY() * 200.0);
                    mesh.push_back(Triangle{a, b, c});
                    mesh.push_back(Triangle{b, d, c});
                }
            }
            const DPlane surface = DPlane::fromPointNormal(place, normal);
            const DVec3 center = place + normal * 34.0;
            const Sphere ball(Vec3(center), 34.0f);
            const Capsule body(Vec3(center), Vec3(center + DVec3{0.0, 0.0, 112.0}), 34.0f);
            const char* const suffix = tilt > 0.0 ? "tilted " : "flat ";
            char label[64];
            const auto named = [&](const char* text) {
                std::snprintf(label, sizeof(label), "%s%s", suffix, text);
                return static_cast<const char*>(label);
            };
            checkFarWalk(named("plane, sphere"), range, surface, ball, plane);
            checkFarWalk(named("plane, capsule"), range, surface, body, plane);
            checkFarWalk(named("mesh, sphere"), range, surface, ball, mesh);
            checkFarWalk(named("mesh, capsule"), range, surface, body, mesh);
        }
    }
}

/// Put in contact by a first sweep, a shape then leaves in a random direction, twice: whatever the
/// rounding of its position, no path may go into the obstacle deeper than that rounding.
template <typename Moving, typename Obstacle, typename MakeMoving, typename MakeObstacle>
void checkNoWayThrough(const char* label, u64 seed, MakeMoving&& makeMoving, MakeObstacle&& makeObstacle) {
    cysokl::Pcg32 rng(seed);
    for (const f64 range : {0.0, 5.0e3, 1.0e5}) {
        const f64 tolerance = 1.0e-4 + 4.0e-7 * range;
        f64 deepest = 0.0;
        int contacts = 0;
        int passed = 0;
        for (int i = 0; i < 20000 / kWorkDivisor; ++i) {
            const DVec3 place = randomUnit(rng) * range;
            const auto obstacle = inPrecision<f32>(Obstacle(makeObstacle(rng, place)));
            const Obstacle exactObstacle(obstacle);
            const DVec3 start = place + randomUnit(rng) * 90.0;
            const DVec3 aim = place + randomVec3(rng, 10.0);
            auto moving = inPrecision<f32>(Moving(makeMoving(rng, start)));
            Vec3 displacement((aim - start) * 1.2);
            for (int leg = 0; leg < 3; ++leg) {
                const SweepHit hit = sweep(moving, displacement, obstacle);
                const Vec3 step = displacement * (hit ? hit.time : 1.0f);
                const Moving from(moving);
                const f64 radii = radiusOf(from) + radiusOf(exactObstacle);
                const f64 before = coreDistance(coreAt(from, DVec3::zero()), exactObstacle) - radii;
                for (const f64 part : {0.01, 0.1, 0.25, 0.5, 0.75, 1.0}) {
                    const f64 gap = coreDistance(coreAt(from, DVec3(step) * part), exactObstacle) - radii;
                    const f64 deeper = (min)(before, 0.0) - gap;
                    deepest = (max)(deepest, deeper);
                    passed += deeper > tolerance ? 1 : 0;
                }
                contacts += hit ? 1 : 0;
                moving = movedBy(moving, step);
                displacement = Vec3(randomUnit(rng) * randomRange(rng, 0.5, 40.0));
            }
        }
        if (passed != 0 || range == 1.0e5) {
            std::printf("       %-20s in contact, at %4.0f m: %d contacts, %d paths through, at most %.2g cm deeper\n", label,
                        range / 100.0, contacts, passed, deepest);
        }
        CHECK_EQ(passed, 0);
        CHECK(contacts > 3000 / kWorkDivisor);
    }
}

CYSKALYR_TEST(NoWayThroughFromContact) {
    const auto plane = [](cysokl::Pcg32& rng, const DVec3& center) { return randomPlane(rng, center); };
    checkNoWayThrough<DSphere, DPlane>("sphere / plane", 811, randomSphere, plane);
    checkNoWayThrough<DSphere, DSphere>("sphere / sphere", 812, randomSphere, randomSphere);
    checkNoWayThrough<DSphere, DCapsule>("sphere / capsule", 813, randomSphere, randomCapsule);
    checkNoWayThrough<DSphere, DAabb>("sphere / box", 814, randomSphere, randomBox);
    checkNoWayThrough<DSphere, DTriangle>("sphere / triangle", 815, randomSphere, randomTriangle);
    checkNoWayThrough<DCapsule, DPlane>("capsule / plane", 816, randomCapsule, plane);
    checkNoWayThrough<DCapsule, DSphere>("capsule / sphere", 817, randomCapsule, randomSphere);
    checkNoWayThrough<DCapsule, DCapsule>("capsule / capsule", 818, randomCapsule, randomCapsule);
    checkNoWayThrough<DCapsule, DAabb>("capsule / box", 819, randomCapsule, randomBox);
    checkNoWayThrough<DCapsule, DTriangle>("capsule / triangle", 820, randomCapsule, randomTriangle);
}

// ---------------------------------------------------------------------------------------------------
// Same bits on every platform
// ---------------------------------------------------------------------------------------------------
void addHit(Digest& digest, const SweepHit& hit) {
    digest.add(u64{hit.hit ? 1u : 0u});
    if (hit.hit) {
        digest.add(hit.time);
        digest.add(hit.point.x);
        digest.add(hit.point.y);
        digest.add(hit.point.z);
        digest.add(hit.normal.x);
        digest.add(hit.normal.y);
        digest.add(hit.normal.z);
        digest.add(u64{hit.startedInContact ? 1u : 0u});
        digest.add(hit.depth);
    }
}

CYSKALYR_TEST(ResultsAreTheSameEverywhere) {
    // Fixed number of cases (not scaled by the build type): the digest is compared with a constant.
    cysokl::Pcg32 rng(771);
    Digest digest;
    int hits = 0;
    for (int i = 0; i < 3000; ++i) {
        const DVec3 from = randomVec3(rng, 70.0);
        const DVec3 target = randomVec3(rng, 30.0);
        const Sphere ball(randomSphere(rng, from));
        const Capsule body(randomCapsule(rng, from));
        const Aabb crate(randomBox(rng, from));
        const Plane plane(randomPlane(rng, target));
        const Sphere sphere(randomSphere(rng, target));
        const Capsule capsule(randomCapsule(rng, target));
        const Aabb box(randomBox(rng, target));
        const Triangle triangle(randomTriangle(rng, target));
        const f64 reach = randomRange(rng, 0.2, 1.6);
        const DVec3 scatter = randomVec3(rng, 25.0);
        const Vec3 move((target - from) * reach + scatter);

        const SweepHit results[] = {
            sweep(ball, move, plane),    sweep(ball, move, sphere), sweep(ball, move, capsule), sweep(ball, move, box),
            sweep(ball, move, triangle), sweep(body, move, plane),  sweep(body, move, sphere),  sweep(body, move, capsule),
            sweep(body, move, box),      sweep(body, move, triangle), sweep(crate, move, box),
        };
        for (const SweepHit& hit : results) {
            addHit(digest, hit);
            hits += hit.hit ? 1 : 0;
        }
        const PointPair nearTriangle = closestPoints(body.axis(), triangle);
        const PointPair nearBox = closestPoints(body.axis(), box);
        digest.add(nearTriangle.distanceSquared());
        digest.add(nearBox.distanceSquared());

        // A decomposition and a picking ray on the same inputs.
        const Quat rotation(randomRotation(rng));
        const Vec3 scale{static_cast<f32>(randomRange(rng, -3.0, 3.0)), static_cast<f32>(randomRange(rng, 0.1, 3.0)),
                         static_cast<f32>(randomRange(rng, 0.1, 3.0))};
        const Decomposition parts = decompose(Mat3x4::fromTRS(Vec3(target), rotation, scale));
        digest.add(parts.transform.rotation.x);
        digest.add(parts.transform.rotation.y);
        digest.add(parts.transform.rotation.z);
        digest.add(parts.transform.rotation.w);
        digest.add(parts.transform.scale.x);
        digest.add(parts.transform.scale.y);
        digest.add(parts.transform.scale.z);
        digest.add(parts.shear);

        const f32 fieldOfView = static_cast<f32>(randomRange(rng, 0.5, 1.8));
        const f32 pixelX = static_cast<f32>(randomRange(rng, 0.0, 1920.0));
        const f32 pixelY = static_cast<f32>(randomRange(rng, 0.0, 1080.0));
        const Viewport viewport{0.0f, 0.0f, 1920.0f, 1080.0f};
        const Mat4 viewProjection = perspectiveReversedZ(fieldOfView, viewport.aspect(), 10.0f, ClipSpaceY::Up) *
                                    viewMatrix(Vec3::zero(), rotation);
        const Ray ray = screenRay(inverse(viewProjection), viewport, ClipSpaceY::Up, Vec2{pixelX, pixelY});
        digest.add(ray.origin.x);
        digest.add(ray.origin.y);
        digest.add(ray.origin.z);
        digest.add(ray.direction.x);
        digest.add(ray.direction.y);
        digest.add(ray.direction.z);
        const ScreenPoint screen = worldToScreen(viewProjection, viewport, ClipSpaceY::Up, ray.pointAt(500.0f));
        digest.add(screen.pixel.x);
        digest.add(screen.pixel.y);
        digest.add(screen.depth);
    }
    std::printf("       engine tools: %d sweep hits of %d, digest 0x%016llX\n", hits, 3000 * 11,
                static_cast<unsigned long long>(digest.value()));
    CHECK(hits > 3000);
    CHECK_EQ(digest.value(), u64{0x0C99266DCA8B2FE9ull}); // identical on every platform
}

} // namespace

} // namespace cyskalyr::tests

int main(int argc, char** argv) {
    return cyskalyr::test::runAll("cyskalyr_engine_tools_regression", argc, argv);
}
