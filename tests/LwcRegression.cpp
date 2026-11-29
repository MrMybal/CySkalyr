// CySkalyr - LwcRegression.cpp
// Jalon 3: large world coordinates (lwc/WorldCoords.h).
//
// - Precision, measured: f64 world positions made relative to a nearby origin keep the full f32
//   precision of the SMALL relative vector, wherever the origin is; the same subtraction made in
//   f32 is off by hundreds of metres.
// - Model matrices built from f64 transforms, conservative bounds (rounded outward), rays.
// - Floating origin: snapping, rebasing without drift.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/conventions/Projection.h"
#include "cyskalyr/geom/Frustum.h"
#include "cyskalyr/lwc/WorldCoords.h"

#include <cmath>
#include <limits>

namespace cyskalyr::tests {

using namespace cyskalyr::test;

namespace {

DVec3 randomVec3(cysokl::Pcg32& rng, f64 range) {
    return {randomRange(rng, -range, range), randomRange(rng, -range, range), randomRange(rng, -range, range)};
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
/// A world position up to 10 million km from the origin (10^12 cm).
DVec3 randomWorldPosition(cysokl::Pcg32& rng) {
    return randomVec3(rng, 1.0e12);
}

} // namespace

// ===================================================================================================
// Compile-time contracts
// ===================================================================================================
static_assert(toCameraRelative(DVec3{1.0e12 + 250.0, -2.0e12, 5.0e11 - 100.0}, DVec3{1.0e12, -2.0e12, 5.0e11}) ==
              Vec3{250.0f, 0.0f, -100.0f});
static_assert(toWorld(Vec3{250.0f, 0.0f, -100.0f}, DVec3{1.0e12, -2.0e12, 5.0e11}) ==
              DVec3{1.0e12 + 250.0, -2.0e12, 5.0e11 - 100.0});
// The same subtraction after rounding the positions to f32 loses the offset entirely.
static_assert(Vec3(DVec3{1.0e12 + 250.0, 0.0, 0.0}) - Vec3(DVec3{1.0e12, 0.0, 0.0}) == Vec3::zero());
static_assert(detail::narrowDown(0.1) == 0.099999994f && detail::narrowUp(0.1) == 0.1f &&
              detail::narrowDown(0.5) == 0.5f && detail::narrowUp(-0.1) == -0.099999994f);
static_assert(snapOrigin(DVec3{100000.0, -40000.0, 32768.0}, 65536.0) == DVec3{131072.0, -65536.0, 65536.0});
static_assert(snapOrigin(DVec3{1.0, 2.0, 3.0}) == DVec3::zero() &&
              snapOrigin(DVec3{1.0e12, 0.0, 0.0}) == DVec3{999999995904.0, 0.0, 0.0});
static_assert(needsRebase(DVec3{70000.0, 0.0, 0.0}, DVec3::zero()) &&
              !needsRebase(DVec3{60000.0, -60000.0, 0.0}, DVec3::zero()));
static_assert(originShift(DVec3{65536.0, 0.0, 0.0}, DVec3{131072.0, 0.0, 0.0}) == Vec3{-65536.0f, 0.0f, 0.0f});
static_assert(rebase(Vec3{70000.0f, 10.0f, 0.0f}, DVec3::zero(), DVec3{65536.0, 0.0, 0.0}) ==
              Vec3{4464.0f, 10.0f, 0.0f});
// Resolution: 1 unit = 1 cm.
static_assert(worldResolution(1.0e12) < 2.0e-4 && worldResolution(4.0e13) < 0.01); // 0.1 mm out to 400 million km
static_assert(relativeResolution(100000.0f) == 0.0078125f &&
              relativeResolution(1.0e7f) == 1.0f); // 0.08 mm at 1 km, 1 cm at 100 km
static_assert(maxWorldDistance(0.01) > 4.5e13 && maxRelativeDistance(0.01f) > 83000.0f &&
              kDefaultOriginCell == 65536.0);
static_assert(toCameraRelativeBounds(DAabb{}, DVec3::zero()).isEmpty());

// ===================================================================================================
// Precision
// ===================================================================================================
CYSKALYR_TEST(RelativePositionsKeepFullPrecision) {
    cysokl::Pcg32 rng(0x1BCull);
    f64 worstRelative = 0.0; // error of the LWC path, in f32 ulps of the relative vector
    f64 worstNaive = 0.0;    // error of the all-f32 path, in centimetres
    for (int i = 0; i < 100000; ++i) {
        const DVec3 origin = randomWorldPosition(rng);
        const DVec3 offset = randomVec3(rng, std::ldexp(1.0, rng.rangeInt(0, 20))); // 1 cm .. 10 km around the camera
        const DVec3 world = origin + offset;
        const DVec3 exact = world - origin; // exact up to the f64 rounding of `world`
        const Vec3 relative = toCameraRelative(world, origin);
        for (usize axis = 0; axis < 3; ++axis) {
            const f64 error = abs(static_cast<f64>(relative[axis]) - exact[axis]);
            const f64 unit = static_cast<f64>(ulp(relative[axis]));
            worstRelative = (max)(worstRelative, error / unit);
        }
        worstNaive = (max)(worstNaive, length(DVec3(Vec3(world) - Vec3(origin)) - exact));
        // Back to world space: the only loss is the f32 rounding of the relative vector.
        const DVec3 back = toWorld(relative, origin);
        CHECK(length(back - world) <=
              0.87 * static_cast<f64>(ulp(maxComponent(abs(relative)))) + 3.0 * worldResolution(1.0e12));
    }
    std::printf("       world f64 -> camera f32: max error %.3f ulp of the relative vector; all-f32 subtraction: up to "
                "%.0f m off\n",
                worstRelative, worstNaive / 100.0);
    CHECK(worstRelative <= 0.5); // one rounding, the subtraction itself is exact here
    CHECK(worstNaive > 10000.0); // more than 100 m
    // 0.1 mm is resolved 10 million km from the origin...
    const DVec3 far{1.0e12, 1.0e12, 1.0e12};
    CHECK(toCameraRelative(far + DVec3{0.01, 0.0, -0.01}, far) != Vec3::zero());
    CHECK(nearlyEqual(toCameraRelative(far + DVec3{0.01, 0.0, -0.01}, far), Vec3{0.01f, 0.0f, -0.01f}, 2.0e-4f, 0.0f));
    // ...and a camera 400 million km away still sees centimetres.
    const DVec3 veryFar{4.0e13, -4.0e13, 4.0e13};
    CHECK(nearlyEqual(toCameraRelative(veryFar + DVec3{1.0, 2.0, 3.0}, veryFar), Vec3{1.0f, 2.0f, 3.0f}, 0.01f, 0.0f));
}

CYSKALYR_TEST(CameraRelativeMatricesAndTransforms) {
    cysokl::Pcg32 rng(0x7A7ull);
    f64 worst = 0.0;
    for (int i = 0; i < 20000; ++i) {
        const DVec3 camera = randomWorldPosition(rng);
        const DTransform entity{
            camera + randomVec3(rng, 50000.0), randomRotation(rng),
            DVec3{randomRange(rng, 0.5, 2.0), randomRange(rng, 0.5, 2.0), randomRange(rng, 0.5, 2.0)}};
        const Vec3 local = Vec3(randomVec3(rng, 500.0));
        // Reference: everything in f64, made relative at the end.
        const DVec3 exact = transformPoint(entity, DVec3(local)) - camera;
        const Mat3x4 model = cameraRelativeMatrix(entity, camera);
        const Vec3 rendered = transformPoint(model, local);
        // The error is a few f32 ulps of the magnitudes involved: the scaled local offset and the
        // distance to the camera.
        const f64 scale = 2.0 * static_cast<f64>(length(local)) + length(entity.translation - camera) + 1.0;
        worst = (max)(worst, length(DVec3(rendered) - exact) / scale);
        CHECK(length(DVec3(rendered) - exact) <= 8.0e-7 * scale);
        // The other entry points agree with it.
        CHECK(model == toCameraRelative(entity.toMat3x4(), camera));
        CHECK(toCameraRelative(entity.toMat4(), camera) == model.toMat4());
        const Transform relativeTransform = toCameraRelative(entity, camera);
        CHECK(isNormalized(relativeTransform.rotation, 1.0e-6f) &&
              relativeTransform.translation == model.translation());
        CHECK(length(DVec3(transformPoint(relativeTransform, local)) - exact) <= 2.0e-6 * scale);
        // The model matrix does not depend on WHERE in the world the pair (camera, entity) is.
        const DVec3 shift = snapOrigin(randomWorldPosition(rng), 1024.0);
        DTransform moved = entity;
        moved.translation += shift;
        CHECK(nearlyEqual(cameraRelativeMatrix(moved, camera + shift).translation(), model.translation(), 2.0e-3f,
                          1.0e-6f));
    }
    std::printf("       model matrix from an f64 transform: relative error %.2e of the rendered coordinates\n", worst);
    // Rendering: with the camera as origin the view matrix has no translation.
    const DVec3 camera{3.0e11, -7.0e11, 1.0e10};
    const DQuat cameraRotation = DQuat::fromAxisAngle(DVec3::up(), 0.7);
    const Mat4 view = viewMatrix(toCameraRelative(camera, camera), Quat(cameraRotation));
    CHECK(view.translation() == Vec3::zero());
    const DVec3 target = camera + rotate(cameraRotation, DVec3{1000.0, 0.0, 0.0}); // 10 m straight ahead
    const Vec3 seen = transformPoint(view, toCameraRelative(target, camera));
    CHECK(nearlyEqual(seen, Vec3{1000.0f, 0.0f, 0.0f}, 2.0e-3f, 0.0f));
    const Mat4 projection = perspectiveReversedZ(1.0f, 16.0f / 9.0f, 10.0f, ClipSpaceY::Up);
    CHECK(nearlyEqual(projectPoint(projection * view, toCameraRelative(target, camera)), Vec3{0.0f, 0.0f, 0.01f},
                      1.0e-5f, 0.0f));
}

CYSKALYR_TEST(ConservativeBounds) {
    cysokl::Pcg32 rng(0xB0D5ull);
    for (int i = 0; i < 50000; ++i) {
        const DVec3 origin = randomWorldPosition(rng);
        const DVec3 center = origin + randomVec3(rng, 1.0e6);
        const DVec3 extents{randomRange(rng, 0.0, 5000.0), randomRange(rng, 0.0, 5000.0),
                            randomRange(rng, 0.0, 5000.0)};
        const DAabb world = DAabb::fromCenterExtents(center, extents);
        const Aabb relative = toCameraRelativeBounds(world, origin);
        const DAabb exact{world.lower - origin, world.upper - origin};
        // Never smaller than the exact box, and at most one f32 step larger on each side.
        CHECK(contains(DAabb(relative), exact));
        for (usize axis = 0; axis < 3; ++axis) {
            CHECK(static_cast<f64>(nextUp(relative.lower[axis])) > exact.lower[axis] &&
                  exact.upper[axis] > static_cast<f64>(nextDown(relative.upper[axis])));
        }
        // Rounding to nearest (the plain conversion) does shrink some boxes: that is why this exists.
        const DSphere worldSphere{center, randomRange(rng, 0.0, 5000.0)};
        const Sphere relativeSphere = toCameraRelativeBounds(worldSphere, origin);
        const DVec3 exactCenter = worldSphere.center - origin;
        // Every point of the exact sphere is inside the f32 sphere (triangle inequality, in f64).
        CHECK(static_cast<f64>(relativeSphere.radius) >=
              worldSphere.radius + distance(DVec3(relativeSphere.center), exactCenter));
        CHECK(static_cast<f64>(relativeSphere.radius) <= worldSphere.radius * (1.0 + 3.0e-7) + 0.2);
        const f64 value = randomRange(rng, -1.0e6, 1.0e6);
        CHECK(static_cast<f64>(detail::narrowDown(value)) <= value &&
              value <= static_cast<f64>(detail::narrowUp(value)));
        CHECK(ulpDistance(detail::narrowDown(value), detail::narrowUp(value)) <= 1);
    }
    int shrunk = 0;
    for (int i = 0; i < 2000; ++i) {
        const DVec3 boxExtents(randomRange(rng, 1.0, 100.0));
        const DVec3 boxCenter = randomVec3(rng, 1000.0);
        const DAabb box = DAabb::fromCenterExtents(boxCenter, boxExtents);
        shrunk += contains(DAabb(Aabb(box)), box) ? 0 : 1;
        CHECK(contains(DAabb(toCameraRelativeBounds(box, DVec3::zero())), box));
    }
    CHECK(shrunk > 1000); // the nearest rounding loses containment most of the time
    // Culling in camera-relative space with conservative bounds never drops a visible world box.
    const DVec3 camera{2.0e11, 1.0e11, -3.0e11};
    const Frustum frustum = Frustum::fromViewProjection(perspectiveReversedZ(1.2f, 1.5f, 10.0f, ClipSpaceY::Up));
    const DFrustum exactFrustum = DFrustum::fromViewProjection(perspectiveReversedZ(1.2, 1.5, 10.0, ClipSpaceY::Up));
    for (int i = 0; i < 20000; ++i) {
        const DAabb world =
            DAabb::fromCenterExtents(camera + randomVec3(rng, 20000.0), DVec3(randomRange(rng, 1.0, 500.0)));
        const DAabb exact{world.lower - camera, world.upper - camera};
        if (contains(exactFrustum, exact.center()) &&
            signedDistance(exactFrustum.plane(FrustumPlane::Near), exact.center()) > 1.0) {
            CHECK(overlaps(frustum, toCameraRelativeBounds(world, camera)));
        }
    }
    // Rays.
    const DRay worldRay{DVec3{1.0e12 + 5.0, 0.0, 0.0}, normalize(DVec3{1.0, 2.0, 3.0})};
    const Ray ray = toCameraRelative(worldRay, DVec3{1.0e12, 0.0, 0.0});
    CHECK(ray.origin == Vec3(5.0f, 0.0f, 0.0f) && isNormalized(ray.direction, 1.0e-6f));
}

// ===================================================================================================
// Floating origin
// ===================================================================================================
CYSKALYR_TEST(FloatingOriginRebasing) {
    cysokl::Pcg32 rng(0x02161ull);
    for (int i = 0; i < 50000; ++i) {
        const DVec3 position = randomWorldPosition(rng);
        const f64 cell = std::ldexp(1.0, rng.rangeInt(8, 20));
        const DVec3 origin = snapOrigin(position, cell);
        // On the grid, and within half a cell of the position.
        for (usize axis = 0; axis < 3; ++axis) {
            CHECK(fmod(origin[axis], cell) == 0.0 && abs(position[axis] - origin[axis]) <= cell * 0.5);
        }
        CHECK(!needsRebase(position, origin, cell) && snapOrigin(origin, cell) == origin);

        // Rebasing a relative position is as accurate as converting the world position again.
        const DVec3 world = position + randomVec3(rng, 30000.0);
        const DVec3 newOrigin =
            origin + DVec3{cell * rng.rangeInt(-3, 3), cell * rng.rangeInt(-3, 3), cell * rng.rangeInt(-3, 3)};
        const Vec3 relative = toCameraRelative(world, origin);
        const Vec3 rebased = rebase(relative, origin, newOrigin);
        const Vec3 direct = toCameraRelative(world, newOrigin);
        for (usize axis = 0; axis < 3; ++axis) {
            // `relative` already carries half an ulp of its own; the rebase adds its final rounding.
            CHECK(abs(static_cast<f64>(rebased[axis]) - static_cast<f64>(direct[axis])) <=
                  0.5 * static_cast<f64>(ulp(relative[axis])) + static_cast<f64>(ulp(direct[axis])) +
                      static_cast<f64>(ulp(rebased[axis])));
        }
        // The shift between two snapped origins is exact in f32.
        const Vec3 shift = originShift(origin, newOrigin);
        CHECK(DVec3(shift) == origin - newOrigin);
    }
    // No drift: positions on a quarter-centimetre lattice survive any number of rebases exactly,
    // as long as they stay within 2^22 cm of the origin (every intermediate value is then
    // representable in f32).
    DVec3 origin = DVec3::zero();
    const Vec3 start{1234.5f, -987.25f, 42.25f};
    Vec3 relative = start;
    DVec3 world = toWorld(relative, origin);
    for (int step = 0; step < 2000; ++step) {
        const DVec3 next =
            origin + DVec3{kDefaultOriginCell * rng.rangeInt(-1, 1), kDefaultOriginCell * rng.rangeInt(-1, 1), 0.0};
        relative = rebase(relative, origin, next);
        origin = next;
        if (maxComponent(abs(relative)) > 600000.0f) { // walk back toward the object before precision is lost
            const DVec3 home = snapOrigin(world);
            relative = rebase(relative, origin, home);
            origin = home;
        }
    }
    relative = rebase(relative, origin, DVec3::zero());
    CHECK(relative == start);
    CHECK(toWorld(relative, DVec3::zero()) == world);
    // A camera travelling 10 million km: the origin follows it, objects next to it stay sharp.
    DVec3 camera = DVec3::zero();
    origin = DVec3::zero();
    int rebases = 0;
    for (int step = 0; step < 20000; ++step) {
        camera += DVec3{5.0e7, 3.0e7, -1.0e7}; // 500 km per step
        if (needsRebase(camera, origin)) {
            origin = snapOrigin(camera);
            ++rebases;
        }
        const DVec3 object = camera + DVec3{123.25, -45.5, 6.75};
        CHECK(toCameraRelative(object, origin) - toCameraRelative(camera, origin) == Vec3(123.25f, -45.5f, 6.75f));
        CHECK(maxComponent(abs(toCameraRelative(camera, origin))) <= 32768.0f);
    }
    CHECK(rebases == 20000 && length(camera) > 1.0e12);
}

} // namespace cyskalyr::tests

int main(int argc, char** argv) {
    return cyskalyr::test::runAll("cyskalyr_lwc_regression", argc, argv);
}
