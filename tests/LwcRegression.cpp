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
#include "cyskalyr/lwc/WorldRigidTransform.h"

#include "cysokl/types/TypeId.h"

#include <cmath>
#include <limits>
#include <type_traits>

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

// A world pose: position in f64, rotation in f32.
static_assert(sizeof(WorldRigidTransform) == 48 && alignof(WorldRigidTransform) == 16 &&
              std::is_trivially_copyable_v<WorldRigidTransform>);
constexpr WorldRigidTransform kBody{DVec3{1.0e12, -2.0e12, 5.0e11}, Quat{0.0f, 0.0f, 1.0f, 0.0f}}; // half a turn about +Z
constexpr DVec3 kBodyPoint{1.0e12 - 1.0, -2.0e12 - 2.0, 5.0e11 + 3.0}; // the local point (1, 2, 3)
static_assert(transformPoint(kBody, Vec3{1.0f, 2.0f, 3.0f}) == kBodyPoint &&
              transformPoint(kBody, DVec3{1.0, 2.0, 3.0}) == kBodyPoint);
static_assert(inverseTransformPoint(kBody, kBodyPoint) == Vec3{1.0f, 2.0f, 3.0f});
static_assert(transformDirection(kBody, Vec3{1.0f, 0.0f, 0.0f}) == Vec3{-1.0f, 0.0f, 0.0f} &&
              inverseTransformDirection(kBody, Vec3{-1.0f, 0.0f, 0.0f}) == Vec3{1.0f, 0.0f, 0.0f});
static_assert((kBody * RigidTransform::fromTranslation({1.0f, 2.0f, 3.0f})).translation == kBodyPoint &&
              relativeTo(kBody * RigidTransform::fromTranslation({1.0f, 2.0f, 3.0f}), kBody) ==
                  RigidTransform::fromTranslation({1.0f, 2.0f, 3.0f}));
static_assert(toCameraRelative(kBody, DVec3{1.0e12, -2.0e12, 5.0e11 - 100.0}) ==
                  RigidTransform{Vec3{0.0f, 0.0f, 100.0f}, kBody.rotation} &&
              toWorld(RigidTransform{Vec3{0.0f, 0.0f, 100.0f}, kBody.rotation},
                      DVec3{1.0e12, -2.0e12, 5.0e11 - 100.0}) == kBody);
static_assert(cameraRelativeMatrix(kBody, kBody.translation) == Mat3x4::fromQuat(kBody.rotation));
static_assert(kBody.widened() == DRigidTransform{kBody.translation, DQuat{0.0, 0.0, 1.0, 0.0}} &&
              WorldRigidTransform(kBody.widened()) == kBody);
static_assert(transformed(kBody, Aabb{}).isEmpty() &&
              contains(transformed(kBody, Aabb{Vec3{1.0f, 2.0f, 3.0f}, Vec3{1.0f, 2.0f, 3.0f}}), kBodyPoint));
static_assert(WorldRigidTransform{} == WorldRigidTransform::identity() && kBody.hash() != WorldRigidTransform{}.hash() &&
              cysokl::typeName<WorldRigidTransform>() == "CySkalyr.WorldRigidTransform");
static_assert(lerp(WorldRigidTransform{}, WorldRigidTransform::fromTranslation({10.0, 0.0, 0.0}), 0.5f).translation ==
              DVec3{5.0, 0.0, 0.0});
static_assert(isFinite(kBody) && !isNaN(kBody) &&
              normalized(WorldRigidTransform{DVec3::zero(), Quat{0.0f, 0.0f, 0.0f, 2.0f}}) == WorldRigidTransform{});
// A pose as a frame: the poses expressed in it keep an f64 translation.
constexpr WorldRigidTransform kInBody = WorldRigidTransform::fromTranslation({1.0, 2.0, 3.0});
static_assert((kBody.widened() * kInBody).translation == kBodyPoint && kBody * kInBody == kBody.widened() * kInBody);
static_assert(relativeToFrame(kBody * kInBody, kBody) == kInBody &&
              relativeToFrame(kBody * kInBody, kBody.widened()) == kInBody);
static_assert(normalizedOr(WorldRigidTransform{kBodyPoint, Quat{0.0f, 0.0f, 0.0f, 0.0f}}) ==
                  WorldRigidTransform::fromTranslation(kBodyPoint) &&
              normalizedOr(kBody) == kBody);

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
// World poses of rigid bodies
// ===================================================================================================
CYSKALYR_TEST(WorldRigidTransforms) {
    cysokl::Pcg32 rng(0xB0D1E5ull);
    f64 worstRotation = 0.0; // the f32 path against the f64 one, as a fraction of the length of the local point
    f64 worstWide = 0.0;     // the f64 point through the matrix of the f32 rotation, against the rotation of unit length
    for (int i = 0; i < 50000; ++i) {
        const DVec3 position = randomWorldPosition(rng);
        const WorldRigidTransform body{position, normalize(Quat(randomRotation(rng)))};
        const Vec3 local = Vec3(randomVec3(rng, std::ldexp(1.0, rng.rangeInt(0, 12)))); // 1 cm .. 40 m from the centre
        const f64 reach = static_cast<f64>(length(local));
        const f64 worldStep = 3.0 * worldResolution(1.0e12);
        // The f64 form: the same position, the rotation exactly of unit length.
        const DRigidTransform wide = body.widened();
        CHECK(wide.translation == body.translation && isNormalized(wide.rotation, 1.0e-15) &&
              sameRotation(wide.rotation, DQuat(body.rotation), 1.0e-6));
        // A local point in the world: rotated in f32, placed in f64.
        const DVec3 exact = transformPoint(wide, DVec3(local));
        const DVec3 world = transformPoint(body, local);
        CHECK(length(world - exact) <= 1.0e-6 * reach + worldStep);
        // A local point given in f64: the matrix of the f32 rotation, widened, applied in f64.
        const DVec3 wideWorld = transformPoint(body, DVec3(local));
        CHECK(wideWorld == DMat3(Mat3::fromQuat(body.rotation)) * DVec3(local) + body.translation);
        CHECK(length(wideWorld - exact) <= 6.0e-7 * reach + worldStep);
        const WorldRigidTransform atOrigin{DVec3::zero(), body.rotation};
        if (reach > 0.0) {
            const DVec3 unit = transformPoint(atOrigin.widened(), DVec3(local));
            worstRotation = (max)(worstRotation, length(transformPoint(atOrigin, local) - unit) / reach);
            worstWide = (max)(worstWide, length(transformPoint(atOrigin, DVec3(local)) - unit) / reach);
        }
        // And back.
        const Vec3 back = inverseTransformPoint(body, world);
        CHECK(length(DVec3(back) - DVec3(local)) <= 3.0e-6 * reach + worldStep);
        CHECK(transformDirection(body, local) == rotate(body.rotation, local) &&
              inverseTransformDirection(body, local) == inverseRotate(body.rotation, local));
        // A shape in its body, and the body seen from the shape's side.
        const RigidTransform shape{Vec3(randomVec3(rng, 200.0)), normalize(Quat(randomRotation(rng)))};
        const WorldRigidTransform shapeInWorld = body * shape;
        CHECK(shapeInWorld.translation == transformPoint(body, shape.translation) &&
              shapeInWorld.rotation == body.rotation * shape.rotation);
        const RigidTransform shapeAgain = relativeTo(shapeInWorld, body);
        CHECK(length(DVec3(shapeAgain.translation) - DVec3(shape.translation)) <=
                  3.0e-6 * static_cast<f64>(length(shape.translation)) + worldStep &&
              sameRotation(shapeAgain.rotation, shape.rotation, 1.0e-5f));
        // Relative to an origin (a camera, a simulation island) and back: only the position moves.
        const DVec3 origin = position + randomVec3(rng, 50000.0);
        const RigidTransform relative = toCameraRelative(body, origin);
        CHECK(relative.translation == toCameraRelative(body.translation, origin) && relative.rotation == body.rotation);
        CHECK(cameraRelativeMatrix(body, origin) == relative.toMat3x4());
        const WorldRigidTransform again = toWorld(relative, origin);
        CHECK(again.rotation == body.rotation &&
              length(again.translation - body.translation) <=
                  0.87 * static_cast<f64>(ulp(maxComponent(abs(relative.translation)))) + worldStep);
        // From the transform of an entity (f64 rotation, a scale): the scale is dropped, the rotation rounded.
        const DTransform entity{position, randomRotation(rng), DVec3{2.0, 3.0, 0.5}};
        const WorldRigidTransform fromEntity(rigidPart(entity));
        CHECK(fromEntity.translation == entity.translation && isNormalized(fromEntity.rotation, 1.0e-6f) &&
              sameRotation(DQuat(fromEntity.rotation), entity.rotation, 1.0e-6));
        const WorldRigidTransform roundTrip(fromEntity.widened());
        CHECK(roundTrip.translation == fromEntity.translation &&
              sameRotation(roundTrip.rotation, fromEntity.rotation, 1.0e-6f));
    }
    std::printf("       world pose: a point rotated in f32 is off by at most %.2e of its distance to the centre; "
                "given in f64, by %.2e\n",
                worstRotation, worstWide);
    CHECK(worstRotation <= 1.0e-6 && worstWide <= 6.0e-7);

    // Where the pair is in the world does not matter: the same bits 10 million km away.
    const auto latticePoint = [&rng]() {
        return DVec3{rng.rangeInt(-64000, 64000) * 0.015625, rng.rangeInt(-64000, 64000) * 0.015625,
                     rng.rangeInt(-64000, 64000) * 0.015625};
    };
    for (int i = 0; i < 20000; ++i) {
        const Quat parentRotation = normalize(Quat(randomRotation(rng)));
        const Quat childRotation = normalize(Quat(randomRotation(rng)));
        const DVec3 parentPosition = latticePoint();
        const DVec3 childPosition = latticePoint();
        const DVec3 shift = snapOrigin(randomWorldPosition(rng), 1024.0);
        const WorldRigidTransform parent{parentPosition, parentRotation};
        const WorldRigidTransform child{childPosition, childRotation};
        const WorldRigidTransform farParent{parentPosition + shift, parentRotation};
        const WorldRigidTransform farChild{childPosition + shift, childRotation};
        CHECK(relativeTo(farChild, farParent) == relativeTo(child, parent));
        CHECK(inverseTransformPoint(farParent, childPosition + shift) == inverseTransformPoint(parent, childPosition));
        CHECK(toCameraRelative(farChild, parentPosition + shift) == toCameraRelative(child, parentPosition));
    }

    // World bounds contain every transformed point of the box, on both paths.
    f64 worstExcess = 0.0; // how far points leave the box turned in f32 and not grown, as a fraction of its reach
    for (int i = 0; i < 20000; ++i) {
        const DVec3 position = (i % 4 == 0) ? DVec3::zero() : randomWorldPosition(rng);
        const WorldRigidTransform body{position, normalize(Quat(randomRotation(rng)))};
        const f64 size = std::ldexp(1.0, rng.rangeInt(0, 14)); // 1 cm .. 160 m
        const Vec3 boxCenter = Vec3(randomVec3(rng, size)); // one draw per statement: the same boxes on every compiler
        const Vec3 boxExtents = Vec3(abs(randomVec3(rng, size)));
        const Aabb box = Aabb::fromCenterExtents(boxCenter, boxExtents);
        const DAabb bounds = transformed(body, box);
        // The box turned in f32 and placed in f64, without the growth.
        const Aabb turned = transformed(RigidTransform{Vec3::zero(), body.rotation}, box);
        const DAabb plain{position + DVec3(turned.lower), position + DVec3(turned.upper)};
        const DVec3 farthest = (max)(abs(DVec3(box.lower)), abs(DVec3(box.upper)));
        const f64 reach = farthest.x + farthest.y + farthest.z;
        const f64 growth = 2.0e-6 * reach + 0x1.0p-50 * (maxComponent(abs(position)) + reach);
        CHECK(contains(bounds, plain));
        // No more than the documented growth on any side (the subtraction itself is rounded there).
        const f64 rounding = 2.0 * ulp(maxComponent(abs(position)) + reach);
        CHECK(maxComponent(plain.lower - bounds.lower) <= 1.0001 * growth + rounding &&
              maxComponent(bounds.upper - plain.upper) <= 1.0001 * growth + rounding);
        // The box computed entirely in f64, with the rotation of unit length, is inside as well.
        CHECK(contains(bounds, transformed(body.widened(), DAabb(box))));
        bool inside = true;
        for (int k = 0; k < 16; ++k) {
            Vec3 p{(k & 1) != 0 ? box.upper.x : box.lower.x, (k & 2) != 0 ? box.upper.y : box.lower.y,
                   (k & 4) != 0 ? box.upper.z : box.lower.z};
            if (k >= 8) { // a point inside the box
                const Vec3 u = Vec3(randomVec3(rng, 0.5)) + Vec3{0.5f, 0.5f, 0.5f};
                p = (min)((max)(box.lower + (box.upper - box.lower) * u, box.lower), box.upper);
            }
            const DVec3 throughF32 = transformPoint(body, p);
            const DVec3 throughF64 = transformPoint(body, DVec3(p));
            inside = inside && contains(bounds, throughF32) && contains(bounds, throughF64);
            if (i % 4 == 0 && reach > 0.0) {
                worstExcess = (max)(worstExcess, sqrt(distanceSquared(plain, throughF32)) / reach);
                worstExcess = (max)(worstExcess, sqrt(distanceSquared(plain, throughF64)) / reach);
            }
        }
        CHECK(inside);
    }
    std::printf("       world bounds: points leave the box turned in f32 by at most %.2e of its reach; the box is "
                "grown by 2.0e-06\n",
                worstExcess);
    CHECK(worstExcess <= 1.0e-6);

    // A pose as a frame: the poses expressed in it have f64 translations, up to 10 000 km from its centre.
    f64 worstUnit = 0.0; // into the frame and back, through widened(): cm
    f64 worstRaw = 0.0;  // the same through the f32 rotation as it is
    for (int i = 0; i < 20000; ++i) {
        const DVec3 framePosition = randomWorldPosition(rng);
        const WorldRigidTransform grid{framePosition, normalize(Quat(randomRotation(rng)))};
        const DVec3 localPosition = randomVec3(rng, 1.0e9);
        const WorldRigidTransform local{localPosition, normalize(Quat(randomRotation(rng)))};
        const DRigidTransform frame = grid.widened();
        const WorldRigidTransform world = frame * local;
        // The translation is the point of the frame, in f64; the rotation is the product, rounded once.
        CHECK(world.translation == transformPoint(frame, local.translation) &&
              world.rotation == Quat(frame.rotation * DQuat(local.rotation)) &&
              sameRotation(world.rotation, grid.rotation * local.rotation, 1.0e-6f));
        // Preparing the frame once gives the bits of the form that prepares it at each call.
        CHECK(grid * local == world && relativeToFrame(world, grid) == relativeToFrame(world, frame));
        // Into the frame and back.
        const WorldRigidTransform back = relativeToFrame(world, frame);
        worstUnit = (max)(worstUnit, length(back.translation - local.translation));
        CHECK(sameRotation(back.rotation, local.rotation, 1.0e-6f));
        const DRigidTransform raw{grid.translation, DQuat(grid.rotation)};
        worstRaw = (max)(worstRaw, length(relativeToFrame(raw * local, raw).translation - local.translation));
        // Near the centre of the frame, the frame form and the f32 form agree.
        const RigidTransform shape{Vec3(randomVec3(rng, 200.0)), local.rotation};
        const WorldRigidTransform throughFrame = frame * WorldRigidTransform{DVec3(shape.translation), shape.rotation};
        const WorldRigidTransform throughBody = grid * shape;
        CHECK(length(throughFrame.translation - throughBody.translation) <=
                  1.0e-6 * static_cast<f64>(length(shape.translation)) + 3.0 * worldResolution(1.0e12) &&
              sameRotation(throughFrame.rotation, throughBody.rotation, 1.0e-6f));
    }
    std::printf("       a pose in a frame, 10 000 km from its centre, there and back: off by %.2g cm through widened(); "
                "%.3g cm through the f32 rotation as it is\n",
                worstUnit, worstRaw);
    CHECK(worstUnit <= 1.0e-3 && worstRaw > 1000.0 * worstUnit);

    // Poses that come from data: a rotation without a direction gets the fallback.
    const WorldRigidTransform broken{DVec3{1.0, 2.0, 3.0}, Quat{0.0f, 0.0f, 0.0f, 0.0f}};
    CHECK(normalizedOr(broken) == WorldRigidTransform::fromTranslation({1.0, 2.0, 3.0}) &&
          normalizedOr(broken, Quat{0.0f, 0.0f, 1.0f, 0.0f}).rotation == Quat(0.0f, 0.0f, 1.0f, 0.0f));
    const WorldRigidTransform faint{DVec3::zero(), Quat{0.0f, 0.0f, 0.0f, 1.0e-4f}};
    CHECK(normalizedOr(faint).rotation == Quat::identity() &&
          normalizedOr(faint, Quat{0.0f, 0.0f, 1.0f, 0.0f}, 1.0e-3f).rotation == Quat(0.0f, 0.0f, 1.0f, 0.0f));

    // The pose to draw between two simulation steps.
    const WorldRigidTransform before{DVec3{1.0e12, 0.0, 0.0}, Quat::identity()};
    const WorldRigidTransform after{DVec3{1.0e12 + 10.0, 4.0, 0.0}, Quat::fromAxisAngle(Vec3::up(), 1.0f)};
    const WorldRigidTransform between = lerp(before, after, 0.5f);
    CHECK(between.translation == DVec3(1.0e12 + 5.0, 2.0, 0.0) && isNormalized(between.rotation, 1.0e-6f) &&
          nearlyEqual(rotationAngle(between.rotation), 0.5f, 1.0e-5f, 0.0f));
    CHECK(cysokl::hashOf(kBody) == kBody.hash() && cysokl::typeInfo<WorldRigidTransform>().size == 48);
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
