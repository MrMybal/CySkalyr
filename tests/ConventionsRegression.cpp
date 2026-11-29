// CySkalyr - ConventionsRegression.cpp
// Jalon 2: the conventions of Cyngine, checked end to end.
//
// - Camera: lookBasis / lookRotation, view matrices (view space is the camera's frame in
//   Cyngine's axes: +X forward, +Y right, +Z up).
// - Projections: reversed depth in [0, 1] (near plane -> 1, infinity or far plane -> 0), explicit
//   clip-space Y direction, field-of-view limits on the edges of the screen.
// - Coordinate systems: glTF, Unity, Blender; axis mapping, handedness, units, and the property
//   that matters: a converted rotation or matrix moves converted points to converted results.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/conventions/CoordinateSystems.h"
#include "cyskalyr/conventions/Projection.h"
#include "cyskalyr/core/Angle.h"
#include "cyskalyr/linear/Rotator.h"

#include <cmath>
#include <limits>

namespace cyskalyr::tests {

using namespace cyskalyr::test;

namespace {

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
template <Real T> T maxDifference(const TMat4<T>& a, const TMat4<T>& b) {
    T worst = T(0);
    for (usize c = 0; c < 4; ++c) {
        for (usize r = 0; r < 4; ++r) {
            worst = (max)(worst, abs(a.at(r, c) - b.at(r, c)));
        }
    }
    return worst;
}

constexpr f32 kTight = 2.0e-6f;

} // namespace

// ===================================================================================================
// Compile-time contracts
// ===================================================================================================
// The frame, once more, where the conventions are gathered.
static_assert(cross(Vec3::forward(), Vec3::right()) == Vec3::up());
static_assert(kCmPerMeter == 100.0 && metersToCm(1.0) == 100.0);

// View space is the camera's own frame: a camera at the origin with no rotation leaves points alone.
static_assert(viewMatrix(Vec3::zero(), Quat::identity()) == Mat4::identity());
static_assert(transformPoint(viewMatrix(Vec3{100.0f, 0.0f, 0.0f}, Quat::identity()), Vec3{350.0f, 20.0f, -5.0f}) ==
              Vec3{250.0f, 20.0f, -5.0f});
static_assert(lookBasis(Vec3{5.0f, 0.0f, 0.0f}) == Mat3::identity() &&
              lookBasis(Vec3{0.0f, 3.0f, 0.0f}).c0 == Vec3::right());
static_assert(lookBasis(Vec3{0.0f, 3.0f, 0.0f}).c1 == Vec3::backward() &&
              lookBasis(Vec3{0.0f, 3.0f, 0.0f}).c2 == Vec3::up()); // turned right: its right is behind
static_assert(transformPoint(lookAt(Vec3{0.0f, -100.0f, 0.0f}, Vec3{0.0f, 0.0f, 0.0f}), Vec3{0.0f, 0.0f, 0.0f}) ==
              Vec3{100.0f, 0.0f, 0.0f}); // the target is straight ahead

// Infinite reversed-Z perspective: 90 degrees of vertical field of view, square screen, near = 10.
constexpr Mat4 kProjection = perspectiveReversedZ(kHalfPi, 1.0f, 10.0f, ClipSpaceY::Up);
static_assert(kProjection.row(3) == Vec4{1.0f, 0.0f, 0.0f, 0.0f});              // clip.w is the distance along +X
static_assert(kProjection.row(2) == Vec4{0.0f, 0.0f, 0.0f, 10.0f});             // clip.z is the near distance
static_assert(projectPoint(kProjection, Vec3{10.0f, 0.0f, 0.0f}).z == 1.0f);    // near plane -> depth 1
static_assert(projectPoint(kProjection, Vec3{1000.0f, 0.0f, 0.0f}).z == 0.01f); // depth = near / distance
static_assert(projectPoint(kProjection, Vec3{1.0e30f, 0.0f, 0.0f}).z > 0.0f &&
              1.0e-28f > projectPoint(kProjection, Vec3{1.0e30f, 0.0f, 0.0f}).z); // never reaches 0
static_assert(projectPoint(kProjection, Vec3{50.0f, 10.0f, 0.0f}).x > 0.0f);      // +Y (right) -> +x on screen
static_assert(projectPoint(kProjection, Vec3{50.0f, 0.0f, 10.0f}).y > 0.0f);      // +Z (up) -> +y with ClipSpaceY::Up
static_assert(projectPoint(perspectiveReversedZ(kHalfPi, 1.0f, 10.0f, ClipSpaceY::Down), Vec3{50.0f, 0.0f, 10.0f}).y <
              0.0f); // Vulkan's native clip space
static_assert(perspectiveReversedZ(kHalfPi, 1.0f, 10.0f, ClipSpaceY::Down).row(0) == kProjection.row(0));
static_assert(viewDistanceFromReversedDepth(0.01f, 10.0f) == 1000.0f &&
              viewDistanceFromReversedDepth(1.0f, 10.0f) == 10.0f);

// With a far plane: 1 on the near plane, 0 on the far plane.
constexpr DMat4 kFinite = perspectiveReversedZ(Constants<f64>::halfPi, 2.0, 10.0, 1000.0, ClipSpaceY::Up);
static_assert(nearlyEqual(projectPoint(kFinite, DVec3{10.0, 0.0, 0.0}).z, 1.0, 1.0e-14, 0.0) &&
              1.0e-14 >= abs(projectPoint(kFinite, DVec3{1000.0, 0.0, 0.0}).z));
static_assert(projectPoint(kFinite, DVec3{100.0, 0.0, 0.0}).z > 0.0 &&
              1.0 > projectPoint(kFinite, DVec3{100.0, 0.0, 0.0}).z);
static_assert(viewDistanceFromReversedDepth(1.0, 10.0, 1000.0) == 10.0 &&
              viewDistanceFromReversedDepth(0.0, 10.0, 1000.0) == 1000.0);

// Orthographic: a 200 x 100 box, depth 1 at the near plane and 0 at the far plane.
constexpr Mat4 kOrtho = orthographicReversedZ(200.0f, 100.0f, 0.0f, 1000.0f, ClipSpaceY::Up);
static_assert(projectPoint(kOrtho, Vec3{0.0f, 100.0f, 50.0f}) == Vec3{1.0f, 1.0f, 1.0f} &&
              projectPoint(kOrtho, Vec3{1000.0f, -100.0f, -50.0f}) == Vec3{-1.0f, -1.0f, 0.0f});
static_assert(projectPoint(kOrtho, Vec3{500.0f, 0.0f, 0.0f}).z == 0.5f && kOrtho.isAffine());

// Frames: axes, handedness, units.
static_assert(kGltfFrame.handedness() == -1 && kBlenderFrame.handedness() == -1 && kUnityFrame.handedness() == 1 &&
              kUnrealFrame.handedness() == 1);
static_assert(directionToFrame(kGltfFrame, Vec3::forward()) == Vec3{0.0f, 0.0f, 1.0f} &&
              directionToFrame(kGltfFrame, Vec3::up()) == Vec3{0.0f, 1.0f, 0.0f});
static_assert(directionToFrame(kGltfFrame, Vec3::right()) ==
              Vec3{-1.0f, 0.0f, 0.0f}); // glTF's +X is to the left of an asset facing +Z
static_assert(directionToFrame(kUnityFrame, Vec3::forward()) == Vec3{0.0f, 0.0f, 1.0f} &&
              directionToFrame(kUnityFrame, Vec3::right()) == Vec3{1.0f, 0.0f, 0.0f});
static_assert(directionToFrame(kUnityFrame, Vec3::up()) == Vec3{0.0f, 1.0f, 0.0f} &&
              directionToFrame(kBlenderFrame, Vec3::up()) == Vec3{0.0f, 0.0f, 1.0f});
static_assert(directionToFrame(kBlenderFrame, Vec3::forward()) == Vec3{0.0f, 1.0f, 0.0f} &&
              directionToFrame(kBlenderFrame, Vec3::right()) == Vec3{1.0f, 0.0f, 0.0f});
static_assert(directionToFrame(kUnrealFrame, Vec3{1.0f, 2.0f, 3.0f}) == Vec3{1.0f, 2.0f, 3.0f} &&
              pointToFrame(kUnrealFrame, Vec3{1.0f, 2.0f, 3.0f}) == Vec3{1.0f, 2.0f, 3.0f});
static_assert(pointToFrame(kGltfFrame, Vec3{250.0f, 100.0f, 50.0f}) ==
              Vec3{-1.0f, 0.5f, 2.5f}); // centimetres -> metres
static_assert(pointFromFrame(kGltfFrame, Vec3{-1.0f, 0.5f, 2.5f}) == Vec3{250.0f, 100.0f, 50.0f});
static_assert(pointToFrame(kUnityFrame, DVec3{250.0, 100.0, 50.0}) == DVec3{1.0, 0.5, 2.5} &&
              pointFromFrame(kBlenderFrame, DVec3{1.0, 2.5, 0.5}) == DVec3{250.0, 100.0, 50.0});
static_assert(scaleToFrame(kGltfFrame, Vec3{2.0f, 3.0f, 4.0f}) == Vec3{3.0f, 4.0f, 2.0f} &&
              scaleFromFrame(kGltfFrame, Vec3{3.0f, 4.0f, 2.0f}) == Vec3{2.0f, 3.0f, 4.0f});
// Rotations: a yaw to the right is, in glTF (right-handed, +Y up), a NEGATIVE turn about +Y.
static_assert(rotationToFrame(kGltfFrame, Quat{0.0f, 0.0f, 0.6f, 0.8f}) == Quat{0.0f, -0.6f, 0.0f, 0.8f});
static_assert(rotationToFrame(kUnityFrame, Quat{0.0f, 0.0f, 0.6f, 0.8f}) ==
              Quat{0.0f, 0.6f, 0.0f, 0.8f}); // Unity is left-handed like Cyngine
static_assert(rotationFromFrame(kGltfFrame, Quat{0.0f, -0.6f, 0.0f, 0.8f}) == Quat{0.0f, 0.0f, 0.6f, 0.8f});
static_assert(rotationToFrame(kBlenderFrame, Quat{0.0f, 0.0f, 0.6f, 0.8f}) == Quat{0.0f, 0.0f, -0.6f, 0.8f});
static_assert(matrixToFrame(kGltfFrame, Mat4::identity()) == Mat4::identity() &&
              matrixFromFrame(kBlenderFrame, Mat4::identity()) == Mat4::identity());
static_assert(matrixToFrame(kGltfFrame, Mat4::fromTranslation({250.0f, 100.0f, 50.0f})) ==
              Mat4::fromTranslation({-1.0f, 0.5f, 2.5f}));
static_assert(matrixToFrame(kGltfFrame, Mat4::fromScale({2.0f, 3.0f, 4.0f})) == Mat4::fromScale({3.0f, 4.0f, 2.0f}));

// ===================================================================================================
// Camera
// ===================================================================================================
CYSKALYR_TEST(LookBasisAndViewMatrix) {
    cysokl::Pcg32 rng(0x100Cull);
    for (int i = 0; i < 20000; ++i) {
        const DVec3 eye = randomVec3<f64>(rng, 1000.0);
        const DVec3 target = eye + randomVec3<f64>(rng, 500.0);
        const DVec3 direction = target - eye;
        if (1.0 > lengthSquared(direction) || abs(direction.z) > 0.999 * length(direction)) {
            continue; // too close, or looking straight up / down (tested below)
        }
        const DMat3 basis = lookBasis(direction);
        CHECK(isRotation(basis, 1.0e-12));
        CHECK(nearlyEqual(basis.c0, normalize(direction), 1.0e-15, 0.0));
        // The right vector is horizontal and the up vector points upward.
        CHECK(abs(basis.c1.z) <= 1.0e-12 && basis.c2.z > 0.0);
        // Handedness of the camera frame: forward x right == up.
        CHECK(nearlyEqual(cross(basis.c0, basis.c1), basis.c2, 1.0e-12, 0.0));
        const DQuat rotation = lookRotation(direction);
        CHECK(isNormalized(rotation, 1.0e-14) && nearlyEqual(forwardVector(rotation), basis.c0, 1.0e-12, 0.0));
        CHECK(nearlyEqual(rightVector(rotation), basis.c1, 1.0e-12, 0.0) &&
              nearlyEqual(upVector(rotation), basis.c2, 1.0e-12, 0.0));

        // View matrix: the inverse of the camera's world matrix.
        const DMat4 view = viewMatrix(eye, rotation);
        const DMat4 world = DMat4::fromTRS(eye, rotation, DVec3::one());
        CHECK(maxDifference(view * world, DMat4::identity()) <= 1.0e-9);
        CHECK(maxDifference(lookAt(eye, target), view) <= 1.0e-9);
        // In view space the target is straight ahead, at its distance, on the +X axis.
        const DVec3 seen = transformPoint(view, target);
        CHECK(nearlyEqual(seen, DVec3{length(direction), 0.0, 0.0}, 1.0e-9, 1.0e-12));
        // A point to the camera's right has +Y in view space, a point above it has +Z.
        CHECK(transformPoint(view, eye + basis.c1 * 10.0).y > 9.99 &&
              transformPoint(view, eye + basis.c2 * 10.0).z > 9.99);
        CHECK(view.isAffine());
    }
    // Looking straight up or down: `up` cannot fix the roll, an arbitrary right vector is used.
    for (const DVec3& direction : {DVec3::up(), DVec3::down(), DVec3{0.0, 0.0, 250.0}}) {
        const DMat3 basis = lookBasis(direction);
        CHECK(isRotation(basis, 1.0e-13) && nearlyEqual(basis.c0, normalize(direction), 1.0e-15, 0.0));
    }
    // A custom up vector: rolling the camera.
    const DMat3 rolled = lookBasis(DVec3::forward(), DVec3::right());
    CHECK(nearlyEqual(rolled.c2, DVec3::right(), 1.0e-15, 0.0) && nearlyEqual(rolled.c1, DVec3::down(), 1.0e-15, 0.0));
    // Camera-relative rendering: with the eye at the origin the view matrix is a pure rotation.
    const Quat rotation = toQuat(Rotator::fromDegrees(-20.0f, 135.0f, 0.0f));
    const Mat4 view = viewMatrix(Vec3::zero(), rotation);
    CHECK(view.translation() == Vec3::zero() && isRotation(view.linear(), 1.0e-5f));
    CHECK(nearlyEqual(transformVector(view, forwardVector(rotation)), Vec3::forward(), kTight, 0.0f));
}

// ===================================================================================================
// Projections
// ===================================================================================================
CYSKALYR_TEST(PerspectiveReversedZ) {
    cysokl::Pcg32 rng(0x9E25ull);
    for (int i = 0; i < 20000; ++i) {
        const f64 fov = randomRange(rng, radians(20.0), radians(120.0));
        const f64 aspect = randomRange(rng, 0.5, 2.5);
        const f64 nearPlane = randomRange(rng, 1.0, 50.0);
        const f64 farPlane = nearPlane + randomRange(rng, 100.0, 1.0e6);
        const ClipSpaceY clipY = rng.nextBool() ? ClipSpaceY::Up : ClipSpaceY::Down;
        const f64 ySign = clipY == ClipSpaceY::Up ? 1.0 : -1.0;
        const DMat4 infinite = perspectiveReversedZ(fov, aspect, nearPlane, clipY);
        const DMat4 finite = perspectiveReversedZ(fov, aspect, nearPlane, farPlane, clipY);

        // Depth: 1 on the near plane, near / distance beyond, 0 at infinity (never negative).
        const f64 distance = nearPlane * (1.0 + randomRange(rng, 0.0, 1.0e4));
        const DVec3 ahead{distance, 0.0, 0.0};
        CHECK(nearlyEqual(projectPoint(infinite, DVec3{nearPlane, 0.0, 0.0}).z, 1.0, 1.0e-15, 0.0));
        CHECK(nearlyEqual(projectPoint(infinite, ahead).z, nearPlane / distance, 0.0, 1.0e-14));
        CHECK(nearlyEqual(viewDistanceFromReversedDepth(projectPoint(infinite, ahead).z, nearPlane), distance, 0.0,
                          1.0e-13));
        CHECK(nearlyEqual(projectPoint(finite, DVec3{nearPlane, 0.0, 0.0}).z, 1.0, 1.0e-12, 0.0));
        CHECK(abs(projectPoint(finite, DVec3{farPlane, 0.0, 0.0}).z) <= 1.0e-12);
        // Depth decreases with the distance (reversed), for both projections.
        const f64 farther = distance * 1.5;
        CHECK(projectPoint(infinite, ahead).z > projectPoint(infinite, DVec3{farther, 0.0, 0.0}).z);
        if (farPlane > farther) {
            CHECK(projectPoint(finite, ahead).z > projectPoint(finite, DVec3{farther, 0.0, 0.0}).z);
            CHECK(nearlyEqual(viewDistanceFromReversedDepth(projectPoint(finite, ahead).z, nearPlane, farPlane),
                              distance, 1.0e-6, 1.0e-9));
        }

        // The edges of the field of view land on the edges of the screen.
        const f64 halfHeight = distance * std::tan(fov * 0.5);
        const f64 halfWidth = halfHeight * aspect;
        const DVec3 topRight = projectPoint(infinite, DVec3{distance, halfWidth, halfHeight});
        CHECK(nearlyEqual(topRight.x, 1.0, 1.0e-12, 0.0) && nearlyEqual(topRight.y, ySign, 1.0e-12, 0.0));
        const DVec3 bottomLeft = projectPoint(finite, DVec3{distance, -halfWidth, -halfHeight});
        CHECK(nearlyEqual(bottomLeft.x, -1.0, 1.0e-12, 0.0) && nearlyEqual(bottomLeft.y, -ySign, 1.0e-12, 0.0));
        // The centre of the screen is the view axis.
        CHECK(projectPoint(infinite, ahead).x == 0.0 && projectPoint(infinite, ahead).y == 0.0);
        // clip.w is the distance along the view axis.
        CHECK((infinite * DVec4{distance, 3.0, -4.0, 1.0}).w == distance &&
              (finite * DVec4{distance, 3.0, -4.0, 1.0}).w == distance);

        // Field-of-view conversions are inverses of each other, and the horizontal field of view
        // is what the projection actually shows.
        const f64 horizontal = horizontalFovFromVertical(fov, aspect);
        CHECK(nearlyEqual(verticalFovFromHorizontal(horizontal, aspect), fov, 1.0e-13, 1.0e-13));
        CHECK(nearlyEqual(distance * std::tan(horizontal * 0.5), halfWidth, 0.0, 1.0e-12));

        // Orthographic box.
        const f64 width = randomRange(rng, 10.0, 5000.0);
        const f64 height = randomRange(rng, 10.0, 5000.0);
        const DMat4 ortho = orthographicReversedZ(width, height, nearPlane, farPlane, clipY);
        const DVec3 corner = projectPoint(ortho, DVec3{nearPlane, width * 0.5, height * 0.5});
        CHECK(nearlyEqual(corner, DVec3{1.0, ySign, 1.0}, 1.0e-12, 0.0));
        CHECK(abs(projectPoint(ortho, DVec3{farPlane, 0.0, 0.0}).z) <= 1.0e-12 && ortho.isAffine());
    }
    // f32: with reversed depth the far distances keep usable precision. At 10 km with a 10 cm
    // near plane, two surfaces one metre apart still get different depths.
    const Mat4 projection = perspectiveReversedZ(radians(60.0f), 16.0f / 9.0f, 10.0f, ClipSpaceY::Up);
    const f32 depthA = projectPoint(projection, Vec3{1.0e6f, 0.0f, 0.0f}).z;
    const f32 depthB = projectPoint(projection, Vec3{1.0e6f + 100.0f, 0.0f, 0.0f}).z;
    CHECK(depthA > depthB && ulpDistance(depthA, depthB) > 100);
    CHECK(projectPoint(projection, Vec3{10.0f, 0.0f, 0.0f}).z == 1.0f);
}

// ===================================================================================================
// Coordinate systems
// ===================================================================================================
CYSKALYR_TEST(FrameConversionsAreConsistent) {
    cysokl::Pcg32 rng(0xF2A3Eull);
    const FrameConvention frames[] = {kCyngineFrame, kUnrealFrame, kUnityFrame, kGltfFrame, kBlenderFrame};
    for (const FrameConvention& frame : frames) {
        CHECK(frame.isValid());
        // A frame keeps or flips the handedness: the image of (forward, right, up) says which.
        const Vec3 f = directionToFrame(frame, Vec3::forward());
        const Vec3 r = directionToFrame(frame, Vec3::right());
        const Vec3 u = directionToFrame(frame, Vec3::up());
        CHECK(cross(f, r) == u * static_cast<f32>(frame.handedness()));
        CHECK(lengthSquared(f) == 1.0f && lengthSquared(r) == 1.0f && lengthSquared(u) == 1.0f);

        for (int i = 0; i < 5000; ++i) {
            const DVec3 p = randomVec3<f64>(rng, 5000.0);
            const DVec3 d = randomVec3<f64>(rng, 1.0);
            const DQuat q = randomUnitQuat<f64>(rng);
            // Axis remapping is exact and invertible; the unit change is within one ulp.
            CHECK(directionFromFrame(frame, directionToFrame(frame, d)) == d);
            CHECK(scaleFromFrame(frame, scaleToFrame(frame, p)) == p);
            CHECK(rotationFromFrame(frame, rotationToFrame(frame, q)) == q);
            const DVec3 roundTrip = pointFromFrame(frame, pointToFrame(frame, p));
            CHECK(ulpDistance(roundTrip.x, p.x) <= 2 && ulpDistance(roundTrip.y, p.y) <= 2 &&
                  ulpDistance(roundTrip.z, p.z) <= 2);
            CHECK(nearlyEqual(length(pointToFrame(frame, p)) * frame.centimetersPerUnit, length(p), 0.0, 1.0e-14));

            // THE property: converting commutes with rotating. The converted quaternion, used
            // with the same rotate() formula in the other frame, gives the converted result.
            const DVec3 rotated = rotate(q, d);
            CHECK(nearlyEqual(rotate(rotationToFrame(frame, q), directionToFrame(frame, d)),
                              directionToFrame(frame, rotated), 1.0e-14, 0.0));
            CHECK(isNormalized(rotationToFrame(frame, q), 1.0e-14));
            // Same for matrices and transforms, translation and unit included.
            const DVec3 s{randomRange(rng, 0.5, 2.0), randomRange(rng, 0.5, 2.0), randomRange(rng, 0.5, 2.0)};
            const DMat4 m = DMat4::fromTRS(p, q, s);
            const DVec3 local = randomVec3<f64>(rng, 300.0);
            const DMat4 converted = matrixToFrame(frame, m);
            CHECK(nearlyEqual(transformPoint(converted, pointToFrame(frame, local)),
                              pointToFrame(frame, transformPoint(m, local)), 1.0e-9, 1.0e-11));
            CHECK(maxDifference(matrixFromFrame(frame, converted), m) <= 1.0e-9);
            const DTransform t{p, q, s};
            const DTransform convertedTransform = transformToFrame(frame, t);
            CHECK(maxDifference(convertedTransform.toMat4(), converted) <= 1.0e-9);
            CHECK(nearlyEqual(transformPoint(convertedTransform, pointToFrame(frame, local)),
                              pointToFrame(frame, transformPoint(t, local)), 1.0e-9, 1.0e-11));
            const DTransform backTransform = transformFromFrame(frame, convertedTransform);
            CHECK(backTransform.rotation == t.rotation && backTransform.scale == t.scale &&
                  nearlyEqual(backTransform.translation, t.translation, 0.0, 1.0e-15));
        }
    }
    // Values whose metre <-> centimetre conversion is exact round-trip exactly.
    for (const f64 meters : {0.0, 0.5, 1.0, 2.25, 100.0, 1234.5, 1.0e9}) {
        const DVec3 p = pointFromFrame(kGltfFrame, DVec3{meters, -meters, meters * 2.0});
        CHECK(pointToFrame(kGltfFrame, p) == DVec3(meters, -meters, meters * 2.0));
    }
    // A concrete case, spelled out: 2.5 m in front, 1 m to the right, 0.5 m up.
    const Vec3 cyngine{250.0f, 100.0f, 50.0f};
    CHECK(pointToFrame(kGltfFrame, cyngine) == Vec3(-1.0f, 0.5f, 2.5f));   // -X is right, +Y up, +Z forward
    CHECK(pointToFrame(kUnityFrame, cyngine) == Vec3(1.0f, 0.5f, 2.5f));   // +X right, +Y up, +Z forward
    CHECK(pointToFrame(kBlenderFrame, cyngine) == Vec3(1.0f, 2.5f, 0.5f)); // +X right, +Y forward, +Z up
    // Turning right by 90 degrees, seen from each frame: forward becomes right.
    const DQuat turnRight = toDQuat(Rotator::fromDegrees(0.0f, 90.0f, 0.0f));
    for (const FrameConvention& frame : frames) {
        const DQuat converted = rotationToFrame(frame, turnRight);
        CHECK(nearlyEqual(rotate(converted, directionToFrame(frame, DVec3::forward())),
                          directionToFrame(frame, DVec3::right()), 1.0e-15, 0.0));
    }
}

} // namespace cyskalyr::tests

int main(int argc, char** argv) {
    return cyskalyr::test::runAll("cyskalyr_conventions_regression", argc, argv);
}
