// CySkalyr example - CameraAndCulling.cpp
// A camera far from the world origin: reversed-depth projection, camera-relative rendering data
// (large world coordinates) and frustum culling of a whole scene with one batch kernel call.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include <cyskalyr/CySkalyr.h>

#include <cysokl/types/Random.h>

#include <cstdio>
#include <vector>

using namespace cyskalyr;

int main() {
    // --- 1. The world is in f64, in centimetres: this camera is 42 700 km from the origin. --------
    const DVec3 cameraPosition{4.0e9, -1.5e9, 2.0e5};
    const DVec3 lookTarget = cameraPosition + DVec3{1000.0, 400.0, -150.0};
    const Quat cameraRotation = lookRotation(Vec3(lookTarget - cameraPosition)); // +X forward, +Z up

    // --- 2. Rendering happens in f32 relative to an origin near the camera. -----------------------
    const DVec3 origin = snapOrigin(cameraPosition); // floating origin on a 655 m grid
    const Vec3 cameraRelative = toCameraRelative(cameraPosition, origin);
    const Mat4 view = viewMatrix(cameraRelative, cameraRotation);
    // Reversed depth (1 at the near plane, 0 at infinity), no far plane, +Y up in clip space.
    const Mat4 projection = perspectiveReversedZ(radians(70.0f), 16.0f / 9.0f, 10.0f, ClipSpaceY::Up);
    const Mat4 viewProjection = projection * view;
    const Frustum frustum = Frustum::fromViewProjection(viewProjection);

    // --- 3. A scene: 10 000 boxes scattered within 2 km of the camera, positions in f64. ----------
    constexpr usize kCount = 10000;
    cysokl::Pcg32 rng(1234);
    std::vector<f64> worldX(kCount);
    std::vector<f64> worldY(kCount);
    std::vector<f64> worldZ(kCount);
    std::vector<f32> extentX(kCount);
    std::vector<f32> extentY(kCount);
    std::vector<f32> extentZ(kCount);
    for (usize i = 0; i < kCount; ++i) {
        const DVec3 center = cameraPosition + DVec3(insideUnitSphere(rng) * 200000.0f);
        worldX[i] = center.x;
        worldY[i] = center.y;
        worldZ[i] = center.z;
        extentX[i] = uniform(rng, 20.0f, 500.0f);
        extentY[i] = uniform(rng, 20.0f, 500.0f);
        extentZ[i] = uniform(rng, 20.0f, 500.0f);
    }

    // --- 4. World f64 -> camera-relative f32, for all of them at once (structure of arrays). ------
    std::vector<f32> centerX(kCount);
    std::vector<f32> centerY(kCount);
    std::vector<f32> centerZ(kCount);
    worldToCameraRelative(ConstDVec3Soa{worldX.data(), worldY.data(), worldZ.data()}, origin,
                          Vec3Soa{centerX.data(), centerY.data(), centerZ.data()}, kCount);

    // --- 5. Cull: one bit per box. ----------------------------------------------------------------
    std::vector<u64> visibleBits(visibilityWordCount(kCount));
    const ConstAabbSoa boxes{centerX.data(), centerY.data(), centerZ.data(),
                             extentX.data(), extentY.data(), extentZ.data()};
    const usize visible = cullAabbs(frustum, boxes, visibleBits.data(), kCount);

    // The kernel gives exactly what the one-box function gives, on every CPU.
    usize expected = 0;
    for (usize i = 0; i < kCount; ++i) {
        const bool one =
            overlapsBox(frustum, Vec3{centerX[i], centerY[i], centerZ[i]}, Vec3{extentX[i], extentY[i], extentZ[i]});
        if (one != isVisible(visibleBits.data(), i)) {
            std::fprintf(stderr, "mismatch at box %zu\n", i);
            return 1;
        }
        expected += one ? 1u : 0u;
    }

    // --- 6. Precision: what an f32 world would have lost. -----------------------------------------
    const f64 distanceFromOrigin = length(cameraPosition);
    std::printf("camera at %.0f km from the world origin\n", distanceFromOrigin * kKmPerCm);
    std::printf("  f64 world resolution there      : %.2e cm\n", worldResolution(distanceFromOrigin));
    std::printf("  f32 resolution at that distance : %.0f cm (unusable)\n",
                static_cast<double>(relativeResolution(static_cast<f32>(distanceFromOrigin))));
    std::printf("  f32 resolution camera-relative  : %.5f cm (%.0f cm from the render origin)\n",
                static_cast<double>(relativeResolution(length(cameraRelative))),
                static_cast<double>(length(cameraRelative)));
    std::printf("culling: %zu of %zu boxes visible, kernels running on %s\n", visible, kCount,
                cysokl::toString(activeKernelBackend()));
    // A point 50 m straight ahead lands in the middle of the screen, at depth near / distance.
    const Vec3 ahead = cameraRelative + rotate(cameraRotation, Vec3::forward()) * 5000.0f;
    const Vec3 ndc = projectPoint(viewProjection, ahead);
    std::printf("point 50 m ahead: ndc (%.3f, %.3f), reversed depth %.5f (near / distance = %.5f)\n",
                static_cast<double>(ndc.x), static_cast<double>(ndc.y), static_cast<double>(ndc.z), 10.0 / 5000.0);
    return visible == expected && visible > 0 && nearlyEqual(ndc.z, 0.002f, 1.0e-5f, 0.0f) ? 0 : 1;
}
