// Consumer smoke test of the installed CySkalyr package.
#include <cyskalyr/CySkalyr.h>

#include <cysokl/platform/Cpu.h>

#include <cstdio>
#include <cstring>

int main(int argc, char** argv) {
    using namespace cyskalyr;
#if defined(CYSKALYR_SHARED)
    const bool shared = true;
#else
    const bool shared = false;
#endif
#if defined(CYSOKL_SHARED)
    const bool sharedCySokl = true;
#else
    const bool sharedCySokl = false;
#endif
    if (argc > 1 && ((std::strcmp(argv[1], "--expect-shared") == 0) != shared)) {
        std::fprintf(stderr, "unexpected package flavour: CYSKALYR_SHARED is %s\n", shared ? "defined" : "not defined");
        return 1;
    }
    if constexpr (shared && !sharedCySokl) {
        std::fprintf(stderr, "a shared CySkalyr must come with a shared CySokl (one copy per process)\n");
        return 1;
    }
    if (linkedVersion() != kCySkalyrVersion || cysokl::linkedVersion() != cysokl::kCySoklVersion ||
        builtAgainstCySoklVersion() != cysokl::linkedVersion()) {
        std::fprintf(stderr, "header/library version mismatch\n");
        return 1;
    }
    // The consumer's own flags must keep IEEE evaluation strict (the package propagates
    // -ffp-contract=off to GCC / Clang).
    if (!floatEnvironmentIsStrict() || !libraryFloatEnvironmentIsStrict()) {
        std::fprintf(stderr, "floating-point environment is not strict\n");
        return 1;
    }
    // The inline SIMD layer, compiled with the consumer's flags.
    constexpr Vec4 expectedVector = Vec4{1.0f, 2.0f, 3.0f, 4.0f} * 2.0f + Vec4::one();
    volatile f32 two = 2.0f;
    const f32 scale = two;
    if (!(Vec4{1.0f, 2.0f, 3.0f, 4.0f} * scale + Vec4::one() == expectedVector) ||
        cross(Vec3::forward(), Vec3::right()) != Vec3::up()) {
        std::fprintf(stderr, "vector arithmetic mismatch\n");
        return 1;
    }
    // The batch kernels, dispatched inside the library on the instruction set of this machine.
    const Mat3x4 placement =
        Mat3x4::fromTRS(Vec3{100.0f, -50.0f, 25.0f}, Quat::fromAxisAngle(Vec3::up(), 0.75f), Vec3{2.0f, 2.0f, 2.0f});
    Vec3 points[7];
    Vec3 moved[7];
    for (int i = 0; i < 7; ++i) {
        points[i] = Vec3{static_cast<f32>(i) * 1.25f, static_cast<f32>(i) - 3.0f, 0.1f * static_cast<f32>(i * i)};
    }
    transformPoints(placement, points, moved, 7);
    for (int i = 0; i < 7; ++i) {
        if (moved[i] != transformPoint(placement, points[i])) {
            std::fprintf(stderr, "batch kernel mismatch at element %d\n", i);
            return 1;
        }
    }
    // The same kernel with fused multiply-adds (where the CPU has them): within rounding of the exact one.
    transformPoints(placement, points, moved, 7, KernelArithmetic::Fused);
    for (int i = 0; i < 7; ++i) {
        if (!nearlyEqual(moved[i], transformPoint(placement, points[i]), 1.0e-3f, 1.0e-5f)) {
            std::fprintf(stderr, "fused batch kernel mismatch at element %d\n", i);
            return 1;
        }
    }
    // Engine tools: a swept capsule stopped by a wall, and the matrix above taken apart again.
    const SweepHit wall = sweep(Capsule{Vec3::zero(), Vec3{0.0f, 0.0f, 10.0f}, 1.0f}, Vec3{8.0f, 0.0f, 0.0f},
                                Aabb{Vec3{5.0f, -5.0f, -5.0f}, Vec3{9.0f, 5.0f, 15.0f}});
    const Decomposition parts = decompose(placement);
    if (!wall.hit || !nearlyEqual(wall.time, 0.5f, 1.0e-6f) ||
        !nearlyEqual(parts.transform.scale, Vec3{2.0f, 2.0f, 2.0f}, 1.0e-5f) || parts.mirrored) {
        std::fprintf(stderr, "engine tools mismatch\n");
        return 1;
    }
    // Physics tools: the ray prepared once, then tested against the four boxes of a node.
    const f32 lowerX[4] = {4.0f, 1.0f, 9.0f, 20.0f};
    const f32 upperX[4] = {6.0f, 2.0f, 10.0f, 30.0f};
    const f32 lowerYZ[4] = {-1.0f, -1.0f, 5.0f, -1.0f};
    const f32 upperYZ[4] = {1.0f, 1.0f, 6.0f, 1.0f};
    const ConstBoundsSoa node{lowerX, lowerYZ, lowerYZ, upperX, upperYZ, upperYZ};
    f32 entries[4];
    u64 hitMask = 0;
    const usize nodeHits = intersectAabbs(raySlabs(Ray{}), 15.0f, node, entries, &hitMask, 4);
    const SwingTwist parted = swingTwist(Quat::fromAxisAngle(Vec3::forward(), 0.5f), Vec3::forward());
    if (nodeHits != 2 || hitMask != 0x3 || entries[0] != 4.0f || entries[1] != 1.0f ||
        !nearlyEqual(parted.swing, Quat::identity(), 1.0e-6f)) {
        std::fprintf(stderr, "physics tools mismatch\n");
        return 1;
    }
    // Cluster tools: bounds of three points, and the cube root.
    const f32 cloudX[3] = {4.0f, -2.0f, 1.0f};
    const f32 cloudYZ[3] = {0.0f, 3.0f, -1.0f};
    const Aabb cloud = boundsOfPoints(ConstVec3Soa{cloudX, cloudYZ, cloudYZ}, 3);
    if (!(cloud.lower == Vec3{-2.0f, -1.0f, -1.0f}) || !(cloud.upper == Vec3{4.0f, 3.0f, 3.0f}) ||
        cyskalyr::cbrt(27.0f) != 3.0f) {
        std::fprintf(stderr, "cluster tools mismatch\n");
        return 1;
    }
    // Bounds kept as records, the layout of a GPU buffer: a sphere in front, one behind the near plane.
    const Frustum view = Frustum::fromViewProjection(
        perspectiveReversedZ(radians(70.0f), 1.0f, 10.0f, ClipSpaceY::Up) * viewMatrix(Vec3::zero(), Quat::identity()));
    const Sphere seen[2] = {Sphere{Vec3{500.0f, 0.0f, 0.0f}, 20.0f}, Sphere{Vec3{-500.0f, 0.0f, 0.0f}, 20.0f}};
    const NormalCone facing[2] = {NormalCone{Vec3{-1.0f, 0.0f, 0.0f}, 0.5f}, NormalCone{Vec3{1.0f, 0.0f, 0.0f}, 0.5f}};
    u64 seenBits = 0;
    cyskalyr::u8 seenBytes[2] = {7, 7};
    cyskalyr::u32 seenList[2] = {7, 7};
    const usize seenCount = cullSpheresAndCones(view, recordsOf(seen), recordsOf(facing), Vec3::zero(), &seenBits, 2);
    visibilityToBytes(&seenBits, 2, seenBytes);
    if (seenCount != 1 || seenBits != 0x1 || seenBytes[0] != 1 || seenBytes[1] != 0 ||
        visibleIndices(&seenBits, 2, seenList) != 1 || seenList[0] != 0) {
        std::fprintf(stderr, "record culling mismatch\n");
        return 1;
    }
    // The same for two clusters in one call, a quaternion with a tolerance, a spin seen by a headset.
    const cyskalyr::u32 rangeOffsets[2] = {0, 1};
    const cyskalyr::u32 rangeCounts[2] = {3, 2};
    Aabb rangeBoxes[2];
    f32 rangeRadii[2] = {};
    boundsOfPointRanges(ConstVec3Soa{cloudX, cloudYZ, cloudYZ}, rangeOffsets, rangeCounts, 2, rangeBoxes, rangeRadii);
    const f32 cloudRadius = maxDistanceSquared(ConstVec3Soa{cloudX, cloudYZ, cloudYZ}, 3, cloud.center());
    if (!(rangeBoxes[0] == cloud) || rangeRadii[0] != cloudRadius || !(rangeBoxes[1].lower == Vec3{-2.0f, -1.0f, -1.0f}) || !(rangeBoxes[1].upper == Vec3{1.0f, 3.0f, 3.0f}) ||
        !(normalizeOr(Quat{0.0f, 0.0f, 0.0f, 1.0e-4f}, Quat::identity(), 1.0e-3f) == Quat::identity()) ||
        !(angularVelocityToFrame(cyskalyr::kOpenXrFrame, Vec3{0.0f, 0.0f, 2.0f}) == Vec3{0.0f, -2.0f, 0.0f}) ||
        !(stableOrthonormalBasis(Vec3::up()).tangent == Vec3{0.0f, 1.0f, 0.0f})) {
        std::fprintf(stderr, "range and frame tools mismatch\n");
        return 1;
    }
    // Rigid poses: a body far from the origin, a shape in it, the body seen from a simulation island.
    const WorldRigidTransform body{DVec3{4.0e12, 0.0, 250.0}, Quat{0.0f, 0.0f, 1.0f, 0.0f}};
    const RigidTransform shape = RigidTransform::fromTranslation(Vec3{10.0f, 0.0f, 0.0f});
    if (!((body * shape).translation == DVec3{4.0e12 - 10.0, 0.0, 250.0}) || !(relativeTo(body * shape, body) == shape) ||
        !(toCameraRelative(body, DVec3{4.0e12, 0.0, 0.0}).translation == Vec3{0.0f, 0.0f, 250.0f}) ||
        !(inverse(shape) * shape == RigidTransform::identity()) ||
        !(relativeToFrame(body * WorldRigidTransform::fromTranslation(DVec3{5.0e8, 0.0, 0.0}), body.widened()) ==
          WorldRigidTransform::fromTranslation(DVec3{5.0e8, 0.0, 0.0})) ||
        !(normalizedOr(RigidTransform{Vec3::zero(), Quat{0.0f, 0.0f, 0.0f, 0.0f}}) == RigidTransform::identity()) ||
        !contains(transformed(body, Aabb{Vec3{-1.0f, -1.0f, -1.0f}, Vec3{1.0f, 1.0f, 1.0f}}), body.translation)) {
        std::fprintf(stderr, "rigid transforms mismatch\n");
        return 1;
    }
    // Migration tools: a sector, a packed normal, a base-2 exponential.
    const SectorCoord sector = sectorOf(DVec3{-1.0, 65536.0, 0.0});
    volatile f64 weldKey = -1234.5;
    if (!(sector == SectorCoord{-1, 1, 0}) || !(unpackOctSnorm16(packOctSnorm16(Vec3::up())) == Vec3::up()) ||
        cyskalyr::exp2(10.0f) != 1024.0f || roundToI64(weldKey) != -1235 || floorToI64(weldKey) != -1235) {
        std::fprintf(stderr, "migration tools mismatch\n");
        return 1;
    }
    // The fast functions are a choice of the caller: close to the exact ones, not the same bits.
    volatile f32 fastInput = 0.5f;
    if (!nearlyEqual(cyskalyr::fast::sin(fastInput), cyskalyr::sin(0.5f), 1.0e-6f)) {
        std::fprintf(stderr, "fast functions mismatch\n");
        return 1;
    }
    constexpr f32 compileTime = cyskalyr::sin(0.5f); // qualified: ::sin from <cmath> is also visible here
    volatile f32 input = 0.5f;
    const f32 runTime = cyskalyr::sin(input);
    std::printf("CySkalyr %s (%s) on CySokl %s (%s) consumer OK: sin(0.5f)=%.9g, inline simd=%s, cpu backend=%s, "
                "kernels=%s\n",
                versionString(), shared ? "shared" : "static", cysokl::versionString(),
                sharedCySokl ? "shared" : "static", static_cast<double>(runTime), simd::toString(simd::kInlineBackend),
                cysokl::toString(cysokl::activeCpuBackend()), cysokl::toString(activeKernelBackend()));
    return compileTime == runTime ? 0 : 1;
}
