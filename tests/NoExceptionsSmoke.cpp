// CySkalyr - NoExceptionsSmoke.cpp
// Compiled with exceptions AND RTTI disabled (-fno-exceptions -fno-rtti / /EHs-c- /GR-): proves
// that the whole public API is usable in such builds (consoles, Android, engine runtimes).
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "cyskalyr/CySkalyr.h"

#include "cysokl/types/Status.h"

#include <cstdio>

#if CYSOKL_HAS_EXCEPTIONS
#error "NoExceptionsSmoke.cpp must be compiled with exceptions disabled"
#endif
#if CYSOKL_HAS_RTTI
#error "NoExceptionsSmoke.cpp must be compiled with RTTI disabled"
#endif

// Inside namespace cyskalyr: unqualified sin / sqrt / floor name CySkalyr's functions.
namespace cyskalyr::smoke {

namespace {

int failures = 0;

void expect(bool ok, const char* what) {
    if (!ok) {
        std::fprintf(stderr, "[FAIL] %s\n", what);
        ++failures;
    }
}

cysokl::Result<f64> checkedSqrt(f64 x) {
    if (x < 0.0) {
        return makeStatus(MathError::OutOfDomain, "negative argument");
    }
    return sqrt(x);
}

cysokl::Result<f64> hypotenuse(f64 a, f64 b) {
    CY_TRY_ASSIGN(const f64 root, checkedSqrt(a * a + b * b));
    return root;
}

template <typename T> T opaque(T value) {
    volatile T barrier = value;
    return barrier;
}

} // namespace

int run() {
    expect(linkedVersion() == kCySkalyrVersion, "header / library version");
    expect(floatEnvironmentIsStrict() && libraryFloatEnvironmentIsStrict(), "strict floating-point environment");

    expect(hypotenuse(3.0, 4.0).value() == 5.0, "Result<T> propagation");
    expect(isMathError(checkedSqrt(-1.0).code()), "math error code");

    // Scalar helpers and the elementary functions, at run time.
    const f32 angle = opaque(radians(30.0f));
    const SinCos<f32> sc = sinCos(angle);
    expect(nearlyEqual(sc.sin, 0.5f) && nearlyEqual(sc.cos, 0.8660254f), "sinCos");
    expect(nearlyEqual(sc.sin * sc.sin + sc.cos * sc.cos, 1.0f), "sin^2 + cos^2");
    expect(nearlyEqual(atan2(opaque(1.0), opaque(1.0)), Constants<f64>::quarterPi), "atan2");
    expect(nearlyEqual(degrees(asin(opaque(0.5))), 30.0, 1.0e-12, 1.0e-12), "asin");
    expect(pow(opaque(2.0), opaque(10.0)) == 1024.0, "pow");
    expect(nearlyEqual(log(exp(opaque(1.5))), 1.5, 1.0e-12, 1.0e-12), "exp / log");
    expect(floor(opaque(-0.5f)) == -1.0f && roundToInt(opaque(2.5)) == 3, "rounding");
    expect(roundToI64(opaque(-2.5)) == -3 && floorToI64(opaque(-0.5f)) == -1 && ceilToI64(opaque(1.0e30)) > 0 &&
               truncToI64(opaque(-7.9)) == -7,
           "rounding to an i64");
    expect(wrapDegrees(opaque(540.0f)) == 180.0f && clamp(opaque(7), 0, 5) == 5, "wrap / clamp");
    expect(ulpDistance(opaque(1.0f), nextUp(1.0f)) == 1, "ulp arithmetic");

    // Vectors: scalar types and the SIMD-backed Vec4.
    const Vec3 direction = normalize(Vec3(opaque(3.0f), 0.0f, opaque(4.0f)));
    expect(direction == Vec3(0.6f, 0.0f, 0.8f), "Vec3 normalize");
    expect(cross(Vec3::forward(), Vec3::right()) == Vec3::up(), "left-handed frame");
    const Vec4 a(opaque(1.0f), 2.0f, 3.0f, 4.0f);
    const Vec4 b = a * 2.0f + Vec4::one();
    expect(b == Vec4(3.0f, 5.0f, 7.0f, 9.0f) && dot(a, b) == 70.0f, "Vec4 arithmetic");
    expect((min)(a, b) == a && abs(-a) == a, "Vec4 min / abs");
    const DVec3 world(opaque(1.0e12), 2.0, 3.0);
    expect(Vec3((world + DVec3(1.0, 0.0, 0.0)) - world) == Vec3::forward(), "f64 world positions");
    expect(cysokl::hashOf(IVec3(1, 2, 3)) == IVec3(1, 2, 3).hash(), "hash");
    expect(cysokl::typeName<Vec3>() == "CySkalyr.Vec3", "stable type name");

    // Rotations, matrices, transforms and the conventions.
    const Quat turnRight = toQuat(Rotator::fromDegrees(0.0f, opaque(180.0f), 0.0f));
    expect(rotate(turnRight, Vec3::forward()) == Vec3::backward(), "Rotator / Quat");
    const Quat quarter = Quat::fromAxisAngle(Vec3::up(), opaque(kHalfPi));
    expect(nearlyEqual(rotate(quarter, Vec3::forward()), Vec3::right(), 1.0e-6f, 0.0f), "a positive yaw turns right");
    const Mat4 worldMatrix = Mat4::fromTRS(Vec3(opaque(10.0f), 0.0f, 0.0f), quarter, Vec3(2.0f));
    expect(nearlyEqual(transformPoint(worldMatrix, Vec3::forward()), Vec3(10.0f, 2.0f, 0.0f), 1.0e-5f, 0.0f),
           "Mat4 TRS");
    expect(nearlyEqual(transformPoint(Mat3x4(worldMatrix), Vec3::forward()),
                       transformPoint(worldMatrix, Vec3::forward()), 0.0f, 0.0f),
           "Mat3x4");
    const cysokl::Result<Mat4> inverted = tryInverse(worldMatrix);
    expect(inverted.ok() &&
               nearlyEqual(transformPoint(inverted.value(), Vec3(10.0f, 2.0f, 0.0f)), Vec3::forward(), 1.0e-5f, 0.0f),
           "tryInverse");
    expect(tryInverse(Mat4::zero()).code() == toErrorCode(MathError::SingularMatrix), "singular matrix is reported");
    const DTransform entity(DVec3(opaque(1.0e12), 0.0, 0.0), DQuat(quarter), DVec3::one());
    expect(nearlyEqual(inverseTransformPoint(entity, transformPoint(entity, DVec3(1.0, 2.0, 3.0))),
                       DVec3(1.0, 2.0, 3.0), 1.0e-3, 0.0),
           "f64 world transform");
    const WorldRigidTransform body{DVec3(opaque(1.0e12), 0.0, 0.0), quarter};
    const RigidTransform shape{Vec3(opaque(10.0f), 0.0f, 0.0f), Quat::identity()};
    expect(nearlyEqual(relativeTo(body * shape, body).translation, shape.translation, 1.0e-3f, 0.0f) &&
               nearlyEqual(transformPoint(inverse(shape) * shape, Vec3(1.0f, 2.0f, 3.0f)), Vec3(1.0f, 2.0f, 3.0f), 1.0e-5f,
                           0.0f),
           "rigid transforms");
    const Mat4 projection = perspectiveReversedZ(radians(opaque(90.0f)), 1.0f, 10.0f, ClipSpaceY::Up);
    expect(projectPoint(projection, Vec3(10.0f, 0.0f, 0.0f)).z == 1.0f, "reversed depth: near plane at 1");
    expect(pointToFrame(kGltfFrame, Vec3(opaque(250.0f), 100.0f, 50.0f)) == Vec3(-1.0f, 0.5f, 2.5f), "glTF frame");

    // Shapes, ray casts, culling and large world coordinates.
    const Aabb room(Vec3(opaque(-100.0f), -100.0f, 0.0f), Vec3(100.0f, 100.0f, 300.0f));
    expect(contains(room, Vec3(0.0f, 0.0f, 150.0f)) && !contains(room, Vec3(0.0f, 0.0f, 301.0f)), "Aabb contains");
    const RayInterval span = intersect(Ray(Vec3(-500.0f, 0.0f, 150.0f), Vec3::forward()), room);
    expect(span.hit && span.entry == 400.0f && span.exit == 600.0f, "ray against a box");
    const Plane ground = Plane::fromPointNormal(Vec3::zero(), Vec3::up());
    expect(classify(ground, Sphere(Vec3(0.0f, 0.0f, opaque(50.0f)), 10.0f)) == PlaneSide::Front,
           "plane classification");
    const Frustum frustum = Frustum::fromViewProjection(projection * viewMatrix(Vec3::zero(), Quat::identity()));
    expect(overlaps(frustum, Sphere(Vec3(500.0f, 0.0f, 0.0f), 10.0f)) &&
               !overlaps(frustum, Sphere(Vec3(-500.0f, 0.0f, 0.0f), 10.0f)),
           "frustum culling");
    const DVec3 farAway(opaque(4.0e12), -2.0e12, 1.0e9);
    const DVec3 renderOrigin = snapOrigin(farAway);
    expect(toCameraRelative(farAway + DVec3(12.5, 0.0, 0.0), renderOrigin) ==
               toCameraRelative(farAway, renderOrigin) + Vec3(12.5f, 0.0f, 0.0f),
           "camera-relative positions keep their precision far from the world origin");

    // Batch kernels (the dispatch and the kernels are built without exceptions too).
    const Vec3 batchIn[5] = {Vec3(opaque(1.0f), 2.0f, 3.0f), Vec3(-4.0f, 5.0f, 6.0f), Vec3(7.0f, -8.0f, 9.0f),
                             Vec3(0.5f, 0.25f, -0.125f), Vec3(100.0f, 200.0f, 300.0f)};
    Vec3 batchOut[5];
    const Mat3x4 batchMatrix(worldMatrix);
    transformPoints(batchMatrix, batchIn, batchOut, 5);
    bool batchSame = hasKernelBackend(activeKernelBackend());
    for (int i = 0; i < 5; ++i) {
        batchSame = batchSame && batchOut[i] == transformPoint(batchMatrix, batchIn[i]);
    }
    expect(batchSame, "batch kernels equal the one-element functions");
    // The fused variant is another rounding of the same values, never another result.
    transformPoints(batchMatrix, batchIn, batchOut, 5, KernelArithmetic::Fused);
    bool fusedClose = true;
    for (int i = 0; i < 5; ++i) {
        fusedClose = fusedClose && nearlyEqual(batchOut[i], transformPoint(batchMatrix, batchIn[i]), 1.0e-3f, 1.0e-5f);
    }
    expect(fusedClose, "fused kernels stay within rounding of the exact ones");

    // Engine tools: picking, matrix decomposition, swept tests.
    const Viewport viewport(0.0f, 0.0f, 1920.0f, 1080.0f);
    const Mat4 pickProjection = perspectiveReversedZ(opaque(1.2f), viewport.aspect(), 10.0f, ClipSpaceY::Up);
    const Ray pick = screenRay(inverse(pickProjection), viewport, ClipSpaceY::Up, viewport.center());
    expect(nearlyEqual(pick.direction, Vec3::forward(), 1.0e-6f) && nearlyEqual(pick.origin.x, 10.0f, 1.0e-4f),
           "the centre pixel looks along the view axis, from the near plane");
    expect(worldToScreen(pickProjection, viewport, ClipSpaceY::Up, Vec3(opaque(500.0f), 0.0f, 0.0f)).pixel ==
               viewport.center(),
           "a point on the view axis lands on the centre pixel");
    const Decomposition parts = decompose(Mat3x4::fromTRS(Vec3(1.0f, 2.0f, 3.0f), Quat::identity(), Vec3(2.0f, 4.0f, 8.0f)));
    expect(parts.transform.scale == Vec3(2.0f, 4.0f, 8.0f) && parts.shear == 0.0f && !parts.mirrored, "decomposition");
    expect(tryDecompose(Mat3x4::fromScale(Vec3(opaque(2.0f), 3.0f, 4.0f))).ok(), "strict decomposition");
    const SweepHit landing =
        sweep(Sphere(Vec3(0.0f, 0.0f, opaque(10.0f)), 2.0f), Vec3(0.0f, 0.0f, -16.0f), Plane(Vec3::up(), 0.0f));
    expect(landing.hit && landing.time == 0.5f && landing.normal == Vec3::up(), "swept sphere against the floor");
    const SweepHit wall = sweep(Capsule(Vec3::zero(), Vec3(0.0f, 0.0f, 10.0f), opaque(1.0f)), Vec3(8.0f, 0.0f, 0.0f),
                                Aabb(Vec3(5.0f, -5.0f, -5.0f), Vec3(9.0f, 5.0f, 15.0f)));
    expect(wall.hit && nearlyEqual(wall.time, 0.5f, 1.0e-6f) && nearlyEqual(wall.normal, -Vec3::forward(), 1.0e-6f),
           "swept capsule against a wall");

    // Physics tools: a ray prepared for a node of eight boxes, a box against the same node, a
    // joint rotation split into swing and twist, a spin integrated, the tangents of a contact.
    const f32 infinite = Constants<f32>::infinity;
    const f32 nodeLower[8] = {opaque(4.0f), infinite, 1.0f, infinite, infinite, infinite, infinite, infinite};
    const f32 nodeUpper[8] = {6.0f, -infinite, 2.0f, -infinite, -infinite, -infinite, -infinite, -infinite};
    const f32 nodeLowerYZ[8] = {-1.0f, infinite, -1.0f, infinite, infinite, infinite, infinite, infinite};
    const f32 nodeUpperYZ[8] = {1.0f, -infinite, 1.0f, -infinite, -infinite, -infinite, -infinite, -infinite};
    const ConstBoundsSoa node{nodeLower, nodeLowerYZ, nodeLowerYZ, nodeUpper, nodeUpperYZ, nodeUpperYZ};
    const RaySlabs prepared = raySlabs(Ray(Vec3::zero(), Vec3::forward()));
    f32 nodeEntries[8];
    u64 nodeMask = 0;
    expect(intersectAabbs(prepared, infinite, node, nodeEntries, &nodeMask, 8) == 2 && nodeMask == 0x05 &&
               nodeEntries[0] == 4.0f && nodeEntries[2] == 1.0f && nodeEntries[1] == infinite,
           "a prepared ray against the eight boxes of a node");
    expect(intersect(prepared, Aabb(Vec3(4.0f, -1.0f, -1.0f), Vec3(6.0f, 1.0f, 1.0f)), opaque(5.0f)).exit == 5.0f,
           "a prepared ray against one box, stopped inside it");
    expect(overlapAabbs(Aabb(Vec3(1.5f, 0.0f, 0.0f), Vec3(3.0f, 0.5f, 0.5f)), node, &nodeMask, 8) == 1 &&
               nodeMask == 0x04,
           "a box against the eight boxes of a node");
    const Quat jointTwist = Quat::fromAxisAngle(Vec3::forward(), opaque(0.5f));
    const Quat jointSwing = Quat::fromAxisAngle(Vec3::up(), 0.25f);
    const SwingTwist jointParts = swingTwist(jointSwing * jointTwist, Vec3::forward());
    expect(nearlyEqual(jointParts.twist, jointTwist, 1.0e-6f) && nearlyEqual(jointParts.swing, jointSwing, 1.0e-6f),
           "swing and twist");
    expect(nearlyEqual(integrateRotation(Quat::identity(), Vec3(0.0f, 0.0f, opaque(0.25f)), 1.0f), jointSwing, 1.0e-6f),
           "an angular velocity integrated over one step");
    const OrthonormalBasis contactBasis = orthonormalBasis(Vec3(0.0f, 0.0f, opaque(1.0f)));
    expect(contactBasis.tangent == Vec3::forward() && contactBasis.bitangent == Vec3::right(), "orthonormal basis");

    // Clusters of triangles: cube root, cone of normals, bounds of a cloud of points.
    expect(cbrt(opaque(27.0f)) == 3.0f && cbrt(opaque(-8.0)) == -2.0, "cube root");
    const f32 clusterX[3] = {opaque(10.0f), 10.0f, -10.0f};
    const f32 clusterYZ[3] = {0.0f, 0.0f, 0.0f};
    const f32 clusterRadius[3] = {1.0f, 1.0f, 1.0f};
    const f32 coneX[3] = {1.0f, -1.0f, 1.0f};
    const f32 coneCutoff[3] = {0.5f, 0.5f, 0.5f};
    u64 clusterMask = 0;
    expect(cullSpheresAndCones(Frustum{}, ConstSphereSoa{clusterX, clusterYZ, clusterYZ, clusterRadius},
                               ConstConeSoa{coneX, clusterYZ, clusterYZ, coneCutoff}, Vec3::zero(), &clusterMask,
                               3) == 2 &&
               clusterMask == 0x06,
           "the cluster that faces away is culled");
    // The same three clusters kept as records, sphere then cone, and the mask as bytes and as a list.
    const f32 clusterRecords[3][8] = {{clusterX[0], 0.0f, 0.0f, 1.0f, 1.0f, 0.0f, 0.0f, 0.5f},
                                      {clusterX[1], 0.0f, 0.0f, 1.0f, -1.0f, 0.0f, 0.0f, 0.5f},
                                      {clusterX[2], 0.0f, 0.0f, 1.0f, 1.0f, 0.0f, 0.0f, 0.5f}};
    u64 recordMask = 0;
    u8 recordBytes[3] = {9, 9, 9};
    u32 recordList[3] = {9, 9, 9};
    expect(cullSpheresAndCones(Frustum{}, ConstFloat4Records{clusterRecords[0], sizeof(clusterRecords[0])},
                               ConstFloat4Records{clusterRecords[0] + 4, sizeof(clusterRecords[0])}, Vec3::zero(),
                               &recordMask, 3) == 2 &&
               recordMask == clusterMask &&
               cullSpheres(Frustum{}, ConstFloat4Records{clusterRecords[0], sizeof(clusterRecords[0])}, &recordMask,
                           3) == 3,
           "clusters kept as records");
    visibilityToBytes(&clusterMask, 3, recordBytes);
    expect(recordBytes[0] == 0 && recordBytes[1] == 1 && recordBytes[2] == 1 &&
               visibleIndices(&clusterMask, 3, recordList) == 2 && recordList[0] == 1 && recordList[1] == 2,
           "visibility mask as bytes and as a list");
    const Aabb cloud = boundsOfPoints(ConstVec3Soa{clusterX, clusterYZ, clusterYZ}, 3);
    expect(cloud.lower == Vec3(-10.0f, 0.0f, 0.0f) && cloud.upper == Vec3(10.0f, 0.0f, 0.0f), "bounds of points");
    expect(maxDistanceSquared(ConstVec3Soa{clusterX, clusterYZ, clusterYZ}, 3, Vec3(4.0f, 0.0f, 0.0f)) == 196.0f,
           "largest squared distance");
    const u32 rangeOffsets[2] = {0, 2};
    const u32 rangeCounts[2] = {3, 1};
    Aabb rangeBoxes[2];
    f32 rangeRadii[2] = {};
    boundsOfPointRanges(ConstVec3Soa{clusterX, clusterYZ, clusterYZ}, rangeOffsets, rangeCounts, 2, rangeBoxes,
                        rangeRadii);
    expect(rangeBoxes[0] == cloud && rangeRadii[0] == 100.0f && rangeBoxes[1].lower == rangeBoxes[1].upper &&
               rangeRadii[1] == 0.0f,
           "bounds of ranges of points");
    expect(normalizeOr(Quat(0.0f, 0.0f, 0.0f, opaque(1.0e-4f)), Quat::identity(), 1.0e-3f) == Quat::identity() &&
               angularVelocityFromFrame(kOpenXrFrame, Vec3(0.0f, opaque(-2.0f), 0.0f)) == Vec3(0.0f, 0.0f, 2.0f) &&
               stableOrthonormalBasis(Vec3(0.0f, 0.0f, opaque(1.0f))).tangent == Vec3(0.0f, 1.0f, 0.0f),
           "tolerant normalisation, angular velocity across frames, stable basis");

    // What the migrations asked for: elementary functions, boxes, segments, sectors, packing.
    expect(exp2(opaque(10.0f)) == 1024.0f && log2(opaque(8.0)) == 3.0 && log10(opaque(1000.0f)) == 3.0f &&
               log1p(opaque(0.0)) == 0.0 && tanh(opaque(40.0f)) == 1.0f && ldexp(opaque(0.75), 4) == 12.0 &&
               frexp(opaque(8.0f)).exponent == 4,
           "exp2, log2, log10, log1p, tanh, ldexp, frexp");
    const Aabb zone(Vec3::zero(), Vec3(10.0f, 10.0f, 10.0f));
    expect(containsHalfOpen(zone, Vec3::zero()) && !containsHalfOpen(zone, Vec3(opaque(10.0f), 5.0f, 5.0f)) &&
               !overlapsInterior(zone, translated(zone, Vec3(10.0f, 0.0f, 0.0f))) &&
               distanceSquared(zone, translated(zone, Vec3(13.0f, 14.0f, 0.0f))) == 25.0f &&
               depthInside(zone, Vec3(1.0f, 5.0f, 8.0f)) == 1.0f,
           "half-open containment, strict overlap, box distance, depth");
    const Segment sight(Vec3(-6.0f, 5.0f, 5.0f), Vec3(opaque(26.0f), 5.0f, 5.0f));
    const Triangle wallTriangle(Vec3(10.0f, -10.0f, -10.0f), Vec3(10.0f, 30.0f, -10.0f), Vec3(10.0f, -10.0f, 30.0f));
    expect(intersect(sight, zone).entry == 0.1875f && intersect(sight, wallTriangle).hit && overlaps(wallTriangle, zone),
           "segment against box and triangle, triangle against box");
    expect(nearlyEqual(fromRotationVector(rotationVector(jointSwing)), jointSwing, 1.0e-6f) &&
               projectOnPlane(Vec3(1.0f, 2.0f, opaque(3.0f)), Vec3::up()) == Vec3(1.0f, 2.0f, 0.0f),
           "rotation vector, projection on a plane");
    const DualQuat rigid = DualQuat::fromRotationTranslation(Quat::identity(), Vec3(opaque(10.0f), 0.0f, 0.0f));
    expect(transformPoint(rigid, Vec3(1.0f, 2.0f, 3.0f)) == Vec3(11.0f, 2.0f, 3.0f), "dual quaternion");
    expect(sectorOf(DVec3(-1.0, opaque(65536.0), 0.0)) == SectorCoord{-1, 1, 0} &&
               unpackOctSnorm16(packOctSnorm16(Vec3::up())) == Vec3::up() && packSnorm16(opaque(1.0f)) == 32767 &&
               halton(opaque(1u), 2u) == 0.5f && pcgHash(opaque(1u)) != pcgHash(2u) &&
               pointFromFrame(kOpenXrFrame, Vec3(1.0f, 2.0f, opaque(-3.0f))) == Vec3(300.0f, 100.0f, 200.0f),
           "sectors, packing, Halton, counter hash, OpenXR frame");
    f32 shiftX[3] = {1.0f, 2.0f, 3.0f};
    f32 shiftYZ[3] = {0.0f, 0.0f, 0.0f};
    translatePoints(ConstVec3Soa{shiftX, shiftYZ, shiftYZ}, Vec3(opaque(10.0f), 0.0f, 0.0f),
                    Vec3Soa{shiftX, shiftYZ, shiftYZ}, 3);
    expect(shiftX[0] == 11.0f && shiftX[2] == 13.0f && shiftYZ[1] == 0.0f, "translation of separate arrays");

    // The other choice: the functions of the platform, close to the exact ones but not specified.
    expect(nearlyEqual(fast::sin(opaque(0.5f)), cyskalyr::sin(0.5f), 1.0e-6f) &&
               nearlyEqual(fast::log2(opaque(8.0)), 3.0, 1.0e-12) && fast::sinCos(opaque(0.0f)).cos == 1.0f,
           "cyskalyr::fast");

    // Random distributions, half floats, colours and curves.
    cysokl::Pcg32 rng(opaque(u64{42}));
    const Vec3 randomDirection = onUnitSphere(rng);
    expect(isNormalized(randomDirection, 1.0e-6f) && isNormalized(randomRotation(rng), 1.0e-6f), "random directions");
    expect(Half(opaque(1.5f)).toFloat() == 1.5f && Half(opaque(65520.0f)).bits == 0x7C00, "half floats");
    expect(toSrgb8(toLinear(Color8::fromRgb(0xFF8800))) == Color8(255, 136, 0, 255), "sRGB round trip");
    expect(easeOutCubic(opaque(0.5f)) == 0.875f && bezierCubic(0.0f, 1.0f, 2.0f, 3.0f, opaque(0.5f)) == 1.5f, "curves");

    if (failures == 0) {
        std::printf("[cyskalyr_no_exceptions_smoke] ok (CySkalyr %s)\n", versionString());
    }
    return failures == 0 ? 0 : 1;
}

} // namespace cyskalyr::smoke

int main() {
    return cyskalyr::smoke::run();
}
