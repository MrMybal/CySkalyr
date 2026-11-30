// CySkalyr - PhysicsToolsRegression.cpp
// Jalon 8: what a physics engine asked for. The ray prepared for many box tests (geom/Ray.h,
// geom/Intersections.h), the swing-twist decomposition and the integration of an angular velocity
// (linear/Quat.h), the orthonormal basis of a normal (linear/Vec3.h). The two batch kernels built
// on the prepared ray are in KernelParityRegression.cpp.
//
// References are independent of the code under test:
// - prepared ray: a slab test written here in f64, with divisions and an explicit case for
//   parallel rays, evaluated on a slightly grown and a slightly shrunk box (the answers that
//   depend on the last bit are set aside, then covered by exact cases);
// - swing-twist: a rotation BUILT from a known swing and a known twist must come back as them;
// - integration: the rotation of angle |w| * dt about w, built with the C library;
// - basis: the three vectors must be orthonormal and oriented like X, Y, Z.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/geom/Aabb.h"
#include "cyskalyr/geom/Intersections.h"
#include "cyskalyr/geom/Ray.h"
#include "cyskalyr/linear/Quat.h"
#include "cyskalyr/linear/Vec3.h"

#include <array>
#include <cmath>
#include <cstdio>

namespace cyskalyr::tests {

using namespace cyskalyr::test;

namespace {

// ---------------------------------------------------------------------------------------------------
// Compile time: closed-form cases
// ---------------------------------------------------------------------------------------------------
constexpr Aabb kBox{Vec3{2.0f, -1.0f, -1.0f}, Vec3{5.0f, 1.0f, 1.0f}};
constexpr RaySlabs kAlongX = raySlabs(Ray(Vec3::zero(), Vec3::unitX()));
constexpr RaySlabs kBackX = raySlabs(Ray(Vec3{10.0f, 0.0f, 0.0f}, -Vec3::unitX()));

static_assert(kAlongX.inverseDirection.x == 1.0f && kAlongX.inverseDirection.y == Constants<f32>::infinity &&
              kAlongX.inverseDirection.z == Constants<f32>::infinity);
// A zero of either sign is "parallel": +infinity, never -infinity.
static_assert(raySlabs(Ray(Vec3::zero(), Vec3{1.0f, -0.0f, 0.0f})).inverseDirection.y == Constants<f32>::infinity);
static_assert(RaySlabs{} == raySlabs(Ray{}));

static_assert(intersect(kAlongX, kBox).hit && intersect(kAlongX, kBox).entry == 2.0f &&
              intersect(kAlongX, kBox).exit == 5.0f);
static_assert(intersect(kBackX, kBox).hit && intersect(kBackX, kBox).entry == 5.0f &&
              intersect(kBackX, kBox).exit == 8.0f);
// The maximum distance: before the box, inside it, exactly on its first face.
static_assert(!intersect(kAlongX, kBox, 1.5f).hit);
static_assert(intersect(kAlongX, kBox, 3.0f).hit && intersect(kAlongX, kBox, 3.0f).exit == 3.0f);
static_assert(intersect(kAlongX, kBox, 2.0f).hit && !intersect(kAlongX, kBox, -1.0f).hit);
// From inside: the entry is 0.
static_assert(intersect(raySlabs(Ray(Vec3{3.0f, 0.0f, 0.0f}, Vec3::unitX())), kBox).entry == 0.0f);
// Behind the origin: nothing.
static_assert(!intersect(raySlabs(Ray(Vec3{6.0f, 0.0f, 0.0f}, Vec3::unitX())), kBox).hit);
// Parallel to a pair of faces: beside the box, inside the slab, and lying IN a face (closed set).
static_assert(!intersect(raySlabs(Ray(Vec3{0.0f, 1.5f, 0.0f}, Vec3::unitX())), kBox).hit);
static_assert(intersect(raySlabs(Ray(Vec3{0.0f, 0.5f, 0.0f}, Vec3::unitX())), kBox).hit);
static_assert(intersect(raySlabs(Ray(Vec3{0.0f, 1.0f, 0.0f}, Vec3::unitX())), kBox).hit);
static_assert(intersect(raySlabs(Ray(Vec3{0.0f, -1.0f, 1.0f}, Vec3::unitX())), kBox).entry == 2.0f);
// An empty box is never hit, whatever the ray; a box reduced to a point is.
static_assert(!intersect(kAlongX, Aabb{}).hit && !intersect(kBackX, Aabb{}).hit);
static_assert(!intersect(kAlongX, Aabb{Vec3{5.0f, -1.0f, -1.0f}, Vec3{2.0f, 1.0f, 1.0f}}).hit);
static_assert(intersect(kAlongX, Aabb::fromPoint(Vec3{4.0f, 0.0f, 0.0f})).entry == 4.0f);
// f64.
static_assert(intersect(raySlabs(DRay(DVec3::zero(), DVec3::unitX())), DAabb(kBox)).exit == 5.0);

// Swing and twist.
constexpr Quat kQuarterTwist = Quat::fromAxisAngle(Vec3::unitX(), Constants<f32>::halfPi);
constexpr Quat kQuarterSwing = Quat::fromAxisAngle(Vec3::unitZ(), Constants<f32>::halfPi);
static_assert(nearlyEqual(swingTwist(kQuarterTwist, Vec3::unitX()).twist, kQuarterTwist, 1.0e-6f));
static_assert(nearlyEqual(swingTwist(kQuarterTwist, Vec3::unitX()).swing, Quat::identity(), 1.0e-6f));
static_assert(nearlyEqual(swingTwist(kQuarterSwing, Vec3::unitX()).swing, kQuarterSwing, 1.0e-6f));
static_assert(swingTwist(kQuarterSwing, Vec3::unitX()).twist == Quat::identity());
static_assert(nearlyEqual(swingTwist(kQuarterSwing * kQuarterTwist, Vec3::unitX()).twist, kQuarterTwist, 1.0e-6f));
// A half turn about an axis perpendicular to the twist axis: no twist can be told apart.
static_assert(swingTwist(Quat{0.0f, 0.0f, 1.0f, 0.0f}, Vec3::unitX()).twist == Quat::identity());
static_assert(swingTwist(Quat{0.0f, 0.0f, 1.0f, 0.0f}, Vec3::unitX()).swing == Quat{0.0f, 0.0f, 1.0f, 0.0f});

// Angular velocity: a quarter turn per unit of time about +Z takes +X (forward) to +Y (right).
static_assert(nearlyEqual(integrateRotation(Quat::identity(), Vec3{0.0f, 0.0f, Constants<f32>::halfPi}, 1.0f),
                          kQuarterSwing, 1.0e-6f));
static_assert(nearlyEqual(rotate(integrateRotation(Quat::identity(), Vec3{0.0f, 0.0f, Constants<f32>::pi}, 0.5f),
                                 Vec3::unitX()),
                          Vec3::unitY(), 1.0e-6f));
static_assert(integrateRotation(kQuarterTwist, Vec3::zero(), 1.0f) == kQuarterTwist);
static_assert(integrateRotation(kQuarterTwist, Vec3::unitX(), 0.0f) == kQuarterTwist);

// Orthonormal basis: the frame itself for +Z.
static_assert(orthonormalBasis(Vec3::unitZ()).tangent == Vec3::unitX() &&
              orthonormalBasis(Vec3::unitZ()).bitangent == Vec3::unitY());
static_assert(cross(orthonormalBasis(Vec3::unitX()).tangent, orthonormalBasis(Vec3::unitX()).bitangent) ==
              Vec3::unitX());
static_assert(cross(orthonormalBasis(-Vec3::unitZ()).tangent, orthonormalBasis(-Vec3::unitZ()).bitangent) ==
              -Vec3::unitZ());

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
/// A unit direction; one time in three it is parallel to one or two pairs of faces (exact zeros).
DVec3 randomDirection(cysokl::Pcg32& rng) {
    DVec3 direction = randomUnit(rng);
    const u32 kind = rng.nextBounded(6);
    if (kind < 2) {
        const usize axis = rng.nextBounded(3);
        direction[axis] = 0.0;
        if (kind == 0) {
            direction[(axis + 1) % 3] = 0.0;
        }
        direction = normalizeOr(direction, DVec3::unitX());
    }
    return direction;
}
DAabb randomBox(cysokl::Pcg32& rng, const DVec3& center) {
    const DVec3 half{randomRange(rng, 0.5, 60.0), randomRange(rng, 0.5, 60.0), randomRange(rng, 0.5, 60.0)};
    return {center - half, center + half};
}

Vec3 opaqueVec(const Vec3& v) {
    return {opaque(v.x), opaque(v.y), opaque(v.z)};
}
Quat opaqueQuat(const Quat& q) {
    return {opaque(q.x), opaque(q.y), opaque(q.z), opaque(q.w)};
}

// ---------------------------------------------------------------------------------------------------
// Prepared ray against a box
// ---------------------------------------------------------------------------------------------------
struct ReferenceSpan {
    bool hit = false;
    f64 entry = 0.0;
    f64 exit = 0.0;
};

/// The slab test, written the long way: divisions, and an explicit case for parallel rays.
ReferenceSpan referenceSlabs(const DVec3& origin, const DVec3& direction, const DAabb& box, f64 maxDistance) {
    f64 entry = 0.0;
    f64 exit = maxDistance;
    for (usize axis = 0; axis < 3; ++axis) {
        if (box.lower[axis] > box.upper[axis]) {
            return {};
        }
        if (direction[axis] == 0.0) {
            if (origin[axis] < box.lower[axis] || origin[axis] > box.upper[axis]) {
                return {};
            }
            continue;
        }
        const f64 a = (box.lower[axis] - origin[axis]) / direction[axis];
        const f64 b = (box.upper[axis] - origin[axis]) / direction[axis];
        entry = std::fmax(entry, std::fmin(a, b));
        exit = std::fmin(exit, std::fmax(a, b));
    }
    if (entry > exit) {
        return {};
    }
    return {true, entry, exit};
}

struct SlabStats {
    int hits = 0;
    int misses = 0;
    int borderline = 0;
    f64 worstError = 0.0;
};

/// Compares the prepared ray, in precision T, with the reference evaluated in f64 on the same
/// (already rounded) inputs.
template <Real T> void checkPreparedRay(u64 seed, f64 margin, f64 absTolerance, f64 relTolerance, SlabStats& stats) {
    cysokl::Pcg32 rng(seed);
    for (int round = 0; round < 60000 / kWorkDivisor; ++round) {
        const DVec3 wideOrigin = randomVec3(rng, 400.0);
        const DVec3 wideDirection = randomDirection(rng);
        const f64 travel = randomRange(rng, 0.0, 700.0);
        const DVec3 scatter = randomVec3(rng, 90.0);
        const DAabb wideBox = randomBox(rng, wideOrigin + wideDirection * travel + scatter);
        const bool bounded = rng.nextBounded(3) != 0;
        const f64 wideMax = randomRange(rng, 0.0, 900.0);

        const TVec3<T> origin(wideOrigin);
        const TVec3<T> direction = normalizeOr(TVec3<T>(wideDirection), TVec3<T>::unitX());
        const TAabb<T> box(wideBox);
        const T maxDistance = bounded ? static_cast<T>(wideMax) : Constants<T>::infinity;
        const TRayInterval<T> span = intersect(raySlabs(TRay<T>(origin, direction)), box, maxDistance);

        // The same inputs, exactly, in f64.
        const DVec3 o(origin);
        const DVec3 d(direction);
        const DAabb b(box);
        const f64 limit = static_cast<f64>(maxDistance);
        const ReferenceSpan reference = referenceSlabs(o, d, b, limit);
        const ReferenceSpan grown = referenceSlabs(o, d, inflated(b, margin), limit + margin);
        const ReferenceSpan shrunk = referenceSlabs(o, d, inflated(b, -margin), limit - margin);
        if (grown.hit != shrunk.hit) {
            ++stats.borderline; // the answer depends on the last bits: covered by the exact cases
            continue;
        }
        if (!CHECK(span.hit == reference.hit)) {
            continue;
        }
        if (!span.hit) {
            ++stats.misses;
            continue;
        }
        ++stats.hits;
        const f64 entryError = std::fabs(static_cast<f64>(span.entry) - reference.entry);
        const f64 exitError = std::fabs(static_cast<f64>(span.exit) - reference.exit);
        CHECK(absTolerance + relTolerance * std::fabs(reference.entry) >= entryError);
        CHECK(absTolerance + relTolerance * std::fabs(reference.exit) >= exitError);
        stats.worstError = std::fmax(stats.worstError, std::fmax(entryError, exitError));
        // The contract of the interval itself.
        CHECK(span.entry >= T(0) && span.exit >= span.entry && maxDistance >= span.exit);
    }
}

CYSKALYR_TEST(PreparedRayMatchesTheSlabTest) {
    SlabStats wide;
    checkPreparedRay<f64>(0x51AB5ull, 1.0e-7, 1.0e-9, 1.0e-12, wide);
    SlabStats single;
    checkPreparedRay<f32>(0x51AB6ull, 2.0e-2, 2.0e-3, 4.0e-6, single);
    std::printf("       prepared ray, f64: %d hits, %d misses, %d borderline; worst distance error %.3g\n", wide.hits,
                wide.misses, wide.borderline, wide.worstError);
    std::printf("       prepared ray, f32: %d hits, %d misses, %d borderline; worst distance error %.3g\n",
                single.hits, single.misses, single.borderline, single.worstError);
    for (const SlabStats& stats : {wide, single}) {
        CHECK(stats.hits * 20 > stats.misses && stats.misses * 20 > stats.hits); // both outcomes are exercised
        CHECK(stats.hits + stats.misses > 20 * stats.borderline);
    }
}

struct SlabCase {
    Vec3 origin;
    Vec3 direction;
    Aabb box;
    f32 maxDistance;
};

constexpr f32 kFar = Constants<f32>::infinity;
constexpr Aabb kUnitBox{Vec3{-1.0f, -1.0f, -1.0f}, Vec3{1.0f, 1.0f, 1.0f}};
// Rays whose answer rests on the last bit or on the handling of 0 * infinity: on faces, along
// edges, through corners, with zeros of both signs, against flat and empty boxes.
constexpr SlabCase kSlabCases[] = {
    {{-3.0f, 1.0f, 0.0f}, {1.0f, 0.0f, 0.0f}, kUnitBox, kFar},      // in the face y = +1
    {{-3.0f, -1.0f, 0.0f}, {1.0f, -0.0f, 0.0f}, kUnitBox, kFar},    // in the face y = -1, direction -0
    {{-3.0f, 1.0f, 1.0f}, {1.0f, 0.0f, -0.0f}, kUnitBox, kFar},     // along an edge
    {{-3.0f, 1.0f, -1.0f}, {1.0f, 0.0f, 0.0f}, kUnitBox, 1.5f},     // along an edge, stopped before it
    {{-3.0f, 1.0000001f, 0.0f}, {1.0f, 0.0f, 0.0f}, kUnitBox, kFar}, // one ulp outside the face
    {{-3.0f, 0.99999994f, 0.0f}, {1.0f, 0.0f, 0.0f}, kUnitBox, kFar}, // one ulp inside
    {{-3.0f, -1.0f, 0.0f}, {0.6f, 0.8f, 0.0f}, kUnitBox, kFar},     // passes beside an edge
    {{-2.0f, -2.0f, -2.0f}, {0.57735026f, 0.57735026f, 0.57735026f}, kUnitBox, kFar}, // through two corners
    {{1.0f, 1.0f, 1.0f}, {0.57735026f, 0.57735026f, 0.57735026f}, kUnitBox, kFar},    // starts ON a corner, leaving
    {{1.0f, 1.0f, 1.0f}, {-0.57735026f, -0.57735026f, -0.57735026f}, kUnitBox, kFar}, // starts on a corner, entering
    {{3.0f, 0.0f, 0.0f}, {-1.0f, 0.0f, 0.0f}, kUnitBox, 2.0f},      // reaches the face exactly at maxDistance
    {{3.0f, 0.0f, 0.0f}, {-1.0f, 0.0f, 0.0f}, kUnitBox, 1.9999999f}, // one ulp short
    {{0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 1.0f}, kUnitBox, 0.0f},       // inside, no distance to travel
    {{0.0f, 0.0f, 5.0f}, {0.0f, 0.0f, 1.0f}, kUnitBox, kFar},       // behind the origin
    {{-3.0f, 0.5f, 0.5f}, {1.0f, 0.0f, 0.0f}, {{0.0f, 0.5f, 0.5f}, {0.0f, 0.5f, 0.5f}}, kFar}, // a point
    {{-3.0f, 0.5f, 0.5f}, {1.0f, 0.0f, 0.0f}, {{0.0f, 0.0f, 0.5f}, {4.0f, 1.0f, 0.5f}}, kFar}, // a flat box, in it
    {{-3.0f, 0.5f, 0.6f}, {1.0f, 0.0f, 0.0f}, {{0.0f, 0.0f, 0.5f}, {4.0f, 1.0f, 0.5f}}, kFar}, // beside it
    {{-3.0f, 0.0f, 0.0f}, {1.0f, 0.0f, 0.0f}, Aabb{}, kFar},        // the empty box
    {{0.0f, 0.0f, 0.0f}, {0.0f, 1.0f, 0.0f}, Aabb{}, kFar},
    {{-3.0f, 0.0f, 0.0f}, {1.0f, 0.0f, 0.0f}, {{1.0f, -1.0f, -1.0f}, {-1.0f, 1.0f, 1.0f}}, kFar}, // inverted on x
    {{0.0f, 0.0f, 0.0f}, {1.0f, 0.0f, 0.0f}, {{-1.0f, 1.0f, -1.0f}, {1.0f, -1.0f, 1.0f}}, kFar},  // inverted on y
    {{1.0e6f, 2.0e6f, -3.0e6f}, {-0.26726124f, -0.5345225f, 0.8017837f}, kUnitBox, kFar},         // from far away
    {{-3.0f, 0.0f, 0.0f}, {1.0f, 1.0e-30f, 0.0f}, kUnitBox, kFar},  // nearly parallel: a huge inverse
    {{-3.0f, 2.0f, 0.0f}, {1.0f, 1.0e-30f, 0.0f}, kUnitBox, kFar},
};
constexpr usize kSlabCaseCount = sizeof(kSlabCases) / sizeof(kSlabCases[0]);

constexpr RayInterval evaluate(const SlabCase& c) {
    return intersect(raySlabs(Ray(c.origin, c.direction)), c.box, c.maxDistance);
}
constexpr std::array<RayInterval, kSlabCaseCount> kSlabExpected = [] {
    std::array<RayInterval, kSlabCaseCount> results{};
    for (usize i = 0; i < kSlabCaseCount; ++i) {
        results[i] = evaluate(kSlabCases[i]);
    }
    return results;
}();
// The outcomes that are part of the contract.
static_assert(kSlabExpected[0].hit && kSlabExpected[1].hit && kSlabExpected[2].hit && !kSlabExpected[3].hit);
static_assert(!kSlabExpected[4].hit && kSlabExpected[5].hit && !kSlabExpected[6].hit);
static_assert(kSlabExpected[8].hit && kSlabExpected[8].entry == 0.0f && kSlabExpected[9].hit);
static_assert(kSlabExpected[10].hit && kSlabExpected[10].entry == 2.0f && !kSlabExpected[11].hit);
static_assert(kSlabExpected[12].hit && kSlabExpected[12].exit == 0.0f && !kSlabExpected[13].hit);
static_assert(kSlabExpected[14].hit && kSlabExpected[14].entry == 3.0f && kSlabExpected[14].exit == 3.0f);
static_assert(kSlabExpected[15].hit && !kSlabExpected[16].hit);
static_assert(!kSlabExpected[17].hit && !kSlabExpected[18].hit && !kSlabExpected[19].hit && !kSlabExpected[20].hit);
static_assert(kSlabExpected[22].hit && !kSlabExpected[23].hit);

CYSKALYR_TEST(PreparedRayIsTheSameAtCompileTimeAndRunTime) {
    int hits = 0;
    for (usize i = 0; i < kSlabCaseCount; ++i) {
        const SlabCase& c = kSlabCases[i];
        const Ray ray(opaqueVec(c.origin), opaqueVec(c.direction));
        const Aabb box{opaqueVec(c.box.lower), opaqueVec(c.box.upper)};
        const RayInterval span = intersect(raySlabs(ray), box, opaque(c.maxDistance));
        CHECK(span.hit == kSlabExpected[i].hit);
        CHECK_BITS(span.entry, kSlabExpected[i].entry);
        CHECK_BITS(span.exit, kSlabExpected[i].exit);
        hits += span.hit ? 1 : 0;
        // The plain ray agrees on every one of these (it divides, but none of them is a tie that
        // a rounded inverse could flip, the huge ones excepted).
        if (i < 22) {
            CHECK(intersect(ray, box).hit == span.hit || c.maxDistance != kFar);
        }
    }
    CHECK(hits > 8 && static_cast<int>(kSlabCaseCount) - hits > 8);
    // NaN: never a hit through maxDistance, and never a crash anywhere else.
    CHECK(!intersect(kAlongX, kBox, opaque(Constants<f32>::nan)).hit);
}

// ---------------------------------------------------------------------------------------------------
// Swing and twist
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(SwingTwistReturnsWhatTheRotationWasBuiltFrom) {
    cysokl::Pcg32 rng(0x5717ull);
    f64 worst = 0.0;
    f32 worstSingle = 0.0f;
    for (int round = 0; round < 40000 / kWorkDivisor; ++round) {
        const DVec3 axis = randomUnit(rng);
        const DOrthonormalBasis basis = orthonormalBasis(axis);
        const f64 heading = randomRange(rng, 0.0, 2.0 * Constants<f64>::pi);
        const DVec3 swingAxis = basis.tangent * std::cos(heading) + basis.bitangent * std::sin(heading);
        // The swing stays away from the half turn, where the twist is not defined.
        const f64 swingAngle = randomRange(rng, 0.0, 0.95 * Constants<f64>::pi);
        const f64 twistAngle = randomRange(rng, -Constants<f64>::pi, Constants<f64>::pi);
        const DQuat builtSwing = DQuat::fromAxisAngle(normalize(swingAxis), swingAngle);
        const DQuat builtTwist = DQuat::fromAxisAngle(axis, twistAngle);
        const DQuat rotation = builtSwing * builtTwist;

        const DSwingTwist parts = swingTwist(rotation, axis);
        // Component by component: the decomposition is unique once the swing has w >= 0.
        CHECK(nearlyEqual(parts.swing, builtSwing, 1.0e-11, 0.0));
        CHECK(nearlyEqual(parts.twist, builtTwist, 1.0e-11, 0.0));
        CHECK(nearlyEqual(parts.swing * parts.twist, rotation, 1.0e-13, 0.0));
        CHECK(parts.swing.w >= 0.0);
        CHECK(isNormalized(parts.swing) && isNormalized(parts.twist));
        // The twist turns about the axis, the swing about a perpendicular.
        CHECK(1.0e-12 >= length(cross(parts.twist.xyz(), axis)));
        CHECK(1.0e-12 >= std::fabs(dot(parts.swing.xyz(), axis)));
        // The twist angle read back, as documented.
        const f64 readBack = 2.0 * std::atan2(dot(parts.twist.xyz(), axis), parts.twist.w);
        CHECK(1.0e-10 >= std::fabs(readBack - twistAngle));
        worst = std::fmax(worst, std::fabs(dot(parts.swing, builtSwing) - 1.0));
        // The opposite quaternion is the same rotation: same swing, opposite twist.
        const DSwingTwist opposite = swingTwist(-rotation, axis);
        CHECK(nearlyEqual(opposite.swing, parts.swing, 1.0e-13, 0.0));
        CHECK(nearlyEqual(opposite.twist, -parts.twist, 1.0e-13, 0.0));

        // f32, on the rounded inputs.
        const Quat single(rotation);
        const Vec3 singleAxis = normalize(Vec3(axis));
        const SwingTwist singleParts = swingTwist(normalize(single), singleAxis);
        CHECK(nearlyEqual(singleParts.swing, Quat(builtSwing), 2.0e-5f, 0.0f));
        CHECK(nearlyEqual(singleParts.twist, Quat(builtTwist), 2.0e-5f, 0.0f));
        worstSingle = (max)(worstSingle, abs(dot(singleParts.swing, Quat(builtSwing)) - 1.0f));
    }
    std::printf("       swing-twist: worst loss of the swing, f64 %.3g, f32 %.3g\n", worst,
                static_cast<f64>(worstSingle));

    // The half turn about a perpendicular axis, at run time, and its neighbourhood.
    const Quat halfTurn = opaqueQuat(Quat{0.0f, 0.0f, 1.0f, 0.0f});
    const SwingTwist undefined = swingTwist(halfTurn, Vec3::unitX());
    CHECK(undefined.twist == Quat::identity() && undefined.swing == halfTurn);
    const SwingTwist nearby = swingTwist(normalize(Quat{1.0e-4f, 0.0f, 1.0f, 2.0e-4f}), Vec3::unitX());
    CHECK(isNormalized(nearby.twist) && isNormalized(nearby.swing));
    CHECK(sameRotation(nearby.swing * nearby.twist, normalize(Quat{1.0e-4f, 0.0f, 1.0f, 2.0e-4f})));
}

// ---------------------------------------------------------------------------------------------------
// Angular velocity
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(IntegrationFollowsAConstantSpin) {
    cysokl::Pcg32 rng(0x1A7Eull);
    f64 worst = 0.0;
    f64 worstSteps = 0.0;
    for (int round = 0; round < 30000 / kWorkDivisor; ++round) {
        const DQuat start = randomRotation(rng);
        const DVec3 axis = randomUnit(rng);
        const f64 rate = randomRange(rng, 0.0, 40.0); // radians per second
        const f64 dt = randomRange(rng, 1.0e-4, 0.1);
        const DVec3 velocity = axis * rate;

        // The rotation of rate * dt about the axis, built with the C library.
        const f64 halfAngle = 0.5 * rate * dt;
        const DQuat delta{axis.x * std::sin(halfAngle), axis.y * std::sin(halfAngle), axis.z * std::sin(halfAngle),
                          std::cos(halfAngle)};
        const DQuat expected = delta * start;
        const DQuat result = integrateRotation(start, velocity, dt);
        CHECK(nearlyEqual(result, expected, 1.0e-12, 0.0));
        CHECK(isNormalized(result, 1.0e-14));
        worst = std::fmax(worst, std::fabs(dot(result, expected) - 1.0));

        // A constant spin: sixteen small steps make the same turn as one large step.
        DQuat stepped = start;
        for (int step = 0; step < 16; ++step) {
            stepped = integrateRotation(stepped, velocity, dt / 16.0);
        }
        CHECK(nearlyEqual(stepped, result, 1.0e-12, 0.0));
        worstSteps = std::fmax(worstSteps, std::fabs(dot(stepped, result) - 1.0));

        // A velocity given in the body's frame, as documented.
        const DQuat local = integrateRotation(start, rotate(start, velocity), dt);
        CHECK(nearlyEqual(local, start * delta, 1.0e-12, 0.0));

        // f32.
        const Quat single = integrateRotation(normalize(Quat(start)), Vec3(velocity), static_cast<f32>(dt));
        CHECK(sameRotation(single, Quat(expected), 1.0e-5f));
        CHECK(isNormalized(single, 1.0e-6f));
    }
    std::printf("       integration: worst loss against the built rotation %.3g, sixteen steps against one %.3g\n",
                worst, worstSteps);

    // Nothing to integrate: the very same quaternion, not a renormalised copy.
    const Quat start = opaqueQuat(normalize(Quat{0.1f, -0.7f, 0.3f, 0.6f}));
    CHECK(integrateRotation(start, Vec3::zero(), opaque(1.0f)) == start);
    CHECK(integrateRotation(start, opaqueVec(Vec3{3.0f, 1.0f, -2.0f}), 0.0f) == start);
    CHECK(integrateRotation(start, opaqueVec(Vec3{1.0e-30f, 0.0f, 0.0f}), 1.0e-10f) == start);
    CHECK(integrateRotation(start, opaqueVec(Vec3{Constants<f32>::infinity, 0.0f, 0.0f}), 1.0f) == start);
    CHECK(integrateRotation(start, opaqueVec(Vec3{Constants<f32>::nan, 0.0f, 0.0f}), 1.0f) == start);
    // A very small turn still turns, in the right direction (sin(x) / x is not lost).
    const DQuat small = integrateRotation(DQuat::identity(), DVec3{0.0, 0.0, 1.0e-9}, 1.0);
    CHECK(nearlyEqual(small.z, 0.5e-9, 1.0e-24, 1.0e-12) && small.w == 1.0);
}

// ---------------------------------------------------------------------------------------------------
// Orthonormal basis
// ---------------------------------------------------------------------------------------------------
template <Real T> f64 basisError(const TVec3<T>& normal) {
    const TOrthonormalBasis<T> basis = orthonormalBasis(normal);
    const DVec3 n(normal);
    const DVec3 t(basis.tangent);
    const DVec3 b(basis.bitangent);
    f64 error = std::fabs(length(t) - 1.0);
    error = std::fmax(error, std::fabs(length(b) - 1.0));
    error = std::fmax(error, std::fabs(dot(t, b)));
    error = std::fmax(error, std::fabs(dot(t, n)));
    error = std::fmax(error, std::fabs(dot(b, n)));
    // Oriented like X, Y, Z.
    error = std::fmax(error, length(cross(t, b) - n));
    return error;
}

CYSKALYR_TEST(OrthonormalBasisIsOrthonormal) {
    cysokl::Pcg32 rng(0xBA515ull);
    f64 worst = 0.0;
    f64 worstSingle = 0.0;
    for (int round = 0; round < 200000 / kWorkDivisor; ++round) {
        DVec3 normal = randomUnit(rng);
        const u32 kind = rng.nextBounded(8);
        if (kind == 0) { // on the seam z == 0, where the two halves of the construction meet
            normal.z = rng.nextBool() ? 0.0 : -0.0;
            normal = normalizeOr(normal, DVec3::unitX());
        } else if (kind == 1) { // next to the poles
            const f64 tilt = randomRange(rng, -1.0e-6, 1.0e-6);
            const f64 pole = rng.nextBool() ? 1.0 : -1.0;
            normal = normalize(DVec3{tilt, tilt * 0.5, pole});
        }
        worst = std::fmax(worst, basisError(normal));
        worstSingle = std::fmax(worstSingle, basisError(normalize(Vec3(normal))));
    }
    for (const Vec3& axis : {Vec3::unitX(), Vec3::unitY(), Vec3::unitZ(), -Vec3::unitX(), -Vec3::unitY(),
                             -Vec3::unitZ(), Vec3{0.0f, 0.0f, -0.0f}}) {
        if (isNormalized(axis)) {
            CHECK_EQ(basisError(opaqueVec(axis)), 0.0); // exact on the axes
        }
    }
    std::printf("       orthonormal basis: worst error f64 %.3g, f32 %.3g\n", worst, worstSingle);
    CHECK(4.0e-15 >= worst);
    CHECK(1.0e-6 >= worstSingle);
}

// ---------------------------------------------------------------------------------------------------
// The same results everywhere
// ---------------------------------------------------------------------------------------------------
void addQuat(Digest& digest, const Quat& q) {
    digest.add(q.x);
    digest.add(q.y);
    digest.add(q.z);
    digest.add(q.w);
}
void addVec(Digest& digest, const Vec3& v) {
    digest.add(v.x);
    digest.add(v.y);
    digest.add(v.z);
}

CYSKALYR_TEST(ResultsAreTheSameEverywhere) {
    cysokl::Pcg32 rng(0xD16E57ull);
    Digest digest;
    int hits = 0;
    for (int round = 0; round < 4000; ++round) {
        const Vec3 origin(randomVec3(rng, 400.0));
        const Vec3 direction = normalizeOr(Vec3(randomDirection(rng)), Vec3::unitX());
        const f64 travel = randomRange(rng, 0.0, 700.0);
        const DVec3 scatter = randomVec3(rng, 90.0);
        const Aabb box(randomBox(rng, DVec3(origin) + DVec3(direction) * travel + scatter));
        const f32 maxDistance = static_cast<f32>(randomRange(rng, 0.0, 900.0));
        const RaySlabs slabs = raySlabs(Ray(origin, direction));
        addVec(digest, slabs.inverseDirection);
        const RayInterval span = intersect(slabs, box, maxDistance);
        digest.add(u64{span.hit ? 1u : 0u});
        digest.add(span.entry);
        digest.add(span.exit);
        hits += span.hit ? 1 : 0;

        const Quat rotation = normalize(Quat(randomRotation(rng)));
        const Vec3 axis = normalize(Vec3(randomUnit(rng)));
        const SwingTwist parts = swingTwist(rotation, axis);
        addQuat(digest, parts.swing);
        addQuat(digest, parts.twist);

        const Vec3 velocity(randomVec3(rng, 30.0));
        const f32 dt = static_cast<f32>(randomRange(rng, 1.0e-3, 0.05));
        addQuat(digest, integrateRotation(rotation, velocity, dt));

        const OrthonormalBasis basis = orthonormalBasis(axis);
        addVec(digest, basis.tangent);
        addVec(digest, basis.bitangent);
    }
    std::printf("       physics tools: %d ray hits of 4000, digest 0x%016llX\n", hits,
                static_cast<unsigned long long>(digest.value()));
    CHECK(hits > 400 && 3600 > hits);
    CHECK_EQ(digest.value(), u64{0xB76AE17B2B95E39Cull}); // identical on every platform
}

} // namespace

} // namespace cyskalyr::tests

int main(int argc, char** argv) {
    return cyskalyr::test::runAll("cyskalyr_physics_tools_regression", argc, argv);
}
