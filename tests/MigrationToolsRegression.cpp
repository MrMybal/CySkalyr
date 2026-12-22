// CySkalyr - MigrationToolsRegression.cpp
// Jalon 10: what the ten migration audits asked for. Box helpers (geom/Aabb.h), triangle against
// box and the segment queries (geom/Triangle.h, geom/Intersections.h), rotation vectors
// (linear/Quat.h), dual quaternions (linear/DualQuat.h), sectors (lwc/Sectors.h), GPU packing
// (extra/Packing.h, extra/Half.h), counter-based random numbers and Halton (random/Sequences.h),
// the OpenXR frame. The elementary functions are in ScalarMathRegression.cpp and the translation
// kernel in KernelParityRegression.cpp.
//
// References are independent of the code under test:
// - box helpers: the same quantities written from the centres and half extents, or face by face;
// - triangle against box: the distance between the two, from the closest-point functions of
//   Jalon 7 (twelve edges of the box against the triangle, three edges of the triangle against
//   the box), with the answers that rest on the last bit set aside;
// - segments: the ray queries, whose distances are the parameter times the length;
// - rotation vectors and dual quaternions: the rotation or the motion they were built from;
// - packing: decode(encode(v)) against v; sectors: the position must come back.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/conventions/CoordinateSystems.h"
#include "cyskalyr/extra/Half.h"
#include "cyskalyr/extra/Packing.h"
#include "cyskalyr/geom/Aabb.h"
#include "cyskalyr/geom/Intersections.h"
#include "cyskalyr/geom/Ray.h"
#include "cyskalyr/geom/Triangle.h"
#include "cyskalyr/linear/DualQuat.h"
#include "cyskalyr/linear/Quat.h"
#include "cyskalyr/linear/Vec3.h"
#include "cyskalyr/lwc/Sectors.h"
#include "cyskalyr/random/Distributions.h"
#include "cyskalyr/random/Sequences.h"

#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

namespace cyskalyr::tests {

using namespace cyskalyr::test;

namespace {

// ---------------------------------------------------------------------------------------------------
// Compile time: closed-form cases
// ---------------------------------------------------------------------------------------------------
constexpr Aabb kCell{Vec3{0.0f, 0.0f, 0.0f}, Vec3{10.0f, 10.0f, 10.0f}};

// Half-open: the lower faces belong to the box, the upper ones to its neighbour.
static_assert(containsHalfOpen(kCell, Vec3{0.0f, 0.0f, 0.0f}) && containsHalfOpen(kCell, Vec3{5.0f, 0.0f, 9.5f}));
static_assert(!containsHalfOpen(kCell, Vec3{10.0f, 5.0f, 5.0f}) && contains(kCell, Vec3{10.0f, 5.0f, 5.0f}));
static_assert(containsHalfOpen(translated(kCell, Vec3{10.0f, 0.0f, 0.0f}), Vec3{10.0f, 5.0f, 5.0f}));
// Touching boxes overlap, but not in volume.
static_assert(overlaps(kCell, translated(kCell, Vec3{10.0f, 0.0f, 0.0f})));
static_assert(!overlapsInterior(kCell, translated(kCell, Vec3{10.0f, 0.0f, 0.0f})));
static_assert(overlapsInterior(kCell, translated(kCell, Vec3{9.0f, 9.0f, 9.0f})) && !overlapsInterior(kCell, Aabb{}));
static_assert(distanceSquared(kCell, translated(kCell, Vec3{13.0f, 14.0f, 0.0f})) == 25.0f);
static_assert(distanceSquared(kCell, translated(kCell, Vec3{10.0f, 0.0f, 0.0f})) == 0.0f);
static_assert(distanceSquared(kCell, translated(kCell, Vec3{-5.0f, 3.0f, 3.0f})) == 0.0f);
static_assert(depthInside(kCell, Vec3{5.0f, 5.0f, 5.0f}) == 5.0f && depthInside(kCell, Vec3{1.0f, 5.0f, 8.0f}) == 1.0f);
static_assert(depthInside(kCell, Vec3{10.0f, 5.0f, 5.0f}) == 0.0f && depthInside(kCell, Vec3{12.0f, 5.0f, 5.0f}) == -2.0f);

// Segments: the results are parameters, 0 at `a` and 1 at `b`.
constexpr Segment kThrough{Vec3{-6.0f, 5.0f, 5.0f}, Vec3{26.0f, 5.0f, 5.0f}}; // 32 long: exact parameters
static_assert(intersect(kThrough, kCell).hit && intersect(kThrough, kCell).entry == 0.1875f &&
              intersect(kThrough, kCell).exit == 0.5f);
static_assert(!intersect(Segment{Vec3{-6.0f, 5.0f, 5.0f}, Vec3{-1.0f, 5.0f, 5.0f}}, kCell).hit); // stops short
static_assert(intersect(Segment{Vec3{-8.0f, 5.0f, 5.0f}, Vec3{0.0f, 5.0f, 5.0f}}, kCell).entry == 1.0f); // ends on a face
static_assert(intersect(Segment{Vec3{5.0f, 5.0f, 5.0f}, Vec3{6.0f, 5.0f, 5.0f}}, kCell).exit == 1.0f);    // inside
static_assert(intersect(Segment{Vec3{5.0f, 5.0f, 5.0f}, Vec3{5.0f, 5.0f, 5.0f}}, kCell).hit);            // a point
static_assert(!intersect(kThrough, Aabb{}).hit);
static_assert(intersect(raySlabs(kThrough), kCell, 1.0f).entry == 0.1875f);

constexpr Triangle kWall{Vec3{10.0f, -10.0f, -10.0f}, Vec3{10.0f, 30.0f, -10.0f}, Vec3{10.0f, -10.0f, 30.0f}};
static_assert(intersect(kThrough, kWall).hit && nearlyEqual(intersect(kThrough, kWall).distance, 0.5f, 1.0e-6f));
static_assert(!intersect(Segment{kThrough.a, Vec3{9.0f, 5.0f, 5.0f}}, kWall).hit); // stops before the wall
static_assert(!intersect(Segment{Vec3{0.0f, 40.0f, 40.0f}, Vec3{20.0f, 40.0f, 40.0f}}, kWall).hit); // beside it
static_assert(intersect(kThrough, kWall).frontFace != intersect(Segment{kThrough.b, kThrough.a}, kWall).frontFace);
static_assert(!intersect(Segment{Vec3{10.0f, 0.0f, 0.0f}, Vec3{10.0f, 5.0f, 5.0f}}, kWall).hit); // lies in the plane

// Triangle against box.
static_assert(overlaps(kWall, kCell) && overlaps(kCell, kWall)); // touches the face x = 10
static_assert(!overlaps(Triangle{Vec3{11.0f, 0.0f, 0.0f}, Vec3{11.0f, 5.0f, 0.0f}, Vec3{11.0f, 0.0f, 5.0f}}, kCell));
static_assert(overlaps(Triangle{Vec3{1.0f, 1.0f, 1.0f}, Vec3{2.0f, 1.0f, 1.0f}, Vec3{1.0f, 2.0f, 1.0f}}, kCell)); // inside
// A large triangle that cuts the box without any vertex in it.
static_assert(overlaps(Triangle{Vec3{-50.0f, -50.0f, 5.0f}, Vec3{70.0f, -50.0f, 5.0f}, Vec3{5.0f, 90.0f, 5.0f}}, kCell));
// Its bounds meet those of the box, but the triangle passes beside the corner (only the plane of
// the triangle separates them).
static_assert(!overlaps(Triangle{Vec3{15.0f, 8.0f, 8.0f}, Vec3{8.0f, 15.0f, 8.0f}, Vec3{8.0f, 8.0f, 15.0f}}, kCell));
static_assert(!overlaps(kWall, Aabb{}));

// Rotation vectors.
constexpr Quat kQuarterTurn = Quat::fromAxisAngle(Vec3::unitZ(), Constants<f32>::halfPi);
static_assert(nearlyEqual(rotationVector(kQuarterTurn), Vec3{0.0f, 0.0f, Constants<f32>::halfPi}, 1.0e-6f));
static_assert(nearlyEqual(rotationVector(-kQuarterTurn), Vec3{0.0f, 0.0f, Constants<f32>::halfPi}, 1.0e-6f));
static_assert(rotationVector(Quat::identity()) == Vec3::zero() && fromRotationVector(Vec3::zero()) == Quat::identity());
static_assert(nearlyEqual(fromRotationVector(Vec3{0.0f, 0.0f, Constants<f32>::halfPi}), kQuarterTurn, 1.0e-6f));

// Vectors.
static_assert(projectOnPlane(Vec3{1.0f, 2.0f, 3.0f}, Vec3::unitZ()) == Vec3{1.0f, 2.0f, 0.0f});
static_assert(normalizeOr(Vec3{0.3f, 0.0f, 0.0f}, Vec3::unitY(), 0.5f) == Vec3::unitY());
static_assert(normalizeOr(Vec3{3.0f, 0.0f, 0.0f}, Vec3::unitY(), 0.5f) == Vec3::unitX());
static_assert(normalizeOr(Vec3{0.5f, 0.0f, 0.0f}, Vec3::unitY(), 0.5f) == Vec3::unitY()); // not greater than

// OpenXR: one metre to the right, two up, three in front of the user (-z).
static_assert(pointFromFrame(kOpenXrFrame, Vec3{1.0f, 2.0f, -3.0f}) == Vec3{300.0f, 100.0f, 200.0f});
static_assert(pointToFrame(kOpenXrFrame, Vec3{300.0f, 100.0f, 200.0f}) == Vec3{1.0f, 2.0f, -3.0f});

// Halves.
static_assert(packHalf2x16(1.0f, -2.0f) == 0xC0003C00u && unpackHalf2x16(0xC0003C00u) == Vec2{1.0f, -2.0f});
static_assert(halfUlp(1.0f) == 0x1.0p-10f && halfUlp(-1.0f) == 0x1.0p-10f && halfUlp(0.0f) == 0x1.0p-24f);
static_assert(halfUlp(65504.0f) == 32.0f && halfUlp(1.0e6f) == Constants<f32>::infinity);

// Sectors of 2^16 cm.
static_assert(sectorOf(DVec3{0.0, 0.0, 0.0}) == SectorCoord{0, 0, 0});
static_assert(sectorOf(DVec3{-1.0, 65536.0, 131071.5}) == SectorCoord{-1, 1, 1});
static_assert(sectorOrigin(SectorCoord{-1, 1, 2}) == DVec3{-65536.0, 65536.0, 131072.0});
static_assert(localInSector(DVec3{-1.0, 65536.0, 131071.5}, SectorCoord{-1, 1, 1}) == Vec3{65535.0f, 0.0f, 65535.5f});
static_assert(worldFromSector(SectorCoord{-1, 1, 1}, Vec3{65535.0f, 0.0f, 65535.5f}) == DVec3{-1.0, 65536.0, 131071.5});
static_assert(sectorShift(SectorCoord{0, 0, 0}, SectorCoord{1, 0, -1}) == Vec3{-65536.0f, 0.0f, 65536.0f});
static_assert(SectorCoord{1, 9, 9} > SectorCoord{0, 99, 99} && SectorCoord{1, 2, 3} + SectorCoord{1, 1, 1} == SectorCoord{2, 3, 4});
static_assert(sectorOf(DVec3{1.0e30, -1.0e30, 0.0}).x == std::numeric_limits<i64>::max());

// Normalised integers and octahedral vectors.
static_assert(packSnorm16(1.0f) == 32767 && packSnorm16(-1.0f) == -32767 && packSnorm16(0.5f) == 16384);
static_assert(packSnorm16(7.0f) == 32767 && packSnorm16(Constants<f32>::nan) == 0 && unpackSnorm16(-32768) == -1.0f);
static_assert(packUnorm8(0.5f) == 128 && packUnorm8(-3.0f) == 0 && unpackUnorm8(255) == 1.0f && packSnorm8(-1.0f) == -127);
static_assert(packUnorm16(1.0f) == 65535 && unpackSnorm8(-128) == -1.0f && unpackSnorm16x2(packSnorm16x2(Vec2{1.0f, -1.0f})) == Vec2{1.0f, -1.0f});
static_assert(octEncode(Vec3::unitZ()) == Vec2{0.0f, 0.0f} && octDecode(Vec2{0.0f, 0.0f}) == Vec3::unitZ());
static_assert(octEncode(-Vec3::unitZ()) == Vec2{1.0f, 1.0f} && octDecode(Vec2{1.0f, 1.0f}) == -Vec3::unitZ());
static_assert(octDecode(octEncode(Vec3::unitX())) == Vec3::unitX() && octDecode(octEncode(-Vec3::unitY())) == -Vec3::unitY());
static_assert(unpackOctSnorm16(packOctSnorm16(Vec3::unitX())) == Vec3::unitX());

// Halton: the digits mirrored around the point.
static_assert(halton(0, 2) == 0.0f && halton(1, 2) == 0.5f && halton(2, 2) == 0.25f && halton(3, 2) == 0.75f);
static_assert(halton(1, 3) == 0x1.555556p-2f && halton(3, 3) == 0x1.c71c72p-4f && halton2D(2) == Vec2{0.25f, 0x1.555556p-1f});

// Dual quaternions.
constexpr DualQuat kStep = DualQuat::fromRotationTranslation(kQuarterTurn, Vec3{10.0f, 0.0f, 0.0f});
static_assert(nearlyEqual(transformPoint(kStep, Vec3::unitX()), Vec3{10.0f, 1.0f, 0.0f}, 1.0e-5f));
static_assert(nearlyEqual(kStep.translation(), Vec3{10.0f, 0.0f, 0.0f}, 1.0e-5f));
static_assert(transformPoint(DualQuat::identity(), Vec3{1.0f, 2.0f, 3.0f}) == Vec3{1.0f, 2.0f, 3.0f});
static_assert(nearlyEqual(transformPoint(conjugate(kStep) * kStep, Vec3{1.0f, 2.0f, 3.0f}), Vec3{1.0f, 2.0f, 3.0f}, 1.0e-5f));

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
DAabb randomBox(cysokl::Pcg32& rng, const DVec3& center, f64 size) {
    const DVec3 half{randomRange(rng, 0.5, size), randomRange(rng, 0.5, size), randomRange(rng, 0.5, size)};
    return {center - half, center + half};
}

// ---------------------------------------------------------------------------------------------------
// Box helpers
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(BoxHelpersAgreeWithTheirDefinitions) {
    cysokl::Pcg32 rng(0xB0Cull);
    int apart = 0;
    int sharing = 0;
    for (int round = 0; round < 60000 / kWorkDivisor; ++round) {
        const DVec3 centerA = randomVec3(rng, 100.0);
        const DAabb a = randomBox(rng, centerA, 30.0);
        const DVec3 offset = randomVec3(rng, 70.0);
        const DAabb b = randomBox(rng, centerA + offset, 30.0);
        const DVec3 point = centerA + randomVec3(rng, 45.0);

        // The gap between two boxes, from their centres and half extents.
        const DVec3 between = abs(b.center() - a.center()) - (a.extents() + b.extents());
        const DVec3 gap = (max)(between, DVec3::zero());
        const f64 expectedGap = lengthSquared(gap);
        CHECK(nearlyEqual(distanceSquared(a, b), expectedGap, 1.0e-9, 1.0e-12));
        CHECK_BITS(distanceSquared(a, b), distanceSquared(b, a));
        apart += expectedGap > 0.0 ? 1 : 0;
        // Sharing a volume: the common part has one.
        const bool volume = (max)(between.x, between.y, between.z) < -1.0e-9;
        const bool touching = std::fabs((max)(between.x, between.y, between.z)) <= 1.0e-9;
        if (!touching) {
            CHECK(overlapsInterior(a, b) == volume);
            CHECK(overlapsInterior(a, b) == (intersection(a, b).volume() > 0.0));
        }
        sharing += volume ? 1 : 0;

        // Depth: the distance to the nearest of the six faces, signed.
        f64 expectedDepth = Constants<f64>::infinity;
        for (usize axis = 0; axis < 3; ++axis) {
            expectedDepth = std::fmin(expectedDepth, point[axis] - a.lower[axis]);
            expectedDepth = std::fmin(expectedDepth, a.upper[axis] - point[axis]);
        }
        CHECK_BITS(depthInside(a, point), expectedDepth);
        CHECK((depthInside(a, point) >= 0.0) == contains(a, point));
        if (depthInside(a, point) > 0.0) {
            CHECK(containsHalfOpen(a, point));
        }
    }
    CHECK(apart > 2000 / kWorkDivisor && sharing > 2000 / kWorkDivisor);

    // A grid of unit cells: every point, the ones on shared faces included, is in exactly one.
    int owners = 0;
    int points = 0;
    for (int round = 0; round < 20000 / kWorkDivisor; ++round) {
        const bool onGrid = rng.nextBounded(3) == 0;
        const f64 x = randomRange(rng, -3.0, 3.0);
        const f64 y = randomRange(rng, -3.0, 3.0);
        const f64 z = randomRange(rng, -3.0, 3.0);
        const DVec3 point{onGrid ? floor(x) : x, y, onGrid ? floor(z) : z};
        ++points;
        for (int i = -4; i < 4; ++i) {
            for (int j = -4; j < 4; ++j) {
                for (int k = -4; k < 4; ++k) {
                    const DVec3 corner{static_cast<f64>(i), static_cast<f64>(j), static_cast<f64>(k)};
                    owners += containsHalfOpen(DAabb{corner, corner + DVec3{1.0, 1.0, 1.0}}, point) ? 1 : 0;
                }
            }
        }
    }
    CHECK_EQ(owners, points);
}

// ---------------------------------------------------------------------------------------------------
// Triangle against box
// ---------------------------------------------------------------------------------------------------
/// The distance between a triangle and a box, from the closest-point functions: an edge of the
/// box against the triangle, or an edge of the triangle against the box (a flat shape and a convex
/// solid that meet do so on one of those).
f64 triangleBoxDistance(const DTriangle& triangle, const DAabb& box) {
    f64 best = Constants<f64>::infinity;
    for (usize edge = 0; edge < 12; ++edge) {
        best = std::fmin(best, closestPoints(detail::boxEdge(box.lower, box.upper, edge), triangle).distanceSquared());
    }
    const DVec3 vertices[3] = {triangle.a, triangle.b, triangle.c};
    for (usize i = 0; i < 3; ++i) {
        best = std::fmin(best, closestPoints(DSegment{vertices[i], vertices[(i + 1) % 3]}, box).distanceSquared());
    }
    return std::sqrt(best);
}

CYSKALYR_TEST(TriangleBoxOverlapMatchesTheDistance) {
    cysokl::Pcg32 rng(0x7A1Bull);
    int together = 0;
    int separate = 0;
    int borderline = 0;
    for (int round = 0; round < 40000 / kWorkDivisor; ++round) {
        const DVec3 center = randomVec3(rng, 100.0);
        const DAabb box = randomBox(rng, center, 20.0);
        const DVec3 near = center + randomVec3(rng, 30.0);
        const f64 spread = randomRange(rng, 1.0, 40.0);
        const DVec3 a = near + randomVec3(rng, spread);
        const DVec3 b = near + randomVec3(rng, spread);
        const DVec3 c = near + randomVec3(rng, spread);
        const DTriangle triangle{a, b, c};
        const f64 distance = triangleBoxDistance(triangle, box);
        if (distance > 1.0e-7 && 1.0e-3 > distance) {
            ++borderline; // grazing: the answer rests on the last bits
            continue;
        }
        const bool expected = 1.0e-7 >= distance;
        CHECK(overlaps(triangle, box) == expected);
        CHECK(overlaps(box, triangle) == expected);
        // f32, on the rounded shapes: a centimetre apart is far beyond its rounding.
        if (distance > 1.0e-2) {
            CHECK(!overlaps(Triangle(triangle), Aabb(box)));
        }
        together += expected ? 1 : 0;
        separate += expected ? 0 : 1;
    }
    std::printf("       triangle / box: %d overlapping, %d apart, %d grazing set aside\n", together, separate, borderline);
    CHECK(together > 4000 / kWorkDivisor && separate > 4000 / kWorkDivisor && together + separate > 50 * borderline);

    // Degenerate triangles are tested as the segment or the point they are.
    const DAabb unit{DVec3{-1.0, -1.0, -1.0}, DVec3{1.0, 1.0, 1.0}};
    const DVec3 inside{0.2, 0.3, -0.4};
    const DVec3 outside{3.0, 0.0, 0.0};
    CHECK(overlaps(DTriangle{inside, inside, inside}, unit) && !overlaps(DTriangle{outside, outside, outside}, unit));
    CHECK(overlaps(DTriangle{outside, -outside, outside}, unit));                           // a segment through the box
    CHECK(!overlaps(DTriangle{outside, outside + DVec3{0.0, 5.0, 0.0}, outside}, unit));    // a segment beside it
    CHECK(overlaps(DTriangle{DVec3{1.0, 0.0, 0.0}, DVec3{5.0, 0.0, 0.0}, DVec3{5.0, 1.0, 0.0}}, unit)); // a vertex on a face
}

// ---------------------------------------------------------------------------------------------------
// Segments
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(SegmentQueriesMatchTheRayQueries) {
    cysokl::Pcg32 rng(0x5E6ull);
    int boxHits = 0;
    int triangleHits = 0;
    int compared = 0;
    for (int round = 0; round < 60000 / kWorkDivisor; ++round) {
        const DVec3 from = randomVec3(rng, 100.0);
        const DVec3 target = from + randomVec3(rng, 80.0);
        const DAabb box = randomBox(rng, target, 25.0);
        const DVec3 a = target + randomVec3(rng, 40.0);
        const DVec3 b = target + randomVec3(rng, 40.0);
        const DVec3 c = target + randomVec3(rng, 40.0);
        const DTriangle triangle{a, b, c};
        const f64 reach = randomRange(rng, 0.2, 2.0);
        const DSegment segment{from, from + (target - from) * reach};
        const f64 len = segment.length();
        if (!(len > 1.0e-3)) {
            continue;
        }
        const DRay ray = DRay::fromTo(segment.a, segment.b);
        ++compared;

        // Box: the ray's distances are the segment's parameters times its length.
        const TRayInterval<f64> alongRay = intersect(ray, box);
        const TRayInterval<f64> alongSegment = intersect(segment, box);
        const bool boxGrazing = alongRay.hit && std::fabs(alongRay.entry - len) < 1.0e-6;
        if (!boxGrazing) {
            const bool expected = alongRay.hit && len >= alongRay.entry;
            CHECK(alongSegment.hit == expected);
            if (expected && alongSegment.hit) {
                CHECK(nearlyEqual(alongSegment.entry * len, alongRay.entry, 1.0e-9, 1.0e-12));
                CHECK(nearlyEqual(alongSegment.exit * len, std::fmin(alongRay.exit, len), 1.0e-9, 1.0e-12));
                CHECK(alongSegment.entry >= 0.0 && alongSegment.exit >= alongSegment.entry && 1.0 >= alongSegment.exit);
                // The prepared form, stopped at 1, says the same.
                const TRayInterval<f64> prepared = intersect(raySlabs(segment), box, 1.0);
                CHECK(prepared.hit && nearlyEqual(prepared.entry, alongSegment.entry, 1.0e-12, 1.0e-12));
                ++boxHits;
            }
        }

        // Triangle.
        const TTriangleHit<f64> rayHit = intersect(ray, triangle);
        const TTriangleHit<f64> segmentHit = intersect(segment, triangle);
        const bool triangleGrazing = rayHit.hit && std::fabs(rayHit.distance - len) < 1.0e-6;
        const bool onAnEdge = rayHit.hit && (1.0e-9 > rayHit.u || 1.0e-9 > rayHit.v || rayHit.u + rayHit.v > 1.0 - 1.0e-9);
        if (!triangleGrazing && !onAnEdge) {
            const bool expected = rayHit.hit && len >= rayHit.distance;
            if (rayHit.hit || segmentHit.hit) {
                CHECK(segmentHit.hit == expected);
            }
            if (expected && segmentHit.hit) {
                CHECK(nearlyEqual(segmentHit.distance * len, rayHit.distance, 1.0e-8, 1.0e-10));
                CHECK(nearlyEqual(segmentHit.u, rayHit.u, 1.0e-9, 1.0e-9) && nearlyEqual(segmentHit.v, rayHit.v, 1.0e-9, 1.0e-9));
                CHECK(segmentHit.frontFace == rayHit.frontFace);
                // The crossing point is on the triangle.
                const DVec3 point = segment.pointAt(segmentHit.distance);
                CHECK(1.0e-9 >= distance(closestPoint(triangle, point), point));
                ++triangleHits;
            }
        }
    }
    std::printf("       segments: %d cases, %d box hits, %d triangle hits\n", compared, boxHits, triangleHits);
    CHECK(boxHits > 5000 / kWorkDivisor && triangleHits > 500 / kWorkDivisor && compared > boxHits + 5000 / kWorkDivisor);
}

// ---------------------------------------------------------------------------------------------------
// Rotation vectors
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(RotationVectorsRoundTrip) {
    cysokl::Pcg32 rng(0x406ull);
    f64 worst = 0.0;
    for (int round = 0; round < 60000 / kWorkDivisor; ++round) {
        const DVec3 axis = randomUnit(rng);
        const u32 kind = rng.nextBounded(8);
        const f64 uniform = randomRange(rng, 0.0, 0.999 * Constants<f64>::pi);
        const f64 tinyMantissa = 1.0 + rng.nextDouble();
        const f64 tiny = std::ldexp(tinyMantissa, rng.rangeInt(-60, -5));
        const f64 angle = kind == 0 ? tiny : uniform;
        const DVec3 built = axis * angle;
        const DQuat q = DQuat::fromAxisAngle(axis, angle);

        const DVec3 back = rotationVector(q);
        CHECK(nearlyEqual(back, built, 1.0e-12, 1.0e-12));
        CHECK(nearlyEqual(rotationVector(-q), built, 1.0e-12, 1.0e-12)); // the same rotation
        CHECK(Constants<f64>::pi + 1.0e-12 >= length(back));
        const DQuat again = fromRotationVector(built);
        CHECK(nearlyEqual(again, q, 1.0e-14, 0.0));
        CHECK(isNormalized(again));
        worst = std::fmax(worst, length(back - built));

        // Integrating a velocity is a rotation vector applied on the left.
        const DQuat start = randomRotation(rng);
        const DVec3 velocity = randomVec3(rng, 20.0);
        const f64 dt = randomRange(rng, 1.0e-3, 0.05);
        const DQuat expected = normalize(fromRotationVector(velocity * dt) * start);
        CHECK(nearlyEqual(integrateRotation(start, velocity, dt), expected, 1.0e-15, 0.0));
        // The difference of two orientations, as a vector, brings one onto the other.
        const DQuat other = randomRotation(rng);
        const DVec3 difference = rotationVector(other * conjugate(start));
        CHECK(sameRotation(fromRotationVector(difference) * start, other, 1.0e-12));

        // f32.
        const Vec3 single = rotationVector(normalize(Quat(q)));
        CHECK(nearlyEqual(single, Vec3(built), 2.0e-5f, 2.0e-5f));
    }
    std::printf("       rotation vectors: worst loss %.3g\n", worst);
    // A half turn has a rotation vector of length pi; vectors too short to have a direction.
    CHECK(nearlyEqual(length(rotationVector(DQuat{0.0, 1.0, 0.0, 0.0})), Constants<f64>::pi, 1.0e-15, 0.0));
    CHECK((fromRotationVector(DVec3{1.0e-200, 0.0, 0.0}) == DQuat{0.5e-200, 0.0, 0.0, 1.0}));
    CHECK(fromRotationVector(DVec3{Constants<f64>::infinity, 0.0, 0.0}) == DQuat::identity());
}

// ---------------------------------------------------------------------------------------------------
// Dual quaternions
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(DualQuaternionsMoveLikeTheirParts) {
    cysokl::Pcg32 rng(0xD0A1ull);
    for (int round = 0; round < 40000 / kWorkDivisor; ++round) {
        const DQuat rotationA = randomRotation(rng);
        const DVec3 translationA = randomVec3(rng, 500.0);
        const DQuat rotationB = randomRotation(rng);
        const DVec3 translationB = randomVec3(rng, 500.0);
        const DVec3 point = randomVec3(rng, 100.0);
        const DDualQuat a = DDualQuat::fromRotationTranslation(rotationA, translationA);
        const DDualQuat b = DDualQuat::fromRotationTranslation(rotationB, translationB);

        CHECK(nearlyEqual(transformPoint(a, point), rotate(rotationA, point) + translationA, 1.0e-10, 1.0e-12));
        CHECK(nearlyEqual(a.translation(), translationA, 1.0e-10, 1.0e-12));
        CHECK(a.rotation() == rotationA && nearlyEqual(transformVector(a, point), rotate(rotationA, point), 1.0e-12, 0.0));
        CHECK(1.0e-10 >= std::fabs(dot(a.real, a.dual))); // unit: the two parts are orthogonal
        // a * b applies b first.
        CHECK(nearlyEqual(transformPoint(a * b, point), transformPoint(a, transformPoint(b, point)), 1.0e-9, 1.0e-12));
        CHECK(nearlyEqual(transformPoint(conjugate(a), transformPoint(a, point)), point, 1.0e-9, 1.0e-12));

        // A multiple of a dual quaternion is the same motion once normalised.
        const f64 factor = randomRange(rng, 0.1, 9.0);
        const DDualQuat scaled{a.real * factor, a.dual * factor};
        CHECK(nearlyEqual(transformPoint(normalize(scaled), point), transformPoint(a, point), 1.0e-9, 1.0e-12));

        // A blend is a rigid motion, whatever the signs of what is blended.
        const f64 weight = randomRange(rng, 0.0, 1.0);
        const DDualQuat sum = accumulate(accumulate(DDualQuat::zero(), a, weight, a), b, 1.0 - weight, a);
        const DDualQuat flipped{-b.real, -b.dual};
        const DDualQuat sumFlipped = accumulate(accumulate(DDualQuat::zero(), a, weight, a), flipped, 1.0 - weight, a);
        if (lengthSquared(sum.real) > 1.0e-3) {
            const DDualQuat blended = normalize(sum);
            CHECK(isNormalized(blended.real) && 1.0e-12 >= std::fabs(dot(blended.real, blended.dual)));
            CHECK(nearlyEqual(transformPoint(normalize(sumFlipped), point), transformPoint(blended, point), 1.0e-9, 1.0e-12));
            // Lengths are preserved: the blend does not shrink.
            const DVec3 other = point + randomUnit(rng) * 10.0;
            CHECK(nearlyEqual(distance(transformPoint(blended, point), transformPoint(blended, other)), 10.0, 1.0e-9, 0.0));
        }
        // All the weight on one of them gives that one back.
        CHECK(nearlyEqual(transformPoint(normalize(accumulate(DDualQuat::zero(), b, 1.0, b)), point),
                          transformPoint(b, point), 1.0e-9, 1.0e-12));

        const DualQuat single = DualQuat::fromRotationTranslation(normalize(Quat(rotationA)), Vec3(translationA));
        CHECK(nearlyEqual(transformPoint(single, Vec3(point)), Vec3(transformPoint(a, point)), 2.0e-3f, 2.0e-5f));
    }
    CHECK(normalize(DualQuat::zero()) == DualQuat::identity());
}

// ---------------------------------------------------------------------------------------------------
// Sectors
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(SectorsTileTheWorld) {
    cysokl::Pcg32 rng(0x5EC7ull);
    for (int round = 0; round < 100000 / kWorkDivisor; ++round) {
        const f64 scale = std::ldexp(1.0, rng.rangeInt(8, 46)); // up to 7e13 cm: beyond the orbit of Neptune
        const u32 kind = rng.nextBounded(8);
        DVec3 world = randomVec3(rng, scale);
        if (kind == 0) { // exactly on the faces of sectors
            world = DVec3{floor(world.x / kDefaultSectorSize) * kDefaultSectorSize, world.y,
                          floor(world.z / kDefaultSectorSize) * kDefaultSectorSize};
        }
        // The default size is a power of two: everything is exact.
        const SectorCoord sector = sectorOf(world);
        const DVec3 origin = sectorOrigin(sector);
        const DVec3 exactLocal = world - origin;
        CHECK(exactLocal.x >= 0.0 && kDefaultSectorSize > exactLocal.x && exactLocal.y >= 0.0 &&
              kDefaultSectorSize > exactLocal.y && exactLocal.z >= 0.0 && kDefaultSectorSize > exactLocal.z);
        CHECK(containsHalfOpen(DAabb{origin, origin + DVec3{kDefaultSectorSize, kDefaultSectorSize, kDefaultSectorSize}}, world));
        const Vec3 local = localInSector(world, sector);
        CHECK(local == (min)(Vec3(exactLocal), Vec3(nextDown(65536.0f))));
        // Back to the world: within the f32 rounding of a local position (2^16 * 2^-24 cm).
        CHECK(0.01 >= distance(worldFromSector(sector, local), world));
        // Seen from the neighbour, the same point is one sector further.
        const SectorCoord neighbour = sector + SectorCoord{1, 0, -1};
        CHECK(nearlyEqual(localInSector(world, neighbour), local + sectorShift(sector, neighbour), 0.02f, 0.0f));
        CHECK((sectorShift(sector, neighbour) == Vec3{-65536.0f, 0.0f, 65536.0f}));
        CHECK(sector.hash() != neighbour.hash() && neighbour > sector);

        // Any other size: the point is in its sector up to the rounding of the division.
        const f64 size = randomRange(rng, 100.0, 5.0e5);
        const SectorCoord odd = sectorOf(world, size);
        const DVec3 oddLocal = world - sectorOrigin(odd, size);
        const f64 slack = 1.0e-9 * (scale + size);
        CHECK(oddLocal.x >= -slack && size + slack > oddLocal.x && oddLocal.z >= -slack && size + slack > oddLocal.z);
    }
}

CYSKALYR_TEST(LocalPositionsStayInTheirSector) {
    // Positions a hair below and on the faces of the sectors, of any size: the local position is in
    // [0, size) on each axis, so that an index of cell made from it is in its table.
    static_assert(localInSector(DVec3{65535.999, -1.0e-6, -1.0e-300}, SectorCoord{0, -1, -1}) == Vec3(65535.996f));
    static_assert(localInSector(DVec3{65536.0, 65535.999, 0.0}, SectorCoord{0, -1, 1}) ==
                  Vec3{65536.0f, 131072.0f, -65536.0f}); // seen from other sectors: as it is
    cysokl::Pcg32 rng(0x4237ull);
    int raised = 0;
    int below = 0;
    f64 worst = 0.0;
    for (int i = 0; i < 60000; ++i) {
        const f64 size = i % 3 == 0 ? kDefaultSectorSize
                                    : (i % 3 == 1 ? static_cast<f64>(1 + rng.nextU32() % 5000u) * 0.1 : randomRange(rng, 1.0, 5.0e5));
        DVec3 world;
        for (usize axis = 0; axis < 3; ++axis) {
            const f64 face = static_cast<f64>(static_cast<i64>(rng.nextU32() % 2001u) - 1000) * size;
            world[axis] = face - (rng.nextDouble() > 0.3 ? size * std::pow(10.0, randomRange(rng, -20.0, 0.0)) : 0.0);
        }
        const SectorCoord sector = sectorOf(world, size);
        const Vec3 local = localInSector(world, sector, size);
        const DVec3 exact = world - sectorOrigin(sector, size);
        for (usize axis = 0; axis < 3; ++axis) {
            CHECK(local[axis] >= 0.0f && size > static_cast<f64>(local[axis]));
            raised += static_cast<f64>(static_cast<f32>(exact[axis])) >= size ? 1 : 0;
            below += 0.0 > exact[axis] ? 1 : 0;
            worst = (max)(worst, std::fabs(static_cast<f64>(local[axis]) - exact[axis]) / size);
        }
        // From the next sector the same point is where the shift says, however it was rounded.
        const Vec3 fromNext = localInSector(world, sector + SectorCoord{1, 1, 1}, size);
        CHECK(0.0f >= maxComponent(fromNext));
    }
    std::printf("       sectors: %d of 180000 coordinates round up to the size, %d fall below 0; local off by %.2g of the size\n",
                raised, below, worst);
    CHECK(raised > 1000 && 1.3e-7 >= worst);
}

namespace {

/// floor(world / size) on one axis, written with the C library only: the definition of sectorOf.
i64 referenceSectorAxis(f64 world, f64 size) {
    const f64 floored = std::floor(world / size);
    if (std::isnan(floored)) {
        return 0;
    }
    if (floored >= 0x1.0p63) {
        return std::numeric_limits<i64>::max();
    }
    if (floored <= -0x1.0p63) {
        return std::numeric_limits<i64>::min();
    }
    return static_cast<i64>(floored);
}

} // namespace

CYSKALYR_TEST(SectorOfIsTheFloorOfTheDivision) {
    // sectorOf converts in one step since 0.7.0; its results are those of the definition, for
    // positions of every magnitude (not finite ones included) and for sizes that are not powers
    // of two.
    cysokl::Pcg32 rng(0x5EC70ull);
    const f64 sizes[] = {kDefaultSectorSize, 100.0, 0.3, 1.0e-3, 3.7e5, 12800.0, 0x1.0p40};
    int wrong = 0;
    const int count = 400000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const f64 size = sizes[i % 7];
        const f64 wx = randomBitsF64(rng);
        const f64 scale = randomLogUniform(rng, -4, 70);
        const f64 wy = randomRange(rng, -1.0, 1.0) * scale;
        // On a face of a sector, and one step on each side of it.
        const f64 face = std::floor(randomRange(rng, -1.0e6, 1.0e6)) * size;
        const int side = rng.rangeInt(-1, 1);
        const f64 wz = side == 0 ? face : (side > 0 ? nextUp(face) : nextDown(face));
        const DVec3 world{opaque(wx), opaque(wy), opaque(wz)};
        const SectorCoord sector = sectorOf(world, size);
        const SectorCoord expected{referenceSectorAxis(world.x, size), referenceSectorAxis(world.y, size),
                                   referenceSectorAxis(world.z, size)};
        if (!(sector == expected) && ++wrong <= 5) {
            std::fprintf(stderr, "  sectorOf mismatch at (%a, %a, %a), size %a\n", world.x, world.y, world.z, size);
        }
    }
    CHECK_EQ(wrong, 0);
}

// ---------------------------------------------------------------------------------------------------
// Packing
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(PackingRoundTrips) {
    // Every code of the normalised formats comes back (-32768 and -128 are the second names of -1).
    int wrong = 0;
    for (int code = -32768; code <= 32767; ++code) {
        const i16 back = packSnorm16(opaque(unpackSnorm16(static_cast<i16>(code))));
        wrong += back == (code == -32768 ? -32767 : code) ? 0 : 1;
    }
    for (int code = 0; code <= 65535; ++code) {
        wrong += packUnorm16(opaque(unpackUnorm16(static_cast<u16>(code)))) == code ? 0 : 1;
    }
    for (int code = -128; code <= 127; ++code) {
        wrong += packSnorm8(opaque(unpackSnorm8(static_cast<i8>(code)))) == (code == -128 ? -127 : code) ? 0 : 1;
    }
    for (int code = 0; code <= 255; ++code) {
        wrong += packUnorm8(opaque(unpackUnorm8(static_cast<u8>(code)))) == code ? 0 : 1;
    }
    CHECK_EQ(wrong, 0);
    // Rounding to the nearest code: the error is at most half a step.
    cysokl::Pcg32 rng(0x9AC4ull);
    f64 worstStep = 0.0;
    f64 worstExact = 0.0;
    f64 worstPacked = 0.0;
    for (int round = 0; round < 200000 / kWorkDivisor; ++round) {
        const f32 value = static_cast<f32>(randomRange(rng, -1.0, 1.0));
        worstStep = std::fmax(worstStep, std::fabs(static_cast<f64>(unpackSnorm16(packSnorm16(value))) - static_cast<f64>(value)) * 32767.0);

        Vec3 unit = normalize(Vec3(randomUnit(rng)));
        const u32 kind = rng.nextBounded(8);
        if (kind == 0) { // on the fold z == 0 and on the axes of the octahedron
            unit = normalizeOr(Vec3{unit.x, unit.y, rng.nextBool() ? 0.0f : -0.0f}, Vec3::unitX());
        } else if (kind == 1) {
            unit = normalizeOr(Vec3{0.0f, unit.y, unit.z}, Vec3::unitZ());
        }
        const Vec2 encoded = octEncode(unit);
        CHECK(1.0f >= abs(encoded.x) && 1.0f >= abs(encoded.y));
        const Vec3 exact = octDecode(encoded);
        const Vec3 packed = unpackOctSnorm16(packOctSnorm16(unit));
        CHECK(isNormalized(exact, 1.0e-6f) && isNormalized(packed, 1.0e-6f));
        worstExact = std::fmax(worstExact, static_cast<f64>(angleBetween(exact, unit)));
        worstPacked = std::fmax(worstPacked, static_cast<f64>(angleBetween(packed, unit)));
    }
    std::printf("       packing: SNORM16 error %.3f step; octahedral %.3g rad exact, %.3g rad in 32 bits\n", worstStep,
                worstExact, worstPacked);
    CHECK(0.5 + 1.0e-3 >= worstStep);
    CHECK(2.0e-6 >= worstExact);
    CHECK(7.0e-5 >= worstPacked); // 0.004 degree
}

// ---------------------------------------------------------------------------------------------------
// Counter-based random numbers, Halton
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(CounterRandomDoesNotDependOnTheOrder) {
    // Draw n of a stream is a function of (seed, key, subkey, n): two streams read in any order
    // agree with the same streams read alone.
    CounterRng first{7u, 100u};
    CounterRng second{7u, 101u};
    std::vector<u32> firstAlone(64);
    std::vector<u32> secondAlone(64);
    for (u32 n = 0; n < 64; ++n) {
        firstAlone[n] = pcgHash(7u, 100u, 0u, n);
        secondAlone[n] = pcgHash(7u, 101u, 0u, n);
    }
    int wrong = 0;
    for (u32 n = 0; n < 64; ++n) {
        const u32 b = second.nextU32();
        const u32 a = first.nextU32();
        wrong += a == firstAlone[n] && b == secondAlone[n] ? 0 : 1;
    }
    CHECK_EQ(wrong, 0);
    CHECK(firstAlone != secondAlone);

    // The three names are the first three arguments of the hash and the draw is the fourth: what
    // a shader computes for (emitter, particle, tick, draw). A stream may start at any draw.
    CounterRng perTick{7u, 100u, 9u};
    CounterRng resumed{7u, 100u, 9u, 40u};
    int unlikeTheHash = 0;
    for (u32 n = 0; n < 64; ++n) {
        const u32 draw = perTick.nextU32();
        unlikeTheHash += draw == pcgHash(7u, 100u, 9u, n) ? 0 : 1;
        if (n >= 40) {
            unlikeTheHash += resumed.nextU32() == draw ? 0 : 1;
        }
    }
    CHECK_EQ(unlikeTheHash, 0);
    CHECK(perTick.counter == 64u && resumed.counter == 64u);
    CounterRng wide{1u, 2u, 3u};
    const u64 high = pcgHash(1u, 2u, 3u, 0u);
    const u64 low = pcgHash(1u, 2u, 3u, 1u);
    CHECK_EQ(wide.nextU64(), (high << 32) | low);

    // The stream feeds every distribution: uniform numbers, and directions on the sphere.
    CounterRng rng{0xC0FFEEu, 3u};
    f64 sum = 0.0;
    DVec3 mean{};
    const int count = 200000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const f32 u = uniform01(rng);
        CHECK(u >= 0.0f && 1.0f > u);
        sum += static_cast<f64>(u);
        mean = mean + DVec3(onUnitSphere(rng));
    }
    const f64 standardError = 0.2887 / std::sqrt(static_cast<f64>(count));
    CHECK(5.0 * standardError >= std::fabs(sum / count - 0.5));
    CHECK(0.02 > length(mean) / count); // the directions average out
    CHECK(unitFloat(0xFFFFFFFFu) == 0x1.fffffep-1f && unitFloat(0u) == 0.0f);

    // Halton, base 2: the first 2^k points fall one in each of 2^k equal intervals.
    for (u32 bits = 1; bits <= 10; ++bits) {
        const u32 cells = 1u << bits;
        std::vector<int> filled(cells, 0);
        for (u32 index = 0; index < cells; ++index) {
            const f32 value = halton(index, 2u);
            CHECK(value >= 0.0f && 1.0f > value);
            ++filled[static_cast<usize>(value * static_cast<f32>(cells))];
        }
        int uneven = 0;
        for (const int n : filled) {
            uneven += n == 1 ? 0 : 1;
        }
        CHECK_EQ(uneven, 0);
    }
    // Base 3, against the same fraction formed in f64, and the largest index.
    f64 worst = 0.0;
    for (u32 index = 0; index < 20000; index += 7) {
        f64 expected = 0.0;
        f64 weight = 1.0 / 3.0;
        for (u32 rest = index; rest != 0; rest /= 3) {
            expected += weight * static_cast<f64>(rest % 3);
            weight /= 3.0;
        }
        worst = std::fmax(worst, std::fabs(static_cast<f64>(halton(index, 3u)) - expected));
    }
    CHECK(6.0e-8 >= worst);
    // The largest index: still below 1, where a plain rounding would give 1.
    CHECK(halton(0xFFFFFFFFu, 2u) == 0x1.fffffep-1f);
    CHECK(1.0f > halton(0xFFFFFFFFu, 3u) && 1.0f > halton(0xFFFFFFFFu, 7u));
}

// ---------------------------------------------------------------------------------------------------
// The same results everywhere
// ---------------------------------------------------------------------------------------------------
void addVec(Digest& digest, const Vec3& v) {
    digest.add(v.x);
    digest.add(v.y);
    digest.add(v.z);
}
void addQuat(Digest& digest, const Quat& q) {
    digest.add(q.x);
    digest.add(q.y);
    digest.add(q.z);
    digest.add(q.w);
}

CYSKALYR_TEST(ResultsAreTheSameEverywhere) {
    cysokl::Pcg32 rng(0x10A110ull);
    Digest digest;
    int overlapping = 0;
    for (int round = 0; round < 4000; ++round) {
        const DVec3 center = randomVec3(rng, 100.0);
        const Aabb box(randomBox(rng, center, 20.0));
        const Aabb other(randomBox(rng, center + randomVec3(rng, 40.0), 20.0));
        const Vec3 point(center + randomVec3(rng, 30.0));
        const Vec3 a(center + randomVec3(rng, 40.0));
        const Vec3 b(center + randomVec3(rng, 40.0));
        const Vec3 c(center + randomVec3(rng, 40.0));
        const Triangle triangle{a, b, c};
        const Segment segment{point, Vec3(center + randomVec3(rng, 60.0))};

        digest.add(distanceSquared(box, other));
        digest.add(depthInside(box, point));
        digest.add(u64{containsHalfOpen(box, point) ? 1u : 0u} + u64{overlapsInterior(box, other) ? 2u : 0u} +
                   u64{overlaps(triangle, box) ? 4u : 0u});
        overlapping += overlaps(triangle, box) ? 1 : 0;
        const RayInterval span = intersect(segment, box);
        digest.add(u64{span.hit ? 1u : 0u});
        digest.add(span.entry);
        digest.add(span.exit);
        const TriangleHit hit = intersect(segment, triangle);
        digest.add(u64{hit.hit ? 1u : 0u});
        digest.add(hit.distance);

        const Quat rotation = normalize(Quat(randomRotation(rng)));
        const Vec3 turn = rotationVector(rotation);
        addVec(digest, turn);
        addQuat(digest, fromRotationVector(turn));
        addVec(digest, projectOnPlane(point, normalize(Vec3(randomUnit(rng)))));

        const DualQuat motion = DualQuat::fromRotationTranslation(rotation, point);
        const DualQuat blended = normalize(accumulate(accumulate(DualQuat::zero(), motion, 0.25f, motion),
                                                      DualQuat::identity(), 0.75f, motion));
        addVec(digest, transformPoint(blended, a));

        const Vec3 unit = normalize(Vec3(randomUnit(rng)));
        digest.add(u64{packOctSnorm16(unit)});
        addVec(digest, unpackOctSnorm16(packOctSnorm16(unit)));
        digest.add(u64{packHalf2x16(point.x, point.y)});
        digest.add(halfUlp(point.z));

        const DVec3 world = randomVec3(rng, 1.0e9);
        const SectorCoord sector = sectorOf(world);
        digest.add(static_cast<u64>(sector.x) ^ (static_cast<u64>(sector.y) << 21) ^ (static_cast<u64>(sector.z) << 42));
        addVec(digest, localInSector(world, sector));

        const u32 index = rng.nextU32();
        digest.add(u64{pcgHash(index)});
        digest.add(u64{pcgHash(index, 1u, 2u, 3u)});
        digest.add(halton(index >> 12, 2u));
        digest.add(halton(index >> 12, 3u));
    }
    std::printf("       migration tools: %d triangles overlap their box of 4000, digest 0x%016llX\n", overlapping,
                static_cast<unsigned long long>(digest.value()));
    CHECK(overlapping > 400 && 3600 > overlapping);
    CHECK_EQ(digest.value(), u64{0xD13EFA2E650322EFull}); // identical on every platform
}

} // namespace

} // namespace cyskalyr::tests

int main(int argc, char** argv) {
    return cyskalyr::test::runAll("cyskalyr_migration_tools_regression", argc, argv);
}
