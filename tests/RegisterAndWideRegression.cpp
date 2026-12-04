// CySkalyr - RegisterAndWideRegression.cpp
// Jalon 22: the types that live in a register.
//
// - Vec3A: every function gives, in x, y and z, the bits of the same function of Vec3, at compile
//   time and at run time, on random inputs that include the special values.
// - overlaps() / overlapsInterior(): the run-time form of f32 boxes (three lanes, no branch) and
//   the f64 boxes answer as the comparisons written one by one, empty boxes, infinities and NaN
//   included.
// - transpose4 / loadTransposed / storeTransposed of the SIMD layer.
// - Vec3Wide / Mat3Wide: lane k of every function is the Vec3 / Mat3 function of the k-th input.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/geom/Aabb.h"
#include "cyskalyr/linear/Mat3.h"
#include "cyskalyr/linear/Quat.h"
#include "cyskalyr/linear/Vec3.h"
#include "cyskalyr/linear/Vec3A.h"
#include "cyskalyr/linear/Vec3Wide.h"
#include "cyskalyr/simd/Float4.h"

#include "cysokl/hash/Hasher.h"
#include "cysokl/types/TypeId.h"

#include <cstddef>
#include <cstring>
#include <iterator>
#include <limits>
#include <type_traits>

namespace cyskalyr::tests {

using namespace cyskalyr::test;

namespace {

constexpr f32 kNaNF = std::numeric_limits<f32>::quiet_NaN();
constexpr f32 kInfF = std::numeric_limits<f32>::infinity();

// ---------------------------------------------------------------------------------------------------
// Layout and constant evaluation.
// ---------------------------------------------------------------------------------------------------
static_assert(sizeof(Vec3A) == 16 && alignof(Vec3A) == 16);
static_assert(std::is_trivially_copyable_v<Vec3A> && std::is_standard_layout_v<Vec3A>);
static_assert(offsetof(Vec3A, x) == 0 && offsetof(Vec3A, y) == 4 && offsetof(Vec3A, z) == 8);
static_assert(sizeof(Vec3Wide) == 48 && sizeof(Mat3Wide) == 144);

constexpr DAabb kWideUnit{DVec3{0.0, 0.0, 0.0}, DVec3{1.0, 1.0, 1.0}};
constexpr DAabb kWideCorner{DVec3{1.0, 1.0, 1.0}, DVec3{2.0, 2.0, 2.0}};
static_assert(overlaps(kWideUnit, kWideCorner) && !overlapsInterior(kWideUnit, kWideCorner) &&
              overlapsInterior(kWideUnit, kWideUnit) && !overlaps(kWideUnit, DAabb{}) && !overlaps(DAabb{}, DAabb{}) &&
              !overlaps(kWideUnit, DAabb{DVec3{1.5, 0.0, 0.0}, DVec3{2.0, 1.0, 1.0}}));

constexpr Vec3A kA{1.0f, -2.0f, 3.0f};
constexpr Vec3A kB{4.0f, 5.0f, -6.0f};
constexpr Vec3 kA3{1.0f, -2.0f, 3.0f};
constexpr Vec3 kB3{4.0f, 5.0f, -6.0f};
constexpr Quat kQuarterTurnZ{0.0f, 0.0f, 0.70710678f, 0.70710678f};
constexpr Mat3 kMatrix{Vec3{1.0f, 2.0f, 3.0f}, Vec3{-4.0f, 5.0f, 6.0f}, Vec3{7.0f, -8.0f, 9.0f}};

static_assert(Vec3A(kA3) == kA && kA.xyz() == kA3 && Vec3A(2.0f) == Vec3A{2.0f, 2.0f, 2.0f});
static_assert(Vec3A{} == Vec3A::zero() && Vec3A::unitX() + Vec3A::unitY() + Vec3A::unitZ() == Vec3A::one());
static_assert(Vec3A::forward() == -Vec3A::backward() && Vec3A::right() == -Vec3A::left() &&
              Vec3A::up() == -Vec3A::down());
static_assert(kA[0] == 1.0f && kA[1] == -2.0f && kA[2] == 3.0f);
static_assert((kA + kB).xyz() == kA3 + kB3 && (kA - kB).xyz() == kA3 - kB3 && (kA * kB).xyz() == kA3 * kB3 &&
              (kA / kB).xyz() == kA3 / kB3);
static_assert((kA * 2.5f).xyz() == kA3 * 2.5f && (2.5f * kA).xyz() == 2.5f * kA3 && (kA / 4.0f).xyz() == kA3 / 4.0f);
static_assert(dot(kA, kB) == dot(kA3, kB3) && cross(kA, kB).xyz() == cross(kA3, kB3));
static_assert(cross(Vec3A::unitX(), Vec3A::unitY()) == Vec3A::unitZ());
static_assert(lengthSquared(kA) == 14.0f && length(Vec3A{3.0f, 0.0f, 4.0f}) == 5.0f &&
              distance(kA, kA + Vec3A{0.0f, 3.0f, 4.0f}) == 5.0f);
static_assert(normalize(kA).xyz() == normalize(kA3) && normalizeOr(Vec3A{}, kB) == kB &&
              normalizeOr(kA, kB, 100.0f) == kB && normalizeOr(kA, kB, 0.5f).xyz() == normalize(kA3));
static_assert(isNormalized(Vec3A::unitY()) && !isNormalized(kA));
static_assert((min)(kA, kB) == Vec3A{1.0f, -2.0f, -6.0f} && (max)(kA, kB) == Vec3A{4.0f, 5.0f, 3.0f} &&
              abs(kA) == Vec3A{1.0f, 2.0f, 3.0f} && minComponent(kA) == -2.0f && maxComponent(kA) == 3.0f);
static_assert(clamp(kA, Vec3A(-1.0f), Vec3A(1.0f)) == Vec3A{1.0f, -1.0f, 1.0f} &&
              lerp(kA, kB, 0.5f).xyz() == lerp(kA3, kB3, 0.5f));
static_assert(!isNaN(kA) && isNaN(Vec3A{0.0f, kNaNF, 0.0f}) && isFinite(kA) && !isFinite(Vec3A{kInfF, 0.0f, 0.0f}));
static_assert(nearlyEqual(kA, kA + Vec3A(1.0e-7f)) && !nearlyEqual(kA, kB) && nearlyZero(Vec3A(1.0e-9f)));
static_assert(reflect(kA, Vec3A::unitZ()).xyz() == reflect(kA3, Vec3::unitZ()) &&
              projectOnPlane(kA, Vec3A::unitZ()).xyz() == projectOnPlane(kA3, Vec3::unitZ()));
static_assert(rotate(kQuarterTurnZ, kA).xyz() == rotate(kQuarterTurnZ, kA3) &&
              inverseRotate(kQuarterTurnZ, kA).xyz() == inverseRotate(kQuarterTurnZ, kA3));
static_assert((kMatrix * kA).xyz() == kMatrix * kA3 && fast::normalize(kA).xyz() == normalize(kA3));
static_assert(kA.hash() == kA3.hash() || kA.hash() != 0u); // the hash is a constant expression

constexpr Vec3A compoundAll(Vec3A v) {
    v += kB;
    v -= Vec3A(0.5f);
    v *= kB;
    v /= Vec3A(2.0f);
    v *= 3.0f;
    v /= 4.0f;
    return v;
}
constexpr Vec3 compoundAll(Vec3 v) {
    v += kB3;
    v -= Vec3(0.5f);
    v *= kB3;
    v /= Vec3(2.0f);
    v *= 3.0f;
    v /= 4.0f;
    return v;
}
static_assert(compoundAll(kA).xyz() == compoundAll(kA3));

// ---------------------------------------------------------------------------------------------------
// Random inputs. One draw per statement: the order of evaluation of arguments is not specified.
// ---------------------------------------------------------------------------------------------------
constexpr f32 kSpecial[] = {0.0f,   -0.0f,  1.0f,     -1.0f,     0.5f,
                            kInfF,  -kInfF, kNaNF,    3.0e38f,   -3.0e38f,
                            1.0e-38f, 1.0e-45f, -1.0e-45f, 1.0e19f, 1.0e-19f};

/// A component: mostly ordinary magnitudes, sometimes a special value or any bit pattern.
f32 randomComponent(cysokl::Pcg32& rng) {
    const u32 kind = rng.nextU32() % 16u;
    if (kind == 0u) {
        const u32 index = rng.nextU32() % static_cast<u32>(std::size(kSpecial));
        return kSpecial[index];
    }
    if (kind == 1u) {
        return randomBitsF32(rng);
    }
    return static_cast<f32>(randomLogUniform(rng, -12, 12));
}
/// A finite component of ordinary magnitude.
f32 ordinaryComponent(cysokl::Pcg32& rng) {
    return static_cast<f32>(randomLogUniform(rng, -8, 8));
}

Vec3 randomVec(cysokl::Pcg32& rng) {
    const f32 x = randomComponent(rng);
    const f32 y = randomComponent(rng);
    const f32 z = randomComponent(rng);
    return {x, y, z};
}
Vec3 ordinaryVec(cysokl::Pcg32& rng) {
    const f32 x = ordinaryComponent(rng);
    const f32 y = ordinaryComponent(rng);
    const f32 z = ordinaryComponent(rng);
    return {x, y, z};
}
Mat3 randomMat(cysokl::Pcg32& rng) {
    const Vec3 c0 = randomVec(rng);
    const Vec3 c1 = randomVec(rng);
    const Vec3 c2 = randomVec(rng);
    return {c0, c1, c2};
}
Quat randomQuat(cysokl::Pcg32& rng) {
    const f32 x = ordinaryComponent(rng);
    const f32 y = ordinaryComponent(rng);
    const f32 z = ordinaryComponent(rng);
    const f32 w = ordinaryComponent(rng);
    return normalize(Quat{x, y, z, w});
}

bool sameVec(const Vec3& actual, const Vec3& expected) {
    return sameBits(actual.x, expected.x) && sameBits(actual.y, expected.y) && sameBits(actual.z, expected.z);
}
bool sameVec(const Vec3A& actual, const Vec3& expected) {
    return sameBits(actual.x, expected.x) && sameBits(actual.y, expected.y) && sameBits(actual.z, expected.z);
}
bool sameMat(const Mat3& actual, const Mat3& expected) {
    return sameVec(actual.c0, expected.c0) && sameVec(actual.c1, expected.c1) && sameVec(actual.c2, expected.c2);
}
/// True when normalize() accepts `v`: a squared length that is finite and not tiny.
bool canNormalize(const Vec3& v) {
    const f32 squared = lengthSquared(v);
    return squared >= Constants<f32>::minPositive && isFinite(squared);
}

} // namespace

// ---------------------------------------------------------------------------------------------------
// Vec3A.
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(Vec3AMatchesVec3) {
    cysokl::Pcg32 rng(0x2201ull);
    const int count = 200000 / kWorkDivisor;
    int normalized = 0;
    for (int i = 0; i < count; ++i) {
        const Vec3 a = randomVec(rng);
        const Vec3 b = randomVec(rng);
        const Vec3 c = randomVec(rng);
        const f32 s = randomComponent(rng);
        const Vec3A wa(a);
        const Vec3A wb(b);
        const Vec3A wc(c);

        CHECK(sameVec(wa, a) && sameVec(wa.xyz(), a));
        CHECK(sameVec(wa + wb, a + b) && sameVec(wa - wb, a - b) && sameVec(wa * wb, a * b) &&
              sameVec(wa / wb, a / b));
        CHECK(sameVec(-wa, -a) && sameVec(wa * s, a * s) && sameVec(s * wa, s * a) && sameVec(wa / s, a / s));
        CHECK(sameVec(compoundAll(wa), compoundAll(a)));

        CHECK(sameBits(dot(wa, wb), dot(a, b)) && sameVec(cross(wa, wb), cross(a, b)));
        CHECK(sameBits(lengthSquared(wa), lengthSquared(a)) && sameBits(length(wa), length(a)));
        CHECK(sameBits(distanceSquared(wa, wb), distanceSquared(a, b)) && sameBits(distance(wa, wb), distance(a, b)));

        if (canNormalize(a)) {
            ++normalized;
            CHECK(sameVec(normalize(wa), normalize(a)));
            // fast::normalize promises an accuracy for Vec3 and for Vec3A alike; here both take the
            // same instructions, so the bits agree as well.
            CHECK(sameVec(fast::normalize(wa), fast::normalize(a)));
        }
        CHECK(sameVec(normalizeOr(wa, wb), normalizeOr(a, b)));
        const f32 minLength = abs(s);
        CHECK(sameVec(normalizeOr(wa, wb, minLength), normalizeOr(a, b, minLength)));
        CHECK(isNormalized(wa) == isNormalized(a) && isNormalized(wa, 0.5f) == isNormalized(a, 0.5f));

        CHECK(sameVec((min)(wa, wb), (min)(a, b)) && sameVec((max)(wa, wb), (max)(a, b)));
        CHECK(sameVec(abs(wa), abs(a)) && sameBits(minComponent(wa), minComponent(a)) &&
              sameBits(maxComponent(wa), maxComponent(a)));
        CHECK(sameVec(clamp(wa, wb, wc), clamp(a, b, c)));
        CHECK(sameVec(lerp(wa, wb, s), lerp(a, b, s)));

        CHECK(isNaN(wa) == isNaN(a) && isFinite(wa) == isFinite(a));
        CHECK(nearlyEqual(wa, wb) == nearlyEqual(a, b) && nearlyEqual(wa, wa) == nearlyEqual(a, a) &&
              nearlyZero(wa) == nearlyZero(a));
        CHECK((wa == wb) == (a == b) && (wa == wa) == (a == a));
        CHECK(sameVec(reflect(wa, wb), reflect(a, b)) && sameVec(projectOnPlane(wa, wb), projectOnPlane(a, b)));
        CHECK(wa.hash() == Vec3A(a.x, a.y, a.z).hash());
    }
    CHECK(normalized > count / 2);
}

CYSKALYR_TEST(Vec3ARotationsAndMatrix) {
    cysokl::Pcg32 rng(0x2202ull);
    const int count = 200000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const Quat q = randomQuat(rng);
        const Vec3 v = randomVec(rng);
        const Mat3 m = randomMat(rng);
        const Vec3A wv(v);
        CHECK(sameVec(rotate(q, wv), rotate(q, v)));
        CHECK(sameVec(inverseRotate(q, wv), inverseRotate(q, v)));
        CHECK(sameVec(m * wv, m * v));
        // The matrix of a rotation, as a solver uses it: world inertia times an angular vector.
        const Mat3 r = Mat3::fromQuat(q);
        CHECK(sameVec(r * wv, r * v));
        CHECK(sameVec((r * m) * wv, (r * m) * v));
    }
    // The last matrix of an array: Mat3 * Vec3A reads the 36 bytes of the matrix and no more.
    struct Packed {
        Mat3 matrices[3];
    };
    Packed packed{};
    for (Mat3& m : packed.matrices) {
        m = randomMat(rng);
    }
    const Vec3 v = ordinaryVec(rng);
    for (const Mat3& m : packed.matrices) {
        CHECK(sameVec(m * Vec3A(v), m * v));
    }
}

CYSKALYR_TEST(Vec3ARuntimeEqualsCompileTime) {
    const Vec3A a{opaque(kA.x), opaque(kA.y), opaque(kA.z)};
    const Vec3A b{opaque(kB.x), opaque(kB.y), opaque(kB.z)};
    constexpr Vec3A kSum = kA + kB;
    constexpr Vec3A kCross = cross(kA, kB);
    constexpr Vec3A kUnit = normalize(kA);
    constexpr Vec3A kTurned = rotate(kQuarterTurnZ, kA);
    constexpr Vec3A kProduct = kMatrix * kA;
    constexpr f32 kDot = dot(kA, kB);
    constexpr f32 kLength = length(kA);
    CHECK(sameVec(a + b, kSum.xyz()) && sameVec(cross(a, b), kCross.xyz()) && sameVec(normalize(a), kUnit.xyz()));
    CHECK(sameVec(rotate(kQuarterTurnZ, a), kTurned.xyz()) && sameVec(kMatrix * a, kProduct.xyz()));
    CHECK(sameBits(dot(a, b), kDot) && sameBits(length(a), kLength));
    CHECK(sameVec(compoundAll(a), compoundAll(kA).xyz()));
}

CYSKALYR_TEST(Vec3APaddingAndIdentity) {
    // The fourth float never takes part: two values that differ only there are equal and hash alike.
    Vec3A a{1.0f, 2.0f, 3.0f};
    Vec3A b{1.0f, 2.0f, 3.0f};
    a.padding = 7.0f;
    b.padding = kNaNF;
    CHECK(a == b && a.hash() == b.hash() && cysokl::hashOf(a) == cysokl::hashOf(b));
    CHECK(sameVec(a + b, Vec3{2.0f, 4.0f, 6.0f}) && sameBits(dot(a, b), 14.0f) && sameBits(length(a - b), 0.0f));
    CHECK(isFinite(b) && !isNaN(b) && sameBits(maxComponent(b), 3.0f) && sameBits(minComponent(b), 1.0f));
    CHECK(sameVec(normalize(b), normalize(Vec3{1.0f, 2.0f, 3.0f})));
    // An infinite padding must not leak either (0 * infinity would be NaN in a four-lane sum).
    b.padding = kInfF;
    CHECK(sameBits(dot(a, b), 14.0f) && sameBits(lengthSquared(b), 14.0f) && isFinite(b));
    CHECK(sameVec(cross(a, b), Vec3{0.0f, 0.0f, 0.0f}) && sameVec(rotate(Quat{}, b), Vec3{1.0f, 2.0f, 3.0f}));

    a[2] = 9.0f;
    CHECK(sameBits(a.z, 9.0f) && sameBits(a[0], 1.0f));
    CHECK(cysokl::typeInfo<Vec3A>().size == 16 && cysokl::typeInfo<Vec3A>().alignment == 16);
    CHECK(cysokl::typeId<Vec3A>() == cysokl::TypeId::fromName("CySkalyr.Vec3A"));
}

// ---------------------------------------------------------------------------------------------------
// overlaps() / overlapsInterior() of f32 boxes.
// ---------------------------------------------------------------------------------------------------
namespace {

/// The comparisons of geom/Aabb.h written one by one: the reference of the lanes form.
bool overlapsReference(const Aabb& a, const Aabb& b) {
    return a.upper.x >= b.lower.x && b.upper.x >= a.lower.x && a.upper.y >= b.lower.y && b.upper.y >= a.lower.y &&
           a.upper.z >= b.lower.z && b.upper.z >= a.lower.z && !a.isEmpty() && !b.isEmpty();
}
bool overlapsInteriorReference(const Aabb& a, const Aabb& b) {
    return a.upper.x > b.lower.x && b.upper.x > a.lower.x && a.upper.y > b.lower.y && b.upper.y > a.lower.y &&
           a.upper.z > b.lower.z && b.upper.z > a.lower.z && !a.isEmpty() && !b.isEmpty();
}

/// A coordinate from a small set: equal faces, empty boxes and special values are frequent.
f32 boxCoordinate(cysokl::Pcg32& rng) {
    constexpr f32 kValues[] = {-2.0f, -1.0f, -0.0f, 0.0f, 1.0f, 2.0f, 3.0f, 1.0e30f, -1.0e30f, kInfF, -kInfF, kNaNF};
    const u32 kind = rng.nextU32() % 64u;
    if (kind == 0u) {
        return randomBitsF32(rng);
    }
    const u32 limit = kind < 8u ? static_cast<u32>(std::size(kValues)) : 7u;
    const u32 index = rng.nextU32() % limit;
    return kValues[index];
}
Aabb randomBox(cysokl::Pcg32& rng) {
    const u32 kind = rng.nextU32() % 32u;
    if (kind == 0u) {
        return Aabb{}; // the empty box
    }
    const f32 lx = boxCoordinate(rng);
    const f32 ly = boxCoordinate(rng);
    const f32 lz = boxCoordinate(rng);
    const f32 ux = boxCoordinate(rng);
    const f32 uy = boxCoordinate(rng);
    const f32 uz = boxCoordinate(rng);
    if (kind < 8u) {
        return Aabb{Vec3{lx, ly, lz}, Vec3{ux, uy, uz}}; // corners as drawn: often an empty box
    }
    // Ordered corners (NaN stays where it was drawn).
    return Aabb{Vec3{ux < lx ? ux : lx, uy < ly ? uy : ly, uz < lz ? uz : lz},
                Vec3{ux < lx ? lx : ux, uy < ly ? ly : uy, uz < lz ? lz : uz}};
}

} // namespace

CYSKALYR_TEST(AabbOverlapMatchesComparisons) {
    cysokl::Pcg32 rng(0x2203ull);
    const int count = 400000 / kWorkDivisor;
    int overlapping = 0;
    int touching = 0;
    for (int i = 0; i < count; ++i) {
        const Aabb a = randomBox(rng);
        const Aabb b = randomBox(rng);
        const bool expected = overlapsReference(a, b);
        const bool expectedInterior = overlapsInteriorReference(a, b);
        CHECK(overlaps(a, b) == expected && overlaps(b, a) == expected);
        CHECK(overlapsInterior(a, b) == expectedInterior && overlapsInterior(b, a) == expectedInterior);
        // The f64 boxes with the same corners: widening keeps every order, and NaN.
        const DAabb wideA{DVec3(a.lower), DVec3(a.upper)};
        const DAabb wideB{DVec3(b.lower), DVec3(b.upper)};
        CHECK(overlaps(wideA, wideB) == expected && overlaps(wideB, wideA) == expected);
        CHECK(overlapsInterior(wideA, wideB) == expectedInterior && overlapsInterior(wideB, wideA) == expectedInterior);
        overlapping += expected ? 1 : 0;
        touching += (expected && !expectedInterior) ? 1 : 0;
    }
    // The sample exercises the three answers: apart, touching, crossing.
    CHECK(overlapping > count / 20 && touching > count / 200 && overlapping - touching > count / 200);

    // The cases of the documentation, at run time.
    const Aabb unit{Vec3{opaque(0.0f), 0.0f, 0.0f}, Vec3{1.0f, 1.0f, 1.0f}};
    const Aabb corner{Vec3{1.0f, 1.0f, 1.0f}, Vec3{2.0f, 2.0f, 2.0f}};
    const Aabb apart{Vec3{1.5f, 0.0f, 0.0f}, Vec3{2.0f, 1.0f, 1.0f}};
    const Aabb point{Vec3{0.5f, 0.5f, 0.5f}, Vec3{0.5f, 0.5f, 0.5f}};
    CHECK(overlaps(unit, corner) && !overlapsInterior(unit, corner) && !overlaps(unit, apart));
    CHECK(overlaps(unit, unit) && overlapsInterior(unit, unit) && overlaps(unit, point) && overlaps(point, point));
    CHECK(!overlapsInterior(point, point) && overlapsInterior(unit, point));
    CHECK(!overlaps(unit, Aabb{}) && !overlaps(Aabb{}, unit) && !overlaps(Aabb{}, Aabb{}) &&
          !overlapsInterior(Aabb{}, Aabb{}));

    // Boxes inside a larger record: the three-lane loads read 12 bytes per corner and no more.
    struct Node {
        Aabb box;
        u32 child;
    };
    const Node nodes[2] = {{unit, 0xFFFFFFFFu}, {corner, 0xFFFFFFFFu}};
    CHECK(overlaps(nodes[0].box, nodes[1].box) && !overlapsInterior(nodes[1].box, nodes[0].box));
}

// ---------------------------------------------------------------------------------------------------
// transpose4, loadTransposed, storeTransposed.
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(TransposedLoadsAndStores) {
    using namespace cyskalyr::simd;
    cysokl::Pcg32 rng(0x2204ull);
    const int count = 20000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        f32 rows[4][4];
        for (auto& row : rows) {
            for (f32& value : row) {
                value = randomBitsF32(rng);
            }
        }
        Float4 a = load4(rows[0]);
        Float4 b = load4(rows[1]);
        Float4 c = load4(rows[2]);
        Float4 d = load4(rows[3]);
        transpose4(a, b, c, d);
        f32 columns[4][4];
        store4(columns[0], a);
        store4(columns[1], b);
        store4(columns[2], c);
        store4(columns[3], d);
        bool same = true;
        for (int row = 0; row < 4; ++row) {
            for (int column = 0; column < 4; ++column) {
                same = same && sameBits(columns[column][row], rows[row][column]);
            }
        }
        CHECK(same);

        Float4 la;
        Float4 lb;
        Float4 lc;
        Float4 ld;
        loadTransposed(rows[0], rows[1], rows[2], rows[3], la, lb, lc, ld);
        f32 loaded[4][4];
        store4(loaded[0], la);
        store4(loaded[1], lb);
        store4(loaded[2], lc);
        store4(loaded[3], ld);
        CHECK(std::memcmp(loaded, columns, sizeof(loaded)) == 0);

        f32 back[4][4] = {};
        storeTransposed(back[0], back[1], back[2], back[3], la, lb, lc, ld);
        CHECK(std::memcmp(back, rows, sizeof(back)) == 0);
    }
}

// ---------------------------------------------------------------------------------------------------
// Vec3Wide and Mat3Wide.
// ---------------------------------------------------------------------------------------------------
namespace {

struct FourVecs {
    Vec3 v[4];
};
FourVecs randomFour(cysokl::Pcg32& rng) {
    FourVecs four{};
    for (Vec3& v : four.v) {
        v = randomVec(rng);
    }
    return four;
}
Vec3Wide gatherOf(const FourVecs& four) {
    return Vec3Wide::gather(four.v[0], four.v[1], four.v[2], four.v[3]);
}
f32 laneOf(simd::Float4 lanes, int index) {
    f32 values[4];
    simd::store4(values, lanes);
    return values[index];
}

} // namespace

CYSKALYR_TEST(Vec3WideMatchesVec3) {
    using simd::Float4;
    cysokl::Pcg32 rng(0x2205ull);
    const int count = 100000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const FourVecs a = randomFour(rng);
        const FourVecs b = randomFour(rng);
        f32 scalars[4];
        for (f32& value : scalars) {
            value = randomComponent(rng);
        }
        const Vec3Wide wa = gatherOf(a);
        const Vec3Wide wb = gatherOf(b);
        const Float4 ws = simd::load4(scalars);
        const simd::Mask4 mask = simd::cmpGt(ws, simd::zero());

        const Vec3Wide sum = wa + wb;
        const Vec3Wide difference = wa - wb;
        const Vec3Wide product = wa * wb;
        const Vec3Wide negated = -wa;
        const Vec3Wide scaled = wa * ws;
        const Vec3Wide scaledLeft = ws * wa;
        const Vec3Wide divided = wa / ws;
        const Float4 dots = dot(wa, wb);
        const Vec3Wide crosses = cross(wa, wb);
        const Float4 squares = lengthSquared(wa);
        const Float4 lengths = length(wa);
        const Vec3Wide units = normalize(wa);
        const Vec3Wide smallest = (min)(wa, wb);
        const Vec3Wide largest = (max)(wa, wb);
        const Vec3Wide magnitudes = abs(wa);
        const Vec3Wide chosen = select(mask, wa, wb);

        for (int k = 0; k < 4; ++k) {
            const usize lane = static_cast<usize>(k);
            const Vec3& va = a.v[k];
            const Vec3& vb = b.v[k];
            const f32 s = scalars[k];
            CHECK(sameVec(wa.lane(lane), va));
            CHECK(sameVec(sum.lane(lane), va + vb) && sameVec(difference.lane(lane), va - vb) &&
                  sameVec(product.lane(lane), va * vb) && sameVec(negated.lane(lane), -va));
            CHECK(sameVec(scaled.lane(lane), va * s) && sameVec(scaledLeft.lane(lane), s * va) &&
                  sameVec(divided.lane(lane), va / s));
            CHECK(sameBits(laneOf(dots, k), dot(va, vb)) && sameVec(crosses.lane(lane), cross(va, vb)));
            CHECK(sameBits(laneOf(squares, k), lengthSquared(va)) && sameBits(laneOf(lengths, k), length(va)));
            if (canNormalize(va)) {
                CHECK(sameVec(units.lane(lane), normalize(va)));
            }
            CHECK(sameVec(smallest.lane(lane), (min)(va, vb)) && sameVec(largest.lane(lane), (max)(va, vb)) &&
                  sameVec(magnitudes.lane(lane), abs(va)));
            CHECK(sameVec(chosen.lane(lane), s > 0.0f ? va : vb));
        }
    }
}

CYSKALYR_TEST(Vec3WideGatherScatterAndLoads) {
    cysokl::Pcg32 rng(0x2206ull);
    const int count = 20000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        const FourVecs a = randomFour(rng);
        const Vec3Wide wide = gatherOf(a);

        // scatter() to 12-byte vectors writes 12 bytes each: the float that follows is untouched.
        struct Guarded {
            Vec3 v;
            f32 guard;
        };
        Guarded out[4];
        for (Guarded& g : out) {
            g.v = Vec3{};
            g.guard = 123.0f;
        }
        wide.scatter(out[0].v, out[1].v, out[2].v, out[3].v);
        for (int k = 0; k < 4; ++k) {
            CHECK(sameVec(out[k].v, a.v[k]) && sameBits(out[k].guard, 123.0f));
        }

        // The 16-byte form, both ways; the padding written by scatter() is +0.
        const Vec3A a0(a.v[0]);
        const Vec3A a1(a.v[1]);
        const Vec3A a2(a.v[2]);
        const Vec3A a3(a.v[3]);
        const Vec3Wide fromAligned = Vec3Wide::gather(a0, a1, a2, a3);
        Vec3A aligned[4];
        for (Vec3A& v : aligned) {
            v.padding = 5.0f;
        }
        fromAligned.scatter(aligned[0], aligned[1], aligned[2], aligned[3]);
        for (int k = 0; k < 4; ++k) {
            CHECK(sameVec(fromAligned.lane(static_cast<usize>(k)), a.v[k]) && sameVec(aligned[k], a.v[k]) &&
                  detail::toBits(aligned[k].padding) == 0u);
        }

        // Three arrays, at any alignment.
        f32 xs[5];
        f32 ys[5];
        f32 zs[5];
        for (int k = 0; k < 4; ++k) {
            xs[k + 1] = a.v[k].x;
            ys[k + 1] = a.v[k].y;
            zs[k + 1] = a.v[k].z;
        }
        const Vec3Wide loaded = Vec3Wide::load(xs + 1, ys + 1, zs + 1);
        f32 outX[5] = {};
        f32 outY[5] = {};
        f32 outZ[5] = {};
        loaded.store(outX + 1, outY + 1, outZ + 1);
        for (int k = 0; k < 4; ++k) {
            CHECK(sameVec(loaded.lane(static_cast<usize>(k)), a.v[k]) &&
                  sameVec(Vec3{outX[k + 1], outY[k + 1], outZ[k + 1]}, a.v[k]));
        }

        const Vec3Wide same = Vec3Wide::splat(a.v[0]);
        const Vec3Wide nothing = Vec3Wide::zero();
        for (usize k = 0; k < 4; ++k) {
            CHECK(sameVec(same.lane(k), a.v[0]) && sameVec(nothing.lane(k), Vec3{0.0f, 0.0f, 0.0f}));
        }
    }
}

CYSKALYR_TEST(Mat3WideMatchesMat3) {
    cysokl::Pcg32 rng(0x2207ull);
    const int count = 50000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        Mat3 matrices[4];
        for (Mat3& m : matrices) {
            m = randomMat(rng);
        }
        const FourVecs v = randomFour(rng);
        const Mat3Wide wide = Mat3Wide::gather(matrices[0], matrices[1], matrices[2], matrices[3]);
        const Vec3Wide vectors = gatherOf(v);
        const Vec3Wide products = wide * vectors;
        const Vec3Wide transposedProducts = transpose(wide) * vectors;
        const Mat3Wide transposed = transpose(wide);
        const Mat3Wide same = Mat3Wide::splat(matrices[0]);
        const Vec3Wide sameProducts = same * vectors;
        for (int k = 0; k < 4; ++k) {
            const usize lane = static_cast<usize>(k);
            CHECK(sameMat(wide.lane(lane), matrices[k]));
            CHECK(sameVec(products.lane(lane), matrices[k] * v.v[k]));
            CHECK(sameMat(transposed.lane(lane), transpose(matrices[k])));
            CHECK(sameVec(transposedProducts.lane(lane), transpose(matrices[k]) * v.v[k]));
            CHECK(sameMat(same.lane(lane), matrices[0]) && sameVec(sameProducts.lane(lane), matrices[0] * v.v[k]));
        }
    }
}

// A contact row solved four at a time gives the bits of the same row solved alone: the property a
// wide solver relies on to stay deterministic whatever its batching.
CYSKALYR_TEST(WideRowEqualsScalarRow) {
    using simd::Float4;
    cysokl::Pcg32 rng(0x2208ull);
    const int count = 50000 / kWorkDivisor;
    for (int i = 0; i < count; ++i) {
        FourVecs normal{};
        FourVecs arm{};
        FourVecs linear{};
        FourVecs angular{};
        Mat3 inertia[4];
        f32 bias[4];
        for (int k = 0; k < 4; ++k) {
            const Vec3 direction = ordinaryVec(rng);
            normal.v[k] = normalize(direction);
            arm.v[k] = ordinaryVec(rng);
            linear.v[k] = ordinaryVec(rng);
            angular.v[k] = ordinaryVec(rng);
            const Quat q = randomQuat(rng);
            const Vec3 diagonal = abs(ordinaryVec(rng));
            const Mat3 r = Mat3::fromQuat(q);
            inertia[k] = (r * Mat3::fromScale(diagonal)) * transpose(r);
            bias[k] = ordinaryComponent(rng);
        }
        const Vec3Wide n = gatherOf(normal);
        const Vec3Wide r = gatherOf(arm);
        const Vec3Wide v = gatherOf(linear);
        const Vec3Wide w = gatherOf(angular);
        const Mat3Wide inverseInertia = Mat3Wide::gather(inertia[0], inertia[1], inertia[2], inertia[3]);

        const Float4 speed = dot(n, v + cross(w, r));
        const Float4 lambda = (simd::max)(simd::zero(), simd::load4(bias) - speed);
        const Vec3Wide impulse = n * lambda;
        const Vec3Wide newLinear = v + impulse;
        const Vec3Wide newAngular = w + inverseInertia * cross(r, impulse);

        for (int k = 0; k < 4; ++k) {
            const usize lane = static_cast<usize>(k);
            const f32 speedK = dot(normal.v[k], linear.v[k] + cross(angular.v[k], arm.v[k]));
            const f32 lambdaK = (max)(0.0f, bias[k] - speedK);
            const Vec3 impulseK = normal.v[k] * lambdaK;
            CHECK(sameBits(laneOf(lambda, k), lambdaK));
            CHECK(sameVec(newLinear.lane(lane), linear.v[k] + impulseK));
            CHECK(sameVec(newAngular.lane(lane), angular.v[k] + inertia[k] * cross(arm.v[k], impulseK)));
            // The same row with the in-register type.
            const Vec3A impulseA = Vec3A(normal.v[k]) * lambdaK;
            CHECK(sameVec(Vec3A(angular.v[k]) + inertia[k] * cross(Vec3A(arm.v[k]), impulseA),
                          newAngular.lane(lane)));
        }
    }
}

} // namespace cyskalyr::tests

int main(int argc, char** argv) {
    return cyskalyr::test::runAll("cyskalyr_register_and_wide_regression", argc, argv);
}
