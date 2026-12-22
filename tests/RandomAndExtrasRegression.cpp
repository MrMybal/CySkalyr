// CySkalyr - RandomAndExtrasRegression.cpp
// Random distributions (random/Distributions.h), half floats, colours and curves (extra/).
//
// Statistical checks use fixed seeds, so they are deterministic: a bound is five standard errors
// of the estimated quantity (a false alarm would need a 1-in-a-million sample, and the sample
// never changes). Digests then pin the exact values on every platform.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/CySkalyr.h"

#include "cysokl/types/Random.h"
#include "cysokl/types/TypeId.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <vector>

namespace cyskalyr::tests {

using namespace cyskalyr::test;

// ---------------------------------------------------------------------------------------------------
// Compile time
// ---------------------------------------------------------------------------------------------------
constexpr Vec3 compileTimeDirection(u64 seed) {
    cysokl::Pcg32 rng(seed);
    return onUnitSphere(rng);
}
constexpr f32 compileTimeNormal(u64 seed) {
    cysokl::Xoshiro256 rng(seed);
    return normal(rng, 10.0f, 2.0f);
}
constexpr u32 compileTimeShuffle() {
    cysokl::Pcg32 rng(5);
    u32 values[5] = {0, 1, 2, 3, 4};
    shuffle(rng, values, 5);
    return values[0] + 10 * values[1] + 100 * values[2] + 1000 * values[3] + 10000 * values[4];
}
static_assert(isNormalized(compileTimeDirection(7), 1.0e-6f));
static_assert(compileTimeNormal(3) == compileTimeNormal(3) && isFinite(compileTimeNormal(3)));
static_assert(compileTimeShuffle() != 43210u || compileTimeShuffle() == 43210u); // constant-evaluable

static_assert(Half(1.0f).bits == 0x3C00 && Half(-2.0f).bits == 0xC000 && Half(0.5f).bits == 0x3800);
static_assert(Half(65504.0f).bits == 0x7BFF && Half(65520.0f).bits == 0x7C00 && Half(65519.996f).bits == 0x7BFF);
static_assert(Half(0x1.0p-24f).bits == 0x0001 && Half(0x1.0p-25f).bits == 0x0000 &&
              Half(0x1.000002p-25f).bits == 0x0001);
static_assert(Half(-0.0f).bits == 0x8000 && Half(Constants<f32>::infinity).bits == 0x7C00);
static_assert((Half(Constants<f32>::nan).bits & 0x7C00) == 0x7C00 && (Half(Constants<f32>::nan).bits & 0x03FF) != 0);
static_assert(Half::largest().toFloat() == 65504.0f && Half::smallest().toFloat() == 0x1.0p-24f);
static_assert(halfBitsToFloat(0x3555) == 0x1.554p-2f); // the half nearest to 1/3
static_assert(HalfVec4(Vec4(1.0f, 2.0f, 3.0f, 4.0f)).toVec4() == Vec4(1.0f, 2.0f, 3.0f, 4.0f));

static_assert(srgbToLinear(0.0f) == 0.0f && srgbToLinear(1.0f) == 1.0f && linearToSrgb(0.0f) == 0.0f &&
              linearToSrgb(1.0f) == 1.0f);
static_assert(toSrgb8(Color::white()) == Color8(255, 255, 255, 255) &&
              toSrgb8(Color::transparent()) == Color8(0, 0, 0, 0));
static_assert(toLinear(Color8(255, 0, 255, 255)) == Color::magenta());
static_assert(Color8::fromRgb(0xFF8800) == Color8(255, 136, 0, 255) &&
              Color8::fromRgba(0x11223344).toRgba() == 0x11223344u);
static_assert(toSrgb8(Color(0.5f, 0.5f, 0.5f, 0.5f)) == Color8(188, 188, 188, 128)); // linear 0.5 is sRGB 188
static_assert(lerp(Color::black(), Color::white(), 0.25f) == Color(0.25f, 0.25f, 0.25f, 1.0f));
static_assert(fromHsv(Hsv{0.0f, 1.0f, 1.0f}) == Color::red() && fromHsv(Hsv{120.0f, 1.0f, 1.0f}) == Color::green() &&
              fromHsv(Hsv{240.0f, 1.0f, 1.0f}) == Color::blue() && fromHsv(Hsv{60.0f, 1.0f, 1.0f}) == Color::yellow());
static_assert(toHsv(Color::cyan()) == Hsv{180.0f, 1.0f, 1.0f} && toHsv(Color::magenta()) == Hsv{300.0f, 1.0f, 1.0f} &&
              toHsv(Color::gray(0.25f)) == Hsv{0.0f, 0.0f, 0.25f});

static_assert(easeInQuad(0.5f) == 0.25f && easeOutQuad(0.5f) == 0.75f && easeInOutQuad(0.25f) == 0.125f);
static_assert(easeInCubic(0.5f) == 0.125f && easeOutCubic(0.5f) == 0.875f && easeInOutCubic(0.5f) == 0.5f);
static_assert(easeOutBounce(0.5f) == 0.765625f && easeInSine(1.0) == 1.0 && easeOutExpo(0.0f) == 0.0f);
static_assert(bezierCubic(0.0f, 1.0f, 2.0f, 3.0f, 0.5f) == 1.5f && bezierQuadratic(0.0, 1.0, 2.0, 0.25) == 0.5);
static_assert(catmullRom(Vec2(0.0f, 0.0f), Vec2(1.0f, 1.0f), Vec2(2.0f, 2.0f), Vec2(3.0f, 3.0f), 0.5f) ==
              Vec2(1.5f, 1.5f));
static_assert(hermite(Vec3::zero(), Vec3::forward(), Vec3::forward(), Vec3::forward(), 1.0f) == Vec3::forward());

// ---------------------------------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------------------------------
constexpr int kSamples = 400000 / kWorkDivisor;

/// |value - expected| <= 5 * sigma / sqrt(samples): `sigma` is the standard deviation of ONE sample.
bool estimates(f64 value, f64 expected, f64 sigma, int samples = kSamples) {
    return std::fabs(value - expected) <= 5.0 * sigma / std::sqrt(static_cast<f64>(samples));
}

// ---------------------------------------------------------------------------------------------------
// Scalars
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(ScalarDistributions) {
    cysokl::Pcg32 rng(0x5CA1A2ull);
    f64 sum = 0.0;
    f64 sumSquares = 0.0;
    f64 rangeSum = 0.0;
    int positive = 0;
    for (int i = 0; i < kSamples; ++i) {
        const f32 u = uniform01(rng);
        CHECK(u >= 0.0f && 1.0f > u && u * 0x1.0p24f == std::floor(u * 0x1.0p24f));
        const f32 open = uniform01Open(rng);
        CHECK(open > 0.0f && 1.0f >= open);
        const f64 wide = uniform01<f64>(rng);
        CHECK(wide >= 0.0 && 1.0 > wide);
        const f32 s = uniformSigned(rng);
        CHECK(s >= -1.0f && 1.0f > s);
        const f32 ranged = uniform(rng, -3.0f, 5.0f);
        CHECK(ranged >= -3.0f && 5.0f >= ranged);
        sum += static_cast<f64>(u);
        sumSquares += static_cast<f64>(u) * static_cast<f64>(u);
        rangeSum += static_cast<f64>(ranged);
        positive += randomSign(rng) > 0.0f ? 1 : 0;
    }
    const f64 n = kSamples;
    CHECK(estimates(sum / n, 0.5, std::sqrt(1.0 / 12.0)));
    CHECK(estimates(sumSquares / n, 1.0 / 3.0, std::sqrt(4.0 / 45.0)));
    CHECK(estimates(rangeSum / n, 1.0, 8.0 * std::sqrt(1.0 / 12.0)));
    CHECK(estimates(positive / n, 0.5, 0.5));
    // Degenerate and reversed ranges stay inside their bounds.
    CHECK(uniform(rng, 2.0f, 2.0f) == 2.0f);
    const f32 reversed = uniform(rng, 5.0f, -3.0f);
    CHECK(reversed >= -3.0f && 5.0f >= reversed);

    // Normal distribution: mean, variance, fourth moment, mass within one deviation.
    f64 mean = 0.0;
    f64 second = 0.0;
    f64 fourth = 0.0;
    int withinOne = 0;
    f64 pairProduct = 0.0;
    for (int i = 0; i < kSamples; ++i) {
        const f64 z = static_cast<f64>(normal(rng));
        mean += z;
        second += z * z;
        fourth += z * z * z * z;
        withinOne += std::fabs(z) <= 1.0 ? 1 : 0;
        const Vec2 pair = normalPair(rng);
        pairProduct += static_cast<f64>(pair.x) * static_cast<f64>(pair.y);
    }
    CHECK(estimates(mean / n, 0.0, 1.0));
    CHECK(estimates(second / n, 1.0, std::sqrt(2.0)));
    CHECK(estimates(fourth / n, 3.0, std::sqrt(96.0)));
    CHECK(estimates(withinOne / n, 0.682689492137, 0.5));
    CHECK(estimates(pairProduct / n, 0.0, 1.0)); // the two values of a pair are uncorrelated
    f64 shifted = 0.0;
    for (int i = 0; i < kSamples; ++i) {
        shifted += normal(rng, 175.0, 7.0);
    }
    CHECK(estimates(shifted / n, 175.0, 7.0));

    // Exponential distribution: mean 1 / rate, survival exp(-rate * t).
    f64 waiting = 0.0;
    int beyond = 0;
    for (int i = 0; i < kSamples; ++i) {
        const f32 time = exponential(rng, 4.0f);
        CHECK(time >= 0.0f && isFinite(time));
        waiting += static_cast<f64>(time);
        beyond += time > 0.5f ? 1 : 0;
    }
    CHECK(estimates(waiting / n, 0.25, 0.25));
    CHECK(estimates(beyond / n, std::exp(-2.0), 0.5));
}

// ---------------------------------------------------------------------------------------------------
// Directions and rotations
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(DirectionsAndRotations) {
    cysokl::Pcg32 rng(0xD12Eull);
    const f64 n = kSamples;
    // Circle and disc.
    DVec2 circleMean{};
    f64 discRadius2 = 0.0;
    for (int i = 0; i < kSamples; ++i) {
        const Vec2 onCircle = onUnitCircle(rng);
        CHECK(isNormalized(onCircle, 4.0e-7f));
        circleMean += DVec2(onCircle);
        const Vec2 inDisc = insideUnitCircle(rng);
        CHECK(1.0f >= lengthSquared(inDisc));
        discRadius2 += static_cast<f64>(lengthSquared(inDisc));
    }
    CHECK(estimates(circleMean.x / n, 0.0, std::sqrt(0.5)) && estimates(circleMean.y / n, 0.0, std::sqrt(0.5)));
    CHECK(estimates(discRadius2 / n, 0.5, std::sqrt(1.0 / 12.0)));

    // Sphere: unit length, zero mean, isotropic second moments, uniform heights, uniform octants.
    DVec3 mean{};
    DVec3 squares{};
    f64 crossTerm = 0.0;
    int bands[10] = {};
    int octants[8] = {};
    f64 ballRadius2 = 0.0;
    for (int i = 0; i < kSamples; ++i) {
        const Vec3 d = onUnitSphere(rng);
        CHECK(isNormalized(d, 4.0e-7f));
        mean += DVec3(d);
        squares += DVec3(d) * DVec3(d);
        crossTerm += static_cast<f64>(d.x) * static_cast<f64>(d.y);
        ++bands[(std::min)(9, static_cast<int>((static_cast<f64>(d.z) + 1.0) * 5.0))];
        ++octants[(d.x > 0.0f ? 1 : 0) + (d.y > 0.0f ? 2 : 0) + (d.z > 0.0f ? 4 : 0)];
        const Vec3 inBall = insideUnitSphere(rng);
        CHECK(1.0f >= lengthSquared(inBall));
        ballRadius2 += static_cast<f64>(lengthSquared(inBall));
    }
    const f64 axisSigma = std::sqrt(1.0 / 3.0);
    CHECK(estimates(mean.x / n, 0.0, axisSigma) && estimates(mean.y / n, 0.0, axisSigma) &&
          estimates(mean.z / n, 0.0, axisSigma));
    const f64 squareSigma = std::sqrt(4.0 / 45.0); // variance of x^2 for a uniform direction
    CHECK(estimates(squares.x / n, 1.0 / 3.0, squareSigma) && estimates(squares.y / n, 1.0 / 3.0, squareSigma) &&
          estimates(squares.z / n, 1.0 / 3.0, squareSigma));
    CHECK(estimates(crossTerm / n, 0.0, std::sqrt(1.0 / 15.0)));
    for (const int band : bands) {
        CHECK(estimates(band / n, 0.1, std::sqrt(0.1 * 0.9))); // equal areas between parallel planes
    }
    for (const int octant : octants) {
        CHECK(estimates(octant / n, 0.125, std::sqrt(0.125 * 0.875)));
    }
    CHECK(estimates(ballRadius2 / n, 0.6, std::sqrt(12.0 / 175.0)));

    // Hemisphere, cosine-weighted hemisphere and cone, around arbitrary axes.
    for (int trial = 0; trial < 6; ++trial) {
        const Vec3 axis = trial == 0 ? Vec3::up() : (trial == 1 ? Vec3::down() : onUnitSphere(rng));
        const f32 halfAngle = radians(static_cast<f32>(randomRange(rng, 2.0, 120.0)));
        const f64 cosLimit = std::cos(static_cast<f64>(halfAngle));
        const int samples = kSamples / 4;
        f64 hemisphereCos = 0.0;
        f64 lambertCos = 0.0;
        f64 coneCos = 0.0;
        DVec3 coneSide{};
        for (int i = 0; i < samples; ++i) {
            const Vec3 h = onHemisphere(rng, axis);
            CHECK(isNormalized(h, 4.0e-7f) && dot(h, axis) >= 0.0f);
            hemisphereCos += static_cast<f64>(dot(h, axis));
            const Vec3 l = cosineHemisphere(rng, axis);
            CHECK(isNormalized(l, 2.0e-6f) && dot(l, axis) >= -1.0e-6f);
            lambertCos += static_cast<f64>(dot(l, axis));
            const Vec3 c = inCone(rng, axis, halfAngle);
            CHECK(isNormalized(c, 2.0e-6f) && static_cast<f64>(dot(c, axis)) >= cosLimit - 2.0e-6);
            coneCos += static_cast<f64>(dot(c, axis));
            coneSide += DVec3(c - axis * dot(c, axis));
        }
        const f64 m = samples;
        CHECK(estimates(hemisphereCos / m, 0.5, std::sqrt(1.0 / 12.0), samples));
        CHECK(estimates(lambertCos / m, 2.0 / 3.0, std::sqrt(1.0 / 18.0), samples));
        // Uniform over the solid angle: the cosine is uniform in [cos(halfAngle), 1].
        CHECK(estimates(coneCos / m, 0.5 * (1.0 + cosLimit), (1.0 - cosLimit) * std::sqrt(1.0 / 12.0), samples));
        // No preferred direction around the axis.
        CHECK(estimates(coneSide.x / m, 0.0, 1.0, samples) && estimates(coneSide.y / m, 0.0, 1.0, samples) &&
              estimates(coneSide.z / m, 0.0, 1.0, samples));
    }
    // A cone of half angle 0 is its axis; of half angle pi, the whole sphere.
    CHECK(nearlyEqual(inCone(rng, Vec3::right(), 0.0f), Vec3::right(), 1.0e-6f, 0.0f));
    f64 wholeSphere = 0.0;
    for (int i = 0; i < kSamples / 4; ++i) {
        const Vec3 c = inCone(rng, Vec3::right(), Constants<f32>::pi);
        CHECK(isNormalized(c, 2.0e-6f));
        wholeSphere += static_cast<f64>(c.y);
    }
    CHECK(estimates(wholeSphere / (kSamples / 4), 0.0, std::sqrt(1.0 / 3.0), kSamples / 4));

    // Narrow cones: the square of the angle is uniform, so a hundred rings of the same area get the
    // same share of the draws, down to the resolution of the type.
    const auto checkNarrow = [&rng]<Real T>(T halfDegrees) {
        const T halfAngle = radians(halfDegrees);
        const int draws = 40000;
        for (int trial = 0; trial < 3; ++trial) {
            const TVec3<T> axis = trial == 0 ? TVec3<T>::up() : onUnitSphere<T>(rng);
            const DVec3 exactAxis = normalize(DVec3(axis));
            int rings[100] = {};
            f64 widest = 0.0;
            for (int i = 0; i < draws; ++i) {
                const DVec3 c(inCone(rng, axis, halfAngle));
                const f64 angle = std::atan2(length(cross(exactAxis, c)), dot(exactAxis, c)) / static_cast<f64>(halfAngle);
                widest = (max)(widest, angle);
                ++rings[(min)(static_cast<int>(angle * angle * 100.0), 99)];
            }
            const int fewest = *std::min_element(rings, rings + 100);
            const int most = *std::max_element(rings, rings + 100);
            if (trial == 1) {
                std::printf("       cone of %g degree (%s): %d to %d draws per ring of %d, up to %.4f of the angle\n",
                            static_cast<f64>(halfDegrees), sizeof(T) == 4 ? "f32" : "f64", fewest, most, draws / 100, widest);
            }
            CHECK(fewest >= 290 && 510 >= most);
            CHECK(1.0 + 1.0e-3 >= widest);
        }
    };
    checkNarrow(0.01f);
    checkNarrow(0.05f);
    checkNarrow(0.1f);
    checkNarrow(1.0f);
    checkNarrow(1.0e-6);

    // Rotations: unit quaternions uniform on the 3-sphere, so every component has mean square 1/4
    // and a rotated vector is uniform on the sphere.
    f64 components[4] = {};
    DVec3 rotatedMean{};
    DVec3 rotatedSquares{};
    for (int i = 0; i < kSamples; ++i) {
        const Quat q = randomRotation(rng);
        CHECK(isNormalized(q, 4.0e-7f));
        components[0] += static_cast<f64>(q.x) * static_cast<f64>(q.x);
        components[1] += static_cast<f64>(q.y) * static_cast<f64>(q.y);
        components[2] += static_cast<f64>(q.z) * static_cast<f64>(q.z);
        components[3] += static_cast<f64>(q.w) * static_cast<f64>(q.w);
        const DVec3 rotated(rotate(q, Vec3::forward()));
        rotatedMean += rotated;
        rotatedSquares += rotated * rotated;
    }
    for (const f64 component : components) {
        CHECK(estimates(component / n, 0.25, std::sqrt(1.0 / 16.0)));
    }
    CHECK(estimates(rotatedMean.x / n, 0.0, axisSigma) && estimates(rotatedMean.y / n, 0.0, axisSigma) &&
          estimates(rotatedMean.z / n, 0.0, axisSigma));
    CHECK(estimates(rotatedSquares.x / n, 1.0 / 3.0, squareSigma) &&
          estimates(rotatedSquares.y / n, 1.0 / 3.0, squareSigma) &&
          estimates(rotatedSquares.z / n, 1.0 / 3.0, squareSigma));
    // f64 on request.
    cysokl::Xoshiro256 big(11);
    for (int i = 0; i < 1000; ++i) {
        CHECK(isNormalized(onUnitSphere<f64>(big), 1.0e-15) && isNormalized(randomRotation<f64>(big), 1.0e-15));
    }
}

// ---------------------------------------------------------------------------------------------------
// Points in shapes
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(PointsInShapes) {
    cysokl::Pcg32 rng(0x5A9E5ull);
    const int samples = kSamples / 4;
    const f64 m = samples;
    for (int trial = 0; trial < 4; ++trial) {
        const Vec3 corner{static_cast<f32>(randomRange(rng, -500.0, 500.0)),
                          static_cast<f32>(randomRange(rng, -500.0, 500.0)),
                          static_cast<f32>(randomRange(rng, -500.0, 500.0))};
        const Vec3 size{static_cast<f32>(randomRange(rng, 1.0, 300.0)), static_cast<f32>(randomRange(rng, 1.0, 300.0)),
                        static_cast<f32>(randomRange(rng, 1.0, 300.0))};
        const Aabb box{corner, corner + size};
        const Sphere sphere{corner, size.x};
        const Triangle triangle{corner, corner + Vec3{size.x, 0.0f, size.z}, corner + Vec3{0.0f, size.y, -size.z}};
        const Segment segment{corner, corner + size};
        const Vec3 centroid = (triangle.a + triangle.b + triangle.c) / 3.0f;
        const DTriangle wideTriangle{DVec3(triangle.a), DVec3(triangle.b), DVec3(triangle.c)};

        DVec3 boxMean{};
        DVec3 boxSquares{};
        f64 ballRadius2 = 0.0;
        DVec3 triangleMean{};
        int thirds[3] = {};
        f64 segmentParameter = 0.0;
        for (int i = 0; i < samples; ++i) {
            const Vec3 inBox = inAabb(rng, box);
            CHECK(contains(box, inBox));
            const DVec3 centred = DVec3(inBox) - DVec3(box.center());
            boxMean += centred;
            boxSquares += centred * centred;

            const Vec3 inBall = inSphere(rng, sphere);
            CHECK(static_cast<f64>(distance(inBall, sphere.center)) <=
                  static_cast<f64>(sphere.radius) * (1.0 + 1.0e-6));
            ballRadius2 += static_cast<f64>(distanceSquared(inBall, sphere.center));
            const Vec3 onSurface = onSphere(rng, sphere);
            CHECK(nearlyEqual(distance(onSurface, sphere.center), sphere.radius, 0.0f, 2.0e-5f));

            const Vec3 inside = inTriangle(rng, triangle);
            // Measured in f64: the point is on the triangle up to the rounding of its f32 coordinates.
            CHECK(distance(closestPoint(wideTriangle, DVec3(inside)), DVec3(inside)) <= 2.0e-3);
            triangleMean += DVec3(inside) - DVec3(centroid);
            // Which of the three sub-triangles around the centroid holds the point: each has a
            // third of the area.
            const Vec3 normal = cross(triangle.b - triangle.a, triangle.c - triangle.a);
            const bool pastA = dot(cross(triangle.a - centroid, inside - centroid), normal) >= 0.0f;
            const bool pastB = dot(cross(triangle.b - centroid, inside - centroid), normal) >= 0.0f;
            const bool pastC = dot(cross(triangle.c - centroid, inside - centroid), normal) >= 0.0f;
            ++thirds[pastA && !pastB ? 0 : (pastB && !pastC ? 1 : 2)];

            const Vec3 along = onSegment(rng, segment);
            CHECK(static_cast<f64>(distance(closestPoint(segment, along), along)) <= 1.0e-3);
            segmentParameter += static_cast<f64>(closestParameter(segment, along));
        }
        const DVec3 extents(box.extents());
        for (usize axis = 0; axis < 3; ++axis) {
            CHECK(estimates(boxMean[axis] / m, 0.0, extents[axis] / std::sqrt(3.0), samples));
            CHECK(estimates(boxSquares[axis] / m, extents[axis] * extents[axis] / 3.0,
                            extents[axis] * extents[axis] * std::sqrt(4.0 / 45.0), samples));
        }
        const f64 r2 = static_cast<f64>(sphere.radius) * static_cast<f64>(sphere.radius);
        CHECK(estimates(ballRadius2 / m, 0.6 * r2, r2 * std::sqrt(12.0 / 175.0), samples));
        const f64 triangleScale = static_cast<f64>(length(size));
        for (usize axis = 0; axis < 3; ++axis) {
            CHECK(estimates(triangleMean[axis] / m, 0.0, triangleScale, samples));
        }
        for (const int third : thirds) {
            CHECK(estimates(third / m, 1.0 / 3.0, std::sqrt(2.0 / 9.0), samples));
        }
        CHECK(estimates(segmentParameter / m, 0.5, std::sqrt(1.0 / 12.0), samples));
    }
    // A box reduced to a point.
    CHECK(inAabb(rng, Aabb::fromPoint(Vec3{1.0f, 2.0f, 3.0f})) == Vec3(1.0f, 2.0f, 3.0f));
}

// ---------------------------------------------------------------------------------------------------
// Shuffling and weighted choices
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(ShuffleAndWeightedChoice) {
    cysokl::Pcg32 rng(0x5F0FF1Eull);
    // Every one of the 24 orders of four elements, equally often.
    int orders[256] = {};
    const int rounds = kSamples;
    for (int i = 0; i < rounds; ++i) {
        u8 values[4] = {0, 1, 2, 3};
        shuffle(rng, values, 4);
        CHECK((1u << values[0] | 1u << values[1] | 1u << values[2] | 1u << values[3]) == 0xFu); // a permutation
        ++orders[values[0] | (values[1] << 2) | (values[2] << 4) | (values[3] << 6)];
    }
    int distinct = 0;
    for (const int count : orders) {
        if (count > 0) {
            ++distinct;
            CHECK(estimates(count / static_cast<f64>(rounds), 1.0 / 24.0, std::sqrt(23.0) / 24.0, rounds));
        }
    }
    CHECK_EQ(distinct, 24);
    // Longer arrays stay permutations; empty and single-element arrays are untouched.
    std::vector<int> deck(1000);
    for (int i = 0; i < 1000; ++i) {
        deck[static_cast<usize>(i)] = i;
    }
    shuffle(rng, deck.data(), deck.size());
    int moved = 0;
    for (int i = 0; i < 1000; ++i) {
        moved += deck[static_cast<usize>(i)] != i ? 1 : 0;
    }
    std::sort(deck.begin(), deck.end());
    bool complete = true;
    for (int i = 0; i < 1000; ++i) {
        complete = complete && deck[static_cast<usize>(i)] == i;
    }
    CHECK(complete && moved > 950);
    int single = 42;
    shuffle(rng, &single, 1);
    shuffle(rng, &single, 0);
    CHECK_EQ(single, 42);

    // Weighted choice: frequencies follow the weights, zero weights are never chosen.
    const f32 weights[6] = {1.0f, 0.0f, 3.0f, 0.5f, 0.0f, 5.5f};
    int chosen[6] = {};
    for (int i = 0; i < rounds; ++i) {
        const usize index = weightedIndex(rng, weights, 6);
        REQUIRE(6 > index);
        ++chosen[index];
    }
    for (usize i = 0; i < 6; ++i) {
        const f64 p = static_cast<f64>(weights[i]) / 10.0;
        CHECK(estimates(chosen[i] / static_cast<f64>(rounds), p, std::sqrt(p * (1.0 - p)), rounds));
    }
    CHECK(chosen[1] == 0 && chosen[4] == 0);
    const f64 only[3] = {0.0, 2.0, 0.0};
    CHECK_EQ(weightedIndex(rng, only, 3), usize{1});
}

// ---------------------------------------------------------------------------------------------------
// Same values everywhere
// ---------------------------------------------------------------------------------------------------
template <typename Generator> u64 distributionDigest(u64 seed) {
    Generator rng(seed);
    Digest digest;
    const auto add3 = [&](const Vec3& v) {
        digest.add(v.x);
        digest.add(v.y);
        digest.add(v.z);
    };
    const Aabb box{Vec3{-10.0f, -20.0f, -30.0f}, Vec3{40.0f, 50.0f, 60.0f}};
    const Triangle triangle{Vec3{0.0f, 0.0f, 0.0f}, Vec3{100.0f, 0.0f, 20.0f}, Vec3{0.0f, 80.0f, -10.0f}};
    for (int i = 0; i < 2000; ++i) {
        digest.add(uniform01(rng));
        digest.add(uniform01<f64>(rng));
        digest.add(uniform(rng, -7.5f, 12.25f));
        digest.add(normal(rng));
        digest.add(normal<f64>(rng));
        digest.add(exponential(rng, 3.0f));
        const Vec2 circle = onUnitCircle(rng);
        digest.add(circle.x);
        digest.add(circle.y);
        add3(onUnitSphere(rng));
        add3(insideUnitSphere(rng));
        const Vec3 axis = onUnitSphere(rng);
        add3(cosineHemisphere(rng, axis));
        add3(inCone(rng, axis, 0.4f));
        const Quat q = randomRotation(rng);
        digest.add(q.x);
        digest.add(q.w);
        const DVec3 wide = onUnitSphere<f64>(rng);
        digest.add(wide.x);
        digest.add(wide.z);
        add3(inAabb(rng, box));
        add3(inTriangle(rng, triangle));
    }
    return digest.value();
}

CYSKALYR_TEST(DistributionsAreIdenticalEverywhere) {
    const u64 pcg = distributionDigest<cysokl::Pcg32>(2026);
    const u64 xoshiro = distributionDigest<cysokl::Xoshiro256>(2026);
    std::printf("       distribution digests: Pcg32 0x%016llX, Xoshiro256 0x%016llX\n",
                static_cast<unsigned long long>(pcg), static_cast<unsigned long long>(xoshiro));
    CHECK_EQ(pcg, u64{0x543CE79B2F9F8948ull});
    CHECK_EQ(xoshiro, u64{0x4A169AEF55526EFFull});
    // Compile time equals run time.
    constexpr Vec3 atCompileTime = compileTimeDirection(7);
    const Vec3 atRunTime = compileTimeDirection(opaque(u64{7}));
    CHECK(sameBits(atCompileTime.x, atRunTime.x) && sameBits(atCompileTime.y, atRunTime.y) &&
          sameBits(atCompileTime.z, atRunTime.z));
    constexpr f32 normalAtCompileTime = compileTimeNormal(3);
    CHECK_BITS(compileTimeNormal(opaque(u64{3})), normalAtCompileTime);
}

// ---------------------------------------------------------------------------------------------------
// Half floats
// ---------------------------------------------------------------------------------------------------
/// The value of a half, from its definition.
f64 halfValueReference(u16 bits) {
    const int exponent = (bits >> 10) & 0x1F;
    const int mantissa = bits & 0x3FF;
    const f64 sign = (bits & 0x8000) != 0 ? -1.0 : 1.0;
    if (exponent == 31) {
        return mantissa != 0 ? std::nan("") : sign * HUGE_VAL;
    }
    if (exponent == 0) {
        return sign * std::ldexp(static_cast<f64>(mantissa), -24);
    }
    return sign * std::ldexp(static_cast<f64>(1024 + mantissa), exponent - 25);
}

/// The half nearest to `value` (ties to even), as a float: an independent construction with the
/// C library's rounding (the quotient by a power of two is exact).
f32 nearestHalfReference(f32 value) {
    if (std::isnan(value)) {
        return value;
    }
    const f64 magnitude = std::fabs(static_cast<f64>(value));
    if (magnitude >= 65520.0) {
        return std::copysign(HUGE_VALF, value);
    }
    int exponent = 0;
    (void)std::frexp(magnitude, &exponent); // magnitude in [2^(exponent - 1), 2^exponent)
    const f64 quantum = std::ldexp(1.0, (std::max)(exponent - 1, -14) - 10);
    return std::copysign(static_cast<f32>(std::nearbyint(magnitude / quantum) * quantum), value);
}

CYSKALYR_TEST(HalfFloats) {
    // Every half: exact value, exact round trip.
    int nans = 0;
    for (u32 bits = 0; bits <= 0xFFFFu; ++bits) {
        const u16 half = static_cast<u16>(bits);
        const f32 value = halfBitsToFloat(half);
        const f64 reference = halfValueReference(half);
        if (std::isnan(reference)) {
            ++nans;
            CHECK(isNaN(value));
            // Quiet NaNs keep their payload; signalling ones are made quiet.
            CHECK_EQ(static_cast<u32>(floatToHalfBits(value)), bits | 0x0200u);
        } else {
            CHECK(static_cast<f64>(value) == reference && signBit(value) == std::signbit(reference));
            CHECK_EQ(static_cast<u32>(floatToHalfBits(value)), bits);
        }
    }
    CHECK_EQ(nans, 2046);

    // Floats to halves against the reference: a sweep of all 2^32 bit patterns (every 1021st,
    // or all of them with CYSKALYR_TEST_EXHAUSTIVE=1), then the neighbourhood of every tie.
    CY_WARNING_PUSH
    CY_WARNING_DISABLE_MSVC(4996)
    CY_WARNING_DISABLE_GNU("-Wdeprecated-declarations")
    const char* exhaustiveSetting = std::getenv("CYSKALYR_TEST_EXHAUSTIVE");
    CY_WARNING_POP
    const bool exhaustive = exhaustiveSetting != nullptr && exhaustiveSetting[0] == '1';
    const u64 step = exhaustive ? 1 : 1021ull * static_cast<u64>(kWorkDivisor);
    u64 wrong = 0;
    u64 tested = 0;
    for (u64 bits = 0; bits <= 0xFFFFFFFFull; bits += step) {
        const f32 value = detail::fromBits<f32>(static_cast<u32>(bits));
        wrong += sameBits(halfBitsToFloat(floatToHalfBits(value)), nearestHalfReference(value)) ? u64{0} : u64{1};
        ++tested;
    }
    for (u32 bits = 0; bits < 0x7C00u; ++bits) {
        // The midpoint between two consecutive halves, and its two neighbours in f32.
        const f64 low = halfValueReference(static_cast<u16>(bits));
        const f64 high = bits == 0x7BFFu ? 65536.0 : halfValueReference(static_cast<u16>(bits + 1));
        const f32 middle = static_cast<f32>(0.5 * (low + high)); // exact: 12 significant bits at most
        for (const f32 value : {nextDown(middle), middle, nextUp(middle), -middle}) {
            wrong += sameBits(halfBitsToFloat(floatToHalfBits(value)), nearestHalfReference(value)) ? u64{0} : u64{1};
            ++tested;
        }
        // A tie goes to the even half.
        const u16 rounded = floatToHalfBits(middle);
        wrong += (rounded & 1u) == 0 && (rounded == bits || rounded == bits + 1) ? u64{0} : u64{1};
    }
    std::printf("       float -> half: %llu values against the reference%s\n", static_cast<unsigned long long>(tested),
                exhaustive ? " (exhaustive)" : "");
    CHECK_EQ(wrong, u64{0});

    // Conversion is monotonic and the vectors pack component by component.
    cysokl::Pcg32 rng(0x4A1Full);
    for (int i = 0; i < 100000 / kWorkDivisor; ++i) {
        const f32 a = static_cast<f32>(randomLogUniform(rng, -26, 17));
        const f32 b = nextUp(a);
        CHECK(Half(b).toFloat() >= Half(a).toFloat());
        const Vec4 v{a, -a, a * 0.5f, 1.0f};
        const HalfVec4 packed(v);
        CHECK(packed.x == Half(v.x) && packed.y == Half(v.y) && packed.z == Half(v.z) && packed.w == Half(v.w));
        CHECK(HalfVec3(v.xyz()).toVec3() == packed.toVec4().xyz() &&
              HalfVec2(Vec2(a, -a)).toVec2().y == packed.y.toFloat());
        // The error is at most half a quantum.
        if (a >= 0x1.0p-14f && 65504.0f >= a) {
            CHECK(std::fabs(static_cast<f64>(Half(a).toFloat()) - static_cast<f64>(a)) <=
                  static_cast<f64>(a) * 0x1.0p-11);
        }
    }
    CHECK(Half(0.0f) == Half(-0.0f) && !(Half(Constants<f32>::nan) == Half(Constants<f32>::nan)));
    CHECK(cysokl::hashOf(Half(1.5f)) == Half(1.5f).hash() && Half(0.0f).hash() == Half(-0.0f).hash());
    CHECK(cysokl::typeName<Half>() == "CySkalyr.Half" && cysokl::typeName<HalfVec4>() == "CySkalyr.HalfVec4");
}

// ---------------------------------------------------------------------------------------------------
// Colours
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(Colors) {
    // The sRGB curves against their definition, evaluated in f64 with the C library.
    Digest digest;
    f64 worstDecode = 0.0;
    f64 worstEncode = 0.0;
    f32 previousLinear = -1.0f;
    f32 previousEncoded = -1.0f;
    for (int i = 0; i <= 4096; ++i) {
        const f32 x = static_cast<f32>(i) / 4096.0f;
        const f64 xd = static_cast<f64>(x);
        const f32 linear = srgbToLinear(x);
        const f32 encoded = linearToSrgb(x);
        const f64 linearReference = xd <= 0.04045 ? xd / 12.92 : std::pow((xd + 0.055) / 1.055, 2.4);
        const f64 encodedReference = xd <= 0.0031308 ? xd * 12.92 : 1.055 * std::pow(xd, 1.0 / 2.4) - 0.055;
        worstDecode = (std::max)(worstDecode, std::fabs(static_cast<f64>(linear) - linearReference));
        worstEncode = (std::max)(worstEncode, std::fabs(static_cast<f64>(encoded) - encodedReference));
        CHECK(linear >= previousLinear && encoded >= previousEncoded); // monotonic, also across the knee
        previousLinear = linear;
        previousEncoded = encoded;
        digest.add(linear);
        digest.add(encoded);
        // The two curves are inverse of each other.
        CHECK(nearlyEqual(linearToSrgb(linear), x, 4.0e-7f, 0.0f) &&
              nearlyEqual(srgbToLinear(encoded), x, 4.0e-7f, 0.0f));
        CHECK(srgbToLinear(-x) == -linear && linearToSrgb(-x) == -encoded);
    }
    std::printf("       sRGB curves: max error %.2e (decode), %.2e (encode) against the definition in f64\n",
                worstDecode, worstEncode);
    CHECK(worstDecode <= 1.5e-7 && worstEncode <= 1.5e-7);

    // Bytes survive a round trip through linear floats, for every value of every channel.
    for (u32 value = 0; value <= 255; ++value) {
        const Color8 encoded(static_cast<u8>(value), static_cast<u8>(255 - value), static_cast<u8>(value ^ 0x55u),
                             static_cast<u8>(value));
        const Color linear = toLinear(encoded);
        CHECK(toSrgb8(linear) == encoded);
        CHECK(toUnorm8(fromUnorm8(encoded)) == encoded);
        digest.add(linear.r);
        CHECK_BITS(linear.a, static_cast<f32>(value) / 255.0f);
    }
    std::printf("       colour digest 0x%016llX\n", static_cast<unsigned long long>(digest.value()));
    CHECK_EQ(digest.value(), u64{0xCBB1A2AE26EF749Cull}); // identical on every platform

    // Encoding clamps; NaN does not crash.
    CHECK(toSrgb8(Color(2.0f, -1.0f, 0.5f, 7.0f)) == Color8(255, 0, 188, 255));
    CHECK(toSrgb8(Color(Constants<f32>::nan, 0.0f, 0.0f, Constants<f32>::nan)) == Color8(0, 0, 0, 0));
    // Known values.
    CHECK(nearlyEqual(srgbToLinear(0.5f), 0.214041140f, 1.0e-7f, 0.0f) &&
          nearlyEqual(linearToSrgb(0.18f), 0.461356129f, 2.0e-7f, 0.0f));
    CHECK(nearlyEqual(luminance(Color::white()), 1.0f, 1.0e-7f, 0.0f) && luminance(Color::black()) == 0.0f);
    CHECK(luminance(Color::green()) > luminance(Color::red()) && luminance(Color::red()) > luminance(Color::blue()));
    CHECK(Color::fromSrgb(1.0f, 0.5f, 0.0f) == Color(1.0f, srgbToLinear(0.5f), 0.0f, 1.0f));

    cysokl::Pcg32 rng(0xC0102ull);
    for (int i = 0; i < 20000; ++i) {
        const Color c{rng.nextFloat(), rng.nextFloat(), rng.nextFloat(), rng.nextFloat() * 0.99f + 0.01f};
        CHECK(nearlyEqual(unpremultiplied(premultiplied(c)), c, 1.0e-5f, 1.0e-5f));
        CHECK(lerp(c, Color::white(), 0.0f) == c && lerp(c, Color::white(), 1.0f) == Color::white());
        CHECK(Color(c.toVec4()) == c && Color(c.rgb(), c.a) == c && c.withAlpha(0.5f).a == 0.5f);
        // HSV round trip (the hue is undefined for greys, the saturation for black).
        const Hsv hsv = toHsv(c);
        CHECK(hsv.hue >= 0.0f && 360.0f > hsv.hue && hsv.saturation >= 0.0f && 1.0f >= hsv.saturation);
        CHECK(nearlyEqual(fromHsv(hsv, c.a), c, 2.0e-6f, 2.0e-6f));
        CHECK(nearlyEqual(fromHsv(Hsv{hsv.hue + 360.0f, hsv.saturation, hsv.value}, c.a), c, 2.0e-4f, 2.0e-4f));
        const Hsv chosen{rng.nextFloat() * 359.0f, rng.nextFloat() * 0.9f + 0.1f, rng.nextFloat() * 0.9f + 0.1f};
        const Hsv back = toHsv(fromHsv(chosen));
        CHECK(nearlyEqual(back.hue, chosen.hue, 2.0e-3f, 0.0f) &&
              nearlyEqual(back.saturation, chosen.saturation, 2.0e-5f, 0.0f) &&
              nearlyEqual(back.value, chosen.value, 1.0e-6f, 0.0f));
    }
    CHECK(unpremultiplied(Color(0.5f, 0.5f, 0.5f, 0.0f)) == Color::transparent());
    CHECK(saturate(Color(2.0f, -1.0f, 0.5f, 3.0f)) == Color(1.0f, 0.0f, 0.5f, 1.0f));
    CHECK(Color::red() + Color::green().withAlpha(0.0f) == Color::yellow() &&
          Color::white() * 0.5f == Color(0.5f, 0.5f, 0.5f, 0.5f));
    CHECK(cysokl::hashOf(Color::red()) == Color::red().hash() &&
          cysokl::hashOf(Color8(1, 2, 3, 4)) == Color8(1, 2, 3, 4).hash());
    CHECK(cysokl::typeName<Color>() == "CySkalyr.Color" && cysokl::typeName<Color8>() == "CySkalyr.Color8");
}

// ---------------------------------------------------------------------------------------------------
// Easing
// ---------------------------------------------------------------------------------------------------
struct EasingFamily {
    const char* name;
    f64 (*in)(f64);
    f64 (*out)(f64);
    f64 (*inOut)(f64);
    f32 (*inF)(f32);
    f32 (*outF)(f32);
    f32 (*inOutF)(f32);
    bool monotonic; ///< stays in [0, 1] and never decreases
};

#define CYSKALYR_EASING_FAMILY(Name, monotonic)                                                                        \
    EasingFamily {                                                                                                     \
        #Name, &easeIn##Name<f64>, &easeOut##Name<f64>, &easeInOut##Name<f64>, &easeIn##Name<f32>,                     \
            &easeOut##Name<f32>, &easeInOut##Name<f32>, monotonic                                                      \
    }

CYSKALYR_TEST(EasingFunctions) {
    const EasingFamily families[] = {
        CYSKALYR_EASING_FAMILY(Quad, true),     CYSKALYR_EASING_FAMILY(Cubic, true),
        CYSKALYR_EASING_FAMILY(Quart, true),    CYSKALYR_EASING_FAMILY(Quint, true),
        CYSKALYR_EASING_FAMILY(Sine, true),     CYSKALYR_EASING_FAMILY(Expo, true),
        CYSKALYR_EASING_FAMILY(Circ, true),     CYSKALYR_EASING_FAMILY(Back, false),
        CYSKALYR_EASING_FAMILY(Elastic, false), CYSKALYR_EASING_FAMILY(Bounce, false),
    };
    Digest digest;
    for (const EasingFamily& family : families) {
        // Exact end points, in both precisions; the middle of InOut is exactly 1/2.
        for (const auto f : {family.in, family.out, family.inOut}) {
            CHECK(f(0.0) == 0.0 && f(1.0) == 1.0);
        }
        for (const auto f : {family.inF, family.outF, family.inOutF}) {
            CHECK(f(0.0f) == 0.0f && f(1.0f) == 1.0f);
        }
        CHECK(family.inOut(0.5) == 0.5 && family.inOutF(0.5f) == 0.5f);

        f64 previous[3] = {0.0, 0.0, 0.0};
        f64 largestStep = 0.0;
        const int steps = 4096;
        for (int i = 0; i <= steps; ++i) {
            const f64 t = static_cast<f64>(i) / steps;
            const f64 values[3] = {family.in(t), family.out(t), family.inOut(t)};
            // The relations between the three members of a family.
            CHECK(nearlyEqual(values[1], 1.0 - family.in(1.0 - t), 1.0e-15, 0.0));
            CHECK(nearlyEqual(values[2], 1.0 - family.inOut(1.0 - t), 1.0e-14, 0.0)); // symmetric about the centre
            CHECK(nearlyEqual(values[2], 0.5 > t ? family.in(2.0 * t) * 0.5 : 1.0 - family.in(2.0 - 2.0 * t) * 0.5, 0.0,
                              0.0));
            for (int k = 0; k < 3; ++k) {
                if (family.monotonic) {
                    CHECK(values[k] >= previous[k] && values[k] >= 0.0 && 1.0 >= values[k]);
                }
                largestStep = (std::max)(largestStep, std::fabs(values[k] - previous[k]));
                previous[k] = values[k];
                digest.add(values[k]);
            }
            // f32 agrees with f64.
            const f32 tf = static_cast<f32>(t);
            CHECK(nearlyEqual(static_cast<f64>(family.inF(tf)), family.in(static_cast<f64>(tf)), 4.0e-6, 0.0));
            CHECK(nearlyEqual(static_cast<f64>(family.outF(tf)), family.out(static_cast<f64>(tf)), 4.0e-6, 0.0));
            CHECK(nearlyEqual(static_cast<f64>(family.inOutF(tf)), family.inOut(static_cast<f64>(tf)), 4.0e-6, 0.0));
            digest.add(family.inF(tf));
        }
        // Continuous: no jump between neighbouring samples (the steepest curve, Elastic, moves
        // by less than 3 % per step of 1/4096).
        CHECK(0.03 > largestStep);
    }
    std::printf("       easing digest 0x%016llX\n", static_cast<unsigned long long>(digest.value()));
    CHECK_EQ(digest.value(), u64{0xF556DD3262841EDCull}); // identical on every platform

    // Known values.
    CHECK(nearlyEqual(easeInSine(0.5), 1.0 - std::cos(0.25 * 3.14159265358979323846), 1.0e-15, 0.0));
    CHECK(nearlyEqual(easeInCirc(0.6), 0.2, 1.0e-15, 0.0) &&
          nearlyEqual(easeInExpo(0.5), (0.03125 - 1.0 / 1024.0) / (1.0 - 1.0 / 1024.0), 1.0e-15, 0.0));
    CHECK(easeOutBounce(0.5) == 0.765625 && easeInBounce(0.5) == 0.234375);
    // Back overshoots by 10 %, Elastic oscillates around its end value.
    f64 lowest = 0.0;
    f64 highest = 0.0;
    for (int i = 0; i <= 4096; ++i) {
        lowest = (std::min)(lowest, easeInBack(i / 4096.0));
        highest = (std::max)(highest, easeOutElastic(i / 4096.0));
    }
    CHECK(nearlyEqual(lowest, -0.1, 1.0e-4, 0.0) && highest > 1.2 && 1.5 > highest);
}

// ---------------------------------------------------------------------------------------------------
// Splines
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(Splines) {
    cysokl::Pcg32 rng(0x5B11Eull);
    const auto randomPoint = [&] {
        return DVec3{randomRange(rng, -100.0, 100.0), randomRange(rng, -100.0, 100.0), randomRange(rng, -100.0, 100.0)};
    };
    for (int i = 0; i < 20000; ++i) {
        const DVec3 p0 = randomPoint();
        const DVec3 p1 = randomPoint();
        const DVec3 p2 = randomPoint();
        const DVec3 p3 = randomPoint();
        const DVec3 p4 = randomPoint();
        const f64 t = rng.nextDouble();
        const f64 h = 1.0e-6;

        // Bezier against De Casteljau's construction (repeated linear interpolation).
        const DVec3 q0 = lerp(p0, p1, t);
        const DVec3 q1 = lerp(p1, p2, t);
        const DVec3 q2 = lerp(p2, p3, t);
        CHECK(nearlyEqual(bezierQuadratic(p0, p1, p2, t), lerp(q0, q1, t), 1.0e-12, 0.0));
        CHECK(nearlyEqual(bezierCubic(p0, p1, p2, p3, t), lerp(lerp(q0, q1, t), lerp(q1, q2, t), t), 1.0e-12, 0.0));
        CHECK(bezierQuadratic(p0, p1, p2, 0.0) == p0 && bezierQuadratic(p0, p1, p2, 1.0) == p2);
        CHECK(bezierCubic(p0, p1, p2, p3, 0.0) == p0 && bezierCubic(p0, p1, p2, p3, 1.0) == p3);
        // Derivatives: at the ends, and against a centred difference.
        CHECK(bezierQuadraticDerivative(p0, p1, p2, 0.0) == (p1 - p0) * 2.0 &&
              bezierCubicDerivative(p0, p1, p2, p3, 1.0) == (p3 - p2) * 3.0);
        CHECK(nearlyEqual(bezierQuadraticDerivative(p0, p1, p2, t),
                          (bezierQuadratic(p0, p1, p2, t + h) - bezierQuadratic(p0, p1, p2, t - h)) / (2.0 * h), 1.0e-5,
                          0.0));
        CHECK(nearlyEqual(bezierCubicDerivative(p0, p1, p2, p3, t),
                          (bezierCubic(p0, p1, p2, p3, t + h) - bezierCubic(p0, p1, p2, p3, t - h)) / (2.0 * h), 1.0e-5,
                          0.0));

        // Hermite: positions and derivatives at both ends are the ones given.
        CHECK(hermite(p0, p1, p2, p3, 0.0) == p0 && hermite(p0, p1, p2, p3, 1.0) == p2);
        CHECK(hermiteDerivative(p0, p1, p2, p3, 0.0) == p1 && hermiteDerivative(p0, p1, p2, p3, 1.0) == p3);
        CHECK(nearlyEqual(hermiteDerivative(p0, p1, p2, p3, t),
                          (hermite(p0, p1, p2, p3, t + h) - hermite(p0, p1, p2, p3, t - h)) / (2.0 * h), 1.0e-5, 0.0));
        // A cubic Bezier is the Hermite curve of its end points and three times its end legs.
        CHECK(nearlyEqual(hermite(p0, (p1 - p0) * 3.0, p3, (p3 - p2) * 3.0, t), bezierCubic(p0, p1, p2, p3, t), 1.0e-11,
                          0.0));

        // Catmull-Rom: through its two middle points, and smooth from one segment to the next.
        CHECK(catmullRom(p0, p1, p2, p3, 0.0) == p1 && catmullRom(p0, p1, p2, p3, 1.0) == p2);
        CHECK(catmullRomDerivative(p0, p1, p2, p3, 1.0) == catmullRomDerivative(p1, p2, p3, p4, 0.0));
        CHECK(catmullRomDerivative(p0, p1, p2, p3, 0.0) == (p2 - p0) * 0.5);
        // Equally spaced points on a line give the line, at constant speed.
        const DVec3 step = p1 - p0;
        CHECK(nearlyEqual(catmullRom(p0, p0 + step, p0 + step * 2.0, p0 + step * 3.0, t), p0 + step * (1.0 + t),
                          1.0e-11, 0.0));
    }
    // Scalars and the f32 vector types.
    CHECK(bezierCubic(0.0f, 0.0f, 1.0f, 1.0f, 0.5f) == 0.5f && hermite(1.0, 0.0, 5.0, 0.0, 0.5) == 3.0);
    CHECK(bezierQuadratic(Vec2(0.0f, 0.0f), Vec2(1.0f, 2.0f), Vec2(2.0f, 0.0f), 0.5f) == Vec2(1.0f, 1.0f));
    CHECK(catmullRom(Vec4::zero(), Vec4::one(), Vec4(2.0f), Vec4(3.0f), 0.25f) == Vec4(1.25f));
    CHECK(bezierCubicDerivative(Vec3::zero(), Vec3::forward(), Vec3::forward() * 2.0f, Vec3::forward() * 3.0f, 0.3f) ==
          Vec3::forward() * 3.0f);
}

} // namespace cyskalyr::tests

int main() {
    return cyskalyr::test::runAll("cyskalyr_random_and_extras_regression");
}
