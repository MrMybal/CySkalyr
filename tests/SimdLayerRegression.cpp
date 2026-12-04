// CySkalyr - SimdLayerRegression.cpp
// Jalon 1: the inline SIMD layer (simd/Float4.h). Every operation is compared, bit for bit, with
// the same operation written lane by lane in plain f32 arithmetic: the SSE2, NEON and scalar
// backends must all agree with that reference (NaN lanes compare as "any NaN").
//
// The whole test suite also runs in a configuration built with CYSKALYR_SIMD_FORCE_SCALAR=ON,
// which exercises the scalar fallback of the layer on x64.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/core/Math.h"
#include "cyskalyr/simd/Estimate.h"
#include "cyskalyr/simd/Float4.h"
#include "cyskalyr/simd/SinLanes.h"

#include <cmath>
#include <cstring>
#include <iterator>
#include <limits>
#include <vector>

namespace cyskalyr::tests {

using namespace cyskalyr::test;
using namespace cyskalyr::simd;

namespace {

struct Lanes {
    f32 v[4];
};

Lanes lanesOf(Float4 a) {
    Lanes lanes{};
    store4(lanes.v, a);
    return lanes;
}

Float4 toFloat4(const Lanes& lanes) {
    return load4(lanes.v);
}

bool sameLanes(Float4 actual, const Lanes& expected) {
    const Lanes got = lanesOf(actual);
    return sameBits(got.v[0], expected.v[0]) && sameBits(got.v[1], expected.v[1]) &&
           sameBits(got.v[2], expected.v[2]) && sameBits(got.v[3], expected.v[3]);
}

f32 randomLane(cysokl::Pcg32& rng) {
    constexpr f32 kSpecial[] = {0.0f,
                                -0.0f,
                                1.0f,
                                -1.0f,
                                2.0f,
                                0.5f,
                                std::numeric_limits<f32>::infinity(),
                                -std::numeric_limits<f32>::infinity(),
                                std::numeric_limits<f32>::quiet_NaN(),
                                std::numeric_limits<f32>::max(),
                                std::numeric_limits<f32>::min(),
                                std::numeric_limits<f32>::denorm_min(),
                                -std::numeric_limits<f32>::denorm_min()};
    switch (rng.nextBounded(4)) {
    case 0: return randomBitsF32(rng);
    case 1: return kSpecial[rng.nextBounded(static_cast<u32>(std::size(kSpecial)))];
    case 2: return static_cast<f32>(randomRange(rng, -100.0, 100.0));
    default: return static_cast<f32>(randomLogUniform(rng, -40, 40));
    }
}

Lanes randomLanes(cysokl::Pcg32& rng) {
    return {{randomLane(rng), randomLane(rng), randomLane(rng), randomLane(rng)}};
}

template <typename Fn> Lanes mapLanes(const Lanes& a, Fn fn) {
    return {{fn(a.v[0]), fn(a.v[1]), fn(a.v[2]), fn(a.v[3])}};
}

template <typename Fn> Lanes zipLanes(const Lanes& a, const Lanes& b, Fn fn) {
    return {{fn(a.v[0], b.v[0]), fn(a.v[1], b.v[1]), fn(a.v[2], b.v[2]), fn(a.v[3], b.v[3])}};
}

/// The reference lane operations go through volatile so that the compiler cannot fuse or
/// reorder them: each is one individually rounded IEEE operation.
f32 exact(f32 value) {
    return opaque(value);
}

u32 maskBits(const Lanes& a, const Lanes& b, bool (*predicate)(f32, f32)) {
    u32 bits = 0;
    for (u32 i = 0; i < 4; ++i) {
        bits |= predicate(a.v[i], b.v[i]) ? (1u << i) : 0u;
    }
    return bits;
}

} // namespace

CYSKALYR_TEST(InlineBackendMatchesTheConfiguration) {
#if CYSKALYR_SIMD_FORCE_SCALAR
    CHECK(kInlineBackend == InlineBackend::Scalar);
#elif CYSOKL_ARCH_X64
    CHECK(kInlineBackend == InlineBackend::Sse2);
#elif CYSOKL_ARCH_ARM64
    CHECK(kInlineBackend == InlineBackend::Neon);
#else
    CHECK(kInlineBackend == InlineBackend::Scalar);
#endif
    CHECK_EQ(CYSKALYR_SIMD_SSE2 + CYSKALYR_SIMD_NEON + CYSKALYR_SIMD_SCALAR, 1);
    CHECK(sizeof(Float4) == 16 && sizeof(Mask4) == 16);
    std::printf("       inline SIMD backend: %s\n", toString(kInlineBackend));
}

CYSKALYR_TEST(ConstructionLoadAndStore) {
    CHECK(sameLanes(zero(), {{0.0f, 0.0f, 0.0f, 0.0f}}));
    CHECK(sameLanes(splat(opaque(2.5f)), {{2.5f, 2.5f, 2.5f, 2.5f}}));
    const Float4 a = set(opaque(1.0f), opaque(2.0f), opaque(3.0f), opaque(4.0f));
    CHECK(sameLanes(a, {{1.0f, 2.0f, 3.0f, 4.0f}}));
    CHECK_BITS(getX(a), 1.0f);
    CHECK_BITS(get<0>(a), 1.0f);
    CHECK_BITS(get<1>(a), 2.0f);
    CHECK_BITS(get<2>(a), 3.0f);
    CHECK_BITS(get<3>(a), 4.0f);

    // Every offset inside a 16-byte block: load4 / store4 take unaligned addresses.
    alignas(16) f32 buffer[12];
    for (int i = 0; i < 12; ++i) {
        buffer[i] = static_cast<f32>(i + 1);
    }
    for (int offset = 0; offset < 4; ++offset) {
        const f32* p = buffer + offset;
        CHECK(sameLanes(load4(p), {{p[0], p[1], p[2], p[3]}}));
        CHECK(sameLanes(load3(p), {{p[0], p[1], p[2], 0.0f}}));
        CHECK(sameLanes(load2(p), {{p[0], p[1], 0.0f, 0.0f}}));

        alignas(16) f32 out[12];
        for (f32& value : out) {
            value = -1.0f;
        }
        store4(out + offset, a);
        CHECK(out[offset] == 1.0f && out[offset + 3] == 4.0f && out[offset + 4] == -1.0f);
        for (f32& value : out) {
            value = -1.0f;
        }
        store3(out + offset, a); // must not touch the fourth float
        CHECK(out[offset] == 1.0f && out[offset + 1] == 2.0f && out[offset + 2] == 3.0f && out[offset + 3] == -1.0f);
        for (f32& value : out) {
            value = -1.0f;
        }
        store2(out + offset, a);
        CHECK(out[offset] == 1.0f && out[offset + 1] == 2.0f && out[offset + 2] == -1.0f);
    }
    CHECK(sameLanes(load4a(buffer), {{1.0f, 2.0f, 3.0f, 4.0f}}));
    alignas(16) f32 aligned[4] = {};
    store4a(aligned, a);
    CHECK(aligned[0] == 1.0f && aligned[3] == 4.0f);

    // Exact-size heap blocks: AddressSanitizer reports any access past the 3rd / 2nd float.
    std::vector<f32> three = {5.0f, 6.0f, 7.0f};
    CHECK(sameLanes(load3(three.data()), {{5.0f, 6.0f, 7.0f, 0.0f}}));
    store3(three.data(), a);
    CHECK(three[0] == 1.0f && three[1] == 2.0f && three[2] == 3.0f);
    std::vector<f32> two = {8.0f, 9.0f};
    CHECK(sameLanes(load2(two.data()), {{8.0f, 9.0f, 0.0f, 0.0f}}));
    store2(two.data(), a);
    CHECK(two[0] == 1.0f && two[1] == 2.0f);
    // The zero lanes of load3 / load2 are +0.
    CHECK(cyskalyr::detail::toBits(get<3>(load3(buffer))) == 0u &&
          cyskalyr::detail::toBits(get<2>(load2(buffer))) == 0u);
}

CYSKALYR_TEST(ArithmeticMatchesScalarLanes) {
    cysokl::Pcg32 rng(0x51D4ull);
    const int count = 300000 / kWorkDivisor;
    int failures = 0;
    for (int i = 0; i < count; ++i) {
        const Lanes a = randomLanes(rng);
        const Lanes b = randomLanes(rng);
        const Lanes c = randomLanes(rng);
        const Float4 fa = toFloat4(a);
        const Float4 fb = toFloat4(b);
        const Float4 fc = toFloat4(c);
        bool ok = true;
        ok = ok && sameLanes(fa + fb, zipLanes(a, b, [](f32 x, f32 y) { return exact(x + y); }));
        ok = ok && sameLanes(fa - fb, zipLanes(a, b, [](f32 x, f32 y) { return exact(x - y); }));
        ok = ok && sameLanes(fa * fb, zipLanes(a, b, [](f32 x, f32 y) { return exact(x * y); }));
        ok = ok && sameLanes(fa / fb, zipLanes(a, b, [](f32 x, f32 y) { return exact(x / y); }));
        ok = ok && sameLanes(-fa, mapLanes(a, [](f32 x) {
                 return cyskalyr::detail::fromBits<f32>(cyskalyr::detail::toBits(x) ^ 0x80000000u);
             }));
        ok = ok && sameLanes(abs(fa), mapLanes(a, [](f32 x) { return std::fabs(x); }));
        ok = ok && sameLanes(sqrt(fa), mapLanes(a, [](f32 x) { return std::sqrt(x); }));
        // min / max: the second operand wins when the comparison fails.
        ok = ok && sameLanes((min)(fa, fb), zipLanes(a, b, [](f32 x, f32 y) { return y > x ? x : y; }));
        ok = ok && sameLanes((max)(fa, fb), zipLanes(a, b, [](f32 x, f32 y) { return x > y ? x : y; }));
        ok = ok && sameLanes(bitXor(fa, fb), zipLanes(a, b, [](f32 x, f32 y) {
                                 return cyskalyr::detail::fromBits<f32>(cyskalyr::detail::toBits(x) ^
                                                                        cyskalyr::detail::toBits(y));
                             }));
        // mulAdd is a multiplication followed by an addition, never a fused operation.
        const Lanes product = zipLanes(a, b, [](f32 x, f32 y) { return exact(x * y); });
        ok = ok && sameLanes(mulAdd(fa, fb, fc), zipLanes(product, c, [](f32 x, f32 y) { return exact(x + y); }));
        if (!ok && ++failures <= 3) {
            std::fprintf(stderr, "  lane mismatch for a=(%a %a %a %a) b=(%a %a %a %a)\n", static_cast<double>(a.v[0]),
                         static_cast<double>(a.v[1]), static_cast<double>(a.v[2]), static_cast<double>(a.v[3]),
                         static_cast<double>(b.v[0]), static_cast<double>(b.v[1]), static_cast<double>(b.v[2]),
                         static_cast<double>(b.v[3]));
        }
    }
    CHECK_EQ(failures, 0);
}

CYSKALYR_TEST(MinMaxSemantics) {
    const f32 nan = std::numeric_limits<f32>::quiet_NaN();
    // (a, b) pairs per lane: (NaN, 1), (1, NaN), (+0, -0), (-0, +0).
    const Float4 a = set(nan, 1.0f, 0.0f, -0.0f);
    const Float4 b = set(1.0f, nan, -0.0f, 0.0f);
    const Lanes lower = lanesOf((min)(a, b));
    CHECK_BITS(lower.v[0], 1.0f);  // NaN in the first operand: the second is returned
    CHECK(isNaN(lower.v[1]));      // NaN in the second operand: the second is returned
    CHECK_BITS(lower.v[2], -0.0f); // equal zeros: the second is returned
    CHECK_BITS(lower.v[3], 0.0f);
    const Lanes upper = lanesOf((max)(a, b));
    CHECK_BITS(upper.v[0], 1.0f);
    CHECK(isNaN(upper.v[1]));
    CHECK_BITS(upper.v[2], -0.0f);
    CHECK_BITS(upper.v[3], 0.0f);
    // Same semantics as the scalar helpers of core/Scalar.h.
    CHECK_BITS(lower.v[0], (cyskalyr::min)(opaque(nan), opaque(1.0f)));
    CHECK_BITS(lower.v[2], (cyskalyr::min)(opaque(0.0f), opaque(-0.0f)));
    CHECK_BITS(upper.v[3], (cyskalyr::max)(opaque(-0.0f), opaque(0.0f)));
}

CYSKALYR_TEST(ComparisonsMasksAndSelect) {
    cysokl::Pcg32 rng(0xC0DEull);
    const int count = 200000 / kWorkDivisor;
    int failures = 0;
    for (int i = 0; i < count; ++i) {
        Lanes a = randomLanes(rng);
        Lanes b = randomLanes(rng);
        for (int lane = 0; lane < 4; ++lane) { // make equal lanes frequent
            if (rng.nextBounded(4) == 0) {
                b.v[lane] = a.v[lane];
            }
        }
        const Float4 fa = toFloat4(a);
        const Float4 fb = toFloat4(b);
        const u32 eq = maskBits(a, b, [](f32 x, f32 y) { return x == y; });
        const u32 ne = maskBits(a, b, [](f32 x, f32 y) { return x != y; });
        const u32 gt = maskBits(a, b, [](f32 x, f32 y) { return x > y; });
        const u32 ge = maskBits(a, b, [](f32 x, f32 y) { return x >= y; });
        const u32 lt = maskBits(a, b, [](f32 x, f32 y) { return x < y; });
        const u32 le = maskBits(a, b, [](f32 x, f32 y) { return x <= y; });
        bool ok = moveMask(cmpEq(fa, fb)) == eq && moveMask(cmpNe(fa, fb)) == ne && moveMask(cmpGt(fa, fb)) == gt &&
                  moveMask(cmpGe(fa, fb)) == ge && moveMask(cmpLt(fa, fb)) == lt && moveMask(cmpLe(fa, fb)) == le;
        const Mask4 mGt = cmpGt(fa, fb);
        const Mask4 mEq = cmpEq(fa, fb);
        ok = ok && moveMask(mGt & mEq) == (gt & eq) && moveMask(mGt | mEq) == (gt | eq) &&
             moveMask(~mGt) == (~gt & 0xFu);
        ok = ok && anyTrue(mGt) == (gt != 0) && allTrue(mGt) == (gt == 0xFu) && allTrue3(mGt) == ((gt & 7u) == 7u);
        // select: bitwise choice, lane by lane (NaN payloads and signed zeros pass through).
        Lanes chosen{};
        for (u32 lane = 0; lane < 4; ++lane) {
            chosen.v[lane] = ((gt >> lane) & 1u) != 0 ? a.v[lane] : b.v[lane];
        }
        const Lanes selected = lanesOf(select(mGt, fa, fb));
        ok = ok && std::memcmp(selected.v, chosen.v, sizeof(chosen.v)) == 0;
        if (!ok) {
            ++failures;
        }
    }
    CHECK_EQ(failures, 0);
    const Float4 ones = splat(1.0f);
    CHECK_EQ(moveMask(cmpEq(ones, ones)), 0xFu);
    CHECK_EQ(moveMask(cmpGt(ones, ones)), 0u);
    CHECK_EQ(moveMask(cmpGt(set(2.0f, 0.0f, 2.0f, 0.0f), ones)), 0x5u); // lanes 0 and 2
}

CYSKALYR_TEST(SwizzleAndShuffle) {
    const Float4 a = set(10.0f, 11.0f, 12.0f, 13.0f);
    const Float4 b = set(20.0f, 21.0f, 22.0f, 23.0f);
    CHECK(sameLanes(swizzle<0, 1, 2, 3>(a), {{10.0f, 11.0f, 12.0f, 13.0f}}));
    CHECK(sameLanes(swizzle<3, 2, 1, 0>(a), {{13.0f, 12.0f, 11.0f, 10.0f}}));
    CHECK(sameLanes(swizzle<1, 2, 0, 3>(a), {{11.0f, 12.0f, 10.0f, 13.0f}}));
    CHECK(sameLanes(swizzle<2, 0, 1, 3>(a), {{12.0f, 10.0f, 11.0f, 13.0f}}));
    CHECK(sameLanes(swizzle<0, 0, 0, 0>(a), {{10.0f, 10.0f, 10.0f, 10.0f}}));
    CHECK(sameLanes(swizzle<3, 3, 3, 3>(a), {{13.0f, 13.0f, 13.0f, 13.0f}}));
    CHECK(sameLanes(swizzle<1, 0, 3, 2>(a), {{11.0f, 10.0f, 13.0f, 12.0f}}));
    CHECK(sameLanes(swizzle<2, 3, 0, 1>(a), {{12.0f, 13.0f, 10.0f, 11.0f}}));
    CHECK(sameLanes(swizzle<0, 2, 1, 3>(a), {{10.0f, 12.0f, 11.0f, 13.0f}}));
    CHECK(sameLanes(shuffle<0, 1, 0, 1>(a, b), {{10.0f, 11.0f, 20.0f, 21.0f}}));
    CHECK(sameLanes(shuffle<2, 3, 2, 3>(a, b), {{12.0f, 13.0f, 22.0f, 23.0f}}));
    CHECK(sameLanes(shuffle<0, 2, 1, 3>(a, b), {{10.0f, 12.0f, 21.0f, 23.0f}}));
    CHECK(sameLanes(shuffle<3, 0, 3, 0>(a, b), {{13.0f, 10.0f, 23.0f, 20.0f}}));
    CHECK(sameLanes(shuffle<1, 1, 2, 2>(b, a), {{21.0f, 21.0f, 12.0f, 12.0f}}));
}

CYSKALYR_TEST(HorizontalSumsHaveAFixedOrder) {
    cysokl::Pcg32 rng(0xD07ull);
    const int count = 300000 / kWorkDivisor;
    int failures = 0;
    for (int i = 0; i < count; ++i) {
        const Lanes a = randomLanes(rng);
        const Lanes b = randomLanes(rng);
        const Float4 fa = toFloat4(a);
        const Float4 fb = toFloat4(b);
        // sum3 = (x + y) + z, sum4 = (x + y) + (z + w): the order matters in floating point.
        const f32 expectedSum3 = exact(exact(a.v[0] + a.v[1]) + a.v[2]);
        const f32 expectedSum4 = exact(exact(a.v[0] + a.v[1]) + exact(a.v[2] + a.v[3]));
        const Lanes p = zipLanes(a, b, [](f32 x, f32 y) { return exact(x * y); });
        const f32 expectedDot3 = exact(exact(p.v[0] + p.v[1]) + p.v[2]);
        const f32 expectedDot4 = exact(exact(p.v[0] + p.v[1]) + exact(p.v[2] + p.v[3]));
        bool ok = sameBits(sum3(fa), expectedSum3) && sameBits(sum4(fa), expectedSum4) &&
                  sameBits(dot3(fa, fb), expectedDot3) && sameBits(dot4(fa, fb), expectedDot4);
        // cross3: (ay*bz - az*by, az*bx - ax*bz, ax*by - ay*bx)
        const Lanes cross = lanesOf(cross3(fa, fb));
        ok = ok && sameBits(cross.v[0], exact(exact(a.v[1] * b.v[2]) - exact(a.v[2] * b.v[1]))) &&
             sameBits(cross.v[1], exact(exact(a.v[2] * b.v[0]) - exact(a.v[0] * b.v[2]))) &&
             sameBits(cross.v[2], exact(exact(a.v[0] * b.v[1]) - exact(a.v[1] * b.v[0])));
        if (!ok) {
            ++failures;
        }
    }
    CHECK_EQ(failures, 0);
    // A case where the association changes the result: 2^25 + 1 - 2^25 in f32.
    const Float4 tricky = set(0x1.0p25f, 1.0f, -0x1.0p25f, 0.0f);
    CHECK_BITS(sum3(tricky), 0.0f); // (2^25 + 1) rounds to 2^25, then - 2^25
    CHECK_BITS(sum4(tricky), 0.0f); // (2^25 + 1) + (-2^25 + 0)
    CHECK_BITS(sum4(set(1.0f, 0x1.0p25f, -0x1.0p25f, 1.0f)), 0.0f);
    CHECK_BITS(sum3(set(0x1.0p25f, -0x1.0p25f, 1.0f, 99.0f)), 1.0f); // lane w is ignored
}

// ===================================================================================================
// Jalon 18: helpers of slerp(Quat) and fast::normalize
// ===================================================================================================
// sinLanes gives every lane the bits of cyskalyr::sin(f32), on every backend. All the f32 values
// of [-kSinLanesLimit, kSinLanesLimit] were checked when it was written; here a regular stride
// over their bit patterns, the ends and the change of reduction constant.
CYSKALYR_TEST(SinLanesIsTheScalarSine) {
    const u32 limitBits = cyskalyr::detail::toBits(kSinLanesLimit);
    const u32 stride = 4093u * static_cast<u32>(kWorkDivisor);
    int failures = 0;
    f32 batch[4] = {};
    int filled = 0;
    const auto flush = [&] {
        const Lanes got = lanesOf(sinLanes(load4(batch)));
        for (int lane = 0; lane < 4; ++lane) {
            if (!sameBits(got.v[lane], cyskalyr::sin(batch[lane]))) {
                ++failures;
            }
        }
        filled = 0;
    };
    const auto add = [&](f32 x) {
        batch[filled++] = x;
        if (filled == 4) {
            flush();
        }
    };
    for (u32 bits = 0; bits <= limitBits; bits += stride) {
        const f32 x = cyskalyr::detail::fromBits<f32>(bits);
        add(x);
        add(-x);
    }
    // pi / 4 (where the reduction constant becomes 1), the end of the range, zero and tiny values.
    constexpr f32 kEdges[] = {0x1.921fb4p-1f, 0x1.921fb6p-1f, 0x1.921fb8p-1f, kSinLanesLimit, 0x1.1ffffep+1f,
                              0.0f,           -0.0f,          0x1.0p-12f,     0x1.0p-149f,    0x1.fffffep-13f,
                              1.0f,           0x1.921fb6p+0f};
    for (const f32 x : kEdges) {
        add(x);
        add(-x);
    }
    while (filled != 0) {
        add(0.5f);
    }
    CHECK_EQ(failures, 0);
}

// The refined reciprocal square root is an accuracy, not bits (simd/Estimate.h).
CYSKALYR_TEST(RefinedReciprocalSquareRootAccuracy) {
    cysokl::Pcg32 rng(0x125Bull);
    f64 worst = 0.0;
    for (int i = 0; i < 200000 / kWorkDivisor; ++i) {
        Lanes x{};
        for (f32& lane : x.v) {
            lane = static_cast<f32>(std::fabs(randomLogUniform(rng, -120, 120)));
        }
        const Lanes r = lanesOf(hardware::rsqrtRefined(toFloat4(x)));
        for (int lane = 0; lane < 4; ++lane) {
            const f64 reference = 1.0 / std::sqrt(static_cast<f64>(x.v[lane]));
            const f64 error = std::fabs(static_cast<f64>(r.v[lane]) - reference) / reference;
            worst = error > worst ? error : worst;
        }
    }
    std::printf("       rsqrtRefined: worst relative error %.3f x 2^-23\n", worst / 0x1.0p-23);
    CHECK(4.0 * 0x1.0p-23 >= worst);
}

} // namespace cyskalyr::tests

int main(int argc, char** argv) {
    return cyskalyr::test::runAll("cyskalyr_simd_layer_regression", argc, argv);
}
