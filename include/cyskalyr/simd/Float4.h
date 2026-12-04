// CySkalyr - simd/Float4.h
// Four f32 lanes in one register: the portable inline SIMD layer on which Vec4, Quat, Mat4,
// Mat3x4 and Transform are built. Implemented with SSE2 (x64), NEON (ARM64) or plain f32 lanes.
//
//   using namespace cyskalyr::simd;
//   Float4 a = load4(p), b = splat(2.0f);
//   Float4 c = (a + b) * a;                       // lane-wise
//   Float4 d = select(cmpGt(c, a), c, a);         // per-lane choice
//   f32 s = dot3(a, b);                           // (x*x' + y*y') + z*z'
//
// Contract: every function gives the same bits on the three backends.
// - One IEEE-exact operation per lane, never an approximation (no rsqrt / rcp instructions) and
//   never a fused multiply-add: a * b + c is a multiplication followed by an addition.
// - min(a, b) is `b > a ? a : b` and max(a, b) is `a > b ? a : b` in every lane (the SSE
//   semantics): when a lane holds NaN, or the two zeros of opposite sign, the SECOND operand is
//   returned. NEON's native min / max behave differently and are not used.
// - The horizontal sums have a fixed order: dot3 = (x + y) + z, dot4 = (x + y) + (z + w).
// - A NaN lane is a NaN on every backend; its sign and payload are unspecified.
//
// Lane 0 is x (the lowest address when loaded / stored).
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include "cyskalyr/simd/Simd.h"

#include <bit>
#include <cmath>

namespace cyskalyr::simd {

// ===================================================================================================
// Types
// ===================================================================================================
/// Four f32 lanes.
struct Float4 {
#if CYSKALYR_SIMD_SSE2
    __m128 v;
#elif CYSKALYR_SIMD_NEON
    float32x4_t v;
#else
    f32 v[4];
#endif
};

/// Result of a lane-wise comparison: each lane is all ones (true) or all zeros (false).
struct Mask4 {
#if CYSKALYR_SIMD_SSE2
    __m128 v;
#elif CYSKALYR_SIMD_NEON
    uint32x4_t v;
#else
    u32 v[4];
#endif
};

// ===================================================================================================
// SSE2
// ===================================================================================================
#if CYSKALYR_SIMD_SSE2

[[nodiscard]] CY_FORCEINLINE Float4 zero() noexcept {
    return {_mm_setzero_ps()};
}
[[nodiscard]] CY_FORCEINLINE Float4 splat(f32 value) noexcept {
    return {_mm_set1_ps(value)};
}
[[nodiscard]] CY_FORCEINLINE Float4 set(f32 x, f32 y, f32 z, f32 w) noexcept {
    return {_mm_set_ps(w, z, y, x)};
}

/// Loads 4 floats from any address.
[[nodiscard]] CY_FORCEINLINE Float4 load4(const f32* p) noexcept {
    return {_mm_loadu_ps(p)};
}
/// Loads 4 floats from a 16-byte aligned address.
[[nodiscard]] CY_FORCEINLINE Float4 load4a(const f32* p) noexcept {
    return {_mm_load_ps(p)};
}
/// Loads exactly 3 floats (no read past p[2]); lane w is +0.
[[nodiscard]] CY_FORCEINLINE Float4 load3(const f32* p) noexcept {
    const __m128 xy = _mm_castsi128_ps(_mm_loadl_epi64(reinterpret_cast<const __m128i*>(p)));
    return {_mm_movelh_ps(xy, _mm_load_ss(p + 2))};
}
/// Loads exactly 2 floats; lanes z and w are +0.
[[nodiscard]] CY_FORCEINLINE Float4 load2(const f32* p) noexcept {
    return {_mm_castsi128_ps(_mm_loadl_epi64(reinterpret_cast<const __m128i*>(p)))};
}

CY_FORCEINLINE void store4(f32* p, Float4 a) noexcept {
    _mm_storeu_ps(p, a.v);
}
CY_FORCEINLINE void store4a(f32* p, Float4 a) noexcept {
    _mm_store_ps(p, a.v);
}
/// Stores lanes x, y, z (no write past p[2]).
CY_FORCEINLINE void store3(f32* p, Float4 a) noexcept {
    _mm_storel_epi64(reinterpret_cast<__m128i*>(p), _mm_castps_si128(a.v));
    _mm_store_ss(p + 2, _mm_movehl_ps(a.v, a.v));
}
CY_FORCEINLINE void store2(f32* p, Float4 a) noexcept {
    _mm_storel_epi64(reinterpret_cast<__m128i*>(p), _mm_castps_si128(a.v));
}

[[nodiscard]] CY_FORCEINLINE f32 getX(Float4 a) noexcept {
    return _mm_cvtss_f32(a.v);
}
/// Lane `Lane` (0 = x ... 3 = w).
template <int Lane> [[nodiscard]] CY_FORCEINLINE f32 get(Float4 a) noexcept {
    static_assert(Lane >= 0 && Lane < 4);
    return _mm_cvtss_f32(_mm_shuffle_ps(a.v, a.v, _MM_SHUFFLE(Lane, Lane, Lane, Lane)));
}

[[nodiscard]] CY_FORCEINLINE Float4 operator+(Float4 a, Float4 b) noexcept {
    return {_mm_add_ps(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Float4 operator-(Float4 a, Float4 b) noexcept {
    return {_mm_sub_ps(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Float4 operator*(Float4 a, Float4 b) noexcept {
    return {_mm_mul_ps(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Float4 operator/(Float4 a, Float4 b) noexcept {
    return {_mm_div_ps(a.v, b.v)};
}
/// Flips the sign bit of every lane.
[[nodiscard]] CY_FORCEINLINE Float4 operator-(Float4 a) noexcept {
    return {_mm_xor_ps(a.v, _mm_set1_ps(-0.0f))};
}
/// Bitwise exclusive or of the lanes: bitXor(v, set(-0.0f, 0.0f, ...)) flips chosen sign bits.
[[nodiscard]] CY_FORCEINLINE Float4 bitXor(Float4 a, Float4 b) noexcept {
    return {_mm_xor_ps(a.v, b.v)};
}
/// Clears the sign bit of every lane.
[[nodiscard]] CY_FORCEINLINE Float4 abs(Float4 a) noexcept {
    return {_mm_andnot_ps(_mm_set1_ps(-0.0f), a.v)};
}
/// Correctly rounded square root of every lane.
[[nodiscard]] CY_FORCEINLINE Float4 sqrt(Float4 a) noexcept {
    return {_mm_sqrt_ps(a.v)};
}
[[nodiscard]] CY_FORCEINLINE Float4(min)(Float4 a, Float4 b) noexcept {
    return {_mm_min_ps(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Float4(max)(Float4 a, Float4 b) noexcept {
    return {_mm_max_ps(a.v, b.v)};
}

[[nodiscard]] CY_FORCEINLINE Mask4 cmpEq(Float4 a, Float4 b) noexcept {
    return {_mm_cmpeq_ps(a.v, b.v)};
}
/// True in a lane when the values differ or either is NaN (like !=).
[[nodiscard]] CY_FORCEINLINE Mask4 cmpNe(Float4 a, Float4 b) noexcept {
    return {_mm_cmpneq_ps(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Mask4 cmpGt(Float4 a, Float4 b) noexcept {
    return {_mm_cmpgt_ps(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Mask4 cmpGe(Float4 a, Float4 b) noexcept {
    return {_mm_cmpge_ps(a.v, b.v)};
}

[[nodiscard]] CY_FORCEINLINE Mask4 operator&(Mask4 a, Mask4 b) noexcept {
    return {_mm_and_ps(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Mask4 operator|(Mask4 a, Mask4 b) noexcept {
    return {_mm_or_ps(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Mask4 operator~(Mask4 a) noexcept {
    return {_mm_xor_ps(a.v, _mm_castsi128_ps(_mm_set1_epi32(-1)))};
}
/// Bit i is set when lane i is true.
[[nodiscard]] CY_FORCEINLINE u32 moveMask(Mask4 m) noexcept {
    return static_cast<u32>(_mm_movemask_ps(m.v));
}
/// Lane-wise `mask ? a : b`.
[[nodiscard]] CY_FORCEINLINE Float4 select(Mask4 mask, Float4 a, Float4 b) noexcept {
    return {_mm_or_ps(_mm_and_ps(mask.v, a.v), _mm_andnot_ps(mask.v, b.v))};
}

/// (a[I0], a[I1], a[I2], a[I3]).
template <int I0, int I1, int I2, int I3> [[nodiscard]] CY_FORCEINLINE Float4 swizzle(Float4 a) noexcept {
    static_assert(I0 >= 0 && I0 < 4 && I1 >= 0 && I1 < 4 && I2 >= 0 && I2 < 4 && I3 >= 0 && I3 < 4);
    return {_mm_shuffle_ps(a.v, a.v, _MM_SHUFFLE(I3, I2, I1, I0))};
}
/// (a[A0], a[A1], b[B2], b[B3]).
template <int A0, int A1, int B2, int B3> [[nodiscard]] CY_FORCEINLINE Float4 shuffle(Float4 a, Float4 b) noexcept {
    static_assert(A0 >= 0 && A0 < 4 && A1 >= 0 && A1 < 4 && B2 >= 0 && B2 < 4 && B3 >= 0 && B3 < 4);
    return {_mm_shuffle_ps(a.v, b.v, _MM_SHUFFLE(B3, B2, A1, A0))};
}

/// (x + y) + z of the lanes.
[[nodiscard]] CY_FORCEINLINE f32 sum3(Float4 a) noexcept {
    const __m128 xy = _mm_add_ss(a.v, _mm_shuffle_ps(a.v, a.v, _MM_SHUFFLE(1, 1, 1, 1)));
    return _mm_cvtss_f32(_mm_add_ss(xy, _mm_movehl_ps(a.v, a.v)));
}
/// (x + y) + (z + w) of the lanes.
[[nodiscard]] CY_FORCEINLINE f32 sum4(Float4 a) noexcept {
    const __m128 pairs = _mm_add_ps(a.v, _mm_shuffle_ps(a.v, a.v, _MM_SHUFFLE(2, 3, 0, 1))); // (x+y, ., z+w, .)
    return _mm_cvtss_f32(_mm_add_ss(pairs, _mm_movehl_ps(pairs, pairs)));
}

// ===================================================================================================
// NEON (AArch64)
// ===================================================================================================
#elif CYSKALYR_SIMD_NEON

[[nodiscard]] CY_FORCEINLINE Float4 zero() noexcept {
    return {vdupq_n_f32(0.0f)};
}
[[nodiscard]] CY_FORCEINLINE Float4 splat(f32 value) noexcept {
    return {vdupq_n_f32(value)};
}
[[nodiscard]] CY_FORCEINLINE Float4 set(f32 x, f32 y, f32 z, f32 w) noexcept {
    const f32 lanes[4] = {x, y, z, w};
    return {vld1q_f32(lanes)};
}

[[nodiscard]] CY_FORCEINLINE Float4 load4(const f32* p) noexcept {
    return {vld1q_f32(p)};
}
[[nodiscard]] CY_FORCEINLINE Float4 load4a(const f32* p) noexcept {
    return {vld1q_f32(p)};
}
[[nodiscard]] CY_FORCEINLINE Float4 load3(const f32* p) noexcept {
    return {vcombine_f32(vld1_f32(p), vset_lane_f32(p[2], vdup_n_f32(0.0f), 0))};
}
[[nodiscard]] CY_FORCEINLINE Float4 load2(const f32* p) noexcept {
    return {vcombine_f32(vld1_f32(p), vdup_n_f32(0.0f))};
}

CY_FORCEINLINE void store4(f32* p, Float4 a) noexcept {
    vst1q_f32(p, a.v);
}
CY_FORCEINLINE void store4a(f32* p, Float4 a) noexcept {
    vst1q_f32(p, a.v);
}
CY_FORCEINLINE void store3(f32* p, Float4 a) noexcept {
    vst1_f32(p, vget_low_f32(a.v));
    p[2] = vgetq_lane_f32(a.v, 2);
}
CY_FORCEINLINE void store2(f32* p, Float4 a) noexcept {
    vst1_f32(p, vget_low_f32(a.v));
}

[[nodiscard]] CY_FORCEINLINE f32 getX(Float4 a) noexcept {
    return vgetq_lane_f32(a.v, 0);
}
template <int Lane> [[nodiscard]] CY_FORCEINLINE f32 get(Float4 a) noexcept {
    static_assert(Lane >= 0 && Lane < 4);
    return vgetq_lane_f32(a.v, Lane);
}

[[nodiscard]] CY_FORCEINLINE Float4 operator+(Float4 a, Float4 b) noexcept {
    return {vaddq_f32(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Float4 operator-(Float4 a, Float4 b) noexcept {
    return {vsubq_f32(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Float4 operator*(Float4 a, Float4 b) noexcept {
    return {vmulq_f32(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Float4 operator/(Float4 a, Float4 b) noexcept {
    return {vdivq_f32(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Float4 operator-(Float4 a) noexcept {
    return {vnegq_f32(a.v)};
}
[[nodiscard]] CY_FORCEINLINE Float4 bitXor(Float4 a, Float4 b) noexcept {
    return {vreinterpretq_f32_u32(veorq_u32(vreinterpretq_u32_f32(a.v), vreinterpretq_u32_f32(b.v)))};
}
[[nodiscard]] CY_FORCEINLINE Float4 abs(Float4 a) noexcept {
    return {vabsq_f32(a.v)};
}
[[nodiscard]] CY_FORCEINLINE Float4 sqrt(Float4 a) noexcept {
    return {vsqrtq_f32(a.v)};
}
// vminq_f32 / vmaxq_f32 return NaN when either operand is NaN: the SSE semantics is obtained
// with an explicit comparison and selection.
[[nodiscard]] CY_FORCEINLINE Float4(min)(Float4 a, Float4 b) noexcept {
    return {vbslq_f32(vcgtq_f32(b.v, a.v), a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Float4(max)(Float4 a, Float4 b) noexcept {
    return {vbslq_f32(vcgtq_f32(a.v, b.v), a.v, b.v)};
}

[[nodiscard]] CY_FORCEINLINE Mask4 cmpEq(Float4 a, Float4 b) noexcept {
    return {vceqq_f32(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Mask4 cmpNe(Float4 a, Float4 b) noexcept {
    return {vmvnq_u32(vceqq_f32(a.v, b.v))};
}
[[nodiscard]] CY_FORCEINLINE Mask4 cmpGt(Float4 a, Float4 b) noexcept {
    return {vcgtq_f32(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Mask4 cmpGe(Float4 a, Float4 b) noexcept {
    return {vcgeq_f32(a.v, b.v)};
}

[[nodiscard]] CY_FORCEINLINE Mask4 operator&(Mask4 a, Mask4 b) noexcept {
    return {vandq_u32(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Mask4 operator|(Mask4 a, Mask4 b) noexcept {
    return {vorrq_u32(a.v, b.v)};
}
[[nodiscard]] CY_FORCEINLINE Mask4 operator~(Mask4 a) noexcept {
    return {vmvnq_u32(a.v)};
}
[[nodiscard]] CY_FORCEINLINE u32 moveMask(Mask4 m) noexcept {
    const u32 bits[4] = {1u, 2u, 4u, 8u};
    return vaddvq_u32(vandq_u32(m.v, vld1q_u32(bits)));
}
[[nodiscard]] CY_FORCEINLINE Float4 select(Mask4 mask, Float4 a, Float4 b) noexcept {
    return {vbslq_f32(mask.v, a.v, b.v)};
}

template <int I0, int I1, int I2, int I3> [[nodiscard]] CY_FORCEINLINE Float4 swizzle(Float4 a) noexcept {
    static_assert(I0 >= 0 && I0 < 4 && I1 >= 0 && I1 < 4 && I2 >= 0 && I2 < 4 && I3 >= 0 && I3 < 4);
    float32x4_t r = vdupq_n_f32(vgetq_lane_f32(a.v, I0));
    r = vsetq_lane_f32(vgetq_lane_f32(a.v, I1), r, 1);
    r = vsetq_lane_f32(vgetq_lane_f32(a.v, I2), r, 2);
    r = vsetq_lane_f32(vgetq_lane_f32(a.v, I3), r, 3);
    return {r};
}
template <int A0, int A1, int B2, int B3> [[nodiscard]] CY_FORCEINLINE Float4 shuffle(Float4 a, Float4 b) noexcept {
    static_assert(A0 >= 0 && A0 < 4 && A1 >= 0 && A1 < 4 && B2 >= 0 && B2 < 4 && B3 >= 0 && B3 < 4);
    float32x4_t r = vdupq_n_f32(vgetq_lane_f32(a.v, A0));
    r = vsetq_lane_f32(vgetq_lane_f32(a.v, A1), r, 1);
    r = vsetq_lane_f32(vgetq_lane_f32(b.v, B2), r, 2);
    r = vsetq_lane_f32(vgetq_lane_f32(b.v, B3), r, 3);
    return {r};
}

[[nodiscard]] CY_FORCEINLINE f32 sum3(Float4 a) noexcept {
    return (vgetq_lane_f32(a.v, 0) + vgetq_lane_f32(a.v, 1)) + vgetq_lane_f32(a.v, 2);
}
[[nodiscard]] CY_FORCEINLINE f32 sum4(Float4 a) noexcept {
    return (vgetq_lane_f32(a.v, 0) + vgetq_lane_f32(a.v, 1)) + (vgetq_lane_f32(a.v, 2) + vgetq_lane_f32(a.v, 3));
}

// ===================================================================================================
// Scalar fallback
// ===================================================================================================
#else

namespace fallback {

[[nodiscard]] CY_FORCEINLINE u32 maskOf(bool condition) noexcept {
    return condition ? 0xFFFFFFFFu : 0u;
}
[[nodiscard]] CY_FORCEINLINE f32 selectLane(u32 mask, f32 a, f32 b) noexcept {
    return std::bit_cast<f32>((std::bit_cast<u32>(a) & mask) | (std::bit_cast<u32>(b) & ~mask));
}

} // namespace fallback

[[nodiscard]] CY_FORCEINLINE Float4 zero() noexcept {
    return {{0.0f, 0.0f, 0.0f, 0.0f}};
}
[[nodiscard]] CY_FORCEINLINE Float4 splat(f32 value) noexcept {
    return {{value, value, value, value}};
}
[[nodiscard]] CY_FORCEINLINE Float4 set(f32 x, f32 y, f32 z, f32 w) noexcept {
    return {{x, y, z, w}};
}

[[nodiscard]] CY_FORCEINLINE Float4 load4(const f32* p) noexcept {
    return {{p[0], p[1], p[2], p[3]}};
}
[[nodiscard]] CY_FORCEINLINE Float4 load4a(const f32* p) noexcept {
    return {{p[0], p[1], p[2], p[3]}};
}
[[nodiscard]] CY_FORCEINLINE Float4 load3(const f32* p) noexcept {
    return {{p[0], p[1], p[2], 0.0f}};
}
[[nodiscard]] CY_FORCEINLINE Float4 load2(const f32* p) noexcept {
    return {{p[0], p[1], 0.0f, 0.0f}};
}

CY_FORCEINLINE void store4(f32* p, Float4 a) noexcept {
    p[0] = a.v[0];
    p[1] = a.v[1];
    p[2] = a.v[2];
    p[3] = a.v[3];
}
CY_FORCEINLINE void store4a(f32* p, Float4 a) noexcept {
    store4(p, a);
}
CY_FORCEINLINE void store3(f32* p, Float4 a) noexcept {
    p[0] = a.v[0];
    p[1] = a.v[1];
    p[2] = a.v[2];
}
CY_FORCEINLINE void store2(f32* p, Float4 a) noexcept {
    p[0] = a.v[0];
    p[1] = a.v[1];
}

[[nodiscard]] CY_FORCEINLINE f32 getX(Float4 a) noexcept {
    return a.v[0];
}
template <int Lane> [[nodiscard]] CY_FORCEINLINE f32 get(Float4 a) noexcept {
    static_assert(Lane >= 0 && Lane < 4);
    return a.v[Lane];
}

[[nodiscard]] CY_FORCEINLINE Float4 operator+(Float4 a, Float4 b) noexcept {
    return {{a.v[0] + b.v[0], a.v[1] + b.v[1], a.v[2] + b.v[2], a.v[3] + b.v[3]}};
}
[[nodiscard]] CY_FORCEINLINE Float4 operator-(Float4 a, Float4 b) noexcept {
    return {{a.v[0] - b.v[0], a.v[1] - b.v[1], a.v[2] - b.v[2], a.v[3] - b.v[3]}};
}
[[nodiscard]] CY_FORCEINLINE Float4 operator*(Float4 a, Float4 b) noexcept {
    return {{a.v[0] * b.v[0], a.v[1] * b.v[1], a.v[2] * b.v[2], a.v[3] * b.v[3]}};
}
[[nodiscard]] CY_FORCEINLINE Float4 operator/(Float4 a, Float4 b) noexcept {
    return {{a.v[0] / b.v[0], a.v[1] / b.v[1], a.v[2] / b.v[2], a.v[3] / b.v[3]}};
}
[[nodiscard]] CY_FORCEINLINE Float4 operator-(Float4 a) noexcept {
    Float4 r;
    for (int i = 0; i < 4; ++i) {
        r.v[i] = std::bit_cast<f32>(std::bit_cast<u32>(a.v[i]) ^ 0x80000000u);
    }
    return r;
}
[[nodiscard]] CY_FORCEINLINE Float4 bitXor(Float4 a, Float4 b) noexcept {
    Float4 r;
    for (int i = 0; i < 4; ++i) {
        r.v[i] = std::bit_cast<f32>(std::bit_cast<u32>(a.v[i]) ^ std::bit_cast<u32>(b.v[i]));
    }
    return r;
}
[[nodiscard]] CY_FORCEINLINE Float4 abs(Float4 a) noexcept {
    Float4 r;
    for (int i = 0; i < 4; ++i) {
        r.v[i] = std::bit_cast<f32>(std::bit_cast<u32>(a.v[i]) & 0x7FFFFFFFu);
    }
    return r;
}
[[nodiscard]] CY_FORCEINLINE Float4 sqrt(Float4 a) noexcept {
    return {{std::sqrt(a.v[0]), std::sqrt(a.v[1]), std::sqrt(a.v[2]), std::sqrt(a.v[3])}};
}
[[nodiscard]] CY_FORCEINLINE Float4(min)(Float4 a, Float4 b) noexcept {
    Float4 r;
    for (int i = 0; i < 4; ++i) {
        r.v[i] = b.v[i] > a.v[i] ? a.v[i] : b.v[i];
    }
    return r;
}
[[nodiscard]] CY_FORCEINLINE Float4(max)(Float4 a, Float4 b) noexcept {
    Float4 r;
    for (int i = 0; i < 4; ++i) {
        r.v[i] = a.v[i] > b.v[i] ? a.v[i] : b.v[i];
    }
    return r;
}

[[nodiscard]] CY_FORCEINLINE Mask4 cmpEq(Float4 a, Float4 b) noexcept {
    return {{fallback::maskOf(a.v[0] == b.v[0]), fallback::maskOf(a.v[1] == b.v[1]), fallback::maskOf(a.v[2] == b.v[2]),
             fallback::maskOf(a.v[3] == b.v[3])}};
}
[[nodiscard]] CY_FORCEINLINE Mask4 cmpNe(Float4 a, Float4 b) noexcept {
    return {{fallback::maskOf(a.v[0] != b.v[0]), fallback::maskOf(a.v[1] != b.v[1]), fallback::maskOf(a.v[2] != b.v[2]),
             fallback::maskOf(a.v[3] != b.v[3])}};
}
[[nodiscard]] CY_FORCEINLINE Mask4 cmpGt(Float4 a, Float4 b) noexcept {
    return {{fallback::maskOf(a.v[0] > b.v[0]), fallback::maskOf(a.v[1] > b.v[1]), fallback::maskOf(a.v[2] > b.v[2]),
             fallback::maskOf(a.v[3] > b.v[3])}};
}
[[nodiscard]] CY_FORCEINLINE Mask4 cmpGe(Float4 a, Float4 b) noexcept {
    return {{fallback::maskOf(a.v[0] >= b.v[0]), fallback::maskOf(a.v[1] >= b.v[1]), fallback::maskOf(a.v[2] >= b.v[2]),
             fallback::maskOf(a.v[3] >= b.v[3])}};
}

[[nodiscard]] CY_FORCEINLINE Mask4 operator&(Mask4 a, Mask4 b) noexcept {
    return {{a.v[0] & b.v[0], a.v[1] & b.v[1], a.v[2] & b.v[2], a.v[3] & b.v[3]}};
}
[[nodiscard]] CY_FORCEINLINE Mask4 operator|(Mask4 a, Mask4 b) noexcept {
    return {{a.v[0] | b.v[0], a.v[1] | b.v[1], a.v[2] | b.v[2], a.v[3] | b.v[3]}};
}
[[nodiscard]] CY_FORCEINLINE Mask4 operator~(Mask4 a) noexcept {
    return {{~a.v[0], ~a.v[1], ~a.v[2], ~a.v[3]}};
}
[[nodiscard]] CY_FORCEINLINE u32 moveMask(Mask4 m) noexcept {
    return (m.v[0] >> 31) | ((m.v[1] >> 31) << 1) | ((m.v[2] >> 31) << 2) | ((m.v[3] >> 31) << 3);
}
[[nodiscard]] CY_FORCEINLINE Float4 select(Mask4 mask, Float4 a, Float4 b) noexcept {
    return {{fallback::selectLane(mask.v[0], a.v[0], b.v[0]), fallback::selectLane(mask.v[1], a.v[1], b.v[1]),
             fallback::selectLane(mask.v[2], a.v[2], b.v[2]), fallback::selectLane(mask.v[3], a.v[3], b.v[3])}};
}

template <int I0, int I1, int I2, int I3> [[nodiscard]] CY_FORCEINLINE Float4 swizzle(Float4 a) noexcept {
    static_assert(I0 >= 0 && I0 < 4 && I1 >= 0 && I1 < 4 && I2 >= 0 && I2 < 4 && I3 >= 0 && I3 < 4);
    return {{a.v[I0], a.v[I1], a.v[I2], a.v[I3]}};
}
template <int A0, int A1, int B2, int B3> [[nodiscard]] CY_FORCEINLINE Float4 shuffle(Float4 a, Float4 b) noexcept {
    static_assert(A0 >= 0 && A0 < 4 && A1 >= 0 && A1 < 4 && B2 >= 0 && B2 < 4 && B3 >= 0 && B3 < 4);
    return {{a.v[A0], a.v[A1], b.v[B2], b.v[B3]}};
}

[[nodiscard]] CY_FORCEINLINE f32 sum3(Float4 a) noexcept {
    return (a.v[0] + a.v[1]) + a.v[2];
}
[[nodiscard]] CY_FORCEINLINE f32 sum4(Float4 a) noexcept {
    return (a.v[0] + a.v[1]) + (a.v[2] + a.v[3]);
}

#endif

// ===================================================================================================
// Backend-independent helpers
// ===================================================================================================
/// Lane-wise a < b and a <= b.
[[nodiscard]] CY_FORCEINLINE Mask4 cmpLt(Float4 a, Float4 b) noexcept {
    return cmpGt(b, a);
}
[[nodiscard]] CY_FORCEINLINE Mask4 cmpLe(Float4 a, Float4 b) noexcept {
    return cmpGe(b, a);
}

[[nodiscard]] CY_FORCEINLINE bool anyTrue(Mask4 m) noexcept {
    return moveMask(m) != 0;
}
[[nodiscard]] CY_FORCEINLINE bool allTrue(Mask4 m) noexcept {
    return moveMask(m) == 0xFu;
}
/// True when the lanes x, y, z are all true (w is ignored).
[[nodiscard]] CY_FORCEINLINE bool allTrue3(Mask4 m) noexcept {
    return (moveMask(m) & 0x7u) == 0x7u;
}

/// a * b + c as two separate, individually rounded operations (never a fused multiply-add).
[[nodiscard]] CY_FORCEINLINE Float4 mulAdd(Float4 a, Float4 b, Float4 c) noexcept {
    return a * b + c;
}

/// (ax*bx + ay*by) + az*bz. Lane w is ignored.
[[nodiscard]] CY_FORCEINLINE f32 dot3(Float4 a, Float4 b) noexcept {
    return sum3(a * b);
}
/// (ax*bx + ay*by) + (az*bz + aw*bw).
[[nodiscard]] CY_FORCEINLINE f32 dot4(Float4 a, Float4 b) noexcept {
    return sum4(a * b);
}

/// Cross product of the x, y, z lanes: (ay*bz - az*by, az*bx - ax*bz, ax*by - ay*bx). Lane w of
/// the result is aw*bw - aw*bw (0 for finite inputs). Three shuffles: the lanes of
/// a * b.yzx - a.yzx * b are those products in the order (z, x, y), rotated once at the end.
[[nodiscard]] CY_FORCEINLINE Float4 cross3(Float4 a, Float4 b) noexcept {
    const Float4 rotated = a * swizzle<1, 2, 0, 3>(b) - swizzle<1, 2, 0, 3>(a) * b;
    return swizzle<1, 2, 0, 3>(rotated);
}

} // namespace cyskalyr::simd
