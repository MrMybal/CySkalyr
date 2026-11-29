// CySkalyr - batch/Kernels.h
// Batch kernels: the same operation on a whole array, with the widest instruction set of the
// machine (SSE2, SSE4.2, AVX2, AVX-512 on x86-64; NEON on ARM64; scalar elsewhere).
//
//   transformPoints(worldFromLocal, localPositions, worldPositions, count);        // Mat3x4 * Vec3[]
//   multiply(viewProjection, worldMatrices, clipMatrices, count);                  // Mat4 * Mat4[]
//   worldToCameraRelative(worldPositions, cameraOrigin, renderPositions, count);   // f64 -> f32
//   u64 bits[64];                                                                  // 4096 boxes
//   const usize visible = cullAabbs(frustum, boxes, bits, 4096);
//   if (isVisible(bits, i)) { ... }
//
// The instruction set is chosen once, at the first call, from cysokl::activeCpuBackend() (see
// batch/Dispatch.h). The library is built for the baseline of its architecture: only the kernel
// translation units use the wider instructions, and only on machines that have them.
//
// Results are IDENTICAL on every instruction set, bit for bit, and identical to the one-element
// functions (transformPoint, operator*, toCameraRelative, overlaps ...) applied in a loop: the
// kernels perform the same IEEE operations in the same order, with no fused multiply-add. The
// only exception is the payload and sign of a NaN result, which may differ.
//
// Arrays: any length (0 included), any alignment, nothing is read or written past `count`
// elements. `out` may be exactly `in` (in-place) where the element types match; partially
// overlapping arrays are not supported. The kernels are thread-safe and never allocate.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include "cyskalyr/core/Config.h"
#include "cyskalyr/geom/Frustum.h"
#include "cyskalyr/linear/Forward.h"
#include "cyskalyr/linear/Mat3x4.h"
#include "cyskalyr/linear/Mat4.h"
#include "cyskalyr/linear/Vec3.h"
#include "cyskalyr/linear/Vec4.h"

namespace cyskalyr {

// ---------------------------------------------------------------------------------------------------
// Structure-of-arrays views (non-owning: three or more parallel arrays of `count` elements)
// ---------------------------------------------------------------------------------------------------
/// Read-only positions or directions as three arrays.
struct ConstVec3Soa {
    const f32* x = nullptr;
    const f32* y = nullptr;
    const f32* z = nullptr;
};
/// Writable positions or directions as three arrays.
struct Vec3Soa {
    f32* x = nullptr;
    f32* y = nullptr;
    f32* z = nullptr;

    [[nodiscard]] constexpr operator ConstVec3Soa() const noexcept { return {x, y, z}; } // NOLINT: by design
};
/// Read-only f64 world positions as three arrays.
struct ConstDVec3Soa {
    const f64* x = nullptr;
    const f64* y = nullptr;
    const f64* z = nullptr;
};
/// Read-only boxes given by their centres and half extents (Aabb::center() / Aabb::extents()).
struct ConstAabbSoa {
    const f32* centerX = nullptr;
    const f32* centerY = nullptr;
    const f32* centerZ = nullptr;
    const f32* extentX = nullptr;
    const f32* extentY = nullptr;
    const f32* extentZ = nullptr;
};
/// Read-only spheres.
struct ConstSphereSoa {
    const f32* centerX = nullptr;
    const f32* centerY = nullptr;
    const f32* centerZ = nullptr;
    const f32* radius = nullptr;
};

// ---------------------------------------------------------------------------------------------------
// Points and directions
// ---------------------------------------------------------------------------------------------------
/// out[i] = transformPoint(m, in[i]).
CYSKALYR_API void transformPoints(const Mat3x4& m, const Vec3* in, Vec3* out, usize count) noexcept;
/// out[i] = transformVector(m, in[i]) (linear part only, not normalised).
CYSKALYR_API void transformVectors(const Mat3x4& m, const Vec3* in, Vec3* out, usize count) noexcept;
/// Same through an affine Mat4 (its last row is ignored, as in transformPoint).
CYSKALYR_API void transformPoints(const Mat4& m, const Vec3* in, Vec3* out, usize count) noexcept;
CYSKALYR_API void transformVectors(const Mat4& m, const Vec3* in, Vec3* out, usize count) noexcept;
/// Same on separate x / y / z arrays; each output array may be the matching input array.
CYSKALYR_API void transformPoints(const Mat3x4& m, const ConstVec3Soa& in, const Vec3Soa& out, usize count) noexcept;
CYSKALYR_API void transformVectors(const Mat3x4& m, const ConstVec3Soa& in, const Vec3Soa& out, usize count) noexcept;
/// out[i] = m * Vec4(in[i], 1): homogeneous clip-space positions, without the perspective divide.
CYSKALYR_API void transformPointsToClip(const Mat4& m, const Vec3* in, Vec4* out, usize count) noexcept;

// ---------------------------------------------------------------------------------------------------
// Matrix products
// ---------------------------------------------------------------------------------------------------
/// out[i] = a[i] * b[i]. `out` may be `a` or `b`.
CYSKALYR_API void multiply(const Mat4* a, const Mat4* b, Mat4* out, usize count) noexcept;
/// out[i] = a * b[i] (one parent, many children). `out` may be `b`.
CYSKALYR_API void multiply(const Mat4& a, const Mat4* b, Mat4* out, usize count) noexcept;
/// out[i] = a[i] * b. `out` may be `a`.
CYSKALYR_API void multiply(const Mat4* a, const Mat4& b, Mat4* out, usize count) noexcept;
CYSKALYR_API void multiply(const Mat3x4* a, const Mat3x4* b, Mat3x4* out, usize count) noexcept;
CYSKALYR_API void multiply(const Mat3x4& a, const Mat3x4* b, Mat3x4* out, usize count) noexcept;
CYSKALYR_API void multiply(const Mat3x4* a, const Mat3x4& b, Mat3x4* out, usize count) noexcept;

// ---------------------------------------------------------------------------------------------------
// Large world coordinates
// ---------------------------------------------------------------------------------------------------
/// out[i] = toCameraRelative(world[i], origin): subtracted in f64, rounded once to f32.
CYSKALYR_API void worldToCameraRelative(const DVec3* world, const DVec3& origin, Vec3* out, usize count) noexcept;
CYSKALYR_API void worldToCameraRelative(const ConstDVec3Soa& world, const DVec3& origin, const Vec3Soa& out,
                                        usize count) noexcept;

// ---------------------------------------------------------------------------------------------------
// Frustum culling
// ---------------------------------------------------------------------------------------------------
/// Number of u64 words a visibility mask of `count` elements needs.
[[nodiscard]] constexpr usize visibilityWordCount(usize count) noexcept {
    return (count + 63) / 64;
}
/// Bit `index` of a visibility mask.
[[nodiscard]] constexpr bool isVisible(const u64* visibleBits, usize index) noexcept {
    return ((visibleBits[index / 64] >> (index % 64)) & 1u) != 0;
}

/// Bit i of `visibleBits` = overlapsBox(frustum, centre i, extents i): cleared only when the box
/// is entirely behind one plane. Writes visibilityWordCount(count) words (the unused bits of the
/// last one are 0) and returns the number of bits set.
CYSKALYR_API usize cullAabbs(const Frustum& frustum, const ConstAabbSoa& boxes, u64* visibleBits, usize count) noexcept;
/// Bit i of `visibleBits` = overlaps(frustum, sphere i). Same output contract as cullAabbs.
CYSKALYR_API usize cullSpheres(const Frustum& frustum, const ConstSphereSoa& spheres, u64* visibleBits,
                               usize count) noexcept;

} // namespace cyskalyr
