// CySkalyr - kernels/KernelTable.h (internal)
// The set of batch kernels of one instruction set, as a table of function pointers.
//
// This header is included by translation units compiled with AVX / AVX-512 flags: it must stay
// free of inline functions and of standard-library templates (see Wide.h), so it only uses
// built-in types. Layouts (all arrays are unaligned and may have any length):
//   points / vectors  x y z x y z ...                      (12 bytes per element)
//   clip positions    x y z w x y z w ...                  (16 bytes per element)
//   Mat3x4            3 rows of 4 floats   (r0, r1, r2)    (48 bytes)
//   Mat4              4 columns of 4 floats (c0 .. c3)     (64 bytes)
//   planes            6 x (normal.x, normal.y, normal.z, d)
//   visibility        bit i of word i / 64; the unused bits of the last word are 0
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include <cstddef>
#include <cstdint>

namespace cyskalyr::kernels {

struct KernelTable {
    /// out_i = (m_i0*x + m_i1*y) + (m_i2*z + m_i3). `out` may be `in`.
    void (*transformPoints)(const float* mat3x4, const float* in, float* out, std::size_t count) noexcept;
    /// out_i = (m_i0*x + m_i1*y) + m_i2*z. `out` may be `in`.
    void (*transformVectors)(const float* mat3x4, const float* in, float* out, std::size_t count) noexcept;
    /// Same as transformPoints on separate x / y / z arrays. Each output may be its input.
    void (*transformPointsSoa)(const float* mat3x4, const float* x, const float* y, const float* z, float* outX,
                               float* outY, float* outZ, std::size_t count) noexcept;
    void (*transformVectorsSoa)(const float* mat3x4, const float* x, const float* y, const float* z, float* outX,
                                float* outY, float* outZ, std::size_t count) noexcept;
    /// out = (c0*x + c1*y) + (c2*z + c3), four components per point.
    void (*transformPointsToClip)(const float* mat4, const float* in, float* out, std::size_t count) noexcept;
    /// out[i] = a[i] * b[i]; aStep / bStep are 16 (array) or 0 (the same matrix every time).
    /// `out` may be `a` or `b` when that operand is an array.
    void (*multiplyMat4)(const float* a, std::size_t aStep, const float* b, std::size_t bStep, float* out,
                         std::size_t count) noexcept;
    /// Same for Mat3x4; the steps are 12 or 0.
    void (*multiplyMat3x4)(const float* a, std::size_t aStep, const float* b, std::size_t bStep, float* out,
                           std::size_t count) noexcept;
    /// out = float(world - origin), component by component; `world` is x y z x y z ... in f64.
    void (*worldToCameraRelative)(const double* world, const double* origin, float* out, std::size_t count) noexcept;
    void (*worldToCameraRelativeSoa)(const double* x, const double* y, const double* z, const double* origin,
                                     float* outX, float* outY, float* outZ, std::size_t count) noexcept;
    /// Bit i is set unless box i is entirely behind one plane:
    ///   0 > (((n.x*c.x + n.y*c.y) + n.z*c.z) + d) + ((|n.x|*e.x + |n.y|*e.y) + |n.z|*e.z)
    void (*cullAabbs)(const float* planes, const float* centerX, const float* centerY, const float* centerZ,
                      const float* extentX, const float* extentY, const float* extentZ, std::uint64_t* visibleBits,
                      std::size_t count) noexcept;
    /// Bit i is set unless sphere i is entirely behind one plane:
    ///   0 > (((n.x*c.x + n.y*c.y) + n.z*c.z) + d) + radius
    void (*cullSpheres)(const float* planes, const float* centerX, const float* centerY, const float* centerZ,
                        const float* radius, std::uint64_t* visibleBits, std::size_t count) noexcept;
};

// One accessor per translation unit of src/kernels/. Only those of the target architecture exist.
namespace scalar {
const KernelTable& table() noexcept;
}
namespace sse2 {
const KernelTable& table() noexcept;
}
namespace sse42 {
const KernelTable& table() noexcept;
}
namespace avx2 {
const KernelTable& table() noexcept;
}
namespace avx512 {
const KernelTable& table() noexcept;
}
namespace neon {
const KernelTable& table() noexcept;
}
// The fused units (KernelArithmetic::Fused): the same kernels, with every a * b + c of the formulas
// above computed by one fused multiply-add (the exact formulas are in KernelsImpl.inl).
namespace avx2fma {
const KernelTable& table() noexcept;
}
namespace avx512fma {
const KernelTable& table() noexcept;
}
namespace neonfma {
const KernelTable& table() noexcept;
}

} // namespace cyskalyr::kernels
