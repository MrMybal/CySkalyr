// CySkalyr - kernels/KernelsImpl.inl (internal)
// The batch kernels, written once on the types of Wide.h and compiled once per instruction set:
// each KernelsXxx.cpp defines its CYSKALYR_KERNEL_ISA_* macro and CYSKALYR_KERNEL_NAMESPACE, then
// includes this file. The operations and their order are the contract documented in
// batch/Kernels.h: every instruction set returns the same bits as the scalar build.
//
// Every "a * b + c" below goes through mulAddF / addMulF / mulAddQ (Wide.h). In the exact units
// they are a multiplication and an addition; in the fused units (KernelArithmetic::Fused) each of them
// is one fused instruction, which is the whole difference between the two families.
//
// Array tails (count not a multiple of the vector width) go through a zero-padded stack copy and
// the same vector code: nothing is read or written past the arrays.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License

#include "KernelTable.h"
#include "Wide.h"

namespace cyskalyr::kernels::CYSKALYR_KERNEL_NAMESPACE {
namespace {

// ---------------------------------------------------------------------------------------------------
// Points and vectors through a Mat3x4
// ---------------------------------------------------------------------------------------------------
/// The twelve coefficients of a Mat3x4, each repeated in every lane (row i at m[4 * i]), for the
/// vectors of separate arrays (WideF) and for those of interleaved arrays (WideA).
struct WideRows {
    WideF m[12];
};
struct WideRowsA {
    WideA m[12];
};

CYSKALYR_KERNEL_INLINE WideRows loadRows(const float* mat3x4) noexcept {
    WideRows rows;
    for (std::size_t k = 0; k < 12; ++k) {
        rows.m[k] = splatF(mat3x4[k]);
    }
    return rows;
}
CYSKALYR_KERNEL_INLINE WideRowsA loadRowsA(const float* mat3x4) noexcept {
    WideRowsA rows;
    for (std::size_t k = 0; k < 12; ++k) {
        rows.m[k] = splatA(mat3x4[k]);
    }
    return rows;
}

/// (m0*x + m1*y) + (m2*z + m3)                 fused: fma(m0, x, m1*y) + fma(m2, z, m3)
CYSKALYR_KERNEL_INLINE WideF pointRow(const WideF* row, WideF x, WideF y, WideF z) noexcept {
    return addF(mulAddF(row[0], x, mulF(row[1], y)), mulAddF(row[2], z, row[3]));
}
/// (m0*x + m1*y) + m2*z                        fused: fma(m2, z, fma(m0, x, m1*y))
CYSKALYR_KERNEL_INLINE WideF vectorRow(const WideF* row, WideF x, WideF y, WideF z) noexcept {
    return addMulF(mulAddF(row[0], x, mulF(row[1], y)), row[2], z);
}
#if CYSKALYR_KERNEL_WIDE_A_IS_DISTINCT
// The same two formulas on the vectors of interleaved arrays, where they are another type.
// (Overloads rather than templates: GCC warns when a vector type is a template argument.)
CYSKALYR_KERNEL_INLINE WideA pointRow(const WideA* row, WideA x, WideA y, WideA z) noexcept {
    return addF(mulAddF(row[0], x, mulF(row[1], y)), mulAddF(row[2], z, row[3]));
}
CYSKALYR_KERNEL_INLINE WideA vectorRow(const WideA* row, WideA x, WideA y, WideA z) noexcept {
    return addMulF(mulAddF(row[0], x, mulF(row[1], y)), row[2], z);
}
#endif

CYSKALYR_KERNEL_INLINE void copyFloats(float* to, const float* from, std::size_t count) noexcept {
    for (std::size_t k = 0; k < count; ++k) {
        to[k] = from[k];
    }
}

CYSKALYR_KERNEL_INLINE void pointsBlockAos(const WideRowsA& rows, const float* in, float* out) noexcept {
    WideA x;
    WideA y;
    WideA z;
    loadAos3(in, x, y, z);
    storeAos3(out, pointRow(rows.m, x, y, z), pointRow(rows.m + 4, x, y, z), pointRow(rows.m + 8, x, y, z));
}
CYSKALYR_KERNEL_INLINE void vectorsBlockAos(const WideRowsA& rows, const float* in, float* out) noexcept {
    WideA x;
    WideA y;
    WideA z;
    loadAos3(in, x, y, z);
    storeAos3(out, vectorRow(rows.m, x, y, z), vectorRow(rows.m + 4, x, y, z), vectorRow(rows.m + 8, x, y, z));
}

void transformPoints(const float* mat3x4, const float* in, float* out, std::size_t count) noexcept {
    const WideRowsA rows = loadRowsA(mat3x4);
    std::size_t i = 0;
    for (; i + kLanesA <= count; i += kLanesA) {
        pointsBlockAos(rows, in + 3 * i, out + 3 * i);
    }
    if (i < count) {
        float buffer[3 * kLanesA] = {};
        copyFloats(buffer, in + 3 * i, 3 * (count - i));
        pointsBlockAos(rows, buffer, buffer);
        copyFloats(out + 3 * i, buffer, 3 * (count - i));
    }
}

void transformVectors(const float* mat3x4, const float* in, float* out, std::size_t count) noexcept {
    const WideRowsA rows = loadRowsA(mat3x4);
    std::size_t i = 0;
    for (; i + kLanesA <= count; i += kLanesA) {
        vectorsBlockAos(rows, in + 3 * i, out + 3 * i);
    }
    if (i < count) {
        float buffer[3 * kLanesA] = {};
        copyFloats(buffer, in + 3 * i, 3 * (count - i));
        vectorsBlockAos(rows, buffer, buffer);
        copyFloats(out + 3 * i, buffer, 3 * (count - i));
    }
}

CYSKALYR_KERNEL_INLINE void pointsBlockSoa(const WideRows& rows, const float* x, const float* y, const float* z,
                                           float* outX, float* outY, float* outZ) noexcept {
    const WideF vx = loadF(x);
    const WideF vy = loadF(y);
    const WideF vz = loadF(z);
    storeF(outX, pointRow(rows.m, vx, vy, vz));
    storeF(outY, pointRow(rows.m + 4, vx, vy, vz));
    storeF(outZ, pointRow(rows.m + 8, vx, vy, vz));
}
CYSKALYR_KERNEL_INLINE void vectorsBlockSoa(const WideRows& rows, const float* x, const float* y, const float* z,
                                            float* outX, float* outY, float* outZ) noexcept {
    const WideF vx = loadF(x);
    const WideF vy = loadF(y);
    const WideF vz = loadF(z);
    storeF(outX, vectorRow(rows.m, vx, vy, vz));
    storeF(outY, vectorRow(rows.m + 4, vx, vy, vz));
    storeF(outZ, vectorRow(rows.m + 8, vx, vy, vz));
}

void transformPointsSoa(const float* mat3x4, const float* x, const float* y, const float* z, float* outX, float* outY,
                        float* outZ, std::size_t count) noexcept {
    const WideRows rows = loadRows(mat3x4);
    std::size_t i = 0;
    for (; i + kLanes <= count; i += kLanes) {
        pointsBlockSoa(rows, x + i, y + i, z + i, outX + i, outY + i, outZ + i);
    }
    if (i < count) {
        float bx[kLanes] = {};
        float by[kLanes] = {};
        float bz[kLanes] = {};
        copyFloats(bx, x + i, count - i);
        copyFloats(by, y + i, count - i);
        copyFloats(bz, z + i, count - i);
        pointsBlockSoa(rows, bx, by, bz, bx, by, bz);
        copyFloats(outX + i, bx, count - i);
        copyFloats(outY + i, by, count - i);
        copyFloats(outZ + i, bz, count - i);
    }
}

void transformVectorsSoa(const float* mat3x4, const float* x, const float* y, const float* z, float* outX, float* outY,
                         float* outZ, std::size_t count) noexcept {
    const WideRows rows = loadRows(mat3x4);
    std::size_t i = 0;
    for (; i + kLanes <= count; i += kLanes) {
        vectorsBlockSoa(rows, x + i, y + i, z + i, outX + i, outY + i, outZ + i);
    }
    if (i < count) {
        float bx[kLanes] = {};
        float by[kLanes] = {};
        float bz[kLanes] = {};
        copyFloats(bx, x + i, count - i);
        copyFloats(by, y + i, count - i);
        copyFloats(bz, z + i, count - i);
        vectorsBlockSoa(rows, bx, by, bz, bx, by, bz);
        copyFloats(outX + i, bx, count - i);
        copyFloats(outY + i, by, count - i);
        copyFloats(outZ + i, bz, count - i);
    }
}

// ---------------------------------------------------------------------------------------------------
// Points through a Mat4, homogeneous result
// ---------------------------------------------------------------------------------------------------
/// The sixteen coefficients of a Mat4, each repeated in every lane (column j at m[4 * j]).
struct WideColumns {
    WideA m[16];
};

/// Component r of (c0*x + c1*y) + (c2*z + c3).   fused: fma(c0, x, c1*y) + fma(c2, z, c3)
CYSKALYR_KERNEL_INLINE WideA clipComponent(const WideColumns& c, std::size_t r, WideA x, WideA y, WideA z) noexcept {
    return addF(mulAddF(c.m[r], x, mulF(c.m[4 + r], y)), mulAddF(c.m[8 + r], z, c.m[12 + r]));
}

CYSKALYR_KERNEL_INLINE void clipBlock(const WideColumns& columns, const float* in, float* out) noexcept {
    WideA x;
    WideA y;
    WideA z;
    loadAos3(in, x, y, z);
    storeAos4(out, clipComponent(columns, 0, x, y, z), clipComponent(columns, 1, x, y, z),
              clipComponent(columns, 2, x, y, z), clipComponent(columns, 3, x, y, z));
}

void transformPointsToClip(const float* mat4, const float* in, float* out, std::size_t count) noexcept {
    WideColumns columns;
    for (std::size_t k = 0; k < 16; ++k) {
        columns.m[k] = splatA(mat4[k]);
    }
    std::size_t i = 0;
    for (; i + kLanesA <= count; i += kLanesA) {
        clipBlock(columns, in + 3 * i, out + 4 * i);
    }
    if (i < count) {
        float padded[3 * kLanesA] = {};
        float result[4 * kLanesA];
        copyFloats(padded, in + 3 * i, 3 * (count - i));
        clipBlock(columns, padded, result);
        copyFloats(out + 4 * i, result, 4 * (count - i));
    }
}

// ---------------------------------------------------------------------------------------------------
// Matrix products
// ---------------------------------------------------------------------------------------------------
inline constexpr std::size_t kQuadFloats = 4 * kQuads;
inline constexpr std::size_t kMat4Steps = 4 / kQuads;

/// Column j of a * b = (a.c0*b_j.x + a.c1*b_j.y) + (a.c2*b_j.z + a.c3*b_j.w). The columns of `a`
/// are repeated in every group; each group of `b` is one of its columns.
/// Fused: fma(a.c0, b_j.x, a.c1*b_j.y) + fma(a.c2, b_j.z, a.c3*b_j.w).
void multiplyMat4(const float* a, std::size_t aStep, const float* b, std::size_t bStep, float* out,
                  std::size_t count) noexcept {
    for (std::size_t i = 0; i < count; ++i) {
        const QuadsF a0 = broadcastQ(a);
        const QuadsF a1 = broadcastQ(a + 4);
        const QuadsF a2 = broadcastQ(a + 8);
        const QuadsF a3 = broadcastQ(a + 12);
        QuadsF result[kMat4Steps];
        for (std::size_t s = 0; s < kMat4Steps; ++s) {
            const QuadsF columns = loadQ(b + s * kQuadFloats);
            result[s] = addQ(mulAddQ(a0, splatQ0(columns), mulQ(a1, splatQ1(columns))),
                             mulAddQ(a2, splatQ2(columns), mulQ(a3, splatQ3(columns))));
        }
        // Stored only now: `out` may be `a` or `b`.
        for (std::size_t s = 0; s < kMat4Steps; ++s) {
            storeQ(out + s * kQuadFloats, result[s]);
        }
        a += aStep;
        b += bStep;
        out += 16;
    }
}

/// Row i of a * b: (a_i0*b.r0 + a_i1*b.r1) + a_i2*b.r2, plus a_i3 on the last element, grouped as
/// (a_i0*b_03 + a_i1*b_13) + (a_i2*b_23 + a_i3). The rows of `b` are repeated in every group; each
/// group of `a` is one of its rows.
/// Fused: fma(a_i0, b.r0, a_i1*b.r1) + a_i2*b.r2, the last element being
/// fma(a_i0, b_03, a_i1*b_13) + fma(a_i2, b_23, a_i3).
void multiplyMat3x4(const float* a, std::size_t aStep, const float* b, std::size_t bStep, float* out,
                    std::size_t count) noexcept {
    for (std::size_t i = 0; i < count; ++i) {
        const QuadsF b0 = broadcastQ(b);
        const QuadsF b1 = broadcastQ(b + 4);
        const QuadsF b2 = broadcastQ(b + 8);
        QuadsF result[kMat3x4Steps];
        for (std::size_t s = 0; s < kMat3x4Steps; ++s) {
            const QuadsF rows = loadRowsQ(a, s);
            const QuadsF third = mulQ(splatQ2(rows), b2);
            // The translation joins element 3 only: the others must stay `third` exactly (adding
            // +0 would turn a -0 into +0).
            const QuadsF tail = blendLane3Q(third, mulAddQ(splatQ2(rows), b2, splatQ3(rows)));
            result[s] = addQ(mulAddQ(splatQ0(rows), b0, mulQ(splatQ1(rows), b1)), tail);
        }
        for (std::size_t s = 0; s < kMat3x4Steps; ++s) {
            storeRowsQ(out, s, result[s]);
        }
        a += aStep;
        b += bStep;
        out += 12;
    }
}

// ---------------------------------------------------------------------------------------------------
// World (f64) to camera-relative (f32)
// ---------------------------------------------------------------------------------------------------
/// The interleaved array is processed as one flat stream of doubles: the origin to subtract
/// repeats every three values, so three vectors of it cover every alignment of the pattern.
void worldToCameraRelative(const double* world, const double* origin, float* out, std::size_t count) noexcept {
    double pattern[3 * kLanesD];
    for (std::size_t k = 0; k < 3 * kLanesD; ++k) {
        pattern[k] = origin[k % 3];
    }
    const WideD origin0 = loadD(pattern);
    const WideD origin1 = loadD(pattern + kLanesD);
    const WideD origin2 = loadD(pattern + 2 * kLanesD);
    std::size_t i = 0;
    for (; i + kLanesD <= count; i += kLanesD) {
        const double* p = world + 3 * i;
        float* q = out + 3 * i;
        storeNarrowD(q, subD(loadD(p), origin0));
        storeNarrowD(q + kLanesD, subD(loadD(p + kLanesD), origin1));
        storeNarrowD(q + 2 * kLanesD, subD(loadD(p + 2 * kLanesD), origin2));
    }
    for (; i < count; ++i) {
        out[3 * i] = static_cast<float>(world[3 * i] - origin[0]);
        out[3 * i + 1] = static_cast<float>(world[3 * i + 1] - origin[1]);
        out[3 * i + 2] = static_cast<float>(world[3 * i + 2] - origin[2]);
    }
}

CYSKALYR_KERNEL_INLINE void relativeStream(const double* in, double origin, float* out, std::size_t count) noexcept {
    const WideD wideOrigin = splatD(origin);
    std::size_t i = 0;
    for (; i + kLanesD <= count; i += kLanesD) {
        storeNarrowD(out + i, subD(loadD(in + i), wideOrigin));
    }
    for (; i < count; ++i) {
        out[i] = static_cast<float>(in[i] - origin);
    }
}

void worldToCameraRelativeSoa(const double* x, const double* y, const double* z, const double* origin, float* outX,
                              float* outY, float* outZ, std::size_t count) noexcept {
    relativeStream(x, origin[0], outX, count);
    relativeStream(y, origin[1], outY, count);
    relativeStream(z, origin[2], outZ, count);
}

// ---------------------------------------------------------------------------------------------------
// Frustum culling
// ---------------------------------------------------------------------------------------------------
inline constexpr unsigned kLaneBits = static_cast<unsigned>((std::uint64_t{1} << kLanes) - 1);

/// The six planes, each coefficient repeated in every lane, and the absolute values of the normals.
struct WidePlanes {
    WideF nx[6];
    WideF ny[6];
    WideF nz[6];
    WideF d[6];
    WideF ax[6];
    WideF ay[6];
    WideF az[6];
};

CYSKALYR_KERNEL_INLINE float absolute(float v) noexcept {
    return 0.0f > v ? -v : v;
}

CYSKALYR_KERNEL_INLINE WidePlanes loadPlanes(const float* planes) noexcept {
    WidePlanes wide;
    for (std::size_t p = 0; p < 6; ++p) {
        wide.nx[p] = splatF(planes[4 * p]);
        wide.ny[p] = splatF(planes[4 * p + 1]);
        wide.nz[p] = splatF(planes[4 * p + 2]);
        wide.d[p] = splatF(planes[4 * p + 3]);
        wide.ax[p] = splatF(absolute(planes[4 * p]));
        wide.ay[p] = splatF(absolute(planes[4 * p + 1]));
        wide.az[p] = splatF(absolute(planes[4 * p + 2]));
    }
    return wide;
}

CYSKALYR_KERNEL_INLINE void clearBits(std::uint64_t* bits, std::size_t count) noexcept {
    const std::size_t words = (count + 63) / 64;
    for (std::size_t w = 0; w < words; ++w) {
        bits[w] = 0;
    }
}

/// ((n.x*c.x + n.y*c.y) + n.z*c.z) + d           fused: fma(n.z, c.z, fma(n.x, c.x, n.y*c.y)) + d
CYSKALYR_KERNEL_INLINE WideF planeDistance(const WidePlanes& planes, std::size_t p, WideF cx, WideF cy,
                                           WideF cz) noexcept {
    return addF(addMulF(mulAddF(planes.nx[p], cx, mulF(planes.ny[p], cy)), planes.nz[p], cz), planes.d[p]);
}

/// One bit per lane: set unless the box is entirely behind a plane.
/// reach = (|n.x|*e.x + |n.y|*e.y) + |n.z|*e.z   fused: fma(|n.z|, e.z, fma(|n.x|, e.x, |n.y|*e.y))
CYSKALYR_KERNEL_INLINE unsigned visibleBoxes(const WidePlanes& planes, const float* centerX, const float* centerY,
                                             const float* centerZ, const float* extentX, const float* extentY,
                                             const float* extentZ) noexcept {
    const WideF cx = loadF(centerX);
    const WideF cy = loadF(centerY);
    const WideF cz = loadF(centerZ);
    const WideF ex = loadF(extentX);
    const WideF ey = loadF(extentY);
    const WideF ez = loadF(extentZ);
    const WideF zero = splatF(0.0f);
    MaskF culled = cmpGtF(zero, zero);
    for (std::size_t p = 0; p < 6; ++p) {
        const WideF reach = addMulF(mulAddF(planes.ax[p], ex, mulF(planes.ay[p], ey)), planes.az[p], ez);
        culled = orM(culled, cmpGtF(zero, addF(planeDistance(planes, p, cx, cy, cz), reach)));
    }
    return ~bitsM(culled) & kLaneBits;
}

/// One bit per lane: set unless the sphere is entirely behind a plane.
CYSKALYR_KERNEL_INLINE unsigned visibleSpheres(const WidePlanes& planes, const float* centerX, const float* centerY,
                                               const float* centerZ, const float* radius) noexcept {
    const WideF cx = loadF(centerX);
    const WideF cy = loadF(centerY);
    const WideF cz = loadF(centerZ);
    const WideF r = loadF(radius);
    const WideF zero = splatF(0.0f);
    MaskF culled = cmpGtF(zero, zero);
    for (std::size_t p = 0; p < 6; ++p) {
        culled = orM(culled, cmpGtF(zero, addF(planeDistance(planes, p, cx, cy, cz), r)));
    }
    return ~bitsM(culled) & kLaneBits;
}

void cullAabbs(const float* planes, const float* centerX, const float* centerY, const float* centerZ,
               const float* extentX, const float* extentY, const float* extentZ, std::uint64_t* visibleBits,
               std::size_t count) noexcept {
    const WidePlanes wide = loadPlanes(planes);
    clearBits(visibleBits, count);
    std::size_t i = 0;
    // kLanes divides 64: the bits of one block never straddle two words.
    for (; i + kLanes <= count; i += kLanes) {
        const unsigned visible =
            visibleBoxes(wide, centerX + i, centerY + i, centerZ + i, extentX + i, extentY + i, extentZ + i);
        visibleBits[i >> 6] |= static_cast<std::uint64_t>(visible) << (i & 63);
    }
    if (i < count) {
        const std::size_t rest = count - i;
        float cx[kLanes] = {};
        float cy[kLanes] = {};
        float cz[kLanes] = {};
        float ex[kLanes] = {};
        float ey[kLanes] = {};
        float ez[kLanes] = {};
        copyFloats(cx, centerX + i, rest);
        copyFloats(cy, centerY + i, rest);
        copyFloats(cz, centerZ + i, rest);
        copyFloats(ex, extentX + i, rest);
        copyFloats(ey, extentY + i, rest);
        copyFloats(ez, extentZ + i, rest);
        const unsigned visible = visibleBoxes(wide, cx, cy, cz, ex, ey, ez) & ((1u << rest) - 1u);
        visibleBits[i >> 6] |= static_cast<std::uint64_t>(visible) << (i & 63);
    }
}

void cullSpheres(const float* planes, const float* centerX, const float* centerY, const float* centerZ,
                 const float* radius, std::uint64_t* visibleBits, std::size_t count) noexcept {
    const WidePlanes wide = loadPlanes(planes);
    clearBits(visibleBits, count);
    std::size_t i = 0;
    for (; i + kLanes <= count; i += kLanes) {
        const unsigned visible = visibleSpheres(wide, centerX + i, centerY + i, centerZ + i, radius + i);
        visibleBits[i >> 6] |= static_cast<std::uint64_t>(visible) << (i & 63);
    }
    if (i < count) {
        const std::size_t rest = count - i;
        float cx[kLanes] = {};
        float cy[kLanes] = {};
        float cz[kLanes] = {};
        float r[kLanes] = {};
        copyFloats(cx, centerX + i, rest);
        copyFloats(cy, centerY + i, rest);
        copyFloats(cz, centerZ + i, rest);
        copyFloats(r, radius + i, rest);
        const unsigned visible = visibleSpheres(wide, cx, cy, cz, r) & ((1u << rest) - 1u);
        visibleBits[i >> 6] |= static_cast<std::uint64_t>(visible) << (i & 63);
    }
}

constexpr KernelTable kTable = {
    &transformPoints,          &transformVectors, &transformPointsSoa, &transformVectorsSoa,
    &transformPointsToClip,    &multiplyMat4,     &multiplyMat3x4,     &worldToCameraRelative,
    &worldToCameraRelativeSoa, &cullAabbs,        &cullSpheres,
};

} // namespace

const KernelTable& table() noexcept {
    return kTable;
}

} // namespace cyskalyr::kernels::CYSKALYR_KERNEL_NAMESPACE
