// CySkalyr - batch/Dispatch.cpp
// Public entry points of the batch kernels: they pick the table of the active instruction set
// (once, lazily) and hand it plain arrays. This file is compiled for the baseline of the
// architecture; the kernels themselves live in src/kernels/, one translation unit per tier.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "cyskalyr/batch/Dispatch.h"

#include "cyskalyr/batch/Kernels.h"

#include "../kernels/KernelTable.h"

#include "cysokl/diag/Assert.h"

#include <atomic>
#include <bit>

// CYSKALYR_KERNELS_X64 / CYSKALYR_KERNELS_NEON are set by cmake/KernelFlags.cmake together with
// the list of kernel sources, so that this file and the build always agree.
#if !defined(CYSKALYR_KERNELS_X64)
#define CYSKALYR_KERNELS_X64 0
#endif
#if !defined(CYSKALYR_KERNELS_NEON)
#define CYSKALYR_KERNELS_NEON 0
#endif

namespace cyskalyr {

namespace {

using cysokl::CpuBackend;
using kernels::KernelTable;

// The kernels see the public types as plain arrays of their components.
static_assert(sizeof(Vec3) == 3 * sizeof(f32) && sizeof(Vec4) == 4 * sizeof(f32) && sizeof(DVec3) == 3 * sizeof(f64));
static_assert(sizeof(Mat3x4) == 12 * sizeof(f32) && sizeof(Mat4) == 16 * sizeof(f32));
static_assert(sizeof(std::uint64_t) == sizeof(u64) && sizeof(std::size_t) == sizeof(usize));

struct Selection {
    const KernelTable* table; ///< KernelArithmetic::Exact
    const KernelTable* fused; ///< KernelArithmetic::Fused: `table` again on a tier without fused multiply-add
    CpuBackend backend;
};

/// The kernels of one tier, or nullptr when the library has none for it.
[[nodiscard]] const KernelTable* tableOf(CpuBackend backend) noexcept {
    switch (backend) {
    case CpuBackend::Scalar: return &kernels::scalar::table();
#if CYSKALYR_KERNELS_X64
    case CpuBackend::Sse2: return &kernels::sse2::table();
    case CpuBackend::Sse42: return &kernels::sse42::table();
    case CpuBackend::Avx2: return &kernels::avx2::table();
    case CpuBackend::Avx512: return &kernels::avx512::table();
#endif
#if CYSKALYR_KERNELS_NEON
    case CpuBackend::Neon: return &kernels::neon::table();
#endif
    default: return nullptr;
    }
}

/// The fused multiply-add kernels of one tier, or nullptr when the tier has none.
[[nodiscard]] const KernelTable* fusedTableOf(CpuBackend backend) noexcept {
    switch (backend) {
#if CYSKALYR_KERNELS_X64
    case CpuBackend::Avx2: return &kernels::avx2fma::table();
    case CpuBackend::Avx512: return &kernels::avx512fma::table();
#endif
#if CYSKALYR_KERNELS_NEON
    case CpuBackend::Neon: return &kernels::neonfma::table();
#endif
    default: return nullptr;
    }
}

/// The best tier with kernels that `active` allows. cysokl only reports tiers the CPU and the
/// operating system support, and its tiers are ordered inside one family.
[[nodiscard]] Selection selectionFor(CpuBackend active) noexcept {
#if CYSKALYR_KERNELS_NEON
    if (active == CpuBackend::Sve) {
        active = CpuBackend::Neon;
    }
#endif
    if (const KernelTable* table = tableOf(active)) {
        const KernelTable* fused = fusedTableOf(active);
        return {table, fused != nullptr ? fused : table, active};
    }
    return {&kernels::scalar::table(), &kernels::scalar::table(), CpuBackend::Scalar};
}

// The table and its tier are published as one pointer to an immutable Selection, so a reader
// never sees one without the other.
[[nodiscard]] const Selection* storedSelection(CpuBackend active) noexcept {
    static const Selection kSelections[] = {
        selectionFor(CpuBackend::Scalar), selectionFor(CpuBackend::Sse2),   selectionFor(CpuBackend::Sse42),
        selectionFor(CpuBackend::Avx2),   selectionFor(CpuBackend::Avx512), selectionFor(CpuBackend::Neon),
        selectionFor(CpuBackend::Sve),
    };
    const usize index = static_cast<usize>(active);
    return &kSelections[index < sizeof(kSelections) / sizeof(kSelections[0]) ? index : 0];
}

std::atomic<const Selection*> gSelection{nullptr};

[[nodiscard]] const Selection& select() noexcept {
    const Selection* selection = storedSelection(cysokl::activeCpuBackend());
    gSelection.store(selection, std::memory_order_release);
    return *selection;
}

[[nodiscard]] const Selection& current() noexcept {
    if (const Selection* selection = gSelection.load(std::memory_order_acquire)) {
        return *selection;
    }
    return select();
}

[[nodiscard]] const KernelTable& active(KernelArithmetic arithmetic = KernelArithmetic::Exact) noexcept {
    const Selection& selection = current();
    return arithmetic == KernelArithmetic::Fused ? *selection.fused : *selection.table;
}

[[nodiscard]] const f32* floats(const Vec3* p) noexcept {
    return reinterpret_cast<const f32*>(p);
}
[[nodiscard]] f32* floats(Vec3* p) noexcept {
    return reinterpret_cast<f32*>(p);
}
[[nodiscard]] const f32* floats(const Mat3x4* p) noexcept {
    return reinterpret_cast<const f32*>(p);
}
[[nodiscard]] f32* floats(Mat3x4* p) noexcept {
    return reinterpret_cast<f32*>(p);
}
[[nodiscard]] const f32* floats(const Mat4* p) noexcept {
    return reinterpret_cast<const f32*>(p);
}
[[nodiscard]] f32* floats(Mat4* p) noexcept {
    return reinterpret_cast<f32*>(p);
}

/// The top three rows of an affine Mat4, in the row layout of a Mat3x4.
struct Rows {
    f32 m[12];
};
[[nodiscard]] Rows rowsOf(const Mat4& m) noexcept {
    return {{m.c0.x, m.c1.x, m.c2.x, m.c3.x, m.c0.y, m.c1.y, m.c2.y, m.c3.y, m.c0.z, m.c1.z, m.c2.z, m.c3.z}};
}

/// The six planes as 6 x (normal.x, normal.y, normal.z, d).
struct Planes {
    f32 p[4 * kFrustumPlaneCount];
};
[[nodiscard]] Planes planesOf(const Frustum& frustum) noexcept {
    Planes planes;
    for (usize i = 0; i < kFrustumPlaneCount; ++i) {
        planes.p[4 * i] = frustum.planes[i].normal.x;
        planes.p[4 * i + 1] = frustum.planes[i].normal.y;
        planes.p[4 * i + 2] = frustum.planes[i].normal.z;
        planes.p[4 * i + 3] = frustum.planes[i].d;
    }
    return planes;
}

[[nodiscard]] usize countBits(const u64* bits, usize count) noexcept {
    usize total = 0;
    for (usize word = 0; word < visibilityWordCount(count); ++word) {
        total += static_cast<usize>(std::popcount(bits[word]));
    }
    return total;
}

} // namespace

// ---------------------------------------------------------------------------------------------------
// Dispatch
// ---------------------------------------------------------------------------------------------------
cysokl::CpuBackend selectKernels() noexcept {
    return select().backend;
}

cysokl::CpuBackend activeKernelBackend() noexcept {
    return current().backend;
}

bool hasKernelBackend(cysokl::CpuBackend backend) noexcept {
    return tableOf(backend) != nullptr && cysokl::cpuInfo().supports(backend);
}

bool fusedKernelsAvailable() noexcept {
    const Selection& selection = current();
    return selection.fused != selection.table;
}

// ---------------------------------------------------------------------------------------------------
// Points and directions
// ---------------------------------------------------------------------------------------------------
void transformPoints(const Mat3x4& m, const Vec3* in, Vec3* out, usize count, KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (in != nullptr && out != nullptr), "transformPoints: null array");
    active(arithmetic).transformPoints(floats(&m), floats(in), floats(out), count);
}

void transformVectors(const Mat3x4& m, const Vec3* in, Vec3* out, usize count, KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (in != nullptr && out != nullptr), "transformVectors: null array");
    active(arithmetic).transformVectors(floats(&m), floats(in), floats(out), count);
}

void transformPoints(const Mat4& m, const Vec3* in, Vec3* out, usize count, KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (in != nullptr && out != nullptr), "transformPoints: null array");
    const Rows rows = rowsOf(m);
    active(arithmetic).transformPoints(rows.m, floats(in), floats(out), count);
}

void transformVectors(const Mat4& m, const Vec3* in, Vec3* out, usize count, KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (in != nullptr && out != nullptr), "transformVectors: null array");
    const Rows rows = rowsOf(m);
    active(arithmetic).transformVectors(rows.m, floats(in), floats(out), count);
}

void transformPoints(const Mat3x4& m, const ConstVec3Soa& in, const Vec3Soa& out, usize count,
                     KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (in.x != nullptr && in.y != nullptr && in.z != nullptr && out.x != nullptr &&
                                 out.y != nullptr && out.z != nullptr),
                  "transformPoints: null array");
    active(arithmetic).transformPointsSoa(floats(&m), in.x, in.y, in.z, out.x, out.y, out.z, count);
}

void transformVectors(const Mat3x4& m, const ConstVec3Soa& in, const Vec3Soa& out, usize count,
                      KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (in.x != nullptr && in.y != nullptr && in.z != nullptr && out.x != nullptr &&
                                 out.y != nullptr && out.z != nullptr),
                  "transformVectors: null array");
    active(arithmetic).transformVectorsSoa(floats(&m), in.x, in.y, in.z, out.x, out.y, out.z, count);
}

void transformPointsToClip(const Mat4& m, const Vec3* in, Vec4* out, usize count, KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (in != nullptr && out != nullptr), "transformPointsToClip: null array");
    active(arithmetic).transformPointsToClip(floats(&m), floats(in), reinterpret_cast<f32*>(out), count);
}

// ---------------------------------------------------------------------------------------------------
// Matrix products
// ---------------------------------------------------------------------------------------------------
void multiply(const Mat4* a, const Mat4* b, Mat4* out, usize count, KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (a != nullptr && b != nullptr && out != nullptr), "multiply: null array");
    active(arithmetic).multiplyMat4(floats(a), 16, floats(b), 16, floats(out), count);
}

void multiply(const Mat4& a, const Mat4* b, Mat4* out, usize count, KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (b != nullptr && out != nullptr), "multiply: null array");
    const Mat4 fixed = a; // `a` may be an element of `out`
    active(arithmetic).multiplyMat4(floats(&fixed), 0, floats(b), 16, floats(out), count);
}

void multiply(const Mat4* a, const Mat4& b, Mat4* out, usize count, KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (a != nullptr && out != nullptr), "multiply: null array");
    const Mat4 fixed = b;
    active(arithmetic).multiplyMat4(floats(a), 16, floats(&fixed), 0, floats(out), count);
}

void multiply(const Mat3x4* a, const Mat3x4* b, Mat3x4* out, usize count, KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (a != nullptr && b != nullptr && out != nullptr), "multiply: null array");
    active(arithmetic).multiplyMat3x4(floats(a), 12, floats(b), 12, floats(out), count);
}

void multiply(const Mat3x4& a, const Mat3x4* b, Mat3x4* out, usize count, KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (b != nullptr && out != nullptr), "multiply: null array");
    const Mat3x4 fixed = a;
    active(arithmetic).multiplyMat3x4(floats(&fixed), 0, floats(b), 12, floats(out), count);
}

void multiply(const Mat3x4* a, const Mat3x4& b, Mat3x4* out, usize count, KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (a != nullptr && out != nullptr), "multiply: null array");
    const Mat3x4 fixed = b;
    active(arithmetic).multiplyMat3x4(floats(a), 12, floats(&fixed), 0, floats(out), count);
}

// ---------------------------------------------------------------------------------------------------
// Large world coordinates
// ---------------------------------------------------------------------------------------------------
void worldToCameraRelative(const DVec3* world, const DVec3& origin, Vec3* out, usize count) noexcept {
    CY_ASSERT_MSG(count == 0 || (world != nullptr && out != nullptr), "worldToCameraRelative: null array");
    const f64 fixed[3] = {origin.x, origin.y, origin.z};
    active().worldToCameraRelative(reinterpret_cast<const f64*>(world), fixed, floats(out), count);
}

void worldToCameraRelative(const ConstDVec3Soa& world, const DVec3& origin, const Vec3Soa& out, usize count) noexcept {
    CY_ASSERT_MSG(count == 0 || (world.x != nullptr && world.y != nullptr && world.z != nullptr && out.x != nullptr &&
                                 out.y != nullptr && out.z != nullptr),
                  "worldToCameraRelative: null array");
    const f64 fixed[3] = {origin.x, origin.y, origin.z};
    active().worldToCameraRelativeSoa(world.x, world.y, world.z, fixed, out.x, out.y, out.z, count);
}

// ---------------------------------------------------------------------------------------------------
// Frustum culling
// ---------------------------------------------------------------------------------------------------
usize cullAabbs(const Frustum& frustum, const ConstAabbSoa& boxes, u64* visibleBits, usize count,
                KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (boxes.centerX != nullptr && boxes.centerY != nullptr && boxes.centerZ != nullptr &&
                                 boxes.extentX != nullptr && boxes.extentY != nullptr && boxes.extentZ != nullptr &&
                                 visibleBits != nullptr),
                  "cullAabbs: null array");
    const Planes planes = planesOf(frustum);
    active(arithmetic).cullAabbs(planes.p, boxes.centerX, boxes.centerY, boxes.centerZ, boxes.extentX, boxes.extentY,
                       boxes.extentZ, visibleBits, count);
    return countBits(visibleBits, count);
}

usize cullSpheres(const Frustum& frustum, const ConstSphereSoa& spheres, u64* visibleBits, usize count,
                  KernelArithmetic arithmetic) noexcept {
    CY_ASSERT_MSG(count == 0 || (spheres.centerX != nullptr && spheres.centerY != nullptr &&
                                 spheres.centerZ != nullptr && spheres.radius != nullptr && visibleBits != nullptr),
                  "cullSpheres: null array");
    const Planes planes = planesOf(frustum);
    active(arithmetic).cullSpheres(planes.p, spheres.centerX, spheres.centerY, spheres.centerZ, spheres.radius, visibleBits,
                         count);
    return countBits(visibleBits, count);
}

} // namespace cyskalyr
