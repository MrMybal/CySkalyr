// CySkalyr - KernelParityRegression.cpp
// The batch kernels of every instruction-set tier this machine can run (forced one after the
// other with cysokl::setMaxCpuBackend) against the one-element functions of the public headers:
// same bits, for every array length from 0 to 67 and beyond, at every alignment, in place or not,
// on data full of special values. Tolerance: 0 ulp (any NaN equals any NaN).
//
// Also: nothing is read or written past the arrays (exact-size heap blocks for AddressSanitizer,
// canaries after every output), and the dispatch is safe to use and to switch from several
// threads (ThreadSanitizer).
//
// The opt-in fused arithmetic (KernelArithmetic::Fused) has its own contract, checked the same
// way: on the tiers that have a fused multiply-add, the kernels return the bits of the documented
// formulas written with std::fma; on the others they return the exact results.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/CySkalyr.h"

#include "cysokl/platform/Cpu.h"

#include <atomic>
#include <bit>
#include <cmath>
#include <memory>
#include <thread>
#include <vector>

namespace cyskalyr::tests {

using namespace cyskalyr::test;
using cysokl::CpuBackend;

// ---------------------------------------------------------------------------------------------------
// Buffers
// ---------------------------------------------------------------------------------------------------
/// `count` elements at `offset` elements from the start of a heap block that ends exactly after
/// the last one (reads past the end are caught by AddressSanitizer), followed, when `canaries` is
/// true, by guard elements whose bytes must never change.
template <typename T> class Block {
  public:
    static constexpr usize kGuard = 4;

    Block(usize count, usize offset, bool canaries)
        : count_(count), offset_(offset), guard_(canaries ? kGuard : 0), storage_(new T[offset + count + guard_]) {
        std::memset(static_cast<void*>(storage_.get()), 0xA5, (offset_ + count_ + guard_) * sizeof(T));
    }

    [[nodiscard]] T* data() noexcept { return storage_.get() + offset_; }
    [[nodiscard]] const T* data() const noexcept { return storage_.get() + offset_; }
    [[nodiscard]] T& operator[](usize i) noexcept { return data()[i]; }
    [[nodiscard]] const T& operator[](usize i) const noexcept { return data()[i]; }
    [[nodiscard]] usize size() const noexcept { return count_; }

    /// True when the bytes before and after the elements are untouched.
    [[nodiscard]] bool intact() const noexcept {
        const auto* bytes = reinterpret_cast<const unsigned char*>(storage_.get());
        for (usize i = 0; i < offset_ * sizeof(T); ++i) {
            if (bytes[i] != 0xA5) {
                return false;
            }
        }
        for (usize i = (offset_ + count_) * sizeof(T); i < (offset_ + count_ + guard_) * sizeof(T); ++i) {
            if (bytes[i] != 0xA5) {
                return false;
            }
        }
        return true;
    }

  private:
    usize count_;
    usize offset_;
    usize guard_;
    std::unique_ptr<T[]> storage_;
};

// ---------------------------------------------------------------------------------------------------
// Random inputs
// ---------------------------------------------------------------------------------------------------
/// Mostly ordinary magnitudes (where a fused multiply-add or a different association would change
/// the last bit), with zeros of both signs, denormals, huge values, infinities and NaN mixed in.
f32 randomF32(cysokl::Pcg32& rng) {
    switch (rng.nextBounded(24)) {
    case 0: return rng.nextBool() ? 0.0f : -0.0f;
    case 1: return randomBitsF32(rng);
    case 2: return static_cast<f32>(randomLogUniform(rng, -149, -120));
    case 3: return static_cast<f32>(randomLogUniform(rng, 100, 127));
    case 4: return rng.nextBool() ? Constants<f32>::infinity : -Constants<f32>::infinity;
    default: return static_cast<f32>(randomLogUniform(rng, -12, 14));
    }
}
f64 randomF64(cysokl::Pcg32& rng) {
    switch (rng.nextBounded(24)) {
    case 0: return rng.nextBool() ? 0.0 : -0.0;
    case 1: return randomBitsF64(rng);
    case 2: return randomLogUniform(rng, 120, 140);   // rounds to an f32 infinity
    case 3: return randomLogUniform(rng, -160, -140); // rounds to an f32 denormal or zero
    default: return randomLogUniform(rng, 20, 44);    // world positions far from the origin
    }
}
Vec3 randomVec3(cysokl::Pcg32& rng) {
    return {randomF32(rng), randomF32(rng), randomF32(rng)};
}
Vec4 randomVec4(cysokl::Pcg32& rng) {
    return {randomF32(rng), randomF32(rng), randomF32(rng), randomF32(rng)};
}
Mat4 randomMat4(cysokl::Pcg32& rng) {
    return {randomVec4(rng), randomVec4(rng), randomVec4(rng), randomVec4(rng)};
}
Mat3x4 randomMat3x4(cysokl::Pcg32& rng) {
    return {randomVec4(rng), randomVec4(rng), randomVec4(rng)};
}

// ---------------------------------------------------------------------------------------------------
// Comparisons
// ---------------------------------------------------------------------------------------------------
bool same(const Vec3& a, const Vec3& b) {
    return sameBits(a.x, b.x) && sameBits(a.y, b.y) && sameBits(a.z, b.z);
}
bool same(const Vec4& a, const Vec4& b) {
    return sameBits(a.x, b.x) && sameBits(a.y, b.y) && sameBits(a.z, b.z) && sameBits(a.w, b.w);
}
bool same(const Mat4& a, const Mat4& b) {
    return same(a.c0, b.c0) && same(a.c1, b.c1) && same(a.c2, b.c2) && same(a.c3, b.c3);
}
bool same(const Mat3x4& a, const Mat3x4& b) {
    return same(a.r0, b.r0) && same(a.r1, b.r1) && same(a.r2, b.r2);
}

/// Number of elements of `actual` that differ from `expected`.
template <typename T> usize mismatches(const Block<T>& actual, const std::vector<T>& expected) {
    usize count = 0;
    for (usize i = 0; i < expected.size(); ++i) {
        count += same(actual[i], expected[i]) ? usize{0} : usize{1};
    }
    return count;
}

// ---------------------------------------------------------------------------------------------------
// Tiers
// ---------------------------------------------------------------------------------------------------
constexpr CpuBackend kTiers[] = {CpuBackend::Scalar, CpuBackend::Sse2,   CpuBackend::Sse42,
                                 CpuBackend::Avx2,   CpuBackend::Avx512, CpuBackend::Neon};

/// Runs `body` once per tier this machine can run, with the kernels switched to that tier, then
/// restores the default selection. Returns the number of tiers.
template <typename Body> int forEachTier(Body&& body) {
    int tiers = 0;
    for (const CpuBackend tier : kTiers) {
        if (!hasKernelBackend(tier)) {
            continue;
        }
        cysokl::setMaxCpuBackend(tier);
        if (!CHECK(selectKernels() == tier) || !CHECK(activeKernelBackend() == tier)) {
            continue; // never report a tier as tested when another one actually ran
        }
        body(tier);
        ++tiers;
    }
    cysokl::resetMaxCpuBackend();
    (void)selectKernels();
    return tiers;
}

/// Array lengths: every length around one, two and four vectors of every width, then long ones.
std::vector<usize> testLengths() {
    std::vector<usize> lengths;
    for (usize n = 0; n <= 67; ++n) {
        lengths.push_back(n);
    }
    for (const usize n : {usize{127}, usize{128}, usize{129}, usize{1000}, usize{4099}}) {
        lengths.push_back(n);
    }
    return lengths;
}

/// Offsets, in elements, of the arrays inside their heap block: with elements of 4 to 64 bytes
/// they cover every alignment an array of that type can have relative to a 64-byte vector.
constexpr usize kOffsets[] = {0, 1, 2, 3, 5};

// ---------------------------------------------------------------------------------------------------
// The dispatch, first: these threads race on the very first selection of the process
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(DispatchIsThreadSafe) {
    constexpr usize kCount = 173;
    cysokl::Pcg32 rng(0xD15Bull);
    const Mat3x4 matrix = randomMat3x4(rng);
    std::vector<Vec3> points(kCount);
    std::vector<Vec3> expected(kCount);
    for (usize i = 0; i < kCount; ++i) {
        points[i] = randomVec3(rng);
        expected[i] = transformPoint(matrix, points[i]);
    }

    std::atomic<bool> stop{false};
    std::atomic<usize> errors{0};
    std::atomic<usize> rounds{0};
    std::vector<std::thread> workers;
    for (int t = 0; t < 4; ++t) {
        workers.emplace_back([&] {
            std::vector<Vec3> out(kCount);
            do {
                transformPoints(matrix, points.data(), out.data(), kCount);
                usize wrong = 0;
                for (usize i = 0; i < kCount; ++i) {
                    wrong += same(out[i], expected[i]) ? usize{0} : usize{1};
                }
                errors.fetch_add(wrong, std::memory_order_relaxed);
                rounds.fetch_add(1, std::memory_order_relaxed);
            } while (!stop.load(std::memory_order_relaxed));
        });
    }
    // Meanwhile the tier changes under their feet: results must not.
    int switches = 0;
    for (int round = 0; round < 400 / kWorkDivisor + 20; ++round) {
        for (const CpuBackend tier : kTiers) {
            if (hasKernelBackend(tier)) {
                cysokl::setMaxCpuBackend(tier);
                (void)selectKernels();
                ++switches;
            }
        }
    }
    stop.store(true, std::memory_order_relaxed);
    for (std::thread& worker : workers) {
        worker.join();
    }
    cysokl::resetMaxCpuBackend();
    CHECK_EQ(errors.load(), usize{0});
    CHECK(rounds.load() >= 4 && switches >= 20);
}

CYSKALYR_TEST(DispatchFollowsCySokl) {
    // Without a limit: the best tier of the machine, as cysokl reports it.
    cysokl::resetMaxCpuBackend();
    const CpuBackend best = cysokl::activeCpuBackend();
    const CpuBackend selected = selectKernels();
    CHECK(selected == activeKernelBackend() && hasKernelBackend(selected));
    CHECK(hasKernelBackend(CpuBackend::Scalar));
    if (best == CpuBackend::Sve) {
        CHECK(selected == CpuBackend::Neon); // no SVE kernels: NEON runs
    } else {
        CHECK(selected == best);
    }
    // The other ISA family is never offered.
    const bool x86 = hasKernelBackend(CpuBackend::Sse2);
    const bool arm = hasKernelBackend(CpuBackend::Neon);
    CHECK(!(x86 && arm));
    CHECK(!hasKernelBackend(CpuBackend::Sve));
    // A tier is available only if every lower tier of its family is.
    if (hasKernelBackend(CpuBackend::Avx512)) {
        CHECK(hasKernelBackend(CpuBackend::Avx2));
    }
    if (hasKernelBackend(CpuBackend::Avx2)) {
        CHECK(hasKernelBackend(CpuBackend::Sse42));
    }
    if (hasKernelBackend(CpuBackend::Sse42)) {
        CHECK(hasKernelBackend(CpuBackend::Sse2));
    }
    // A limit is followed only after selectKernels().
    cysokl::setMaxCpuBackend(CpuBackend::Scalar);
    CHECK(activeKernelBackend() == selected);
    CHECK(selectKernels() == CpuBackend::Scalar && activeKernelBackend() == CpuBackend::Scalar);
    cysokl::resetMaxCpuBackend();
    CHECK(selectKernels() == selected);

    std::string names;
    const int tiers = forEachTier([&](CpuBackend tier) {
        names += names.empty() ? "" : ", ";
        names += cysokl::toString(tier);
    });
    std::printf("       kernel tiers exercised on this machine: %s (best: %s)\n", names.c_str(),
                cysokl::toString(selected));
    CHECK(tiers >= 1);
#if defined(__x86_64__) || defined(_M_X64)
    CHECK(tiers >= 2); // at least scalar and SSE2
#endif
}

// ---------------------------------------------------------------------------------------------------
// Points and directions
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(TransformsMatchTheScalarFunctions) {
    cysokl::Pcg32 rng(0x7A11ull);
    const std::vector<usize> lengths = testLengths();
    Digest digest;
    usize elements = 0;
    for (const usize count : lengths) {
        const Mat3x4 affine = randomMat3x4(rng);
        const Mat4 full = randomMat4(rng); // its last row is not (0, 0, 0, 1): it must be ignored
        std::vector<Vec3> input(count);
        std::vector<Vec3> pointsExpected(count);
        std::vector<Vec3> vectorsExpected(count);
        std::vector<Vec3> pointsExpected4(count);
        std::vector<Vec3> vectorsExpected4(count);
        std::vector<Vec4> clipExpected(count);
        for (usize i = 0; i < count; ++i) {
            input[i] = randomVec3(rng);
            pointsExpected[i] = transformPoint(affine, input[i]);
            vectorsExpected[i] = transformVector(affine, input[i]);
            pointsExpected4[i] = transformPoint(full, input[i]);
            vectorsExpected4[i] = transformVector(full, input[i]);
            clipExpected[i] = full * Vec4(input[i], 1.0f);
            for (const Vec3& v : {pointsExpected[i], vectorsExpected[i], pointsExpected4[i], vectorsExpected4[i]}) {
                digest.add(v.x);
                digest.add(v.y);
                digest.add(v.z);
            }
            digest.add(clipExpected[i].x);
            digest.add(clipExpected[i].w);
        }
        elements += count;

        forEachTier([&](CpuBackend) {
            for (const usize offset : kOffsets) {
                Block<Vec3> in(count, offset, false);
                std::copy(input.begin(), input.end(), in.data());

                // Array of structures.
                Block<Vec3> out(count, offset ^ 1, true);
                transformPoints(affine, in.data(), out.data(), count);
                CHECK_EQ(mismatches(out, pointsExpected), usize{0});
                transformVectors(affine, in.data(), out.data(), count);
                CHECK_EQ(mismatches(out, vectorsExpected), usize{0});
                transformPoints(full, in.data(), out.data(), count);
                CHECK_EQ(mismatches(out, pointsExpected4), usize{0});
                transformVectors(full, in.data(), out.data(), count);
                CHECK_EQ(mismatches(out, vectorsExpected4), usize{0});
                CHECK(out.intact());

                // In place.
                Block<Vec3> inPlace(count, offset, true);
                std::copy(input.begin(), input.end(), inPlace.data());
                transformPoints(affine, inPlace.data(), inPlace.data(), count);
                CHECK_EQ(mismatches(inPlace, pointsExpected), usize{0});
                std::copy(input.begin(), input.end(), inPlace.data());
                transformVectors(affine, inPlace.data(), inPlace.data(), count);
                CHECK_EQ(mismatches(inPlace, vectorsExpected), usize{0});
                CHECK(inPlace.intact());

                // Homogeneous clip-space positions.
                Block<Vec4> clip(count, offset, true);
                transformPointsToClip(full, in.data(), clip.data(), count);
                CHECK_EQ(mismatches(clip, clipExpected), usize{0});
                CHECK(clip.intact());

                // Structure of arrays, to separate arrays and in place.
                Block<f32> x(count, offset, false);
                Block<f32> y(count, offset + 1, false);
                Block<f32> z(count, offset + 2, false);
                for (usize i = 0; i < count; ++i) {
                    x[i] = input[i].x;
                    y[i] = input[i].y;
                    z[i] = input[i].z;
                }
                Block<f32> outX(count, offset + 2, true);
                Block<f32> outY(count, offset, true);
                Block<f32> outZ(count, offset + 1, true);
                const ConstVec3Soa soaIn{x.data(), y.data(), z.data()};
                const Vec3Soa soaOut{outX.data(), outY.data(), outZ.data()};
                usize wrong = 0;
                transformPoints(affine, soaIn, soaOut, count);
                for (usize i = 0; i < count; ++i) {
                    wrong += same(Vec3(outX[i], outY[i], outZ[i]), pointsExpected[i]) ? usize{0} : usize{1};
                }
                transformVectors(affine, soaIn, soaOut, count);
                for (usize i = 0; i < count; ++i) {
                    wrong += same(Vec3(outX[i], outY[i], outZ[i]), vectorsExpected[i]) ? usize{0} : usize{1};
                }
                for (usize i = 0; i < count; ++i) {
                    outX[i] = input[i].x;
                    outY[i] = input[i].y;
                    outZ[i] = input[i].z;
                }
                transformPoints(affine, soaOut, soaOut, count);
                for (usize i = 0; i < count; ++i) {
                    wrong += same(Vec3(outX[i], outY[i], outZ[i]), pointsExpected[i]) ? usize{0} : usize{1};
                }
                CHECK_EQ(wrong, usize{0});
                CHECK(outX.intact() && outY.intact() && outZ.intact());
            }
        });
    }
    std::printf("       transforms: %llu elements per tier and offset, digest 0x%016llX\n",
                static_cast<unsigned long long>(elements), static_cast<unsigned long long>(digest.value()));
    CHECK_EQ(digest.value(), u64{0xAF83FB852702F38Aull}); // identical on every platform
}

// ---------------------------------------------------------------------------------------------------
// Matrix products
// ---------------------------------------------------------------------------------------------------
template <typename Matrix, typename Random> void checkProducts(u64 seed, Random&& randomMatrix, u64 expectedDigest) {
    cysokl::Pcg32 rng(seed);
    Digest digest;
    for (const usize count : testLengths()) {
        if (count > 200) {
            continue; // long arrays add nothing here: one matrix is one independent step
        }
        std::vector<Matrix> a(count);
        std::vector<Matrix> b(count);
        std::vector<Matrix> expected(count);
        std::vector<Matrix> expectedFixedA(count);
        std::vector<Matrix> expectedFixedB(count);
        const Matrix fixed = randomMatrix(rng);
        for (usize i = 0; i < count; ++i) {
            a[i] = randomMatrix(rng);
            b[i] = randomMatrix(rng);
            expected[i] = a[i] * b[i];
            expectedFixedA[i] = fixed * b[i];
            expectedFixedB[i] = a[i] * fixed;
            const f32* values = reinterpret_cast<const f32*>(&expected[i]);
            for (usize k = 0; k < sizeof(Matrix) / sizeof(f32); ++k) {
                digest.add(values[k]);
            }
        }
        forEachTier([&](CpuBackend) {
            for (const usize offset : {usize{0}, usize{1}}) {
                Block<Matrix> lhs(count, offset, false);
                Block<Matrix> rhs(count, offset, false);
                std::copy(a.begin(), a.end(), lhs.data());
                std::copy(b.begin(), b.end(), rhs.data());
                Block<Matrix> out(count, offset, true);
                multiply(lhs.data(), rhs.data(), out.data(), count);
                CHECK_EQ(mismatches(out, expected), usize{0});
                multiply(fixed, rhs.data(), out.data(), count);
                CHECK_EQ(mismatches(out, expectedFixedA), usize{0});
                multiply(lhs.data(), fixed, out.data(), count);
                CHECK_EQ(mismatches(out, expectedFixedB), usize{0});
                CHECK(out.intact());

                // In place, on either operand.
                Block<Matrix> inPlace(count, offset, true);
                std::copy(a.begin(), a.end(), inPlace.data());
                multiply(inPlace.data(), rhs.data(), inPlace.data(), count);
                CHECK_EQ(mismatches(inPlace, expected), usize{0});
                std::copy(b.begin(), b.end(), inPlace.data());
                multiply(lhs.data(), inPlace.data(), inPlace.data(), count);
                CHECK_EQ(mismatches(inPlace, expected), usize{0});
                std::copy(b.begin(), b.end(), inPlace.data());
                multiply(fixed, inPlace.data(), inPlace.data(), count);
                CHECK_EQ(mismatches(inPlace, expectedFixedA), usize{0});
                CHECK(inPlace.intact());

                // The fixed operand may be an element of the output array: it is read first.
                if (count > 2) {
                    std::copy(b.begin(), b.end(), inPlace.data());
                    const Matrix first = inPlace[1];
                    std::vector<Matrix> expectedSelf(count);
                    for (usize i = 0; i < count; ++i) {
                        expectedSelf[i] = first * b[i];
                    }
                    multiply(inPlace[1], inPlace.data(), inPlace.data(), count);
                    CHECK_EQ(mismatches(inPlace, expectedSelf), usize{0});
                }
            }
        });
    }
    std::printf("       %s products: digest 0x%016llX\n", sizeof(Matrix) == 64 ? "Mat4" : "Mat3x4",
                static_cast<unsigned long long>(digest.value()));
    CHECK_EQ(digest.value(), expectedDigest); // identical on every platform
}

CYSKALYR_TEST(MatrixProductsMatchTheScalarOperators) {
    checkProducts<Mat4>(0x4A44ull, [](cysokl::Pcg32& rng) { return randomMat4(rng); }, 0xE9EAD78B10BF7D95ull);
    checkProducts<Mat3x4>(0x3A34ull, [](cysokl::Pcg32& rng) { return randomMat3x4(rng); }, 0x2E97AB4E6300114Full);
    // Signed zeros: the translation must not be added to the first three columns.
    const Mat3x4 negativeZero{Vec4(-0.0f, 0.0f, 0.0f, 0.0f), Vec4(0.0f, -0.0f, 0.0f, 0.0f),
                              Vec4(0.0f, 0.0f, -0.0f, 0.0f)};
    const Mat3x4 one{Vec4(1.0f, 0.0f, 0.0f, 0.0f), Vec4(0.0f, 1.0f, 0.0f, 0.0f), Vec4(0.0f, 0.0f, 1.0f, 0.0f)};
    const Mat3x4 expected = negativeZero * one;
    forEachTier([&](CpuBackend) {
        Mat3x4 out;
        multiply(&negativeZero, &one, &out, 1);
        CHECK(same(out, expected));
    });
}

// ---------------------------------------------------------------------------------------------------
// Large world coordinates
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(CameraRelativeMatchesTheScalarFunction) {
    cysokl::Pcg32 rng(0x1AC0ull);
    Digest digest;
    for (const usize count : testLengths()) {
        const DVec3 origin{randomLogUniform(rng, 20, 44), randomLogUniform(rng, 20, 44), randomLogUniform(rng, 20, 44)};
        std::vector<DVec3> world(count);
        std::vector<Vec3> expected(count);
        for (usize i = 0; i < count; ++i) {
            // Mostly positions near the origin of the frame (the interesting case), some anywhere.
            world[i] = rng.nextBounded(4) == 0
                           ? DVec3{randomF64(rng), randomF64(rng), randomF64(rng)}
                           : origin + DVec3{randomLogUniform(rng, -8, 22), randomLogUniform(rng, -8, 22),
                                            randomLogUniform(rng, -8, 22)};
            expected[i] = toCameraRelative(world[i], origin);
            digest.add(expected[i].x);
            digest.add(expected[i].y);
            digest.add(expected[i].z);
        }
        forEachTier([&](CpuBackend) {
            for (const usize offset : kOffsets) {
                Block<DVec3> in(count, offset, false);
                std::copy(world.begin(), world.end(), in.data());
                Block<Vec3> out(count, offset ^ 1, true);
                worldToCameraRelative(in.data(), origin, out.data(), count);
                CHECK_EQ(mismatches(out, expected), usize{0});
                CHECK(out.intact());

                Block<f64> x(count, offset, false);
                Block<f64> y(count, offset + 1, false);
                Block<f64> z(count, offset + 2, false);
                for (usize i = 0; i < count; ++i) {
                    x[i] = world[i].x;
                    y[i] = world[i].y;
                    z[i] = world[i].z;
                }
                Block<f32> outX(count, offset + 1, true);
                Block<f32> outY(count, offset + 2, true);
                Block<f32> outZ(count, offset, true);
                worldToCameraRelative(ConstDVec3Soa{x.data(), y.data(), z.data()}, origin,
                                      Vec3Soa{outX.data(), outY.data(), outZ.data()}, count);
                usize wrong = 0;
                for (usize i = 0; i < count; ++i) {
                    wrong += same(Vec3(outX[i], outY[i], outZ[i]), expected[i]) ? usize{0} : usize{1};
                }
                CHECK_EQ(wrong, usize{0});
                CHECK(outX.intact() && outY.intact() && outZ.intact());
            }
        });
    }
    std::printf("       camera-relative positions: digest 0x%016llX\n",
                static_cast<unsigned long long>(digest.value()));
    CHECK_EQ(digest.value(), u64{0xC5C1E623292721FBull}); // identical on every platform
}

// ---------------------------------------------------------------------------------------------------
// Frustum culling
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(CullingMatchesTheScalarTests) {
    cysokl::Pcg32 rng(0xC011ull);
    Digest digest;
    usize visibleTotal = 0;
    usize testedTotal = 0;
    for (const usize count : testLengths()) {
        // A real camera most of the time; sometimes arbitrary planes, special values included.
        Frustum frustum;
        if (rng.nextBounded(4) == 0) {
            for (Plane& plane : frustum.planes) {
                plane.normal = randomVec3(rng);
                plane.d = randomF32(rng);
            }
        } else {
            const Vec3 eye{static_cast<f32>(randomRange(rng, -500.0, 500.0)),
                           static_cast<f32>(randomRange(rng, -500.0, 500.0)),
                           static_cast<f32>(randomRange(rng, -500.0, 500.0))};
            // One random number per statement: the order in which the arguments of a call are
            // evaluated is unspecified (MSVC and GCC go right to left, Clang left to right), and
            // the digest below must be the same everywhere.
            const f32 roll = static_cast<f32>(randomRange(rng, -30.0, 30.0));
            const f32 yaw = static_cast<f32>(randomRange(rng, -180.0, 180.0));
            const f32 pitch = static_cast<f32>(randomRange(rng, -80.0, 80.0));
            const Quat rotation = toQuat(Rotator::fromDegrees(pitch, yaw, roll));
            const f32 aspect = static_cast<f32>(randomRange(rng, 0.8, 2.4));
            const f32 fieldOfView = radians(static_cast<f32>(randomRange(rng, 40.0, 110.0)));
            const Mat4 projection = perspectiveReversedZ(fieldOfView, aspect, 10.0f, 20000.0f, ClipSpaceY::Up);
            frustum = Frustum::fromViewProjection(projection * viewMatrix(eye, rotation));
        }
        std::vector<Vec3> centers(count);
        std::vector<Vec3> extents(count);
        std::vector<f32> radii(count);
        std::vector<bool> boxExpected(count);
        std::vector<bool> sphereExpected(count);
        usize boxesVisible = 0;
        usize spheresVisible = 0;
        for (usize i = 0; i < count; ++i) {
            const u32 kind = rng.nextBounded(16);
            if (kind == 0) {
                centers[i] = randomVec3(rng);
                extents[i] = randomVec3(rng);
                radii[i] = randomF32(rng);
            } else if (kind < 6) {
                // A point ON one of the planes, with no size: the signed distance is pure rounding
                // noise around zero, so the outcome depends on the last bit of every operation.
                const Plane& plane = frustum.planes[rng.nextBounded(6)];
                centers[i] = closestPoint(plane, Vec3{static_cast<f32>(randomRange(rng, -6000.0, 6000.0)),
                                                      static_cast<f32>(randomRange(rng, -6000.0, 6000.0)),
                                                      static_cast<f32>(randomRange(rng, -6000.0, 6000.0))});
                extents[i] = Vec3::zero();
                radii[i] = 0.0f;
            } else {
                centers[i] = Vec3{static_cast<f32>(randomRange(rng, -6000.0, 6000.0)),
                                  static_cast<f32>(randomRange(rng, -6000.0, 6000.0)),
                                  static_cast<f32>(randomRange(rng, -6000.0, 6000.0))};
                extents[i] =
                    Vec3{static_cast<f32>(randomRange(rng, 0.0, 800.0)), static_cast<f32>(randomRange(rng, 0.0, 800.0)),
                         static_cast<f32>(randomRange(rng, 0.0, 800.0))};
                radii[i] = static_cast<f32>(randomRange(rng, 0.0, 800.0));
            }
            boxExpected[i] = overlapsBox(frustum, centers[i], extents[i]);
            sphereExpected[i] = overlaps(frustum, Sphere(centers[i], radii[i]));
            boxesVisible += boxExpected[i] ? usize{1} : usize{0};
            spheresVisible += sphereExpected[i] ? usize{1} : usize{0};
            digest.add(u64{boxExpected[i] ? 1u : 0u} + u64{sphereExpected[i] ? 2u : 0u});
        }
        visibleTotal += boxesVisible;
        testedTotal += count;

        forEachTier([&](CpuBackend) {
            for (const usize offset : kOffsets) {
                Block<f32> cx(count, offset, false);
                Block<f32> cy(count, offset + 1, false);
                Block<f32> cz(count, offset + 2, false);
                Block<f32> ex(count, offset + 3, false);
                Block<f32> ey(count, offset, false);
                Block<f32> ez(count, offset + 1, false);
                Block<f32> radius(count, offset + 2, false);
                for (usize i = 0; i < count; ++i) {
                    cx[i] = centers[i].x;
                    cy[i] = centers[i].y;
                    cz[i] = centers[i].z;
                    ex[i] = extents[i].x;
                    ey[i] = extents[i].y;
                    ez[i] = extents[i].z;
                    radius[i] = radii[i];
                }
                const usize words = visibilityWordCount(count);
                Block<u64> bits(words, offset & 1, true);
                const ConstAabbSoa boxes{cx.data(), cy.data(), cz.data(), ex.data(), ey.data(), ez.data()};
                CHECK_EQ(cullAabbs(frustum, boxes, bits.data(), count), boxesVisible);
                usize wrong = 0;
                for (usize i = 0; i < count; ++i) {
                    wrong += isVisible(bits.data(), i) == boxExpected[i] ? usize{0} : usize{1};
                }
                // The bits past `count` in the last word are zero.
                for (usize i = count; i < words * 64; ++i) {
                    wrong += isVisible(bits.data(), i) ? usize{1} : usize{0};
                }
                CHECK_EQ(wrong, usize{0});

                const ConstSphereSoa spheres{cx.data(), cy.data(), cz.data(), radius.data()};
                CHECK_EQ(cullSpheres(frustum, spheres, bits.data(), count), spheresVisible);
                wrong = 0;
                for (usize i = 0; i < count; ++i) {
                    wrong += isVisible(bits.data(), i) == sphereExpected[i] ? usize{0} : usize{1};
                }
                for (usize i = count; i < words * 64; ++i) {
                    wrong += isVisible(bits.data(), i) ? usize{1} : usize{0};
                }
                CHECK_EQ(wrong, usize{0});
                CHECK(bits.intact());
            }
        });
    }
    std::printf("       culling: %llu of %llu boxes visible, digest 0x%016llX\n",
                static_cast<unsigned long long>(visibleTotal), static_cast<unsigned long long>(testedTotal),
                static_cast<unsigned long long>(digest.value()));
    // Both outcomes are exercised.
    CHECK(visibleTotal * 20 > testedTotal && testedTotal > visibleTotal * 2);
    CHECK_EQ(digest.value(), u64{0xB5E0F0D9334342D0ull}); // identical on every platform

    // The default frustum contains everything; an empty array writes nothing.
    forEachTier([&](CpuBackend) {
        const f32 zeros[5] = {};
        u64 word = ~u64{0};
        CHECK_EQ(cullSpheres(Frustum{}, ConstSphereSoa{zeros, zeros, zeros, zeros}, &word, 5), usize{5});
        CHECK_EQ(word, u64{0x1F});
        word = 0x1234;
        CHECK_EQ(cullSpheres(Frustum{}, ConstSphereSoa{}, &word, 0), usize{0});
        CHECK_EQ(word, u64{0x1234});
    });
}

// ---------------------------------------------------------------------------------------------------
// Fused arithmetic (KernelArithmetic::Fused)
// ---------------------------------------------------------------------------------------------------
// The formulas of the fused kernels, as documented in src/kernels/KernelsImpl.inl, written with the
// correctly rounded std::fma of the C library.
f32 fusedPointRow(const Vec4& row, const Vec3& p) {
    return std::fma(row.x, p.x, row.y * p.y) + std::fma(row.z, p.z, row.w);
}
f32 fusedVectorRow(const Vec4& row, const Vec3& v) {
    return std::fma(row.z, v.z, std::fma(row.x, v.x, row.y * v.y));
}
Vec3 fusedTransformPoint(const Mat3x4& m, const Vec3& p) {
    return {fusedPointRow(m.r0, p), fusedPointRow(m.r1, p), fusedPointRow(m.r2, p)};
}
Vec3 fusedTransformVector(const Mat3x4& m, const Vec3& v) {
    return {fusedVectorRow(m.r0, v), fusedVectorRow(m.r1, v), fusedVectorRow(m.r2, v)};
}
Vec3 fusedTransformPoint(const Mat4& m, const Vec3& p) {
    return {fusedPointRow(m.row(0), p), fusedPointRow(m.row(1), p), fusedPointRow(m.row(2), p)};
}
Vec3 fusedTransformVector(const Mat4& m, const Vec3& v) {
    return {fusedVectorRow(m.row(0), v), fusedVectorRow(m.row(1), v), fusedVectorRow(m.row(2), v)};
}
Vec4 fusedClip(const Mat4& m, const Vec3& p) {
    return {fusedPointRow(m.row(0), p), fusedPointRow(m.row(1), p), fusedPointRow(m.row(2), p),
            fusedPointRow(m.row(3), p)};
}
Vec4 fusedColumn(const Mat4& a, const Vec4& b) {
    Vec4 result;
    for (usize r = 0; r < 4; ++r) {
        result[r] = std::fma(a.c0[r], b.x, a.c1[r] * b.y) + std::fma(a.c2[r], b.z, a.c3[r] * b.w);
    }
    return result;
}
Mat4 fusedProduct(const Mat4& a, const Mat4& b) {
    return {fusedColumn(a, b.c0), fusedColumn(a, b.c1), fusedColumn(a, b.c2), fusedColumn(a, b.c3)};
}
Vec4 fusedRow(const Vec4& a, const Mat3x4& b) {
    Vec4 result;
    for (usize k = 0; k < 3; ++k) {
        result[k] = std::fma(a.x, b.r0[k], a.y * b.r1[k]) + a.z * b.r2[k];
    }
    result.w = std::fma(a.x, b.r0.w, a.y * b.r1.w) + std::fma(a.z, b.r2.w, a.w);
    return result;
}
Mat3x4 fusedProduct(const Mat3x4& a, const Mat3x4& b) {
    return {fusedRow(a.r0, b), fusedRow(a.r1, b), fusedRow(a.r2, b)};
}
f32 fusedPlaneDistance(const Plane& plane, const Vec3& c) {
    return std::fma(plane.normal.z, c.z, std::fma(plane.normal.x, c.x, plane.normal.y * c.y)) + plane.d;
}
bool fusedBoxVisible(const Frustum& frustum, const Vec3& c, const Vec3& e) {
    for (const Plane& plane : frustum.planes) {
        const Vec3 n = abs(plane.normal);
        const f32 reach = std::fma(n.z, e.z, std::fma(n.x, e.x, n.y * e.y));
        if (0.0f > fusedPlaneDistance(plane, c) + reach) {
            return false;
        }
    }
    return true;
}
bool fusedSphereVisible(const Frustum& frustum, const Vec3& c, f32 radius) {
    for (const Plane& plane : frustum.planes) {
        if (0.0f > fusedPlaneDistance(plane, c) + radius) {
            return false;
        }
    }
    return true;
}

/// A value of ordinary magnitude, either sign: where one rounding more or less shows.
f32 ordinaryF32(cysokl::Pcg32& rng) {
    return static_cast<f32>(randomLogUniform(rng, -6, 10));
}

CYSKALYR_TEST(FusedKernelsMatchTheFusedFormulas) {
    cysokl::Pcg32 rng(0xF05Eull);
    Digest digest;
    usize compared = 0;
    usize differing = 0;
    f64 worstGap = 0.0;
    int fusedTiers = 0;
    int exactTiers = 0;
    const usize lengths[] = {0, 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33, 47, 64, 67, 129, 1000};
    for (const usize count : lengths) {
        const Mat3x4 affine = randomMat3x4(rng);
        const Mat4 projective = randomMat4(rng);
        std::vector<Vec3> points(count);
        std::vector<Mat4> left(count);
        std::vector<Mat4> right(count);
        std::vector<Mat3x4> affineLeft(count);
        std::vector<Mat3x4> affineRight(count);
        // What Fused must return on a tier with a fused multiply-add, and on a tier without one.
        std::vector<Vec3> fusedPoints(count), exactPoints(count), fusedVectors(count), exactVectors(count);
        std::vector<Vec3> fusedPoints4(count), exactPoints4(count), fusedVectors4(count), exactVectors4(count);
        std::vector<Vec4> fusedClips(count), exactClips(count);
        std::vector<Mat4> fusedProducts(count), exactProducts(count);
        std::vector<Mat3x4> fusedAffine(count), exactAffine(count);
        for (usize i = 0; i < count; ++i) {
            points[i] = randomVec3(rng);
            left[i] = randomMat4(rng);
            right[i] = randomMat4(rng);
            affineLeft[i] = randomMat3x4(rng);
            affineRight[i] = randomMat3x4(rng);
            fusedPoints[i] = fusedTransformPoint(affine, points[i]);
            exactPoints[i] = transformPoint(affine, points[i]);
            fusedVectors[i] = fusedTransformVector(affine, points[i]);
            exactVectors[i] = transformVector(affine, points[i]);
            fusedPoints4[i] = fusedTransformPoint(projective, points[i]);
            exactPoints4[i] = transformPoint(projective, points[i]);
            fusedVectors4[i] = fusedTransformVector(projective, points[i]);
            exactVectors4[i] = transformVector(projective, points[i]);
            fusedClips[i] = fusedClip(projective, points[i]);
            exactClips[i] = projective * Vec4{points[i], 1.0f};
            fusedProducts[i] = fusedProduct(left[i], right[i]);
            exactProducts[i] = left[i] * right[i];
            fusedAffine[i] = fusedProduct(affineLeft[i], affineRight[i]);
            exactAffine[i] = affineLeft[i] * affineRight[i];
            for (const Vec3& v : {fusedPoints[i], fusedVectors[i], fusedPoints4[i], fusedVectors4[i]}) {
                digest.add(v.x);
                digest.add(v.y);
                digest.add(v.z);
            }
            digest.add(fusedClips[i].w);
            digest.add(fusedProducts[i].c2.y);
            digest.add(fusedAffine[i].r1.w);
            // How far the two arithmetics are from each other on values of ordinary magnitude, in
            // units of the rounding error of the terms (half an ulp of |m0 x| + |m1 y| + |m2 z| + |m3|).
            const Vec4 row{ordinaryF32(rng), ordinaryF32(rng), ordinaryF32(rng), ordinaryF32(rng)};
            const Vec3 q{ordinaryF32(rng), ordinaryF32(rng), ordinaryF32(rng)};
            const f32 fusedValue = fusedPointRow(row, q);
            const f32 exactValue = (row.x * q.x + row.y * q.y) + (row.z * q.z + row.w);
            const f64 size = std::fabs(static_cast<f64>(row.x) * static_cast<f64>(q.x)) +
                             std::fabs(static_cast<f64>(row.y) * static_cast<f64>(q.y)) +
                             std::fabs(static_cast<f64>(row.z) * static_cast<f64>(q.z)) +
                             std::fabs(static_cast<f64>(row.w));
            ++compared;
            differing += sameBits(fusedValue, exactValue) ? usize{0} : usize{1};
            const f64 gap = std::fabs(static_cast<f64>(fusedValue) - static_cast<f64>(exactValue));
            worstGap = (max)(worstGap, gap / (size * 0x1.0p-24));
        }

        // Culling: ordinary planes and shapes, a third of them exactly on a plane.
        Frustum frustum;
        for (Plane& plane : frustum.planes) {
            const Vec3 direction{ordinaryF32(rng), ordinaryF32(rng), ordinaryF32(rng)};
            plane.normal = normalize(direction);
            plane.d = ordinaryF32(rng);
        }
        std::vector<Vec3> centers(count);
        std::vector<Vec3> extents(count);
        std::vector<f32> radii(count);
        std::vector<bool> fusedBoxes(count), exactBoxes(count), fusedSpheres(count), exactSpheres(count);
        usize fusedBoxCount = 0;
        usize exactBoxCount = 0;
        usize fusedSphereCount = 0;
        usize exactSphereCount = 0;
        for (usize i = 0; i < count; ++i) {
            const Vec3 anywhere{ordinaryF32(rng), ordinaryF32(rng), ordinaryF32(rng)};
            const u32 kind = rng.nextBounded(3);
            const Plane& plane = frustum.planes[rng.nextBounded(6)];
            centers[i] = kind == 0 ? closestPoint(plane, anywhere) : anywhere;
            const Vec3 size{ordinaryF32(rng), ordinaryF32(rng), ordinaryF32(rng)};
            extents[i] = kind == 0 ? Vec3::zero() : abs(size);
            const f32 radius = ordinaryF32(rng);
            radii[i] = kind == 0 ? 0.0f : abs(radius);
            fusedBoxes[i] = fusedBoxVisible(frustum, centers[i], extents[i]);
            exactBoxes[i] = overlapsBox(frustum, centers[i], extents[i]);
            fusedSpheres[i] = fusedSphereVisible(frustum, centers[i], radii[i]);
            exactSpheres[i] = overlaps(frustum, Sphere(centers[i], radii[i]));
            fusedBoxCount += fusedBoxes[i] ? usize{1} : usize{0};
            exactBoxCount += exactBoxes[i] ? usize{1} : usize{0};
            fusedSphereCount += fusedSpheres[i] ? usize{1} : usize{0};
            exactSphereCount += exactSpheres[i] ? usize{1} : usize{0};
            digest.add(u64{fusedBoxes[i] ? 1u : 0u} + u64{fusedSpheres[i] ? 2u : 0u});
        }

        forEachTier([&](CpuBackend tier) {
            const bool fused = fusedKernelsAvailable();
            CHECK(fused == (tier == CpuBackend::Avx2 || tier == CpuBackend::Avx512 || tier == CpuBackend::Neon));
            if (count == 0) {
                (fused ? fusedTiers : exactTiers) += 1;
            }
            const usize offset = count % 4;
            const KernelArithmetic mode = KernelArithmetic::Fused;

            Block<Vec3> in(count, offset, false);
            Block<Vec3> out(count, offset + 1, true);
            for (usize i = 0; i < count; ++i) {
                in[i] = points[i];
            }
            transformPoints(affine, in.data(), out.data(), count, mode);
            CHECK_EQ(mismatches(out, fused ? fusedPoints : exactPoints), usize{0});
            transformVectors(affine, in.data(), out.data(), count, mode);
            CHECK_EQ(mismatches(out, fused ? fusedVectors : exactVectors), usize{0});
            transformPoints(projective, in.data(), out.data(), count, mode);
            CHECK_EQ(mismatches(out, fused ? fusedPoints4 : exactPoints4), usize{0});
            transformVectors(projective, in.data(), out.data(), count, mode);
            CHECK_EQ(mismatches(out, fused ? fusedVectors4 : exactVectors4), usize{0});
            CHECK(out.intact());
            // Naming the default changes nothing.
            transformPoints(affine, in.data(), out.data(), count, KernelArithmetic::Exact);
            CHECK_EQ(mismatches(out, exactPoints), usize{0});

            // Separate arrays.
            Block<f32> x(count, offset, false), y(count, offset + 1, false), z(count, offset + 2, false);
            Block<f32> outX(count, offset + 3, true), outY(count, offset, true), outZ(count, offset + 1, true);
            for (usize i = 0; i < count; ++i) {
                x[i] = points[i].x;
                y[i] = points[i].y;
                z[i] = points[i].z;
            }
            usize wrong = 0;
            transformPoints(affine, ConstVec3Soa{x.data(), y.data(), z.data()},
                            Vec3Soa{outX.data(), outY.data(), outZ.data()}, count, mode);
            for (usize i = 0; i < count; ++i) {
                wrong += same(Vec3{outX[i], outY[i], outZ[i]}, (fused ? fusedPoints : exactPoints)[i]) ? usize{0} : usize{1};
            }
            transformVectors(affine, ConstVec3Soa{x.data(), y.data(), z.data()},
                             Vec3Soa{outX.data(), outY.data(), outZ.data()}, count, mode);
            for (usize i = 0; i < count; ++i) {
                wrong +=
                    same(Vec3{outX[i], outY[i], outZ[i]}, (fused ? fusedVectors : exactVectors)[i]) ? usize{0} : usize{1};
            }
            CHECK_EQ(wrong, usize{0});
            CHECK(outX.intact() && outY.intact() && outZ.intact());

            Block<Vec4> clip(count, offset, true);
            transformPointsToClip(projective, in.data(), clip.data(), count, mode);
            CHECK_EQ(mismatches(clip, fused ? fusedClips : exactClips), usize{0});
            CHECK(clip.intact());

            // Matrix products: two arrays, then a fixed operand on each side (in place).
            Block<Mat4> products(count, offset & 1, true);
            multiply(left.data(), right.data(), products.data(), count, mode);
            CHECK_EQ(mismatches(products, fused ? fusedProducts : exactProducts), usize{0});
            Block<Mat3x4> affineProducts(count, offset & 1, true);
            multiply(affineLeft.data(), affineRight.data(), affineProducts.data(), count, mode);
            CHECK_EQ(mismatches(affineProducts, fused ? fusedAffine : exactAffine), usize{0});
            wrong = 0;
            for (usize i = 0; i < count; ++i) {
                products[i] = right[i];
                affineProducts[i] = affineRight[i];
            }
            multiply(projective, products.data(), products.data(), count, mode);
            multiply(affine, affineProducts.data(), affineProducts.data(), count, mode);
            for (usize i = 0; i < count; ++i) {
                wrong += same(products[i], fused ? fusedProduct(projective, right[i]) : projective * right[i]) ? usize{0}
                                                                                                             : usize{1};
                wrong += same(affineProducts[i], fused ? fusedProduct(affine, affineRight[i]) : affine * affineRight[i])
                             ? usize{0}
                             : usize{1};
                products[i] = left[i];
                affineProducts[i] = affineLeft[i];
            }
            multiply(products.data(), projective, products.data(), count, mode);
            multiply(affineProducts.data(), affine, affineProducts.data(), count, mode);
            for (usize i = 0; i < count; ++i) {
                wrong += same(products[i], fused ? fusedProduct(left[i], projective) : left[i] * projective) ? usize{0}
                                                                                                           : usize{1};
                wrong += same(affineProducts[i], fused ? fusedProduct(affineLeft[i], affine) : affineLeft[i] * affine)
                             ? usize{0}
                             : usize{1};
            }
            CHECK_EQ(wrong, usize{0});
            CHECK(products.intact() && affineProducts.intact());

            // Culling.
            Block<f32> cx(count, offset, false), cy(count, offset + 1, false), cz(count, offset + 2, false);
            Block<f32> ex(count, offset + 3, false), ey(count, offset, false), ez(count, offset + 1, false);
            Block<f32> radius(count, offset + 2, false);
            for (usize i = 0; i < count; ++i) {
                cx[i] = centers[i].x;
                cy[i] = centers[i].y;
                cz[i] = centers[i].z;
                ex[i] = extents[i].x;
                ey[i] = extents[i].y;
                ez[i] = extents[i].z;
                radius[i] = radii[i];
            }
            const usize words = visibilityWordCount(count);
            Block<u64> bits(words, offset & 1, true);
            const ConstAabbSoa boxes{cx.data(), cy.data(), cz.data(), ex.data(), ey.data(), ez.data()};
            CHECK_EQ(cullAabbs(frustum, boxes, bits.data(), count, mode), fused ? fusedBoxCount : exactBoxCount);
            wrong = 0;
            for (usize i = 0; i < count; ++i) {
                wrong += isVisible(bits.data(), i) == (fused ? fusedBoxes : exactBoxes)[i] ? usize{0} : usize{1};
            }
            const ConstSphereSoa spheres{cx.data(), cy.data(), cz.data(), radius.data()};
            CHECK_EQ(cullSpheres(frustum, spheres, bits.data(), count, mode), fused ? fusedSphereCount : exactSphereCount);
            for (usize i = 0; i < count; ++i) {
                wrong += isVisible(bits.data(), i) == (fused ? fusedSpheres : exactSpheres)[i] ? usize{0} : usize{1};
            }
            for (usize i = count; i < words * 64; ++i) {
                wrong += isVisible(bits.data(), i) ? usize{1} : usize{0};
            }
            CHECK_EQ(wrong, usize{0});
            CHECK(bits.intact());
        });
    }
    std::printf("       fused arithmetic: %d tier(s) with a fused multiply-add, %d without; %llu of %llu point "
                "coordinates differ from the exact ones, by at most %.2f rounding errors of their terms; digest "
                "0x%016llX\n",
                fusedTiers, exactTiers, static_cast<unsigned long long>(differing),
                static_cast<unsigned long long>(compared), worstGap, static_cast<unsigned long long>(digest.value()));
    // The two arithmetics are really different (the test would otherwise prove nothing), and never
    // by more than a few rounding errors.
    CHECK(differing * 20 > compared);
    CHECK(4.0 >= worstGap);
    CHECK(exactTiers >= 1);
    CHECK_EQ(digest.value(), u64{0x1DF7A5E827A606CAull}); // identical on every platform
}

} // namespace cyskalyr::tests

int main() {
    return cyskalyr::test::runAll("cyskalyr_kernel_parity_regression");
}
