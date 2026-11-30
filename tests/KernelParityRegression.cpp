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
// Bounding-volume queries: one ray, or one box, against many boxes
// ---------------------------------------------------------------------------------------------------
Vec3 randomPoint(cysokl::Pcg32& rng, f64 range) {
    return {static_cast<f32>(randomRange(rng, -range, range)), static_cast<f32>(randomRange(rng, -range, range)),
            static_cast<f32>(randomRange(rng, -range, range))};
}

CYSKALYR_TEST(BoundsQueriesMatchTheOneElementFunctions) {
    cysokl::Pcg32 rng(0xB0C5ull);
    Digest digest;
    usize hitTotal = 0;
    usize overlapTotal = 0;
    usize testedTotal = 0;
    for (const usize count : testLengths()) {
        // The ray: ordinary, parallel to one or two pairs of faces (zeros of both signs), or made
        // of arbitrary values, special ones included.
        RaySlabs slabs;
        const u32 rayKind = rng.nextBounded(8);
        const Vec3 origin = randomPoint(rng, 300.0);
        Vec3 direction = randomPoint(rng, 1.0);
        if (rayKind == 0) {
            slabs.origin = randomVec3(rng);
            slabs.inverseDirection = randomVec3(rng);
        } else {
            if (rayKind < 4) {
                const usize axis = rng.nextBounded(3);
                direction[axis] = rng.nextBool() ? 0.0f : -0.0f;
                if (rayKind == 1) {
                    direction[(axis + 1) % 3] = 0.0f;
                }
            }
            slabs = raySlabs(Ray(origin, normalizeOr(direction, Vec3::unitX())));
        }
        const Vec3 along = normalizeOr(direction, Vec3::unitX());
        const bool bounded = rng.nextBounded(4) != 0;
        const f32 reach = static_cast<f32>(randomRange(rng, 0.0, 900.0));
        const f32 maxDistance = bounded ? reach : Constants<f32>::infinity;

        // The query box: ordinary, empty, or arbitrary.
        const u32 queryKind = rng.nextBounded(8);
        const Vec3 queryCenter = randomPoint(rng, 300.0);
        const Vec3 queryHalf{static_cast<f32>(randomRange(rng, 0.0, 250.0)),
                             static_cast<f32>(randomRange(rng, 0.0, 250.0)),
                             static_cast<f32>(randomRange(rng, 0.0, 250.0))};
        Aabb query{queryCenter - queryHalf, queryCenter + queryHalf};
        if (queryKind == 0) {
            query = Aabb{};
        } else if (queryKind == 1) {
            query.lower = randomVec3(rng);
            query.upper = randomVec3(rng);
        }

        std::vector<Aabb> boxes(count);
        std::vector<bool> hitExpected(count);
        std::vector<f32> entryExpected(count);
        std::vector<bool> overlapExpected(count);
        usize hits = 0;
        usize overlapping = 0;
        for (usize i = 0; i < count; ++i) {
            const u32 kind = rng.nextBounded(16);
            const Vec3 scatter = randomPoint(rng, 400.0);
            const f32 travel = static_cast<f32>(randomRange(rng, 0.0, 600.0));
            // Half of the boxes are spread along the ray, the others anywhere.
            const Vec3 center = kind >= 8 ? origin + along * travel + scatter * 0.2f : scatter;
            const Vec3 half{static_cast<f32>(randomRange(rng, 0.0, 200.0)),
                            static_cast<f32>(randomRange(rng, 0.0, 200.0)),
                            static_cast<f32>(randomRange(rng, 0.0, 200.0))};
            Aabb box{center - half, center + half};
            if (kind == 0) {
                box.lower = randomVec3(rng);
                box.upper = randomVec3(rng);
            } else if (kind == 1) {
                box = Aabb{}; // the unused slot of a node
            } else if (kind < 5) {
                // A face in the plane of the ray's origin: a ray parallel to it starts ON it, and
                // the product (face - origin) * inverse is 0 * infinity.
                const usize axis = rng.nextBounded(3);
                if (rng.nextBool()) {
                    box.lower[axis] = slabs.origin[axis];
                } else {
                    box.upper[axis] = slabs.origin[axis];
                }
            } else if (kind < 7) {
                // Touching the query box exactly.
                const usize axis = rng.nextBounded(3);
                if (rng.nextBool()) {
                    box.lower[axis] = query.upper[axis];
                } else {
                    box.upper[axis] = query.lower[axis];
                }
            }
            boxes[i] = box;
            const RayInterval span = intersect(slabs, box, maxDistance);
            hitExpected[i] = span.hit;
            entryExpected[i] = span.hit ? span.entry : Constants<f32>::infinity;
            overlapExpected[i] = overlaps(query, box);
            hits += hitExpected[i] ? usize{1} : usize{0};
            overlapping += overlapExpected[i] ? usize{1} : usize{0};
            digest.add(u64{hitExpected[i] ? 1u : 0u} + u64{overlapExpected[i] ? 2u : 0u});
            digest.add(entryExpected[i]);
        }
        hitTotal += hits;
        overlapTotal += overlapping;
        testedTotal += count;

        forEachTier([&](CpuBackend) {
            for (const usize offset : kOffsets) {
                Block<f32> lx(count, offset, false);
                Block<f32> ly(count, offset + 1, false);
                Block<f32> lz(count, offset + 2, false);
                Block<f32> ux(count, offset + 3, false);
                Block<f32> uy(count, offset, false);
                Block<f32> uz(count, offset + 1, false);
                for (usize i = 0; i < count; ++i) {
                    lx[i] = boxes[i].lower.x;
                    ly[i] = boxes[i].lower.y;
                    lz[i] = boxes[i].lower.z;
                    ux[i] = boxes[i].upper.x;
                    uy[i] = boxes[i].upper.y;
                    uz[i] = boxes[i].upper.z;
                }
                const ConstBoundsSoa bounds{lx.data(), ly.data(), lz.data(), ux.data(), uy.data(), uz.data()};
                const usize words = visibilityWordCount(count);
                Block<u64> bits(words, offset & 1, true);
                Block<f32> entries(count, offset + 2, true);

                // Twice: through the public function, which tests up to kInlineBoundsQueryCount
                // boxes inline (the 128-bit layer, whatever the tier) and hands longer arrays to
                // the kernels, then straight through the kernel of the tier for every length.
                for (const bool kernel : {false, true}) {
                    for (usize i = 0; i < count; ++i) {
                        entries[i] = -1.0f;
                    }
                    const usize found =
                        kernel ? detail::intersectAabbsKernel(slabs, maxDistance, bounds, entries.data(), bits.data(),
                                                              count)
                               : intersectAabbs(slabs, maxDistance, bounds, entries.data(), bits.data(), count);
                    CHECK_EQ(found, hits);
                    usize wrong = 0;
                    for (usize i = 0; i < count; ++i) {
                        wrong += isVisible(bits.data(), i) == hitExpected[i] ? usize{0} : usize{1};
                        wrong += sameBits(entries[i], entryExpected[i]) ? usize{0} : usize{1};
                    }
                    // The bits past `count` in the last word are zero.
                    for (usize i = count; i < words * 64; ++i) {
                        wrong += isVisible(bits.data(), i) ? usize{1} : usize{0};
                    }
                    CHECK_EQ(wrong, usize{0});
                    CHECK(entries.intact());

                    const usize touching = kernel ? detail::overlapAabbsKernel(query, bounds, bits.data(), count)
                                              : overlapAabbs(query, bounds, bits.data(), count);
                    CHECK_EQ(touching, overlapping);
                    wrong = 0;
                    for (usize i = 0; i < count; ++i) {
                        wrong += isVisible(bits.data(), i) == overlapExpected[i] ? usize{0} : usize{1};
                    }
                    for (usize i = count; i < words * 64; ++i) {
                        wrong += isVisible(bits.data(), i) ? usize{1} : usize{0};
                    }
                    CHECK_EQ(wrong, usize{0});
                    CHECK(bits.intact());
                }
            }
        });
    }
    std::printf("       bounds queries: %llu boxes hit by the ray and %llu overlapping, of %llu; digest 0x%016llX\n",
                static_cast<unsigned long long>(hitTotal), static_cast<unsigned long long>(overlapTotal),
                static_cast<unsigned long long>(testedTotal), static_cast<unsigned long long>(digest.value()));
    // Both outcomes are exercised.
    CHECK(hitTotal * 40 > testedTotal && testedTotal > hitTotal * 2);
    CHECK(overlapTotal * 40 > testedTotal && testedTotal * 9 > overlapTotal * 10);
    CHECK_EQ(digest.value(), u64{0x53FA02CE4F0F02A1ull}); // identical on every platform

    // A node of a hierarchy: eight slots, three boxes, the others empty. And an empty array.
    forEachTier([&](CpuBackend) {
        const f32 inf = Constants<f32>::infinity;
        const f32 lowerX[8] = {4.0f, inf, 1.0f, inf, inf, 9.0f, inf, inf};
        const f32 lowerYZ[8] = {-1.0f, inf, -1.0f, inf, inf, 5.0f, inf, inf};
        const f32 upperX[8] = {6.0f, -inf, 2.0f, -inf, -inf, 10.0f, -inf, -inf};
        const f32 upperYZ[8] = {1.0f, -inf, 1.0f, -inf, -inf, 6.0f, -inf, -inf};
        const ConstBoundsSoa node{lowerX, lowerYZ, lowerYZ, upperX, upperYZ, upperYZ};
        const RaySlabs forward = raySlabs(Ray(Vec3::zero(), Vec3::unitX()));
        f32 entries[8];
        u64 mask = ~u64{0};
        CHECK_EQ(intersectAabbs(forward, inf, node, entries, &mask, 8), usize{2});
        CHECK_EQ(mask, u64{0x05});
        CHECK(entries[0] == 4.0f && entries[2] == 1.0f && entries[1] == inf && entries[5] == inf && entries[7] == inf);
        // Stopped at 3: only the nearer box is left.
        CHECK_EQ(intersectAabbs(forward, 3.0f, node, entries, &mask, 8), usize{1});
        CHECK_EQ(mask, u64{0x04});
        CHECK_EQ(overlapAabbs(Aabb{Vec3{5.0f, 0.0f, 0.0f}, Vec3{9.0f, 5.0f, 5.0f}}, node, &mask, 8), usize{2});
        CHECK_EQ(mask, u64{0x21}); // inside the first, touching the corner of the sixth
        CHECK_EQ(overlapAabbs(Aabb{}, node, &mask, 8), usize{0});
        CHECK_EQ(mask, u64{0});

        // The same node through the kernel of the tier.
        CHECK_EQ(detail::intersectAabbsKernel(forward, inf, node, entries, &mask, 8), usize{2});
        CHECK_EQ(mask, u64{0x05});
        CHECK(entries[0] == 4.0f && entries[2] == 1.0f && entries[1] == inf && entries[7] == inf);
        CHECK_EQ(detail::overlapAabbsKernel(Aabb{Vec3{5.0f, 0.0f, 0.0f}, Vec3{9.0f, 5.0f, 5.0f}}, node, &mask, 8),
                 usize{2});
        CHECK_EQ(mask, u64{0x21});

        mask = 0x1234;
        CHECK_EQ(intersectAabbs(forward, inf, ConstBoundsSoa{}, nullptr, &mask, 0), usize{0});
        CHECK_EQ(overlapAabbs(Aabb{Vec3::zero(), Vec3{1.0f, 1.0f, 1.0f}}, ConstBoundsSoa{}, &mask, 0), usize{0});
        CHECK_EQ(detail::intersectAabbsKernel(forward, inf, ConstBoundsSoa{}, nullptr, &mask, 0), usize{0});
        CHECK_EQ(detail::overlapAabbsKernel(Aabb{}, ConstBoundsSoa{}, &mask, 0), usize{0});
        CHECK_EQ(mask, u64{0x1234});
    });
}

// ---------------------------------------------------------------------------------------------------
// Clusters of triangles: frustum and cone of normals, bounds of a cloud of points
// ---------------------------------------------------------------------------------------------------
// The cone test in closed form: a camera at the origin, a cluster ten units ahead of it.
constexpr Sphere kCluster{Vec3{10.0f, 0.0f, 0.0f}, 1.0f};
static_assert(facesAway(NormalCone{Vec3::unitX(), 0.5f}, kCluster, Vec3::zero()));   // 10 >= 0.5 * 10 + 1
static_assert(!facesAway(NormalCone{-Vec3::unitX(), 0.5f}, kCluster, Vec3::zero())); // it faces the camera
static_assert(!facesAway(NormalCone{Vec3::unitX(), 0.5f}, Sphere{Vec3{10.0f, 0.0f, 0.0f}, 6.0f}, Vec3::zero()));
static_assert(facesAway(NormalCone{Vec3::unitX(), 0.5f}, Sphere{Vec3{10.0f, 0.0f, 0.0f}, 5.0f}, Vec3::zero())); // equality
static_assert(!facesAway(NormalCone{}, kCluster, Vec3::zero()));                      // the default cone hides nothing
static_assert(!facesAway(NormalCone{Vec3::unitX(), 0.5f}, kCluster, Vec3{20.0f, 0.0f, 0.0f})); // seen from the other side

/// The fused formula of cullSpheresAndCones, written with std::fma.
bool fusedClusterVisible(const Frustum& frustum, const Vec3& c, f32 radius, const Vec3& axis, f32 cutoff,
                         const Vec3& eye) {
    for (const Plane& plane : frustum.planes) {
        const f32 distance = std::fma(plane.normal.z, c.z, std::fma(plane.normal.x, c.x, plane.normal.y * c.y)) + plane.d;
        if (0.0f > distance + radius) {
            return false;
        }
    }
    const f32 dx = c.x - eye.x;
    const f32 dy = c.y - eye.y;
    const f32 dz = c.z - eye.z;
    const f32 along = std::fma(dz, axis.z, std::fma(dx, axis.x, dy * axis.y));
    const f32 distance = std::sqrt(std::fma(dz, dz, std::fma(dx, dx, dy * dy)));
    return !(along >= std::fma(cutoff, distance, radius));
}

CYSKALYR_TEST(ClusterQueriesMatchTheOneElementFunctions) {
    cysokl::Pcg32 rng(0xC1057E2ull);
    Digest digest;
    usize visibleTotal = 0;
    usize awayTotal = 0;
    usize fusedDifferences = 0;
    usize testedTotal = 0;
    for (const usize count : testLengths()) {
        const Vec3 eye = randomPoint(rng, 500.0);
        const f32 roll = static_cast<f32>(randomRange(rng, -30.0, 30.0));
        const f32 yaw = static_cast<f32>(randomRange(rng, -180.0, 180.0));
        const f32 pitch = static_cast<f32>(randomRange(rng, -80.0, 80.0));
        const Quat rotation = toQuat(Rotator::fromDegrees(pitch, yaw, roll));
        const f32 fieldOfView = radians(static_cast<f32>(randomRange(rng, 40.0, 110.0)));
        const Mat4 projection = perspectiveReversedZ(fieldOfView, 1.6f, 10.0f, 20000.0f, ClipSpaceY::Up);
        const Frustum frustum = Frustum::fromViewProjection(projection * viewMatrix(eye, rotation));
        const Vec3 ahead = rotate(rotation, Vec3::forward());

        std::vector<Vec3> centers(count);
        std::vector<Vec3> axes(count);
        std::vector<f32> radii(count);
        std::vector<f32> cutoffs(count);
        std::vector<bool> expected(count);
        std::vector<bool> fusedExpected(count);
        usize visible = 0;
        usize fusedVisible = 0;
        // The bounds of the centres, grown coordinate by coordinate, NaN skipped, zeros as +0.
        Aabb boundsExpected;
        f32 farthestExpected = 0.0f;
        for (usize i = 0; i < count; ++i) {
            const u32 kind = rng.nextBounded(16);
            const Vec3 scatter = randomPoint(rng, 2500.0);
            const f32 depth = static_cast<f32>(randomRange(rng, 50.0, 9000.0));
            const Vec3 direction = normalizeOr(randomPoint(rng, 1.0), Vec3::unitX());
            const f32 size = static_cast<f32>(randomRange(rng, 0.0, 400.0));
            const f32 threshold = static_cast<f32>(randomRange(rng, -1.0, 1.0));
            centers[i] = eye + ahead * depth + scatter; // mostly in front of the camera
            axes[i] = direction;
            radii[i] = size;
            cutoffs[i] = threshold;
            if (kind == 0) { // anything, special values included
                centers[i] = randomVec3(rng);
                axes[i] = randomVec3(rng);
                radii[i] = randomF32(rng);
                cutoffs[i] = randomF32(rng);
            } else if (kind < 5) {
                // On the edge of the cone: the cutoff is the one that makes the two sides equal, so
                // the answer rests on the last bit of every operation.
                const Vec3 offset = centers[i] - eye;
                cutoffs[i] = (dot(offset, direction) - size) / length(offset);
            } else if (kind == 5) { // zeros of both signs, for the bounds
                centers[i] = Vec3{0.0f, -0.0f, rng.nextBool() ? 0.0f : -0.0f};
            }
            const Sphere bounds(centers[i], radii[i]);
            const bool inFrustum = overlaps(frustum, bounds);
            const bool away = facesAway(NormalCone{axes[i], cutoffs[i]}, bounds, eye);
            expected[i] = inFrustum && !away;
            fusedExpected[i] = fusedClusterVisible(frustum, centers[i], radii[i], axes[i], cutoffs[i], eye);
            visible += expected[i] ? usize{1} : usize{0};
            fusedVisible += fusedExpected[i] ? usize{1} : usize{0};
            awayTotal += (inFrustum && away) ? usize{1} : usize{0};
            fusedDifferences += expected[i] != fusedExpected[i] ? usize{1} : usize{0};
            digest.add(u64{expected[i] ? 1u : 0u} + u64{fusedExpected[i] ? 2u : 0u});

            for (usize axis = 0; axis < 3; ++axis) {
                const f32 value = centers[i][axis];
                if (!isNaN(value)) {
                    boundsExpected.lower[axis] = boundsExpected.lower[axis] > value ? value : boundsExpected.lower[axis];
                    boundsExpected.upper[axis] = value > boundsExpected.upper[axis] ? value : boundsExpected.upper[axis];
                }
            }
            const Vec3 d = centers[i] - eye;
            const f32 squared = (d.x * d.x + d.y * d.y) + d.z * d.z;
            farthestExpected = squared > farthestExpected ? squared : farthestExpected;
        }
        for (usize axis = 0; axis < 3; ++axis) {
            boundsExpected.lower[axis] = boundsExpected.lower[axis] + 0.0f;
            boundsExpected.upper[axis] = boundsExpected.upper[axis] + 0.0f;
            digest.add(boundsExpected.lower[axis]);
            digest.add(boundsExpected.upper[axis]);
        }
        digest.add(farthestExpected);
        visibleTotal += visible;
        testedTotal += count;

        forEachTier([&](CpuBackend) {
            for (const usize offset : kOffsets) {
                Block<f32> cx(count, offset, false);
                Block<f32> cy(count, offset + 1, false);
                Block<f32> cz(count, offset + 2, false);
                Block<f32> radius(count, offset + 3, false);
                Block<f32> ax(count, offset, false);
                Block<f32> ay(count, offset + 1, false);
                Block<f32> az(count, offset + 2, false);
                Block<f32> cutoff(count, offset + 3, false);
                for (usize i = 0; i < count; ++i) {
                    cx[i] = centers[i].x;
                    cy[i] = centers[i].y;
                    cz[i] = centers[i].z;
                    radius[i] = radii[i];
                    ax[i] = axes[i].x;
                    ay[i] = axes[i].y;
                    az[i] = axes[i].z;
                    cutoff[i] = cutoffs[i];
                }
                const ConstSphereSoa spheres{cx.data(), cy.data(), cz.data(), radius.data()};
                const ConstConeSoa cones{ax.data(), ay.data(), az.data(), cutoff.data()};
                const usize words = visibilityWordCount(count);
                Block<u64> bits(words, offset & 1, true);
                for (const KernelArithmetic mode : {KernelArithmetic::Exact, KernelArithmetic::Fused}) {
                    // Fused: the fused formula where the tier has the instruction, the exact one elsewhere.
                    const bool fused = mode == KernelArithmetic::Fused && fusedKernelsAvailable();
                    const std::vector<bool>& reference = fused ? fusedExpected : expected;
                    CHECK_EQ(cullSpheresAndCones(frustum, spheres, cones, eye, bits.data(), count, mode),
                             fused ? fusedVisible : visible);
                    usize wrong = 0;
                    for (usize i = 0; i < count; ++i) {
                        wrong += isVisible(bits.data(), i) == reference[i] ? usize{0} : usize{1};
                    }
                    for (usize i = count; i < words * 64; ++i) {
                        wrong += isVisible(bits.data(), i) ? usize{1} : usize{0};
                    }
                    CHECK_EQ(wrong, usize{0});
                    CHECK(bits.intact());
                }

                // The same clusters as records of four floats, in three layouts: the 32-byte bounds
                // of a GPU buffer (sphere then cone), two arrays of 16-byte records, and two fields
                // of a 44-byte structure (a stride that is not a multiple of 16). The blocks have
                // the exact size of the records: a read past the last one is an error under ASan.
                struct RecordLayout {
                    usize strideFloats;
                    usize sphereAt;
                    usize coneAt;
                    bool twoArrays;
                };
                for (const RecordLayout layout :
                     {RecordLayout{8, 0, 4, false}, RecordLayout{4, 0, 0, true}, RecordLayout{11, 6, 1, false}}) {
                    const usize floats = count * layout.strideFloats;
                    Block<f32> first(floats, offset, false);
                    Block<f32> second(layout.twoArrays ? floats : 0, offset + 1, false);
                    for (usize k = 0; k < floats; ++k) {
                        first[k] = -7.0e8f; // what a kernel reading the wrong floats would see
                    }
                    f32* sphereBase = count == 0 ? nullptr : first.data() + layout.sphereAt;
                    f32* coneBase = count == 0 ? nullptr : (layout.twoArrays ? second.data() : first.data() + layout.coneAt);
                    for (usize i = 0; i < count; ++i) {
                        f32* sphere = sphereBase + i * layout.strideFloats;
                        f32* cone = coneBase + i * layout.strideFloats;
                        sphere[0] = centers[i].x;
                        sphere[1] = centers[i].y;
                        sphere[2] = centers[i].z;
                        sphere[3] = radii[i];
                        cone[0] = axes[i].x;
                        cone[1] = axes[i].y;
                        cone[2] = axes[i].z;
                        cone[3] = cutoffs[i];
                    }
                    const usize stride = layout.strideFloats * sizeof(f32);
                    const ConstFloat4Records sphereRecords{sphereBase, stride};
                    const ConstFloat4Records coneRecords{coneBase, stride};
                    for (const KernelArithmetic mode : {KernelArithmetic::Exact, KernelArithmetic::Fused}) {
                        const bool fused = mode == KernelArithmetic::Fused && fusedKernelsAvailable();
                        const std::vector<bool>& reference = fused ? fusedExpected : expected;
                        Block<u64> recordBits(words, offset & 1, true);
                        CHECK_EQ(cullSpheresAndCones(frustum, sphereRecords, coneRecords, eye, recordBits.data(), count, mode),
                                 fused ? fusedVisible : visible);
                        usize wrong = 0;
                        for (usize i = 0; i < count; ++i) {
                            wrong += isVisible(recordBits.data(), i) == reference[i] ? usize{0} : usize{1};
                        }
                        for (usize i = count; i < words * 64; ++i) {
                            wrong += isVisible(recordBits.data(), i) ? usize{1} : usize{0};
                        }
                        CHECK_EQ(wrong, usize{0});
                        CHECK(recordBits.intact());

                        // The frustum alone: word for word the mask of the kernel on separate arrays.
                        Block<u64> separateBits(words, 0, true);
                        Block<u64> sphereBits(words, 1, true);
                        CHECK_EQ(cullSpheres(frustum, sphereRecords, sphereBits.data(), count, mode),
                                 cullSpheres(frustum, spheres, separateBits.data(), count, mode));
                        usize different = 0;
                        for (usize w = 0; w < words; ++w) {
                            different += sphereBits[w] == separateBits[w] ? usize{0} : usize{1};
                        }
                        CHECK_EQ(different, usize{0});
                        CHECK(sphereBits.intact());

                        // What a renderer does with the mask: one byte per cluster, or the list of
                        // the visible ones.
                        if (mode == KernelArithmetic::Exact) {
                            Block<u8> bytes(count, offset, true);
                            Block<u32> indices(visible, offset & 1, true);
                            visibilityToBytes(recordBits.data(), count, bytes.data());
                            CHECK_EQ(visibleIndices(recordBits.data(), count, indices.data()), visible);
                            usize listed = 0;
                            usize badBytes = 0;
                            for (usize i = 0; i < count; ++i) {
                                badBytes += bytes[i] == (expected[i] ? 1u : 0u) ? usize{0} : usize{1};
                                if (expected[i]) {
                                    badBytes += listed < visible && indices[listed] == i ? usize{0} : usize{1};
                                    ++listed;
                                }
                            }
                            CHECK_EQ(badBytes, usize{0});
                            CHECK(bytes.intact() && indices.intact());
                        }
                    }
                }

                const ConstVec3Soa points{cx.data(), cy.data(), cz.data()};
                const Aabb bounds = boundsOfPoints(points, count);
                CHECK(sameBits(bounds.lower.x, boundsExpected.lower.x) && sameBits(bounds.lower.y, boundsExpected.lower.y) &&
                      sameBits(bounds.lower.z, boundsExpected.lower.z));
                CHECK(sameBits(bounds.upper.x, boundsExpected.upper.x) && sameBits(bounds.upper.y, boundsExpected.upper.y) &&
                      sameBits(bounds.upper.z, boundsExpected.upper.z));
                CHECK_BITS(maxDistanceSquared(points, count, eye), farthestExpected);
            }
        });
    }
    std::printf("       clusters: %llu visible, %llu hidden by their cone alone, of %llu; %llu answers differ with "
                "fused arithmetic; digest 0x%016llX\n",
                static_cast<unsigned long long>(visibleTotal), static_cast<unsigned long long>(awayTotal),
                static_cast<unsigned long long>(testedTotal), static_cast<unsigned long long>(fusedDifferences),
                static_cast<unsigned long long>(digest.value()));
    // The frustum and the cone both reject, and both keep.
    CHECK(visibleTotal * 20 > testedTotal && testedTotal > visibleTotal * 2);
    CHECK(awayTotal * 40 > testedTotal);
    CHECK_EQ(digest.value(), u64{0xF907FADA6E1290D4ull}); // identical on every platform

    forEachTier([&](CpuBackend) {
        // No points: the empty box and a zero radius. All NaN on one coordinate: empty on that one.
        const f32 nan = Constants<f32>::nan;
        const f32 xs[3] = {nan, nan, nan};
        const f32 ys[3] = {2.0f, nan, -3.0f};
        const f32 zs[3] = {-0.0f, 0.0f, -0.0f};
        CHECK(boundsOfPoints(ConstVec3Soa{}, 0) == Aabb{});
        CHECK_BITS(maxDistanceSquared(ConstVec3Soa{}, 0, Vec3::zero()), 0.0f);
        const Aabb partial = boundsOfPoints(ConstVec3Soa{xs, ys, zs}, 3);
        CHECK(partial.lower.x == Constants<f32>::infinity && partial.upper.x == -Constants<f32>::infinity);
        CHECK(partial.lower.y == -3.0f && partial.upper.y == 2.0f);
        CHECK_BITS(partial.lower.z, 0.0f); // +0, whatever the zeros were
        CHECK_BITS(partial.upper.z, 0.0f);
        CHECK(partial.isEmpty());
        // A point with a NaN coordinate has no distance: it is skipped.
        CHECK_BITS(maxDistanceSquared(ConstVec3Soa{ys, ys, zs}, 3, Vec3::zero()), 18.0f);

        // Clouds longer than a vector with a SIGNALLING NaN, and with infinities of both signs.
        // The tiers that keep their running bounds with a one-instruction minimum (NEON) are wrong
        // for a signalling NaN and must notice it and walk the cloud again; the sum they watch is
        // also a NaN for +infinity and -infinity together, which must change nothing.
        const f32 signalling = detail::fromBits<f32>(0x7FA00000u);
        const f32 infinity = Constants<f32>::infinity;
        for (const usize length : {usize{9}, usize{16}, usize{33}, usize{70}}) {
            std::vector<f32> px(length);
            std::vector<f32> py(length);
            std::vector<f32> pz(length);
            std::vector<f32> pw(length, signalling); // a NaN in every point
            for (usize i = 0; i < length; ++i) {
                px[i] = static_cast<f32>(i % 7) - 2.0f;  // -2 .. 4
                py[i] = static_cast<f32>(i % 5) * 0.5f;  // 0 .. 2
                pz[i] = 10.0f - static_cast<f32>(i % 3); // 8 .. 10
            }
            px[length / 2] = signalling;
            px[1] = detail::fromBits<f32>(0xFFB12345u); // a negative signalling NaN with a payload
            py[0] = infinity;
            py[length - 1] = -infinity;
            const Aabb box = boundsOfPoints(ConstVec3Soa{px.data(), py.data(), pz.data()}, length);
            CHECK_BITS(box.lower.x, -2.0f);
            CHECK_BITS(box.upper.x, 4.0f);
            CHECK_BITS(box.lower.y, -infinity);
            CHECK_BITS(box.upper.y, infinity);
            CHECK_BITS(box.lower.z, 8.0f);
            CHECK_BITS(box.upper.z, 10.0f);
            const Aabb none = boundsOfPoints(ConstVec3Soa{pw.data(), pz.data(), pw.data()}, length);
            CHECK(none.lower.x == infinity && none.upper.x == -infinity && none.lower.z == infinity &&
                  none.upper.z == -infinity && none.lower.y == 8.0f && none.upper.y == 10.0f);
            // The same through the ranges, and the distances: every point but the two with a NaN
            // in x and the two at infinity counts, from the origin.
            const u32 offsets[1] = {0};
            const u32 counts[1] = {static_cast<u32>(length)};
            Aabb rangeBox;
            f32 rangeRadius = -1.0f;
            boundsOfPointRanges(ConstVec3Soa{px.data(), py.data(), pz.data()}, offsets, counts, 1, &rangeBox, &rangeRadius);
            CHECK(sameBits(rangeBox.lower.x, box.lower.x) && sameBits(rangeBox.upper.x, box.upper.x) &&
                  sameBits(rangeBox.lower.y, box.lower.y) && sameBits(rangeBox.upper.y, box.upper.y) &&
                  sameBits(rangeBox.lower.z, box.lower.z) && sameBits(rangeBox.upper.z, box.upper.z));
            f32 farthest = 0.0f;
            for (usize i = 0; i < length; ++i) {
                const f32 squared = (px[i] * px[i] + py[i] * py[i]) + pz[i] * pz[i];
                farthest = squared > farthest ? squared : farthest; // false for a NaN: skipped
            }
            CHECK_BITS(maxDistanceSquared(ConstVec3Soa{px.data(), py.data(), pz.data()}, length, Vec3::zero()), farthest);
        }
    });
}

// ---------------------------------------------------------------------------------------------------
// Bounds of many ranges in one call
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(BoundsOfRangesAreTheBoundsOfEachRange) {
    cysokl::Pcg32 rng(0x4A26E5ull);
    Digest digest;
    usize rangesTotal = 0;
    usize emptyTotal = 0;
    for (int round = 0; round < 24; ++round) { // not scaled by kWorkDivisor: the digest covers every round
        const usize pointCount = 1 + rng.nextBounded(3000);
        const bool tame = rng.nextBounded(4) != 0; // mostly the vertices of a mesh
        std::vector<Vec3> points(pointCount);
        for (Vec3& point : points) {
            point = tame ? randomPoint(rng, 500.0) : randomVec3(rng);
        }
        const usize rangeCount = 1 + rng.nextBounded(160);
        std::vector<u32> firsts(rangeCount);
        std::vector<u32> lengths(rangeCount);
        std::vector<Aabb> boxesExpected(rangeCount);
        std::vector<f32> radiiExpected(rangeCount);
        for (usize r = 0; r < rangeCount; ++r) {
            // Every length around one and two vectors of every width, the 64 to 256 points of a
            // cluster, and a few empty ranges.
            const u32 kind = rng.nextBounded(8);
            u32 length = rng.nextBounded(70);
            if (kind == 0) {
                length = 0;
            } else if (kind < 4) {
                length = 64 + rng.nextBounded(193);
            }
            length = length > pointCount ? static_cast<u32>(pointCount) : length;
            firsts[r] = rng.nextBounded(static_cast<u32>(pointCount) - length + 1);
            lengths[r] = length;

            // Written without the library: minima and maxima that skip NaN, zeros as +0, then the
            // farthest point from the middle of the box.
            f32 low[3] = {Constants<f32>::infinity, Constants<f32>::infinity, Constants<f32>::infinity};
            f32 high[3] = {-Constants<f32>::infinity, -Constants<f32>::infinity, -Constants<f32>::infinity};
            for (u32 i = 0; i < length; ++i) {
                const Vec3& p = points[firsts[r] + i];
                const f32 value[3] = {p.x, p.y, p.z};
                for (usize axis = 0; axis < 3; ++axis) {
                    if (!isNaN(value[axis])) {
                        low[axis] = low[axis] > value[axis] ? value[axis] : low[axis];
                        high[axis] = value[axis] > high[axis] ? value[axis] : high[axis];
                    }
                }
            }
            f32 middle[3];
            for (usize axis = 0; axis < 3; ++axis) {
                low[axis] = low[axis] == 0.0f ? 0.0f : low[axis];
                high[axis] = high[axis] == 0.0f ? 0.0f : high[axis];
                middle[axis] = (low[axis] + high[axis]) * 0.5f;
                digest.add(low[axis]);
                digest.add(high[axis]);
            }
            f32 farthest = 0.0f;
            for (u32 i = 0; i < length; ++i) {
                const Vec3& p = points[firsts[r] + i];
                const f32 dx = p.x - middle[0];
                const f32 dy = p.y - middle[1];
                const f32 dz = p.z - middle[2];
                const f32 squared = (dx * dx + dy * dy) + dz * dz;
                farthest = squared > farthest ? squared : farthest;
            }
            digest.add(farthest);
            boxesExpected[r] = Aabb{Vec3{low[0], low[1], low[2]}, Vec3{high[0], high[1], high[2]}};
            radiiExpected[r] = farthest;
            emptyTotal += boxesExpected[r].isEmpty() ? usize{1} : usize{0};
        }
        rangesTotal += rangeCount;

        forEachTier([&](CpuBackend) {
            for (const usize offsetInBlock : kOffsets) {
                Block<f32> x(pointCount, offsetInBlock, false);
                Block<f32> y(pointCount, offsetInBlock + 1, false);
                Block<f32> z(pointCount, offsetInBlock + 2, false);
                for (usize i = 0; i < pointCount; ++i) {
                    x[i] = points[i].x;
                    y[i] = points[i].y;
                    z[i] = points[i].z;
                }
                Block<u32> offsets(rangeCount, offsetInBlock, false);
                Block<u32> counts(rangeCount, offsetInBlock + 1, false);
                for (usize r = 0; r < rangeCount; ++r) {
                    offsets[r] = firsts[r];
                    counts[r] = lengths[r];
                }
                Block<Aabb> boxes(rangeCount, offsetInBlock, true);
                Block<f32> radii(rangeCount, offsetInBlock + 3, true);
                const ConstVec3Soa soa{x.data(), y.data(), z.data()};
                boundsOfPointRanges(soa, offsets.data(), counts.data(), rangeCount, boxes.data(), radii.data());

                usize wrong = 0;
                usize unlikeTheSingleCalls = 0;
                for (usize r = 0; r < rangeCount; ++r) {
                    const bool exact = same(boxes[r].lower, boxesExpected[r].lower) &&
                                       same(boxes[r].upper, boxesExpected[r].upper) &&
                                       sameBits(radii[r], radiiExpected[r]);
                    wrong += exact ? usize{0} : usize{1};
                    // The contract of the header: the two one-cloud functions, range by range.
                    const ConstVec3Soa range{x.data() + firsts[r], y.data() + firsts[r], z.data() + firsts[r]};
                    const Aabb single = boundsOfPoints(range, lengths[r]);
                    const f32 radius = maxDistanceSquared(range, lengths[r], single.center());
                    const bool alike = same(boxes[r].lower, single.lower) && same(boxes[r].upper, single.upper) &&
                                       sameBits(radii[r], radius);
                    unlikeTheSingleCalls += alike ? usize{0} : usize{1};
                }
                CHECK_EQ(wrong, usize{0});
                CHECK_EQ(unlikeTheSingleCalls, usize{0});
                CHECK(boxes.intact() && radii.intact());
            }
        });
    }
    std::printf("       ranges: %llu ranges, %llu of them empty; digest 0x%016llX\n",
                static_cast<unsigned long long>(rangesTotal), static_cast<unsigned long long>(emptyTotal),
                static_cast<unsigned long long>(digest.value()));
    CHECK(emptyTotal * 3 > rangesTotal / 8 && rangesTotal > emptyTotal * 3);
    CHECK_EQ(digest.value(), u64{0x3E1301B383F0D061ull}); // identical on every platform

    forEachTier([&](CpuBackend) {
        // No range: nothing is read, nothing is written.
        boundsOfPointRanges(ConstVec3Soa{}, nullptr, nullptr, 0, nullptr, nullptr);
        // An empty range, a range whose x is NaN everywhere, one point, and the zeros.
        const f32 nan = Constants<f32>::nan;
        const f32 xs[5] = {nan, nan, 4.0f, -0.0f, 0.0f};
        const f32 ys[5] = {2.0f, -6.0f, 1.0f, 0.0f, -0.0f};
        const f32 zs[5] = {1.0f, 3.0f, -2.0f, -0.0f, -0.0f};
        const u32 offsets[4] = {1, 0, 2, 3};
        const u32 counts[4] = {0, 2, 1, 2};
        Aabb boxes[4];
        f32 radii[4] = {-1.0f, -1.0f, -1.0f, -1.0f};
        boundsOfPointRanges(ConstVec3Soa{xs, ys, zs}, offsets, counts, 4, boxes, radii);
        CHECK(boxes[0] == Aabb{});
        CHECK_BITS(radii[0], 0.0f);
        CHECK(boxes[1].lower.x == Constants<f32>::infinity && boxes[1].upper.x == -Constants<f32>::infinity);
        CHECK(boxes[1].lower.y == -6.0f && boxes[1].upper.y == 2.0f && boxes[1].lower.z == 1.0f);
        CHECK_BITS(radii[1], 0.0f); // the centre of an empty box is NaN: no point has a distance
        CHECK((boxes[2] == Aabb{Vec3{4.0f, 1.0f, -2.0f}, Vec3{4.0f, 1.0f, -2.0f}}));
        CHECK_BITS(radii[2], 0.0f);
        CHECK_BITS(boxes[3].lower.x, 0.0f);
        CHECK_BITS(boxes[3].upper.y, 0.0f);
        CHECK_BITS(boxes[3].lower.z, 0.0f);
        CHECK_BITS(boxes[3].upper.z, 0.0f);
    });
}

// ---------------------------------------------------------------------------------------------------
// Translation of separate arrays
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(TranslationMatchesTheAddition) {
    cysokl::Pcg32 rng(0x7A45ull);
    Digest digest;
    for (const usize count : testLengths()) {
        const Vec3 offset = rng.nextBounded(4) == 0 ? randomVec3(rng) : randomPoint(rng, 70000.0);
        std::vector<Vec3> points(count);
        std::vector<Vec3> expected(count);
        for (usize i = 0; i < count; ++i) {
            points[i] = randomVec3(rng);
            expected[i] = points[i] + offset;
            digest.add(expected[i].x);
            digest.add(expected[i].y);
            digest.add(expected[i].z);
        }
        forEachTier([&](CpuBackend) {
            for (const usize offsetInBlock : kOffsets) {
                for (const bool inPlace : {false, true}) {
                    Block<f32> x(count, offsetInBlock, true);
                    Block<f32> y(count, offsetInBlock + 1, true);
                    Block<f32> z(count, offsetInBlock + 2, true);
                    Block<f32> ox(count, offsetInBlock + 3, true);
                    Block<f32> oy(count, offsetInBlock, true);
                    Block<f32> oz(count, offsetInBlock + 1, true);
                    for (usize i = 0; i < count; ++i) {
                        x[i] = points[i].x;
                        y[i] = points[i].y;
                        z[i] = points[i].z;
                    }
                    const ConstVec3Soa in{x.data(), y.data(), z.data()};
                    const Vec3Soa out = inPlace ? Vec3Soa{x.data(), y.data(), z.data()}
                                                : Vec3Soa{ox.data(), oy.data(), oz.data()};
                    translatePoints(in, offset, out, count);
                    usize wrong = 0;
                    for (usize i = 0; i < count; ++i) {
                        wrong += same(Vec3{out.x[i], out.y[i], out.z[i]}, expected[i]) ? usize{0} : usize{1};
                    }
                    CHECK_EQ(wrong, usize{0});
                    CHECK(x.intact() && y.intact() && z.intact() && ox.intact() && oy.intact() && oz.intact());
                }
            }
        });
    }
    std::printf("       translation: digest 0x%016llX\n", static_cast<unsigned long long>(digest.value()));
    CHECK_EQ(digest.value(), u64{0x2E732A3616A2618Cull}); // identical on every platform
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
