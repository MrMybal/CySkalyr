// CySkalyr - Measurements.cpp
// Performance measurements (not a pass/fail test): the batch kernels on every instruction-set
// tier this machine can run against a plain loop over the one-element functions, the elementary
// functions against the C library, and the inline SIMD types. Build with
// CYSKALYR_BUILD_MEASUREMENTS=ON in an optimised configuration (Release / RelWithDebInfo).
//
//   cyskalyr_measurements            # full run
//   cyskalyr_measurements --quick    # shorter iterations (smoke run)
//
// Numbers depend on the machine, the compiler and the array size: read them as ratios. The
// results themselves do not depend on the tier (see tests/KernelParityRegression.cpp).
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "cyskalyr/CySkalyr.h"

#include "cysokl/platform/Cpu.h"
#include "cysokl/types/Random.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace cyskalyr::measurements {

using Clock = std::chrono::steady_clock;
using cysokl::CpuBackend;

bool gQuick = false;

/// Prevents the optimiser from discarding a computed value.
template <typename T> CY_NOINLINE void sink(const T& value) {
    static volatile unsigned char bucket;
    unsigned char bytes[sizeof(T)];
    std::memcpy(bytes, &value, sizeof(T));
    bucket = static_cast<unsigned char>(bucket ^ bytes[0]);
}

double secondsSince(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

/// Runs `fn` (which performs `opsPerCall` operations) for at least `minSeconds`; returns ns/op.
template <typename F> double nsPerOp(F&& fn, double opsPerCall, double minSeconds = 0.2) {
    if (gQuick) {
        minSeconds = 0.01;
    }
    fn(); // warm-up
    usize batch = 1;
    for (;;) { // calibrate: one batch must last >= 1 ms
        const auto t0 = Clock::now();
        for (usize i = 0; i < batch; ++i) {
            fn();
        }
        if (secondsSince(t0) >= 1e-3 || batch >= (usize{1} << 30)) {
            break;
        }
        batch *= 2;
    }
    // Best of three: the least disturbed run.
    double best = 1.0e300;
    for (int attempt = 0; attempt < 3; ++attempt) {
        usize calls = 0;
        const auto start = Clock::now();
        double elapsed = 0.0;
        do {
            for (usize i = 0; i < batch; ++i) {
                fn();
            }
            calls += batch;
            elapsed = secondsSince(start);
        } while (elapsed < minSeconds / 3.0);
        best = std::fmin(best, elapsed * 1e9 / (static_cast<double>(calls) * opsPerCall));
    }
    return best;
}

void header(const char* title) {
    std::printf("\n== %s\n", title);
}

constexpr CpuBackend kTiers[] = {CpuBackend::Scalar, CpuBackend::Sse2,   CpuBackend::Sse42,
                                 CpuBackend::Avx2,   CpuBackend::Avx512, CpuBackend::Neon};

/// Prints one line: the plain loop, then every tier with its speed-up over that loop.
template <typename Loop, typename Kernel> void compare(const char* name, usize count, Loop&& loop, Kernel&& kernel) {
    const double n = static_cast<double>(count);
    const double loopNs = nsPerOp(loop, n);
    std::printf("  %-34s loop %6.2f ns |", name, loopNs);
    for (const CpuBackend tier : kTiers) {
        if (!hasKernelBackend(tier)) {
            continue;
        }
        cysokl::setMaxCpuBackend(tier);
        (void)selectKernels();
        const double ns = nsPerOp(kernel, n);
        std::printf(" %s %5.2f (x%.1f)", cysokl::toString(tier), ns, loopNs / ns);
    }
    cysokl::resetMaxCpuBackend();
    (void)selectKernels();
    std::printf("\n");
}

f32 randomCoordinate(cysokl::Pcg32& rng) {
    return rng.rangeFloat(-5000.0f, 5000.0f);
}

void measureKernels() {
    // 4096 elements: the arrays stay in the L1 / L2 caches, the figures are those of the code.
    constexpr usize kCount = 4096;
    cysokl::Pcg32 rng(2026);
    std::printf("  ns per element, %zu elements per call; (xN) = speed-up over the plain loop\n", kCount);

    const Mat3x4 matrix =
        Mat3x4::fromTRS(Vec3{100.0f, 200.0f, 300.0f}, Quat::fromAxisAngle(normalize(Vec3{1.0f, 2.0f, 3.0f}), 0.7f),
                        Vec3{1.5f, 2.0f, 0.5f});
    const Mat4 projection = perspectiveReversedZ(radians(70.0f), 16.0f / 9.0f, 10.0f, ClipSpaceY::Up) *
                            viewMatrix(Vec3{10.0f, 20.0f, 30.0f}, Quat::fromAxisAngle(Vec3::up(), 0.3f));
    std::vector<Vec3> in(kCount);
    std::vector<Vec3> out(kCount);
    std::vector<Vec4> clip(kCount);
    std::vector<f32> x(kCount);
    std::vector<f32> y(kCount);
    std::vector<f32> z(kCount);
    std::vector<f32> ox(kCount);
    std::vector<f32> oy(kCount);
    std::vector<f32> oz(kCount);
    for (usize i = 0; i < kCount; ++i) {
        in[i] = Vec3{randomCoordinate(rng), randomCoordinate(rng), randomCoordinate(rng)};
        x[i] = in[i].x;
        y[i] = in[i].y;
        z[i] = in[i].z;
    }
    header("Batch kernels: points");
    compare(
        "transformPoints (Mat3x4, AoS)", kCount,
        [&] {
            for (usize i = 0; i < kCount; ++i) {
                out[i] = transformPoint(matrix, in[i]);
            }
            sink(out[kCount / 2]);
        },
        [&] {
            transformPoints(matrix, in.data(), out.data(), kCount);
            sink(out[kCount / 2]);
        });
    compare(
        "transformPoints (Mat3x4, SoA)", kCount,
        [&] {
            for (usize i = 0; i < kCount; ++i) {
                const Vec3 p = transformPoint(matrix, Vec3{x[i], y[i], z[i]});
                ox[i] = p.x;
                oy[i] = p.y;
                oz[i] = p.z;
            }
            sink(ox[kCount / 2]);
        },
        [&] {
            transformPoints(matrix, ConstVec3Soa{x.data(), y.data(), z.data()},
                            Vec3Soa{ox.data(), oy.data(), oz.data()}, kCount);
            sink(ox[kCount / 2]);
        });
    compare(
        "transformVectors (Mat3x4, AoS)", kCount,
        [&] {
            for (usize i = 0; i < kCount; ++i) {
                out[i] = transformVector(matrix, in[i]);
            }
            sink(out[kCount / 2]);
        },
        [&] {
            transformVectors(matrix, in.data(), out.data(), kCount);
            sink(out[kCount / 2]);
        });
    compare(
        "transformPointsToClip (Mat4)", kCount,
        [&] {
            for (usize i = 0; i < kCount; ++i) {
                clip[i] = projection * Vec4(in[i], 1.0f);
            }
            sink(clip[kCount / 2]);
        },
        [&] {
            transformPointsToClip(projection, in.data(), clip.data(), kCount);
            sink(clip[kCount / 2]);
        });

    header("Batch kernels: matrices");
    constexpr usize kMatrices = 1024;
    std::vector<Mat4> a4(kMatrices);
    std::vector<Mat4> o4(kMatrices);
    std::vector<Mat3x4> a3(kMatrices);
    std::vector<Mat3x4> o3(kMatrices);
    for (usize i = 0; i < kMatrices; ++i) {
        a3[i] = Mat3x4::fromTRS(Vec3{randomCoordinate(rng), randomCoordinate(rng), randomCoordinate(rng)},
                                Quat::fromAxisAngle(Vec3::up(), rng.rangeFloat(-3.0f, 3.0f)), Vec3{1.0f, 2.0f, 3.0f});
        a4[i] = a3[i].toMat4();
    }
    compare(
        "multiply (Mat4 * Mat4[])", kMatrices,
        [&] {
            for (usize i = 0; i < kMatrices; ++i) {
                o4[i] = projection * a4[i];
            }
            sink(o4[kMatrices / 2]);
        },
        [&] {
            multiply(projection, a4.data(), o4.data(), kMatrices);
            sink(o4[kMatrices / 2]);
        });
    compare(
        "multiply (Mat3x4 * Mat3x4[])", kMatrices,
        [&] {
            for (usize i = 0; i < kMatrices; ++i) {
                o3[i] = matrix * a3[i];
            }
            sink(o3[kMatrices / 2]);
        },
        [&] {
            multiply(matrix, a3.data(), o3.data(), kMatrices);
            sink(o3[kMatrices / 2]);
        });

    header("Batch kernels: large world coordinates");
    std::vector<DVec3> world(kCount);
    const DVec3 origin{4.0e12, -2.0e12, 1.0e9};
    for (usize i = 0; i < kCount; ++i) {
        world[i] = origin + DVec3(in[i]);
    }
    compare(
        "worldToCameraRelative (AoS)", kCount,
        [&] {
            for (usize i = 0; i < kCount; ++i) {
                out[i] = toCameraRelative(world[i], origin);
            }
            sink(out[kCount / 2]);
        },
        [&] {
            worldToCameraRelative(world.data(), origin, out.data(), kCount);
            sink(out[kCount / 2]);
        });

    header("Batch kernels: frustum culling");
    const Frustum frustum = Frustum::fromViewProjection(projection);
    std::vector<f32> ex(kCount);
    std::vector<f32> ey(kCount);
    std::vector<f32> ez(kCount);
    std::vector<f32> radius(kCount);
    for (usize i = 0; i < kCount; ++i) {
        ex[i] = rng.rangeFloat(10.0f, 400.0f);
        ey[i] = rng.rangeFloat(10.0f, 400.0f);
        ez[i] = rng.rangeFloat(10.0f, 400.0f);
        radius[i] = rng.rangeFloat(10.0f, 400.0f);
    }
    std::vector<u64> bits(visibilityWordCount(kCount));
    std::vector<u8> flags(kCount);
    usize visible = 0;
    compare(
        "cullAabbs", kCount,
        [&] {
            for (usize i = 0; i < kCount; ++i) {
                flags[i] = overlapsBox(frustum, Vec3{x[i], y[i], z[i]}, Vec3{ex[i], ey[i], ez[i]}) ? u8{1} : u8{0};
            }
            sink(flags[kCount / 2]);
        },
        [&] {
            visible = cullAabbs(frustum, ConstAabbSoa{x.data(), y.data(), z.data(), ex.data(), ey.data(), ez.data()},
                                bits.data(), kCount);
            sink(visible);
        });
    std::printf("  (%zu of %zu boxes visible)\n", visible, kCount);
    compare(
        "cullSpheres", kCount,
        [&] {
            for (usize i = 0; i < kCount; ++i) {
                flags[i] = overlaps(frustum, Sphere(Vec3{x[i], y[i], z[i]}, radius[i])) ? u8{1} : u8{0};
            }
            sink(flags[kCount / 2]);
        },
        [&] {
            visible =
                cullSpheres(frustum, ConstSphereSoa{x.data(), y.data(), z.data(), radius.data()}, bits.data(), kCount);
            sink(visible);
        });
}

/// One line: a CySkalyr function against the C library's, on the same inputs.
template <typename T, typename Ours, typename Theirs>
void compareFunction(const char* name, const std::vector<T>& inputs, Ours&& ours, Theirs&& theirs) {
    const double n = static_cast<double>(inputs.size());
    const double oursNs = nsPerOp(
        [&] {
            T sum = T(0);
            for (const T value : inputs) {
                sum += ours(value);
            }
            sink(sum);
        },
        n);
    const double theirsNs = nsPerOp(
        [&] {
            T sum = T(0);
            for (const T value : inputs) {
                sum += theirs(value);
            }
            sink(sum);
        },
        n);
    std::printf("  %-12s exact %7.2f ns | fast %7.2f ns | ratio %.2f\n", name, oursNs, theirsNs,
                oursNs / theirsNs);
}

void measureElementaryFunctions() {
    header("Elementary functions: exact (cyskalyr::) against fast (cyskalyr::fast::, the C library)");
    cysokl::Pcg32 rng(7);
    std::vector<f32> angles(1024);
    std::vector<f32> unit(1024);
    std::vector<f32> positive(1024);
    std::vector<f64> angles64(1024);
    std::vector<f64> unit64(1024);
    std::vector<f64> positive64(1024);
    for (usize i = 0; i < 1024; ++i) {
        angles[i] = rng.rangeFloat(-20.0f, 20.0f);
        unit[i] = rng.rangeFloat(-1.0f, 1.0f);
        positive[i] = rng.rangeFloat(0.01f, 100.0f);
        angles64[i] = static_cast<f64>(angles[i]);
        unit64[i] = static_cast<f64>(unit[i]);
        positive64[i] = static_cast<f64>(positive[i]);
    }
    std::printf("  f32\n");
    compareFunction("sin", angles, [](f32 v) { return cyskalyr::sin(v); }, [](f32 v) { return cyskalyr::fast::sin(v); });
    compareFunction("cos", angles, [](f32 v) { return cyskalyr::cos(v); }, [](f32 v) { return cyskalyr::fast::cos(v); });
    compareFunction("tan", angles, [](f32 v) { return cyskalyr::tan(v); }, [](f32 v) { return cyskalyr::fast::tan(v); });
    compareFunction("asin", unit, [](f32 v) { return cyskalyr::asin(v); }, [](f32 v) { return cyskalyr::fast::asin(v); });
    compareFunction("atan", angles, [](f32 v) { return cyskalyr::atan(v); }, [](f32 v) { return cyskalyr::fast::atan(v); });
    compareFunction("cbrt", angles, [](f32 v) { return cyskalyr::cbrt(v); }, [](f32 v) { return cyskalyr::fast::cbrt(v); });
    compareFunction("cbrt (f64)", angles64, [](f64 v) { return cyskalyr::cbrt(v); },
                    [](f64 v) { return cyskalyr::fast::cbrt(v); });
    compareFunction("exp2", angles, [](f32 v) { return cyskalyr::exp2(v); }, [](f32 v) { return cyskalyr::fast::exp2(v); });
    compareFunction("log2", positive, [](f32 v) { return cyskalyr::log2(v); }, [](f32 v) { return cyskalyr::fast::log2(v); });
    compareFunction("log10", positive, [](f32 v) { return cyskalyr::log10(v); }, [](f32 v) { return cyskalyr::fast::log10(v); });
    compareFunction("log1p", positive, [](f32 v) { return cyskalyr::log1p(v); }, [](f32 v) { return cyskalyr::fast::log1p(v); });
    compareFunction("tanh", angles, [](f32 v) { return cyskalyr::tanh(v); }, [](f32 v) { return cyskalyr::fast::tanh(v); });
    compareFunction("exp2 (f64)", angles64, [](f64 v) { return cyskalyr::exp2(v); },
                    [](f64 v) { return cyskalyr::fast::exp2(v); });
    compareFunction("log2 (f64)", positive64, [](f64 v) { return cyskalyr::log2(v); },
                    [](f64 v) { return cyskalyr::fast::log2(v); });
    compareFunction("tanh (f64)", angles64, [](f64 v) { return cyskalyr::tanh(v); },
                    [](f64 v) { return cyskalyr::fast::tanh(v); });
    compareFunction(
        "atan2", angles, [](f32 v) { return cyskalyr::atan2(v, 1.5f); }, [](f32 v) { return cyskalyr::fast::atan2(v, 1.5f); });
    compareFunction("exp", unit, [](f32 v) { return cyskalyr::exp(v); }, [](f32 v) { return cyskalyr::fast::exp(v); });
    compareFunction("log", positive, [](f32 v) { return cyskalyr::log(v); }, [](f32 v) { return cyskalyr::fast::log(v); });
    compareFunction(
        "pow", positive, [](f32 v) { return cyskalyr::pow(v, 2.4f); }, [](f32 v) { return cyskalyr::fast::pow(v, 2.4f); });
    compareFunction("sqrt", positive, [](f32 v) { return cyskalyr::sqrt(v); }, [](f32 v) { return std::sqrt(v); });
    std::printf("  f64\n");
    compareFunction("sin", angles64, [](f64 v) { return cyskalyr::sin(v); }, [](f64 v) { return cyskalyr::fast::sin(v); });
    compareFunction("cos", angles64, [](f64 v) { return cyskalyr::cos(v); }, [](f64 v) { return cyskalyr::fast::cos(v); });
    compareFunction("tan", angles64, [](f64 v) { return cyskalyr::tan(v); }, [](f64 v) { return cyskalyr::fast::tan(v); });
    compareFunction("asin", unit64, [](f64 v) { return cyskalyr::asin(v); }, [](f64 v) { return cyskalyr::fast::asin(v); });
    compareFunction("atan", angles64, [](f64 v) { return cyskalyr::atan(v); }, [](f64 v) { return cyskalyr::fast::atan(v); });
    compareFunction("exp", unit64, [](f64 v) { return cyskalyr::exp(v); }, [](f64 v) { return cyskalyr::fast::exp(v); });
    compareFunction("log", positive64, [](f64 v) { return cyskalyr::log(v); }, [](f64 v) { return cyskalyr::fast::log(v); });
    compareFunction(
        "pow", positive64, [](f64 v) { return cyskalyr::pow(v, 2.4); }, [](f64 v) { return cyskalyr::fast::pow(v, 2.4); });
}

/// The array functions (batch/ArrayMath.h) against the loop over the scalar function they reproduce.
void measureArrayFunctions() {
    header("Elementary functions over arrays (batch/ArrayMath.h): same bits as the scalar loop");
    constexpr usize kCount = 4096;
    cysokl::Pcg32 rng(17);
    std::vector<f32> angles(kCount), small(kCount), positive(kCount), out(kCount), out2(kCount);
    for (usize i = 0; i < kCount; ++i) {
        angles[i] = rng.rangeFloat(-20.0f, 20.0f);
        small[i] = rng.rangeFloat(-10.0f, 10.0f);
        positive[i] = rng.rangeFloat(0.01f, 100.0f);
    }
    std::printf("  ns per element, %zu elements per call; (xN) = speed-up over the loop of the scalar function\n",
                kCount);
    const auto unary = [&](const char* name, const std::vector<f32>& in, auto scalar, auto array) {
        compare(
            name, kCount,
            [&] {
                for (usize i = 0; i < kCount; ++i) {
                    out[i] = scalar(in[i]);
                }
                sink(out[kCount - 1]);
            },
            [&] {
                array(in.data(), out.data(), kCount);
                sink(out[kCount - 1]);
            });
    };
    unary("sin", angles, [](f32 v) { return cyskalyr::sin(v); },
          [](const f32* i, f32* o, usize n) { cyskalyr::sin(i, o, n); });
    unary("cos", angles, [](f32 v) { return cyskalyr::cos(v); },
          [](const f32* i, f32* o, usize n) { cyskalyr::cos(i, o, n); });
    compare(
        "sinCos", kCount,
        [&] {
            for (usize i = 0; i < kCount; ++i) {
                const SinCos<f32> sc = cyskalyr::sinCos(angles[i]);
                out[i] = sc.sin;
                out2[i] = sc.cos;
            }
            sink(out[kCount - 1] + out2[kCount - 1]);
        },
        [&] {
            cyskalyr::sinCos(angles.data(), out.data(), out2.data(), kCount);
            sink(out[kCount - 1] + out2[kCount - 1]);
        });
    unary("exp", small, [](f32 v) { return cyskalyr::exp(v); },
          [](const f32* i, f32* o, usize n) { cyskalyr::exp(i, o, n); });
    unary("exp2", small, [](f32 v) { return cyskalyr::exp2(v); },
          [](const f32* i, f32* o, usize n) { cyskalyr::exp2(i, o, n); });
    unary("log", positive, [](f32 v) { return cyskalyr::log(v); },
          [](const f32* i, f32* o, usize n) { cyskalyr::log(i, o, n); });
    unary("log2", positive, [](f32 v) { return cyskalyr::log2(v); },
          [](const f32* i, f32* o, usize n) { cyskalyr::log2(i, o, n); });

    header("Fast elementary functions over arrays (cyskalyr::fast::, a few ulps)");
    std::printf("  ns per element; loop = the scalar cyskalyr::fast function (the C library), and the fused\n"
                "  multiply-add on the tiers that have one\n");
    unary("fast::sin", angles, [](f32 v) { return fast::sin(v); },
          [](const f32* i, f32* o, usize n) { fast::sin(i, o, n); });
    unary("fast::cos", angles, [](f32 v) { return fast::cos(v); },
          [](const f32* i, f32* o, usize n) { fast::cos(i, o, n); });
    compare(
        "fast::sinCos", kCount,
        [&] {
            for (usize i = 0; i < kCount; ++i) {
                const SinCos<f32> sc = fast::sinCos(angles[i]);
                out[i] = sc.sin;
                out2[i] = sc.cos;
            }
            sink(out[kCount - 1] + out2[kCount - 1]);
        },
        [&] {
            fast::sinCos(angles.data(), out.data(), out2.data(), kCount);
            sink(out[kCount - 1] + out2[kCount - 1]);
        });
    unary("fast::exp", small, [](f32 v) { return fast::exp(v); },
          [](const f32* i, f32* o, usize n) { fast::exp(i, o, n); });
    unary("fast::exp2", small, [](f32 v) { return fast::exp2(v); },
          [](const f32* i, f32* o, usize n) { fast::exp2(i, o, n); });
    unary("fast::log", positive, [](f32 v) { return fast::log(v); },
          [](const f32* i, f32* o, usize n) { fast::log(i, o, n); });
    unary("fast::log2", positive, [](f32 v) { return fast::log2(v); },
          [](const f32* i, f32* o, usize n) { fast::log2(i, o, n); });
}

void measureInlineTypes() {
    header("Inline types (128-bit SIMD where available)");
    std::printf("  inline backend: %s\n", simd::toString(simd::kInlineBackend));
    cysokl::Pcg32 rng(11);
    constexpr usize kCount = 1024;
    std::vector<Mat4> matrices(kCount);
    std::vector<Quat> rotations(kCount);
    std::vector<Transform> transforms(kCount);
    std::vector<Vec3> points(kCount);
    for (usize i = 0; i < kCount; ++i) {
        rotations[i] = randomRotation(rng);
        points[i] = Vec3{randomCoordinate(rng), randomCoordinate(rng), randomCoordinate(rng)};
        transforms[i] = Transform{points[i], rotations[i], Vec3{1.0f, 2.0f, 3.0f}};
        matrices[i] = Mat4::fromTRS(points[i], rotations[i], Vec3{1.0f, 2.0f, 3.0f});
    }
    const double n = static_cast<double>(kCount);
    std::printf("  Mat4 * Mat4                 %7.2f ns\n", nsPerOp(
                                                                [&] {
                                                                    Mat4 total = Mat4::identity();
                                                                    for (usize i = 0; i + 1 < kCount; ++i) {
                                                                        total = matrices[i] * matrices[i + 1];
                                                                        sink(total);
                                                                    }
                                                                },
                                                                n - 1.0));
    std::printf("  inverse(Mat4)               %7.2f ns\n", nsPerOp(
                                                                [&] {
                                                                    for (usize i = 0; i < kCount; ++i) {
                                                                        sink(inverse(matrices[i]));
                                                                    }
                                                                },
                                                                n));
    std::printf("  Quat * Quat                 %7.2f ns\n", nsPerOp(
                                                                [&] {
                                                                    for (usize i = 0; i + 1 < kCount; ++i) {
                                                                        sink(rotations[i] * rotations[i + 1]);
                                                                    }
                                                                },
                                                                n - 1.0));
    std::printf("  rotate(Quat, Vec3)          %7.2f ns\n", nsPerOp(
                                                                [&] {
                                                                    for (usize i = 0; i < kCount; ++i) {
                                                                        sink(rotate(rotations[i], points[i]));
                                                                    }
                                                                },
                                                                n));
    std::printf("  slerp(Quat, Quat)           %7.2f ns\n",
                nsPerOp(
                    [&] {
                        for (usize i = 0; i + 1 < kCount; ++i) {
                            sink(slerp(rotations[i], rotations[i + 1], 0.3f));
                        }
                    },
                    n - 1.0));
    std::printf("  Transform * Transform       %7.2f ns\n", nsPerOp(
                                                                [&] {
                                                                    for (usize i = 0; i + 1 < kCount; ++i) {
                                                                        sink(transforms[i] * transforms[i + 1]);
                                                                    }
                                                                },
                                                                n - 1.0));
    std::printf("  Transform -> Mat3x4         %7.2f ns\n", nsPerOp(
                                                                [&] {
                                                                    for (usize i = 0; i < kCount; ++i) {
                                                                        sink(transforms[i].toMat3x4());
                                                                    }
                                                                },
                                                                n));
    // The centre of a small shape, as a collision routine sums it: a short loop on an accumulator.
    volatile usize cornerCountSource = 3;
    const usize cornerCount = cornerCountSource;
    const double triangles = static_cast<double>(kCount / 3);
    const double compound = nsPerOp(
        [&] {
            for (usize i = 0; i + 3 <= kCount; i += 3) {
                Vec3 c = Vec3::zero();
                for (usize k = 0; k < cornerCount; ++k) {
                    c += points[i + k];
                }
                sink(c * (1.0f / 3.0f));
            }
        },
        triangles);
    const double byComponents = nsPerOp(
        [&] {
            for (usize i = 0; i + 3 <= kCount; i += 3) {
                f32 x = 0.0f;
                f32 y = 0.0f;
                f32 z = 0.0f;
                for (usize k = 0; k < cornerCount; ++k) {
                    x += points[i + k].x;
                    y += points[i + k].y;
                    z += points[i + k].z;
                }
                sink(Vec3{x, y, z} * (1.0f / 3.0f));
            }
        },
        triangles);
    std::printf("  sum of 3 points with +=     %7.2f ns (%.2f ns with three scalars)\n", compound, byComponents);

    header("Random distributions and conversions");
    cysokl::Pcg32 stream(3);
    std::printf("  onUnitSphere                %7.2f ns\n", nsPerOp([&] { sink(onUnitSphere(stream)); }, 1.0));
    std::printf("  randomRotation              %7.2f ns\n", nsPerOp([&] { sink(randomRotation(stream)); }, 1.0));
    std::printf("  normal                      %7.2f ns\n", nsPerOp([&] { sink(normal(stream)); }, 1.0));
    std::printf("  insideUnitSphere            %7.2f ns\n", nsPerOp([&] { sink(insideUnitSphere(stream)); }, 1.0));
    std::printf("  f32 -> Half -> f32          %7.2f ns\n", nsPerOp(
                                                                [&] {
                                                                    for (usize i = 0; i < kCount; ++i) {
                                                                        sink(Half(points[i].x).toFloat());
                                                                    }
                                                                },
                                                                n));
    std::printf("  toSrgb8(toLinear(Color8))   %7.2f ns\n", nsPerOp(
                                                                [&] {
                                                                    for (u32 i = 0; i < 256; ++i) {
                                                                        const u8 v = static_cast<u8>(i);
                                                                        sink(toSrgb8(toLinear(Color8(v, v, v, v))));
                                                                    }
                                                                },
                                                                256.0));
}

/// Best and worst time of a kernel over many placements of its arrays. The worst cases come from
/// the processor, not from the code: a load or store that straddles a cache line while the output
/// array sits 64 KiB (times k) plus a few bytes after the input, which is what consecutive heap
/// blocks produce. The matrix kernels avoid such accesses; the float-array kernels cannot.
void measureLayoutSensitivity() {
    header("Sensitivity to the placement of the arrays (ns per element, best .. worst)");
    constexpr usize kCount = 1024;
    constexpr usize kRegion = 65536;
    std::vector<unsigned char> storage(13 * kRegion);
    const usize base = (reinterpret_cast<usize>(storage.data()) + kRegion - 1) & ~(kRegion - 1);
    const auto region = [&](usize index, usize offset) { return base + index * kRegion + offset; };
    const Mat4 fixed =
        Mat4::fromTRS(Vec3{1.0f, 2.0f, 3.0f}, Quat::fromAxisAngle(Vec3::up(), 0.3f), Vec3{1.0f, 2.0f, 3.0f});
    const Mat3x4 affine(fixed);
    const DVec3 origin{1.0e9, 2.0e9, 3.0e9};
    const usize offsets[] = {0, 4, 16, 32, 36, 48};
    const usize distanceStep = gQuick ? 64 : 16;
    for (const CpuBackend tier : kTiers) {
        if (!hasKernelBackend(tier) || tier == CpuBackend::Scalar) {
            continue;
        }
        cysokl::setMaxCpuBackend(tier);
        (void)selectKernels();
        double best[5] = {1.0e300, 1.0e300, 1.0e300, 1.0e300, 1.0e300};
        double worst[5] = {};
        for (const usize offset : offsets) {
            for (usize distance = 0; distance <= 256; distance += distanceStep) {
                // Matrices keep their 16-byte alignment; float arrays may sit anywhere.
                Mat4* a = reinterpret_cast<Mat4*>(region(0, offset & ~usize{15}));
                Mat4* o = reinterpret_cast<Mat4*>(region(1, (offset & ~usize{15}) + (distance & ~usize{15})));
                f32* x = reinterpret_cast<f32*>(region(2, offset));
                f32* y = reinterpret_cast<f32*>(region(3, offset));
                f32* z = reinterpret_cast<f32*>(region(4, offset));
                f32* ox = reinterpret_cast<f32*>(region(5, offset + distance));
                f32* oy = reinterpret_cast<f32*>(region(6, offset + distance));
                f32* oz = reinterpret_cast<f32*>(region(7, offset + distance));
                Vec3* in = reinterpret_cast<Vec3*>(region(8, offset));
                Vec3* out = reinterpret_cast<Vec3*>(region(9, offset + distance));
                DVec3* world = reinterpret_cast<DVec3*>(region(10, offset & ~usize{7}));
                Vec3* relative = reinterpret_cast<Vec3*>(region(11, offset + distance));
                for (usize i = 0; i < kCount; ++i) {
                    a[i] = fixed;
                    x[i] = static_cast<f32>(i);
                    y[i] = 2.0f;
                    z[i] = 1.0f;
                    in[i] = Vec3{static_cast<f32>(i), 2.0f, 3.0f};
                    world[i] = origin + DVec3{static_cast<f64>(i), 1.0, 2.0};
                }
                const double n = static_cast<double>(kCount);
                const double times[5] = {
                    nsPerOp([&] { multiply(fixed, a, o, kCount); }, n, 0.004),
                    nsPerOp([&] { transformPoints(affine, ConstVec3Soa{x, y, z}, Vec3Soa{ox, oy, oz}, kCount); }, n,
                            0.004),
                    nsPerOp([&] { transformPoints(affine, in, out, kCount); }, n, 0.004),
                    nsPerOp([&] { transformPointsToClip(fixed, in, reinterpret_cast<Vec4*>(o), kCount); }, n, 0.004),
                    nsPerOp([&] { worldToCameraRelative(world, origin, relative, kCount); }, n, 0.004),
                };
                for (int k = 0; k < 5; ++k) {
                    best[k] = std::fmin(best[k], times[k]);
                    worst[k] = std::fmax(worst[k], times[k]);
                }
            }
        }
        std::printf("  %-6s Mat4 product %5.2f .. %5.2f | points SoA %4.2f .. %4.2f | points AoS %4.2f .. %4.2f | "
                    "to clip %4.2f .. %4.2f | camera-relative %4.2f .. %4.2f\n",
                    cysokl::toString(tier), best[0], worst[0], best[1], worst[1], best[2], worst[2], best[3], worst[3],
                    best[4], worst[4]);
    }
    cysokl::resetMaxCpuBackend();
    (void)selectKernels();
}

/// The same kernels with KernelArithmetic::Exact and KernelArithmetic::Fused, on every tier that
/// has a fused multiply-add.
void measureFusedArithmetic() {
    header("Fused arithmetic (KernelArithmetic::Fused) against exact");
    std::printf("  ns per element; (xN) = speed-up of the fused kernel over the exact one\n");
    constexpr usize kCount = 4096;
    constexpr usize kMatrices = 1024;
    cysokl::Pcg32 rng(2027);
    const Mat3x4 matrix =
        Mat3x4::fromTRS(Vec3{100.0f, 200.0f, 300.0f}, Quat::fromAxisAngle(normalize(Vec3{1.0f, 2.0f, 3.0f}), 0.7f),
                        Vec3{1.5f, 2.0f, 0.5f});
    const Mat4 projection = perspectiveReversedZ(radians(70.0f), 16.0f / 9.0f, 10.0f, ClipSpaceY::Up) *
                            viewMatrix(Vec3{10.0f, 20.0f, 30.0f}, Quat::fromAxisAngle(Vec3::up(), 0.3f));
    const Frustum frustum = Frustum::fromViewProjection(projection);
    std::vector<Vec3> in(kCount);
    std::vector<Vec3> out(kCount);
    std::vector<Vec4> clip(kCount);
    std::vector<f32> x(kCount), y(kCount), z(kCount), ox(kCount), oy(kCount), oz(kCount);
    std::vector<f32> ex(kCount), ey(kCount), ez(kCount), radius(kCount);
    for (usize i = 0; i < kCount; ++i) {
        in[i] = Vec3{randomCoordinate(rng), randomCoordinate(rng), randomCoordinate(rng)};
        x[i] = in[i].x;
        y[i] = in[i].y;
        z[i] = in[i].z;
        ex[i] = rng.rangeFloat(10.0f, 400.0f);
        ey[i] = rng.rangeFloat(10.0f, 400.0f);
        ez[i] = rng.rangeFloat(10.0f, 400.0f);
        radius[i] = rng.rangeFloat(10.0f, 400.0f);
    }
    std::vector<Mat4> a4(kMatrices), o4(kMatrices);
    std::vector<Mat3x4> a3(kMatrices), o3(kMatrices);
    for (usize i = 0; i < kMatrices; ++i) {
        a3[i] = Mat3x4::fromTRS(Vec3{randomCoordinate(rng), randomCoordinate(rng), randomCoordinate(rng)},
                                Quat::fromAxisAngle(Vec3::up(), rng.rangeFloat(-3.0f, 3.0f)), Vec3{1.0f, 2.0f, 3.0f});
        a4[i] = a3[i].toMat4();
    }
    std::vector<u64> bits(visibilityWordCount(kCount));

    const auto both = [](const char* name, usize count, const auto& kernel) {
        const double n = static_cast<double>(count);
        const double exact = nsPerOp([&] { kernel(KernelArithmetic::Exact); }, n);
        const double fused = nsPerOp([&] { kernel(KernelArithmetic::Fused); }, n);
        std::printf("    %-30s exact %5.2f | fused %5.2f (x%.2f)\n", name, exact, fused, exact / fused);
    };
    int tiers = 0;
    for (const CpuBackend tier : kTiers) {
        if (!hasKernelBackend(tier)) {
            continue;
        }
        cysokl::setMaxCpuBackend(tier);
        (void)selectKernels();
        if (!fusedKernelsAvailable()) {
            continue;
        }
        ++tiers;
        std::printf("  %s\n", cysokl::toString(tier));
        both("transformPoints (Mat3x4, AoS)", kCount, [&](KernelArithmetic mode) {
            transformPoints(matrix, in.data(), out.data(), kCount, mode);
            sink(out[kCount / 2]);
        });
        both("transformPoints (Mat3x4, SoA)", kCount, [&](KernelArithmetic mode) {
            transformPoints(matrix, ConstVec3Soa{x.data(), y.data(), z.data()}, Vec3Soa{ox.data(), oy.data(), oz.data()},
                            kCount, mode);
            sink(ox[kCount / 2]);
        });
        both("transformPointsToClip (Mat4)", kCount, [&](KernelArithmetic mode) {
            transformPointsToClip(projection, in.data(), clip.data(), kCount, mode);
            sink(clip[kCount / 2]);
        });
        both("multiply (Mat4 * Mat4[])", kMatrices, [&](KernelArithmetic mode) {
            multiply(projection, a4.data(), o4.data(), kMatrices, mode);
            sink(o4[kMatrices / 2]);
        });
        both("multiply (Mat3x4 * Mat3x4[])", kMatrices, [&](KernelArithmetic mode) {
            multiply(matrix, a3.data(), o3.data(), kMatrices, mode);
            sink(o3[kMatrices / 2]);
        });
        both("cullAabbs", kCount, [&](KernelArithmetic mode) {
            sink(cullAabbs(frustum, ConstAabbSoa{x.data(), y.data(), z.data(), ex.data(), ey.data(), ez.data()},
                           bits.data(), kCount, mode));
        });
        both("cullSpheres", kCount, [&](KernelArithmetic mode) {
            sink(cullSpheres(frustum, ConstSphereSoa{x.data(), y.data(), z.data(), radius.data()}, bits.data(), kCount,
                             mode));
        });
    }
    cysokl::resetMaxCpuBackend();
    (void)selectKernels();
    if (tiers == 0) {
        std::printf("  no tier with a fused multiply-add on this machine: Fused runs the exact kernels\n");
    }
}

/// Swept tests, decomposition and picking: one call each, on 1024 random inputs.
void measureEngineTools() {
    header("Engine tools (one call, f32)");
    cysokl::Pcg32 rng(12);
    constexpr usize kCount = 1024;
    std::vector<Sphere> balls(kCount);
    std::vector<Capsule> bodies(kCount);
    std::vector<Aabb> crates(kCount);
    std::vector<Vec3> moves(kCount);
    std::vector<Triangle> triangles(kCount);
    std::vector<Aabb> boxes(kCount);
    std::vector<Mat3x4> matrices(kCount);
    std::vector<Vec2> pixels(kCount);
    for (usize i = 0; i < kCount; ++i) {
        const Vec3 from{rng.rangeFloat(-70.0f, 70.0f), rng.rangeFloat(-70.0f, 70.0f), rng.rangeFloat(-70.0f, 70.0f)};
        const Vec3 target{rng.rangeFloat(-30.0f, 30.0f), rng.rangeFloat(-30.0f, 30.0f), rng.rangeFloat(-30.0f, 30.0f)};
        const Vec3 half{rng.rangeFloat(-10.0f, 10.0f), rng.rangeFloat(-10.0f, 10.0f), rng.rangeFloat(-10.0f, 10.0f)};
        const Vec3 extents{rng.rangeFloat(1.0f, 15.0f), rng.rangeFloat(1.0f, 15.0f), rng.rangeFloat(1.0f, 15.0f)};
        const Vec3 a{rng.rangeFloat(-25.0f, 25.0f), rng.rangeFloat(-25.0f, 25.0f), rng.rangeFloat(-25.0f, 25.0f)};
        const Vec3 b{rng.rangeFloat(-25.0f, 25.0f), rng.rangeFloat(-25.0f, 25.0f), rng.rangeFloat(-25.0f, 25.0f)};
        const Vec3 c{rng.rangeFloat(-25.0f, 25.0f), rng.rangeFloat(-25.0f, 25.0f), rng.rangeFloat(-25.0f, 25.0f)};
        const f32 size = rng.rangeFloat(1.0f, 6.0f);
        const Quat rotation = randomRotation(rng);
        balls[i] = Sphere{from, size};
        bodies[i] = Capsule{from - half, from + half, size};
        crates[i] = Aabb::fromCenterExtents(from, extents);
        moves[i] = (target - from) * 1.2f;
        triangles[i] = Triangle{target + a, target + b, target + c};
        boxes[i] = Aabb::fromCenterExtents(target, extents);
        matrices[i] = Mat3x4::fromTRS(target, rotation, extents);
        pixels[i] = Vec2{rng.rangeFloat(0.0f, 1920.0f), rng.rangeFloat(0.0f, 1080.0f)};
    }
    const double n = static_cast<double>(kCount);
    const auto each = [&](const char* name, const auto& call) {
        const double ns = nsPerOp(
            [&] {
                for (usize i = 0; i < kCount; ++i) {
                    call(i);
                }
            },
            n);
        std::printf("  %-34s %8.2f ns\n", name, ns);
    };
    each("sweep(Sphere, Triangle)", [&](usize i) { sink(sweep(balls[i], moves[i], triangles[i])); });
    each("sweep(Sphere, Aabb)", [&](usize i) { sink(sweep(balls[i], moves[i], boxes[i])); });
    each("sweep(Capsule, Triangle)", [&](usize i) { sink(sweep(bodies[i], moves[i], triangles[i])); });
    each("sweep(Capsule, Aabb)", [&](usize i) { sink(sweep(bodies[i], moves[i], boxes[i])); });
    each("sweep(Capsule, Capsule)",
         [&](usize i) { sink(sweep(bodies[i], moves[i], Capsule{triangles[i].a, triangles[i].b, 3.0f})); });
    each("sweep(Aabb, Aabb)", [&](usize i) { sink(sweep(crates[i], moves[i], boxes[i])); });
    // Moving away from the obstacle: rejected by the bounding boxes.
    each("sweep(Capsule, Triangle), far", [&](usize i) { sink(sweep(bodies[i], -moves[i], triangles[i])); });
    each("sweep(Capsule, Aabb), far", [&](usize i) { sink(sweep(bodies[i], -moves[i], boxes[i])); });
    each("closestPoints(Segment, Triangle)", [&](usize i) { sink(closestPoints(bodies[i].axis(), triangles[i])); });
    each("closestPoints(Segment, Aabb)", [&](usize i) { sink(closestPoints(bodies[i].axis(), boxes[i])); });
    each("intersect(Ray, Capsule)", [&](usize i) {
        sink(intersect(Ray{balls[i].center, Vec3{1.0f, 0.0f, 0.0f}}, Capsule{triangles[i].a, triangles[i].b, 3.0f}));
    });
    each("decompose(Mat3x4)", [&](usize i) { sink(decompose(matrices[i])); });
    each("transformed(Mat3x4, Aabb)", [&](usize i) { sink(transformed(matrices[i], boxes[i])); });
    each("transformedBounds(Mat3x4, Aabb)", [&](usize i) { sink(transformedBounds(matrices[i], boxes[i])); });
    const Viewport viewport{0.0f, 0.0f, 1920.0f, 1080.0f};
    const Mat4 inverseViewProjection =
        inverse(perspectiveReversedZ(radians(70.0f), viewport.aspect(), 10.0f, ClipSpaceY::Up) *
                viewMatrix(Vec3::zero(), Quat::fromAxisAngle(Vec3::up(), 0.3f)));
    each("screenRay", [&](usize i) { sink(screenRay(inverseViewProjection, viewport, ClipSpaceY::Up, pixels[i])); });
}

void measurePhysicsTools() {
    // 512 nodes of 8 boxes, laid out one node after the other: 4096 boxes in six arrays.
    constexpr usize kNodes = 512;
    constexpr usize kCount = 8 * kNodes;
    cysokl::Pcg32 rng(31);
    std::vector<f32> lx(kCount);
    std::vector<f32> ly(kCount);
    std::vector<f32> lz(kCount);
    std::vector<f32> ux(kCount);
    std::vector<f32> uy(kCount);
    std::vector<f32> uz(kCount);
    std::vector<Aabb> boxes(kCount);
    for (usize i = 0; i < kCount; ++i) {
        const Vec3 center{rng.rangeFloat(0.0f, 900.0f), rng.rangeFloat(-200.0f, 200.0f), rng.rangeFloat(-200.0f, 200.0f)};
        const Vec3 half{rng.rangeFloat(5.0f, 120.0f), rng.rangeFloat(5.0f, 120.0f), rng.rangeFloat(5.0f, 120.0f)};
        boxes[i] = Aabb{center - half, center + half};
        lx[i] = boxes[i].lower.x;
        ly[i] = boxes[i].lower.y;
        lz[i] = boxes[i].lower.z;
        ux[i] = boxes[i].upper.x;
        uy[i] = boxes[i].upper.y;
        uz[i] = boxes[i].upper.z;
    }
    const Ray ray(Vec3{-50.0f, 10.0f, -20.0f}, normalize(Vec3{0.96f, 0.2f, 0.15f}));
    const RaySlabs slabs = raySlabs(ray);
    const Aabb query{Vec3{300.0f, -60.0f, -60.0f}, Vec3{420.0f, 60.0f, 60.0f}};
    const f32 maxDistance = 700.0f;
    std::vector<f32> entries(kCount);
    std::vector<u64> bits(visibilityWordCount(kCount));
    const ConstBoundsSoa all{lx.data(), ly.data(), lz.data(), ux.data(), uy.data(), uz.data()};
    const auto nodeAt = [&](usize first) {
        return ConstBoundsSoa{lx.data() + first, ly.data() + first, lz.data() + first,
                              ux.data() + first, uy.data() + first, uz.data() + first};
    };

    header("Batch kernels: bounding-volume queries");
    std::printf("  ns per box, %zu boxes; (xN) = speed-up over a loop of one-box tests\n", kCount);
    const auto rayLoop = [&] {
        usize hits = 0;
        for (usize i = 0; i < kCount; ++i) {
            const RayInterval span = intersect(slabs, boxes[i], maxDistance);
            entries[i] = span.entry;
            hits += span.hit ? usize{1} : usize{0};
        }
        sink(hits);
    };
    const auto overlapLoop = [&] {
        usize touching = 0;
        for (usize i = 0; i < kCount; ++i) {
            touching += overlaps(query, boxes[i]) ? usize{1} : usize{0};
        }
        sink(touching);
    };
    compare("intersectAabbs, one call", kCount, rayLoop,
            [&] { sink(intersectAabbs(slabs, maxDistance, all, entries.data(), bits.data(), kCount)); });
    compare("overlapAabbs, one call", kCount, overlapLoop,
            [&] { sink(overlapAabbs(query, all, bits.data(), kCount)); });

    header("Bounding-volume queries, one node per call (inline, same code on every tier)");
    std::printf("  ns per call; the count is a constant in each loop, as in the traversal of a hierarchy\n");
    // Each loop is written out: a test reached through another function would be measured with
    // the cost of that call (ten vector registers to save and restore on Windows).
    const auto perCall = [&](const char* name, usize perNode, const auto& loop) {
        const double ns = nsPerOp(loop, static_cast<double>(kCount / perNode));
        std::printf("  %-34s %8.2f ns\n", name, ns);
    };
    perCall("(the loop alone)", 8, [&] {
        usize total = 0;
        for (usize first = 0; first < kCount; first += 8) {
            const ConstBoundsSoa node = nodeAt(first);
            total += node.lowerX[0] > node.upperZ[0] ? usize{1} : usize{0};
        }
        sink(total);
    });
    perCall("intersectAabbs, 4 boxes", 4, [&] {
        usize total = 0;
        u64 mask = 0;
        for (usize first = 0; first < kCount; first += 4) {
            total += intersectAabbs(slabs, maxDistance, nodeAt(first), entries.data() + first, &mask, 4);
        }
        sink(total);
    });
    perCall("intersectAabbs, 8 boxes", 8, [&] {
        usize total = 0;
        u64 mask = 0;
        for (usize first = 0; first < kCount; first += 8) {
            total += intersectAabbs(slabs, maxDistance, nodeAt(first), entries.data() + first, &mask, 8);
        }
        sink(total);
    });
    perCall("intersectAabbs, 16 boxes", 16, [&] {
        usize total = 0;
        u64 mask = 0;
        for (usize first = 0; first < kCount; first += 16) {
            total += intersectAabbs(slabs, maxDistance, nodeAt(first), entries.data() + first, &mask, 16);
        }
        sink(total);
    });
    perCall("8 x intersect(RaySlabs, Aabb)", 8, [&] {
        usize total = 0;
        for (usize i = 0; i < kCount; ++i) {
            const RayInterval span = intersect(slabs, boxes[i], maxDistance);
            entries[i] = span.entry;
            total += span.hit ? usize{1} : usize{0};
        }
        sink(total);
    });
    perCall("the kernel instead, 8 boxes", 8, [&] {
        usize total = 0;
        u64 mask = 0;
        for (usize first = 0; first < kCount; first += 8) {
            total += detail::intersectAabbsKernel(slabs, maxDistance, nodeAt(first), entries.data() + first, &mask, 8);
        }
        sink(total);
    });
    perCall("overlapAabbs, 4 boxes", 4, [&] {
        usize total = 0;
        u64 mask = 0;
        for (usize first = 0; first < kCount; first += 4) {
            total += overlapAabbs(query, nodeAt(first), &mask, 4);
        }
        sink(total);
    });
    perCall("overlapAabbs, 8 boxes", 8, [&] {
        usize total = 0;
        u64 mask = 0;
        for (usize first = 0; first < kCount; first += 8) {
            total += overlapAabbs(query, nodeAt(first), &mask, 8);
        }
        sink(total);
    });
    perCall("8 x overlaps(Aabb, Aabb)", 8, overlapLoop);

    header("Physics tools (one call, f32)");
    constexpr usize kCalls = 1024;
    std::vector<Quat> rotations(kCalls);
    std::vector<Vec3> axes(kCalls);
    std::vector<Vec3> velocities(kCalls);
    for (usize i = 0; i < kCalls; ++i) {
        rotations[i] = randomRotation(rng);
        axes[i] = onUnitSphere(rng);
        velocities[i] = Vec3{rng.rangeFloat(-20.0f, 20.0f), rng.rangeFloat(-20.0f, 20.0f), rng.rangeFloat(-20.0f, 20.0f)};
    }
    const double n = static_cast<double>(kCalls);
    const auto each = [&](const char* name, const auto& call) {
        const double ns = nsPerOp(
            [&] {
                for (usize i = 0; i < kCalls; ++i) {
                    call(i);
                }
            },
            n);
        std::printf("  %-34s %8.2f ns\n", name, ns);
    };
    each("intersect(Ray, Aabb)", [&](usize i) { sink(intersect(ray, boxes[i])); });
    each("intersect(RaySlabs, Aabb)", [&](usize i) { sink(intersect(slabs, boxes[i], maxDistance)); });
    each("swingTwist", [&](usize i) { sink(swingTwist(rotations[i], axes[i])); });
    each("integrateRotation", [&](usize i) { sink(integrateRotation(rotations[i], velocities[i], 0.016f)); });
    each("orthonormalBasis", [&](usize i) { sink(orthonormalBasis(axes[i])); });
    each("rotationVector", [&](usize i) { sink(rotationVector(rotations[i])); });
    each("fromRotationVector", [&](usize i) { sink(fromRotationVector(velocities[i] * 0.05f)); });
    each("overlaps(Triangle, Aabb)", [&](usize i) {
        const Vec3 c = boxes[i].center();
        sink(overlaps(Triangle{c + velocities[i], c - axes[i] * 60.0f, c + axes[(i + 1) % kCalls] * 90.0f}, boxes[i]));
    });
    each("intersect(Segment, Aabb)", [&](usize i) {
        sink(intersect(Segment{ray.origin, boxes[i].center() + velocities[i]}, boxes[i]));
    });
    each("octEncode + octDecode", [&](usize i) { sink(octDecode(octEncode(axes[i]))); });
    each("packOctSnorm16", [&](usize i) { sink(packOctSnorm16(axes[i])); });
    each("DualQuat transformPoint", [&](usize i) {
        sink(transformPoint(DualQuat::fromRotationTranslation(rotations[i], velocities[i]), axes[i]));
    });
    each("sectorOf", [&](usize i) { sink(sectorOf(DVec3(velocities[i]) * 1.0e6)); });
    each("pcgHash (4 values)", [&](usize i) { sink(pcgHash(static_cast<u32>(i), 7u, 11u, 13u)); });
    each("halton (base 3)", [&](usize i) { sink(halton(static_cast<u32>(i) * 977u, 3u)); });
}

/// floor(value) as an i64 the way 0.6.0 computed it in sectorOf: through the rounded f64.
i64 floorThroughFloat(f64 value) noexcept {
    if (isNaN(value)) {
        return 0;
    }
    const f64 floored = floor(value);
    if (floored >= 0x1.0p63) {
        return std::numeric_limits<i64>::max();
    }
    if (-0x1.0p63 > floored) {
        return std::numeric_limits<i64>::min();
    }
    return static_cast<i64>(floored);
}

void measureIntegerRounding() {
    header("Rounding to an integer: through the rounded float -> in one conversion (ns per value)");
    constexpr usize kCount = 4096;
    cysokl::Pcg32 rng(53);
    std::vector<f64> values(kCount);
    std::vector<f32> narrow(kCount);
    std::vector<DVec3> positions(kCount);
    std::vector<i64> keys(kCount);
    std::vector<i32> smallKeys(kCount);
    std::vector<SectorCoord> sectors(kCount);
    for (usize i = 0; i < kCount; ++i) {
        const f64 px = static_cast<f64>(rng.rangeFloat(-4.0e6f, 4.0e6f));
        const f64 py = static_cast<f64>(rng.rangeFloat(-4.0e6f, 4.0e6f));
        const f64 pz = static_cast<f64>(rng.rangeFloat(-2.0e5f, 2.0e5f));
        positions[i] = DVec3{px, py, pz};
        values[i] = px * 100.0; // a weld key: a position times the inverse of the weld distance
        narrow[i] = rng.rangeFloat(-1.0f, 1.0f) * 32767.0f;
    }
    const double n = static_cast<double>(kCount);
    const auto row = [&](const char* name, const auto& before, const auto& after) {
        const double beforeNs = nsPerOp(before, n);
        const double afterNs = nsPerOp(after, n);
        std::printf("  %-34s %6.2f ns -> %6.2f ns (x%.2f)\n", name, beforeNs, afterNs, beforeNs / afterNs);
    };
    const auto fill = [&](auto& out, const auto& one) {
        return [&out, one] {
            for (usize i = 0; i < kCount; ++i) {
                out[i] = one(i);
            }
            sink(out[kCount - 1]);
        };
    };
    row("round(f64) as an i64",
        fill(keys, [&](usize i) { return static_cast<i64>(round(values[i])); }),
        fill(keys, [&](usize i) { return roundToI64(values[i]); }));
    row("floor(f64) as an i64",
        fill(keys, [&](usize i) { return static_cast<i64>(floor(values[i])); }),
        fill(keys, [&](usize i) { return floorToI64(values[i]); }));
    row("round(f32) as an i32",
        fill(smallKeys, [&](usize i) { return static_cast<i32>(round(narrow[i])); }),
        fill(smallKeys, [&](usize i) { return roundToInt(narrow[i]); }));
    row("sectorOf (three axes)",
        fill(sectors,
             [&](usize i) {
                 const DVec3& p = positions[i];
                 return SectorCoord{floorThroughFloat(p.x / kDefaultSectorSize), floorThroughFloat(p.y / kDefaultSectorSize),
                                    floorThroughFloat(p.z / kDefaultSectorSize)};
             }),
        fill(sectors, [&](usize i) { return sectorOf(positions[i]); }));
}

void measureRigidPoses() {
    header("World poses of rigid bodies: the hand-written form, or the frame prepared at each call -> the library "
           "(ns per body)");
    constexpr usize kCount = 4096;
    cysokl::Pcg32 rng(59);
    std::vector<WorldRigidTransform> bodies(kCount);
    std::vector<Aabb> boxes(kCount);
    std::vector<DVec3> localPoints(kCount);
    std::vector<DAabb> bounds(kCount);
    std::vector<DVec3> points(kCount);
    for (usize i = 0; i < kCount; ++i) {
        const f64 px = static_cast<f64>(rng.rangeFloat(-4.0e9f, 4.0e9f));
        const f64 py = static_cast<f64>(rng.rangeFloat(-4.0e9f, 4.0e9f));
        const f64 pz = static_cast<f64>(rng.rangeFloat(-2.0e5f, 2.0e5f));
        const f32 qx = rng.rangeFloat(-1.0f, 1.0f);
        const f32 qy = rng.rangeFloat(-1.0f, 1.0f);
        const f32 qz = rng.rangeFloat(-1.0f, 1.0f);
        bodies[i] = WorldRigidTransform{DVec3{px, py, pz}, normalizeOr(Quat{qx, qy, qz, 0.75f})};
        const f32 cx = rng.rangeFloat(-50.0f, 50.0f);
        const f32 cy = rng.rangeFloat(-50.0f, 50.0f);
        const f32 cz = rng.rangeFloat(-50.0f, 50.0f);
        const f32 ex = rng.rangeFloat(5.0f, 100.0f);
        const f32 ey = rng.rangeFloat(5.0f, 100.0f);
        const f32 ez = rng.rangeFloat(5.0f, 100.0f);
        boxes[i] = Aabb::fromCenterExtents(Vec3{cx, cy, cz}, Vec3{ex, ey, ez});
        localPoints[i] = DVec3{static_cast<f64>(cx), static_cast<f64>(cy), static_cast<f64>(cz)};
    }
    const double n = static_cast<double>(kCount);
    const auto row = [&](const char* name, const auto& before, const auto& after) {
        const double beforeNs = nsPerOp(before, n);
        const double afterNs = nsPerOp(after, n);
        std::printf("  %-44s %6.2f ns -> %6.2f ns (x%.2f)\n", name, beforeNs, afterNs, beforeNs / afterNs);
    };
    const auto fill = [&](auto& out, const auto& one) {
        return [&out, one] {
            for (usize i = 0; i < kCount; ++i) {
                out[i] = one(i);
            }
            sink(out[kCount - 1]);
        };
    };
    // What a broad phase asks for every awake body at every step.
    row("world bounds of a local box",
        fill(bounds,
             [&](usize i) { // rotated in f32, placed in f64: the boxes are not grown, and do not contain every point
                 const Aabb turned = transformed(RigidTransform{Vec3::zero(), bodies[i].rotation}, boxes[i]);
                 return DAabb{toWorld(turned.lower, bodies[i].translation), toWorld(turned.upper, bodies[i].translation)};
             }),
        fill(bounds, [&](usize i) { return transformed(bodies[i], boxes[i]); }));
    row("a local point given in f64, in the world",
        fill(points,
             [&](usize i) { // the f32 rotation widened, and the rotation by a quaternion in f64
                 return rotate(DQuat(bodies[i].rotation), localPoints[i]) + bodies[i].translation;
             }),
        fill(points, [&](usize i) { return transformPoint(bodies[i], localPoints[i]); }));
    // A grid that carries its bodies: their poses have f64 translations in it.
    std::vector<WorldRigidTransform> inGrid(kCount);
    std::vector<WorldRigidTransform> inWorld(kCount);
    for (usize i = 0; i < kCount; ++i) {
        inGrid[i] = WorldRigidTransform{bodies[i].translation * 0.001, bodies[kCount - 1 - i].rotation};
    }
    const WorldRigidTransform grid = bodies[0];
    const DRigidTransform frame = grid.widened();
    row("a pose in a frame (frame * local)",
        fill(inWorld, [&](usize i) { return grid * inGrid[i]; }), // the frame prepared at each call
        fill(inWorld, [&](usize i) { return frame * inGrid[i]; }));
    row("a world pose seen from a frame",
        fill(inWorld, [&](usize i) { return relativeToFrame(inGrid[i], grid); }),
        fill(inWorld, [&](usize i) { return relativeToFrame(inGrid[i], frame); }));
}

void measureClusterTools() {
    constexpr usize kCount = 4096;
    cysokl::Pcg32 rng(47);
    std::vector<f32> cx(kCount);
    std::vector<f32> cy(kCount);
    std::vector<f32> cz(kCount);
    std::vector<f32> radius(kCount);
    std::vector<f32> ax(kCount);
    std::vector<f32> ay(kCount);
    std::vector<f32> az(kCount);
    std::vector<f32> cutoff(kCount);
    for (usize i = 0; i < kCount; ++i) {
        const Vec3 axis = onUnitSphere(rng);
        cx[i] = rng.rangeFloat(0.0f, 6000.0f);
        cy[i] = rng.rangeFloat(-3000.0f, 3000.0f);
        cz[i] = rng.rangeFloat(-3000.0f, 3000.0f);
        radius[i] = rng.rangeFloat(5.0f, 200.0f);
        ax[i] = axis.x;
        ay[i] = axis.y;
        az[i] = axis.z;
        cutoff[i] = rng.rangeFloat(0.0f, 0.9f);
    }
    const Vec3 eye{-200.0f, 0.0f, 0.0f};
    const Frustum frustum = Frustum::fromViewProjection(
        perspectiveReversedZ(radians(70.0f), 16.0f / 9.0f, 10.0f, ClipSpaceY::Up) * viewMatrix(eye, Quat::identity()));
    const ConstSphereSoa spheres{cx.data(), cy.data(), cz.data(), radius.data()};
    const ConstConeSoa cones{ax.data(), ay.data(), az.data(), cutoff.data()};
    const ConstVec3Soa points{cx.data(), cy.data(), cz.data()};
    std::vector<u64> bits(visibilityWordCount(kCount));

    header("Batch kernels: clusters of triangles");
    std::printf("  ns per element, %zu elements per call; (xN) = speed-up over the plain loop\n", kCount);
    compare(
        "cullSpheresAndCones", kCount,
        [&] {
            usize visible = 0;
            for (usize i = 0; i < kCount; ++i) {
                const Sphere bounds{Vec3{cx[i], cy[i], cz[i]}, radius[i]};
                const bool keep =
                    overlaps(frustum, bounds) && !facesAway(NormalCone{Vec3{ax[i], ay[i], az[i]}, cutoff[i]}, bounds, eye);
                visible += keep ? usize{1} : usize{0};
            }
            sink(visible);
        },
        [&] { sink(cullSpheresAndCones(frustum, spheres, cones, eye, bits.data(), kCount)); });
    compare(
        "boundsOfPoints", kCount,
        [&] {
            Aabb box;
            for (usize i = 0; i < kCount; ++i) {
                box.expand(Vec3{cx[i], cy[i], cz[i]});
            }
            sink(box);
        },
        [&] { sink(boundsOfPoints(points, kCount)); });
    compare(
        "maxDistanceSquared", kCount,
        [&] {
            f32 farthest = 0.0f;
            for (usize i = 0; i < kCount; ++i) {
                farthest = (max)(distanceSquared(Vec3{cx[i], cy[i], cz[i]}, eye), farthest);
            }
            sink(farthest);
        },
        [&] { sink(maxDistanceSquared(points, kCount, eye)); });

    // The refit of many small clusters: a box and a radius per cluster. One call for all of them
    // against two calls per cluster, which pay the dispatch every time.
    std::printf("\n  refit of %zu points in clusters, ns per cluster\n", kCount);
    std::printf("  %-22s %12s %16s %22s\n", "points per cluster", "plain loop", "2 calls each", "boundsOfPointRanges");
    for (const usize perCluster : {usize{16}, usize{64}, usize{128}, usize{256}}) {
        const usize clusters = kCount / perCluster;
        std::vector<u32> offsets(clusters);
        std::vector<u32> counts(clusters);
        for (usize c = 0; c < clusters; ++c) {
            offsets[c] = static_cast<u32>(c * perCluster);
            counts[c] = static_cast<u32>(perCluster);
        }
        std::vector<Aabb> boxes(clusters);
        std::vector<f32> radii(clusters);
        const double loop = nsPerOp(
            [&] {
                for (usize c = 0; c < clusters; ++c) {
                    Aabb box;
                    for (usize i = offsets[c]; i < offsets[c] + perCluster; ++i) {
                        box.expand(Vec3{cx[i], cy[i], cz[i]});
                    }
                    const Vec3 center = box.center();
                    f32 farthest = 0.0f;
                    for (usize i = offsets[c]; i < offsets[c] + perCluster; ++i) {
                        farthest = (max)(distanceSquared(Vec3{cx[i], cy[i], cz[i]}, center), farthest);
                    }
                    boxes[c] = box;
                    radii[c] = farthest;
                }
                sink(radii[clusters - 1]);
            },
            static_cast<double>(clusters));
        const double twoCalls = nsPerOp(
            [&] {
                for (usize c = 0; c < clusters; ++c) {
                    const ConstVec3Soa range{cx.data() + offsets[c], cy.data() + offsets[c], cz.data() + offsets[c]};
                    boxes[c] = boundsOfPoints(range, perCluster);
                    radii[c] = maxDistanceSquared(range, perCluster, boxes[c].center());
                }
                sink(radii[clusters - 1]);
            },
            static_cast<double>(clusters));
        const double oneCall = nsPerOp(
            [&] {
                boundsOfPointRanges(points, offsets.data(), counts.data(), clusters, boxes.data(), radii.data());
                sink(radii[clusters - 1]);
            },
            static_cast<double>(clusters));
        std::printf("  %-22zu %12.1f %16.1f %14.1f (x%.1f)\n", perCluster, loop, twoCalls, oneCall, twoCalls / oneCall);
    }
}

/// The bounds of a meshlet as a GPU buffer keeps them: 32 bytes, sphere then cone.
struct ClusterRecord {
    f32 sphere[4];
    f32 cone[4];
};

void measureRecordCulling() {
    // 65 536 clusters, the size of a large scene: the records (2 MB) do not fit the first caches.
    constexpr usize kCount = 65536;
    header("Culling of 65 536 clusters kept as 32-byte records (frustum and cone), ns per cluster");
    cysokl::Pcg32 rng(59);
    std::vector<ClusterRecord> records(kCount);
    for (ClusterRecord& record : records) {
        const Vec3 axis = onUnitSphere(rng);
        record.sphere[0] = rng.rangeFloat(0.0f, 6000.0f);
        record.sphere[1] = rng.rangeFloat(-3000.0f, 3000.0f);
        record.sphere[2] = rng.rangeFloat(-3000.0f, 3000.0f);
        record.sphere[3] = rng.rangeFloat(5.0f, 200.0f);
        record.cone[0] = axis.x;
        record.cone[1] = axis.y;
        record.cone[2] = axis.z;
        record.cone[3] = rng.rangeFloat(0.0f, 0.9f);
    }
    const Vec3 eye{-200.0f, 0.0f, 0.0f};
    const Frustum frustum = Frustum::fromViewProjection(
        perspectiveReversedZ(radians(70.0f), 16.0f / 9.0f, 10.0f, ClipSpaceY::Up) * viewMatrix(eye, Quat::identity()));
    const ConstFloat4Records spheres{records[0].sphere, sizeof(ClusterRecord)};
    const ConstFloat4Records cones{records[0].cone, sizeof(ClusterRecord)};
    std::vector<u64> bits(visibilityWordCount(kCount));
    std::vector<u8> bytes(kCount);
    std::vector<u32> indices(kCount);
    std::vector<f32> columns(8 * kCount);
    const double n = static_cast<double>(kCount);
    // What a caller had to do before: copy the records into eight arrays, then the kernel on them.
    const auto viaArrays = [&] {
        f32* column[8];
        for (usize c = 0; c < 8; ++c) {
            column[c] = columns.data() + c * kCount;
        }
        for (usize i = 0; i < kCount; ++i) {
            for (usize c = 0; c < 4; ++c) {
                column[c][i] = records[i].sphere[c];
                column[4 + c][i] = records[i].cone[c];
            }
        }
        sink(cullSpheresAndCones(frustum, ConstSphereSoa{column[0], column[1], column[2], column[3]},
                                 ConstConeSoa{column[4], column[5], column[6], column[7]}, eye, bits.data(), kCount));
    };
    const auto plainLoop = [&] {
        usize visible = 0;
        for (usize i = 0; i < kCount; ++i) {
            const ClusterRecord& record = records[i];
            const Sphere sphere{Vec3{record.sphere[0], record.sphere[1], record.sphere[2]}, record.sphere[3]};
            const NormalCone cone{Vec3{record.cone[0], record.cone[1], record.cone[2]}, record.cone[3]};
            const bool seen = overlaps(frustum, sphere) && !facesAway(cone, sphere, eye);
            bytes[i] = seen ? u8{1} : u8{0};
            visible += seen ? usize{1} : usize{0};
        }
        sink(visible);
    };
    std::printf("  %-34s %6.2f ns\n", "one cluster at a time", nsPerOp(plainLoop, n));
    std::printf("  %-34s", "copy to arrays, then the kernel");
    for (const CpuBackend tier : kTiers) {
        if (!hasKernelBackend(tier)) {
            continue;
        }
        cysokl::setMaxCpuBackend(tier);
        (void)selectKernels();
        std::printf(" %s %5.2f", cysokl::toString(tier), nsPerOp(viaArrays, n));
    }
    std::printf("\n  %-34s", "the kernel on the records");
    for (const CpuBackend tier : kTiers) {
        if (!hasKernelBackend(tier)) {
            continue;
        }
        cysokl::setMaxCpuBackend(tier);
        (void)selectKernels();
        std::printf(" %s %5.2f", cysokl::toString(tier),
                    nsPerOp([&] { sink(cullSpheresAndCones(frustum, spheres, cones, eye, bits.data(), kCount)); }, n));
    }
    cysokl::resetMaxCpuBackend();
    (void)selectKernels();
    const usize visible = cullSpheresAndCones(frustum, spheres, cones, eye, bits.data(), kCount);
    std::printf("\n  %-34s %6.2f ns (the widest tier)\n", "  then one byte per cluster", nsPerOp(
        [&] {
            (void)cullSpheresAndCones(frustum, spheres, cones, eye, bits.data(), kCount);
            visibilityToBytes(bits.data(), kCount, bytes.data());
            sink(bytes[kCount - 1]);
        },
        n));
    std::printf("  %-34s %6.2f ns (%zu visible)\n", "  then the list of the visible", nsPerOp(
        [&] {
            (void)cullSpheresAndCones(frustum, spheres, cones, eye, bits.data(), kCount);
            sink(visibleIndices(bits.data(), kCount, indices.data()));
        },
        n), visible);
}

// The rows of a contact solver as a rigid-body engine applies them: read two bodies, two cross
// products and a dot product, write the two bodies back. V is Vec3 or Vec3A.
template <typename V> struct SolverBody {
    V linear;
    V angular;
    V inverseInertia; // of a body whose inertia is diagonal in the world
    f32 inverseMass;
};
template <typename V> struct SolverBodyFull {
    V linear;
    V angular;
    Mat3 inverseInertia;
    f32 inverseMass;
};
template <typename V> struct SolverRow {
    V normal;
    V armA;
    V armB;
    f32 effectiveMass;
    u32 a;
    u32 b;
};

template <typename V>
CY_NOINLINE void solveRows(std::vector<SolverBody<V>>& bodies, const std::vector<SolverRow<V>>& rows) {
    for (const SolverRow<V>& row : rows) {
        SolverBody<V>& a = bodies[row.a];
        SolverBody<V>& b = bodies[row.b];
        const f32 speed =
            dot(row.normal, (b.linear + cross(b.angular, row.armB)) - (a.linear + cross(a.angular, row.armA)));
        const V impulse = row.normal * (-speed * row.effectiveMass);
        a.linear = a.linear - impulse * a.inverseMass;
        a.angular = a.angular - cross(row.armA, impulse) * a.inverseInertia;
        b.linear = b.linear + impulse * b.inverseMass;
        b.angular = b.angular + cross(row.armB, impulse) * b.inverseInertia;
    }
}
template <typename V>
CY_NOINLINE void solveRowsFull(std::vector<SolverBodyFull<V>>& bodies, const std::vector<SolverRow<V>>& rows) {
    for (const SolverRow<V>& row : rows) {
        SolverBodyFull<V>& a = bodies[row.a];
        SolverBodyFull<V>& b = bodies[row.b];
        const f32 speed =
            dot(row.normal, (b.linear + cross(b.angular, row.armB)) - (a.linear + cross(a.angular, row.armA)));
        const V impulse = row.normal * (-speed * row.effectiveMass);
        a.linear = a.linear - impulse * a.inverseMass;
        a.angular = a.angular - a.inverseInertia * cross(row.armA, impulse);
        b.linear = b.linear + impulse * b.inverseMass;
        b.angular = b.angular + b.inverseInertia * cross(row.armB, impulse);
    }
}
// The data stay 12-byte Vec3; only the computation is in registers.
CY_NOINLINE void solveRowsInRegisters(std::vector<SolverBody<Vec3>>& bodies, const std::vector<SolverRow<Vec3>>& rows) {
    for (const SolverRow<Vec3>& row : rows) {
        SolverBody<Vec3>& a = bodies[row.a];
        SolverBody<Vec3>& b = bodies[row.b];
        const Vec3A normal(row.normal);
        const Vec3A armA(row.armA);
        const Vec3A armB(row.armB);
        const Vec3A linearA(a.linear);
        const Vec3A angularA(a.angular);
        const Vec3A linearB(b.linear);
        const Vec3A angularB(b.angular);
        const f32 speed = dot(normal, (linearB + cross(angularB, armB)) - (linearA + cross(angularA, armA)));
        const Vec3A impulse = normal * (-speed * row.effectiveMass);
        a.linear = (linearA - impulse * a.inverseMass).xyz();
        a.angular = (angularA - cross(armA, impulse) * Vec3A(a.inverseInertia)).xyz();
        b.linear = (linearB + impulse * b.inverseMass).xyz();
        b.angular = (angularB + cross(armB, impulse) * Vec3A(b.inverseInertia)).xyz();
    }
}
// Four rows at a time; the four rows of a group touch eight different bodies.
CY_NOINLINE void solveRowsWide(std::vector<SolverBody<Vec3A>>& bodies, const std::vector<SolverRow<Vec3A>>& rows) {
    using simd::Float4;
    for (usize i = 0; i + 4 <= rows.size(); i += 4) {
        const SolverRow<Vec3A>* r = &rows[i];
        SolverBody<Vec3A>* a[4] = {&bodies[r[0].a], &bodies[r[1].a], &bodies[r[2].a], &bodies[r[3].a]};
        SolverBody<Vec3A>* b[4] = {&bodies[r[0].b], &bodies[r[1].b], &bodies[r[2].b], &bodies[r[3].b]};
        const Vec3Wide normal = Vec3Wide::gather(r[0].normal, r[1].normal, r[2].normal, r[3].normal);
        const Vec3Wide armA = Vec3Wide::gather(r[0].armA, r[1].armA, r[2].armA, r[3].armA);
        const Vec3Wide armB = Vec3Wide::gather(r[0].armB, r[1].armB, r[2].armB, r[3].armB);
        const Vec3Wide linearA = Vec3Wide::gather(a[0]->linear, a[1]->linear, a[2]->linear, a[3]->linear);
        const Vec3Wide angularA = Vec3Wide::gather(a[0]->angular, a[1]->angular, a[2]->angular, a[3]->angular);
        const Vec3Wide linearB = Vec3Wide::gather(b[0]->linear, b[1]->linear, b[2]->linear, b[3]->linear);
        const Vec3Wide angularB = Vec3Wide::gather(b[0]->angular, b[1]->angular, b[2]->angular, b[3]->angular);
        const Vec3Wide inertiaA = Vec3Wide::gather(a[0]->inverseInertia, a[1]->inverseInertia, a[2]->inverseInertia,
                                                   a[3]->inverseInertia);
        const Vec3Wide inertiaB = Vec3Wide::gather(b[0]->inverseInertia, b[1]->inverseInertia, b[2]->inverseInertia,
                                                   b[3]->inverseInertia);
        const Float4 massA = simd::set(a[0]->inverseMass, a[1]->inverseMass, a[2]->inverseMass, a[3]->inverseMass);
        const Float4 massB = simd::set(b[0]->inverseMass, b[1]->inverseMass, b[2]->inverseMass, b[3]->inverseMass);
        const Float4 effective =
            simd::set(r[0].effectiveMass, r[1].effectiveMass, r[2].effectiveMass, r[3].effectiveMass);
        const Float4 speed = dot(normal, (linearB + cross(angularB, armB)) - (linearA + cross(angularA, armA)));
        const Vec3Wide impulse = normal * (-speed * effective);
        (linearA - impulse * massA).scatter(a[0]->linear, a[1]->linear, a[2]->linear, a[3]->linear);
        (angularA - cross(armA, impulse) * inertiaA).scatter(a[0]->angular, a[1]->angular, a[2]->angular, a[3]->angular);
        (linearB + impulse * massB).scatter(b[0]->linear, b[1]->linear, b[2]->linear, b[3]->linear);
        (angularB + cross(armB, impulse) * inertiaB).scatter(b[0]->angular, b[1]->angular, b[2]->angular, b[3]->angular);
    }
}
CY_NOINLINE void solveRowsWideFull(std::vector<SolverBodyFull<Vec3A>>& bodies,
                                   const std::vector<SolverRow<Vec3A>>& rows) {
    using simd::Float4;
    for (usize i = 0; i + 4 <= rows.size(); i += 4) {
        const SolverRow<Vec3A>* r = &rows[i];
        SolverBodyFull<Vec3A>* a[4] = {&bodies[r[0].a], &bodies[r[1].a], &bodies[r[2].a], &bodies[r[3].a]};
        SolverBodyFull<Vec3A>* b[4] = {&bodies[r[0].b], &bodies[r[1].b], &bodies[r[2].b], &bodies[r[3].b]};
        const Vec3Wide normal = Vec3Wide::gather(r[0].normal, r[1].normal, r[2].normal, r[3].normal);
        const Vec3Wide armA = Vec3Wide::gather(r[0].armA, r[1].armA, r[2].armA, r[3].armA);
        const Vec3Wide armB = Vec3Wide::gather(r[0].armB, r[1].armB, r[2].armB, r[3].armB);
        const Vec3Wide linearA = Vec3Wide::gather(a[0]->linear, a[1]->linear, a[2]->linear, a[3]->linear);
        const Vec3Wide angularA = Vec3Wide::gather(a[0]->angular, a[1]->angular, a[2]->angular, a[3]->angular);
        const Vec3Wide linearB = Vec3Wide::gather(b[0]->linear, b[1]->linear, b[2]->linear, b[3]->linear);
        const Vec3Wide angularB = Vec3Wide::gather(b[0]->angular, b[1]->angular, b[2]->angular, b[3]->angular);
        const Mat3Wide inertiaA = Mat3Wide::gather(a[0]->inverseInertia, a[1]->inverseInertia, a[2]->inverseInertia,
                                                   a[3]->inverseInertia);
        const Mat3Wide inertiaB = Mat3Wide::gather(b[0]->inverseInertia, b[1]->inverseInertia, b[2]->inverseInertia,
                                                   b[3]->inverseInertia);
        const Float4 massA = simd::set(a[0]->inverseMass, a[1]->inverseMass, a[2]->inverseMass, a[3]->inverseMass);
        const Float4 massB = simd::set(b[0]->inverseMass, b[1]->inverseMass, b[2]->inverseMass, b[3]->inverseMass);
        const Float4 effective =
            simd::set(r[0].effectiveMass, r[1].effectiveMass, r[2].effectiveMass, r[3].effectiveMass);
        const Float4 speed = dot(normal, (linearB + cross(angularB, armB)) - (linearA + cross(angularA, armA)));
        const Vec3Wide impulse = normal * (-speed * effective);
        (linearA - impulse * massA).scatter(a[0]->linear, a[1]->linear, a[2]->linear, a[3]->linear);
        (angularA - inertiaA * cross(armA, impulse)).scatter(a[0]->angular, a[1]->angular, a[2]->angular, a[3]->angular);
        (linearB + impulse * massB).scatter(b[0]->linear, b[1]->linear, b[2]->linear, b[3]->linear);
        (angularB + inertiaB * cross(armB, impulse)).scatter(b[0]->angular, b[1]->angular, b[2]->angular, b[3]->angular);
    }
}

void measureRegisterTypes() {
    constexpr usize kCount = 4096;
    cysokl::Pcg32 rng(61);
    const double n = static_cast<double>(kCount);
    const auto row = [&](const char* name, const auto& before, const auto& after) {
        const double beforeNs = nsPerOp(before, n);
        const double afterNs = nsPerOp(after, n);
        std::printf("  %-44s %6.2f ns -> %6.2f ns (x%.2f)\n", name, beforeNs, afterNs, beforeNs / afterNs);
    };
    const auto fill = [&](auto& out, const auto& one) {
        return [&out, one] {
            for (usize i = 0; i < kCount; ++i) {
                out[i] = one(i);
            }
            sink(out[kCount - 1]);
        };
    };

    header("One vector in a register: arrays of Vec3 -> the same arrays of Vec3A (ns per element, the same bits)");
    std::vector<Vec3> a(kCount);
    std::vector<Vec3> b(kCount);
    std::vector<Vec3> c(kCount);
    std::vector<Vec3> out(kCount);
    std::vector<Vec3A> wa(kCount);
    std::vector<Vec3A> wb(kCount);
    std::vector<Vec3A> wc(kCount);
    std::vector<Vec3A> wout(kCount);
    std::vector<Quat> q(kCount);
    std::vector<Mat3> m(kCount);
    std::vector<f32> s(kCount);
    std::vector<f32> sout(kCount);
    for (usize i = 0; i < kCount; ++i) {
        const f32 ax = rng.rangeFloat(-50.0f, 50.0f);
        const f32 ay = rng.rangeFloat(-50.0f, 50.0f);
        const f32 az = rng.rangeFloat(-50.0f, 50.0f);
        const f32 bx = rng.rangeFloat(-50.0f, 50.0f);
        const f32 by = rng.rangeFloat(-50.0f, 50.0f);
        const f32 bz = rng.rangeFloat(-50.0f, 50.0f);
        const f32 cx = rng.rangeFloat(-50.0f, 50.0f);
        const f32 cy = rng.rangeFloat(-50.0f, 50.0f);
        const f32 cz = rng.rangeFloat(-50.0f, 50.0f);
        const f32 qx = rng.rangeFloat(-1.0f, 1.0f);
        const f32 qy = rng.rangeFloat(-1.0f, 1.0f);
        const f32 qz = rng.rangeFloat(-1.0f, 1.0f);
        a[i] = Vec3{ax, ay, az};
        b[i] = Vec3{bx, by, bz};
        c[i] = normalize(Vec3{cx, cy, cz + 80.0f});
        wa[i] = Vec3A(a[i]);
        wb[i] = Vec3A(b[i]);
        wc[i] = Vec3A(c[i]);
        q[i] = normalizeOr(Quat{qx, qy, qz, 0.75f});
        m[i] = Mat3::fromQuat(q[i]) * Mat3::fromScale(abs(a[i]));
        s[i] = rng.rangeFloat(0.1f, 2.0f);
    }
    row("a + b * s - c", fill(out, [&](usize i) { return a[i] + b[i] * s[i] - c[i]; }),
        fill(wout, [&](usize i) { return wa[i] + wb[i] * s[i] - wc[i]; }));
    row("a / s, a / b", fill(out, [&](usize i) { return a[i] / s[i] + a[i] / b[i]; }),
        fill(wout, [&](usize i) { return wa[i] / s[i] + wa[i] / wb[i]; }));
    row("dot(a, b)", fill(sout, [&](usize i) { return dot(a[i], b[i]); }),
        fill(sout, [&](usize i) { return dot(wa[i], wb[i]); }));
    row("cross(a, b)", fill(out, [&](usize i) { return cross(a[i], b[i]); }),
        fill(wout, [&](usize i) { return cross(wa[i], wb[i]); }));
    row("cross(a - b, c)", fill(out, [&](usize i) { return cross(a[i] - b[i], c[i]); }),
        fill(wout, [&](usize i) { return cross(wa[i] - wb[i], wc[i]); }));
    row("length(a), distance(a, b)", fill(sout, [&](usize i) { return length(a[i]) + distance(a[i], b[i]); }),
        fill(sout, [&](usize i) { return length(wa[i]) + distance(wa[i], wb[i]); }));
    row("normalize(a)", fill(out, [&](usize i) { return normalize(a[i]); }),
        fill(wout, [&](usize i) { return normalize(wa[i]); }));
    row("normalizeOr(a, c)", fill(out, [&](usize i) { return normalizeOr(a[i], c[i]); }),
        fill(wout, [&](usize i) { return normalizeOr(wa[i], wc[i]); }));
    row("fast::normalize(a)", fill(out, [&](usize i) { return fast::normalize(a[i]); }),
        fill(wout, [&](usize i) { return fast::normalize(wa[i]); }));
    row("normalize(cross(a - b, c))", fill(out, [&](usize i) { return normalize(cross(a[i] - b[i], c[i])); }),
        fill(wout, [&](usize i) { return normalize(cross(wa[i] - wb[i], wc[i])); }));
    row("clamp(a, min(b, c), max(b, c)), abs",
        fill(out, [&](usize i) { return abs(clamp(a[i], (min)(b[i], c[i]), (max)(b[i], c[i]))); }),
        fill(wout, [&](usize i) { return abs(clamp(wa[i], (min)(wb[i], wc[i]), (max)(wb[i], wc[i]))); }));
    row("lerp(a, b, s)", fill(out, [&](usize i) { return lerp(a[i], b[i], s[i]); }),
        fill(wout, [&](usize i) { return lerp(wa[i], wb[i], s[i]); }));
    row("reflect(a, c)", fill(out, [&](usize i) { return reflect(a[i], c[i]); }),
        fill(wout, [&](usize i) { return reflect(wa[i], wc[i]); }));
    row("projectOnPlane(a, c)", fill(out, [&](usize i) { return projectOnPlane(a[i], c[i]); }),
        fill(wout, [&](usize i) { return projectOnPlane(wa[i], wc[i]); }));
    row("rotate(q, a)", fill(out, [&](usize i) { return rotate(q[i], a[i]); }),
        fill(wout, [&](usize i) { return rotate(q[i], wa[i]); }));
    row("inverseRotate(q, a)", fill(out, [&](usize i) { return inverseRotate(q[i], a[i]); }),
        fill(wout, [&](usize i) { return inverseRotate(q[i], wa[i]); }));
    row("Mat3 * a", fill(out, [&](usize i) { return m[i] * a[i]; }), fill(wout, [&](usize i) { return m[i] * wa[i]; }));
    row("Mat3 * cross(a, b)", fill(out, [&](usize i) { return m[i] * cross(a[i], b[i]); }),
        fill(wout, [&](usize i) { return m[i] * cross(wa[i], wb[i]); }));
    row("Vec3A(v) and back, a + b on 12-byte data", fill(out, [&](usize i) { return a[i] + b[i]; }),
        fill(out, [&](usize i) { return (Vec3A(a[i]) + Vec3A(b[i])).xyz(); }));

    header("Rows of a contact solver: Vec3 -> Vec3A or Vec3Wide (ns per row, the same bits)");
    constexpr usize kBodies = 1024;
    std::vector<SolverBody<Vec3>> bodies(kBodies);
    std::vector<SolverBody<Vec3A>> bodiesA(kBodies);
    std::vector<SolverBodyFull<Vec3>> bodiesFull(kBodies);
    std::vector<SolverBodyFull<Vec3A>> bodiesFullA(kBodies);
    std::vector<SolverRow<Vec3>> rows(kCount);
    std::vector<SolverRow<Vec3A>> rowsA(kCount);
    for (usize i = 0; i < kBodies; ++i) {
        const f32 ix = rng.rangeFloat(0.001f, 0.01f);
        const f32 iy = rng.rangeFloat(0.001f, 0.01f);
        const f32 iz = rng.rangeFloat(0.001f, 0.01f);
        const f32 inverseMass = rng.rangeFloat(0.001f, 0.01f);
        const Vec3 inverseInertia{ix, iy, iz};
        const Mat3 turn = Mat3::fromQuat(q[i]);
        const Mat3 full = (turn * Mat3::fromScale(inverseInertia)) * transpose(turn);
        bodies[i] = {a[i], c[i], inverseInertia, inverseMass};
        bodiesA[i] = {wa[i], wc[i], Vec3A(inverseInertia), inverseMass};
        bodiesFull[i] = {a[i], c[i], full, inverseMass};
        bodiesFullA[i] = {wa[i], wc[i], full, inverseMass};
    }
    const auto setPairs = [&](int layout) {
        for (usize i = 0; i < kCount; ++i) {
            const u32 first = rng.nextU32() % static_cast<u32>(kBodies);
            const u32 step = 1u + rng.nextU32() % static_cast<u32>(kBodies - 1);
            const usize lead = i - i % 4;
            const u32 lane = static_cast<u32>(i % 4);
            u32 bodyA = first;
            u32 bodyB = (first + step) % static_cast<u32>(kBodies);
            if (layout == 1 && lane != 0u) { // the four rows of a manifold: the same two bodies
                bodyA = rows[lead].a;
                bodyB = rows[lead].b;
            } else if (layout == 2 && lane != 0u) { // four independent rows: eight different bodies
                bodyA = (rows[lead].a + 2u * lane) % static_cast<u32>(kBodies);
                bodyB = (rows[lead].a + 2u * lane + 1u) % static_cast<u32>(kBodies);
            } else if (layout == 2) {
                bodyB = (first + 1u) % static_cast<u32>(kBodies);
            }
            rows[i] = {c[i], a[i], b[i], s[i] * 0.001f, bodyA, bodyB};
            rowsA[i] = {wc[i], wa[i], wb[i], s[i] * 0.001f, bodyA, bodyB};
        }
    };
    // Every call starts from the same velocities: the timings do not depend on how far the
    // iteration has converged.
    std::vector<SolverBody<Vec3>> work;
    std::vector<SolverBody<Vec3A>> workA;
    std::vector<SolverBodyFull<Vec3>> workFull;
    std::vector<SolverBodyFull<Vec3A>> workFullA;
    const auto solveVec3 = [&] {
        work = bodies;
        solveRows(work, rows);
        sink(work[0]);
    };
    const auto solveVec3A = [&] {
        workA = bodiesA;
        solveRows(workA, rowsA);
        sink(workA[0]);
    };
    const auto solveInRegisters = [&] {
        work = bodies;
        solveRowsInRegisters(work, rows);
        sink(work[0]);
    };
    const auto solveFull = [&] {
        workFull = bodiesFull;
        solveRowsFull(workFull, rows);
        sink(workFull[0]);
    };
    const auto solveFullA = [&] {
        workFullA = bodiesFullA;
        solveRowsFull(workFullA, rowsA);
        sink(workFullA[0]);
    };
    setPairs(0);
    row("one row per pair, Vec3A stored", solveVec3, solveVec3A);
    row("one row per pair, Vec3 stored", solveVec3, solveInRegisters);
    row("one row per pair, Mat3 * Vec3A", solveFull, solveFullA);
    setPairs(1);
    row("four rows per pair, Vec3A stored", solveVec3, solveVec3A);
    row("four rows per pair, Vec3 stored", solveVec3, solveInRegisters);
    row("four rows per pair, Mat3 * Vec3A", solveFull, solveFullA);
    setPairs(2);
    row("independent rows, Vec3A stored", solveVec3, solveVec3A);
    row("independent rows, four at a time (Vec3Wide)", solveVec3, [&] {
        workA = bodiesA;
        solveRowsWide(workA, rowsA);
        sink(workA[0]);
    });
    row("independent rows, Mat3Wide * Vec3Wide", solveFull, [&] {
        workFullA = bodiesFullA;
        solveRowsWideFull(workFullA, rowsA);
        sink(workFullA[0]);
    });

    header("Four records to four lanes and back (ns per group of four)");
    {
        const double groups = static_cast<double>(kCount / 4);
        std::printf("  %-44s %6.2f ns\n", "Vec3Wide::gather + scatter (Vec3)", nsPerOp(
            [&] {
                for (usize i = 0; i + 4 <= kCount; i += 4) {
                    Vec3Wide::gather(a[i], a[i + 1], a[i + 2], a[i + 3]).scatter(out[i], out[i + 1], out[i + 2], out[i + 3]);
                }
                sink(out[kCount - 1]);
            },
            groups));
        std::printf("  %-44s %6.2f ns\n", "Vec3Wide::gather + scatter (Vec3A)", nsPerOp(
            [&] {
                for (usize i = 0; i + 4 <= kCount; i += 4) {
                    Vec3Wide::gather(wa[i], wa[i + 1], wa[i + 2], wa[i + 3])
                        .scatter(wout[i], wout[i + 1], wout[i + 2], wout[i + 3]);
                }
                sink(wout[kCount - 1]);
            },
            groups));
        std::printf("  %-44s %6.2f ns\n", "Mat3Wide::gather, lane sums", nsPerOp(
            [&] {
                simd::Float4 sum = simd::zero();
                for (usize i = 0; i + 4 <= kCount; i += 4) {
                    const Mat3Wide wide = Mat3Wide::gather(m[i], m[i + 1], m[i + 2], m[i + 3]);
                    sum = sum + (wide.c0.x + wide.c1.y) + wide.c2.z;
                }
                sink(sum);
            },
            groups));
        std::printf("  %-44s %6.2f ns\n", "loadTransposed + storeTransposed", nsPerOp(
            [&] {
                for (usize i = 0; i + 4 <= kCount; i += 4) {
                    simd::Float4 x;
                    simd::Float4 y;
                    simd::Float4 z;
                    simd::Float4 w;
                    simd::loadTransposed(&wa[i].x, &wa[i + 1].x, &wa[i + 2].x, &wa[i + 3].x, x, y, z, w);
                    simd::storeTransposed(&wout[i].x, &wout[i + 1].x, &wout[i + 2].x, &wout[i + 3].x, x, y, z, w);
                }
                sink(wout[kCount - 1]);
            },
            groups));
    }

    header("Overlap of two f32 boxes: the comparisons chained with && -> the library (ns per test)");
    // Three populations: the answer cannot be guessed, is almost always no, is almost always yes.
    const f32 spreads[3] = {100.0f, 3000.0f, 10.0f};
    const char* const populations[3] = {"half overlap", "almost none", "almost all"};
    const auto chained = [](const auto& p, const auto& r) {
        return p.upper.x >= r.lower.x && r.upper.x >= p.lower.x && p.upper.y >= r.lower.y && r.upper.y >= p.lower.y &&
               p.upper.z >= r.lower.z && r.upper.z >= p.lower.z && !p.isEmpty() && !r.isEmpty();
    };
    const auto chainedInterior = [](const auto& p, const auto& r) {
        return p.upper.x > r.lower.x && r.upper.x > p.lower.x && p.upper.y > r.lower.y && r.upper.y > p.lower.y &&
               p.upper.z > r.lower.z && r.upper.z > p.lower.z && !p.isEmpty() && !r.isEmpty();
    };
    for (int population = 0; population < 3; ++population) {
        const f32 spread = spreads[population];
        std::vector<Aabb> boxes(kCount);
        for (usize i = 0; i < kCount; ++i) {
            const f32 x = rng.rangeFloat(-spread, spread);
            const f32 y = rng.rangeFloat(-spread, spread);
            const f32 z = rng.rangeFloat(-spread, spread);
            const f32 ex = rng.rangeFloat(40.0f, 90.0f);
            const f32 ey = rng.rangeFloat(40.0f, 90.0f);
            const f32 ez = rng.rangeFloat(40.0f, 90.0f);
            boxes[i] = Aabb::fromCenterExtents(Vec3{x, y, z}, Vec3{ex, ey, ez});
        }
        const auto pairs = [&](const auto& set, const auto& test) {
            return [&set, test] {
                usize count = 0;
                for (usize i = 0; i + 1 < kCount; ++i) {
                    count += test(set[i], set[i + 1]) ? 1u : 0u;
                }
                sink(count);
            };
        };
        const auto oneQuery = [&](const auto& set, const auto& test) {
            return [&set, test] {
                const auto query = set[7]; // a copy: the query box of a tree traversal
                usize count = 0;
                for (usize i = 0; i < kCount; ++i) {
                    count += test(set[i], query) ? 1u : 0u;
                }
                sink(count);
            };
        };
        const auto library = [](const auto& p, const auto& r) { return overlaps(p, r); };
        const auto libraryInterior = [](const auto& p, const auto& r) { return overlapsInterior(p, r); };
        char name[64];
        std::snprintf(name, sizeof(name), "f32, pairs of an array, %s", populations[population]);
        row(name, pairs(boxes, chained), pairs(boxes, library));
        std::snprintf(name, sizeof(name), "f32, one box against the others, %s", populations[population]);
        row(name, oneQuery(boxes, chained), oneQuery(boxes, library));
        std::snprintf(name, sizeof(name), "f32 interior, one box, %s", populations[population]);
        row(name, oneQuery(boxes, chainedInterior), oneQuery(boxes, libraryInterior));
    }
}

int run(int argc, char** argv) {
    const char* only = nullptr; // --only <section>: one section, to compare two builds without the wait
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--quick") == 0) {
            gQuick = true;
        } else if (std::strcmp(argv[i], "--only") == 0 && i + 1 < argc) {
            only = argv[++i];
        }
    }
    const cysokl::CpuInfo& cpu = cysokl::cpuInfo();
    std::printf("CySkalyr %s measurements%s\n", versionString(), gQuick ? " (quick)" : "");
    std::printf("CPU: %s, best backend %s, kernels available:", cpu.brand, cysokl::toString(cpu.bestBackend));
    for (const CpuBackend tier : kTiers) {
        if (hasKernelBackend(tier)) {
            std::printf(" %s", cysokl::toString(tier));
        }
    }
    std::printf("\n");
    struct Section {
        const char* name;
        void (*run)();
    };
    const Section sections[] = {
        {"kernels", &measureKernels},        {"fused", &measureFusedArithmetic},
        {"layout", &measureLayoutSensitivity}, {"elementary", &measureElementaryFunctions}, {"arrays", &measureArrayFunctions},
        {"inline", &measureInlineTypes},     {"engine", &measureEngineTools},
        {"physics", &measurePhysicsTools},   {"clusters", &measureClusterTools},
        {"rounding", &measureIntegerRounding}, {"records", &measureRecordCulling},
        {"poses", &measureRigidPoses},        {"registers", &measureRegisterTypes},
    };
    bool ran = false;
    for (const Section& section : sections) {
        if (only == nullptr || std::strcmp(only, section.name) == 0) {
            section.run();
            ran = true;
        }
    }
    if (!ran) {
        std::printf("unknown section '%s'; sections:", only);
        for (const Section& section : sections) {
            std::printf(" %s", section.name);
        }
        std::printf("\n");
        return 2;
    }
    std::printf("\n");
    return 0;
}

} // namespace cyskalyr::measurements

int main(int argc, char** argv) {
    return cyskalyr::measurements::run(argc, argv);
}
