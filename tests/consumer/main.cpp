// Consumer smoke test of the installed CySkalyr package.
#include <cyskalyr/CySkalyr.h>

#include <cysokl/platform/Cpu.h>

#include <cstdio>
#include <cstring>

int main(int argc, char** argv) {
    using namespace cyskalyr;
#if defined(CYSKALYR_SHARED)
    const bool shared = true;
#else
    const bool shared = false;
#endif
#if defined(CYSOKL_SHARED)
    const bool sharedCySokl = true;
#else
    const bool sharedCySokl = false;
#endif
    if (argc > 1 && ((std::strcmp(argv[1], "--expect-shared") == 0) != shared)) {
        std::fprintf(stderr, "unexpected package flavour: CYSKALYR_SHARED is %s\n", shared ? "defined" : "not defined");
        return 1;
    }
    if (shared && !sharedCySokl) {
        std::fprintf(stderr, "a shared CySkalyr must come with a shared CySokl (one copy per process)\n");
        return 1;
    }
    if (linkedVersion() != kCySkalyrVersion || cysokl::linkedVersion() != cysokl::kCySoklVersion ||
        builtAgainstCySoklVersion() != cysokl::linkedVersion()) {
        std::fprintf(stderr, "header/library version mismatch\n");
        return 1;
    }
    // The consumer's own flags must keep IEEE evaluation strict (the package propagates
    // -ffp-contract=off to GCC / Clang).
    if (!floatEnvironmentIsStrict() || !libraryFloatEnvironmentIsStrict()) {
        std::fprintf(stderr, "floating-point environment is not strict\n");
        return 1;
    }
    // The inline SIMD layer, compiled with the consumer's flags.
    constexpr Vec4 expectedVector = Vec4{1.0f, 2.0f, 3.0f, 4.0f} * 2.0f + Vec4::one();
    volatile f32 two = 2.0f;
    const f32 scale = two;
    if (!(Vec4{1.0f, 2.0f, 3.0f, 4.0f} * scale + Vec4::one() == expectedVector) ||
        cross(Vec3::forward(), Vec3::right()) != Vec3::up()) {
        std::fprintf(stderr, "vector arithmetic mismatch\n");
        return 1;
    }
    // The batch kernels, dispatched inside the library on the instruction set of this machine.
    const Mat3x4 placement =
        Mat3x4::fromTRS(Vec3{100.0f, -50.0f, 25.0f}, Quat::fromAxisAngle(Vec3::up(), 0.75f), Vec3{2.0f, 2.0f, 2.0f});
    Vec3 points[7];
    Vec3 moved[7];
    for (int i = 0; i < 7; ++i) {
        points[i] = Vec3{static_cast<f32>(i) * 1.25f, static_cast<f32>(i) - 3.0f, 0.1f * static_cast<f32>(i * i)};
    }
    transformPoints(placement, points, moved, 7);
    for (int i = 0; i < 7; ++i) {
        if (moved[i] != transformPoint(placement, points[i])) {
            std::fprintf(stderr, "batch kernel mismatch at element %d\n", i);
            return 1;
        }
    }
    // The same kernel with fused multiply-adds (where the CPU has them): within rounding of the exact one.
    transformPoints(placement, points, moved, 7, KernelArithmetic::Fused);
    for (int i = 0; i < 7; ++i) {
        if (!nearlyEqual(moved[i], transformPoint(placement, points[i]), 1.0e-3f, 1.0e-5f)) {
            std::fprintf(stderr, "fused batch kernel mismatch at element %d\n", i);
            return 1;
        }
    }
    // Engine tools: a swept capsule stopped by a wall, and the matrix above taken apart again.
    const SweepHit wall = sweep(Capsule{Vec3::zero(), Vec3{0.0f, 0.0f, 10.0f}, 1.0f}, Vec3{8.0f, 0.0f, 0.0f},
                                Aabb{Vec3{5.0f, -5.0f, -5.0f}, Vec3{9.0f, 5.0f, 15.0f}});
    const Decomposition parts = decompose(placement);
    if (!wall.hit || !nearlyEqual(wall.time, 0.5f, 1.0e-6f) ||
        !nearlyEqual(parts.transform.scale, Vec3{2.0f, 2.0f, 2.0f}, 1.0e-5f) || parts.mirrored) {
        std::fprintf(stderr, "engine tools mismatch\n");
        return 1;
    }
    constexpr f32 compileTime = cyskalyr::sin(0.5f); // qualified: ::sin from <cmath> is also visible here
    volatile f32 input = 0.5f;
    const f32 runTime = cyskalyr::sin(input);
    std::printf("CySkalyr %s (%s) on CySokl %s (%s) consumer OK: sin(0.5f)=%.9g, inline simd=%s, cpu backend=%s, "
                "kernels=%s\n",
                versionString(), shared ? "shared" : "static", cysokl::versionString(),
                sharedCySokl ? "shared" : "static", static_cast<double>(runTime), simd::toString(simd::kInlineBackend),
                cysokl::toString(cysokl::activeCpuBackend()), cysokl::toString(activeKernelBackend()));
    return compileTime == runTime ? 0 : 1;
}
