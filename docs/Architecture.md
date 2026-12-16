# CySkalyr — Architecture

CySkalyr is the mathematics layer of the Cyngine ecosystem:

```text
CySokl (foundation: types, CPU detection, hashing, errors)  ->  CySkalyr (maths)  ->  Cyngine Core
```

Normal math builds depend only on CySokl 0.4.0. Optional `CYSKALYR_TRACE` instrumentation uses
one application-wide shared CyInsightLib runtime; see the [tracing guide](../.CyDocBuild/manual/en/tracing.md).
This document describes how the library is
organised and why; the conventions it implements are in [Conventions.md](Conventions.md), the
numerical guarantees in [SimdAndDeterminism.md](SimdAndDeterminism.md), what is proven and how in
[Validation.md](Validation.md).

## Scope

| In | Out (by decision, see `ExecutionPlan.md` section 4.8) |
|---|---|
| Scalars, angles, deterministic elementary functions | Noise functions |
| `Vec2/3/4`, `Quat`, `Mat3`, `Mat4`, `Mat3x4`, `Transform`, rigid transforms, `Rotator`, integer vectors, dual quaternions | Stateful animation systems |
| Projections, look-at, conversions to other axis conventions, 64-bit integer sector coordinates | Scene ownership |
| Shapes: `Aabb`, `Sphere`, `Plane`, `Ray`, `Segment`, `Triangle`, `Capsule`, `Obb`, `Frustum`, intersections | Physics, collision response |
| Large world coordinates (f64 world, f32 camera-relative) | Scene graph, culling structures (BVH...) |
| Batch kernels with run-time dispatch | Stateful animation (springs, curve assets) |
| Random distributions, half floats, colours, easing and splines | |

## Layout

```text
include/cyskalyr/
  CySkalyr.h              umbrella header
  core/                   Config, Version, Errors, Constants, Scalar, Approx, Angle, Math
    detail/               FloatBits, DoubleDouble, MathTables (generated)
  simd/                   Simd.h, Float4.h   <- the ONLY public headers that include intrinsics
  linear/                 Forward, Vec2, Vec3, Vec4, Quat, Mat3, Mat4, Mat3x4, Transform, Rotator,
                          Decomposition, DualQuat, RigidTransform
  conventions/            Projection (view, reversed-depth projections), Screen (pixels, picking
                          rays), CoordinateSystems
  geom/                   Aabb, Sphere, Plane, Ray (+ Segment), Triangle (+ Capsule), Obb, Frustum,
                          Intersections (ray casts), Sweeps (moving sphere / capsule / box),
                          NormalCone (back-facing clusters of triangles)
  lwc/                    WorldCoords, Sectors (64-bit sector coordinates), WorldRigidTransform
  batch/                  Kernels (array API; the bounding-volume queries are inline up to 64
                          boxes), Dispatch (which instruction set runs)
  random/                 Distributions, Sequences (stateless counter hash, Halton)
  extra/                  Color, Curves, Half
src/
  core/Version.cpp        the only compiled code besides the kernels
  batch/Dispatch.cpp      public entry points of the kernels, selection of the tier
  kernels/                KernelTable.h, Wide.h, KernelsImpl.inl, one .cpp per instruction set,
                          plus one per instruction set with a fused multiply-add (Kernels*Fma.cpp)
cmake/                    package config, KernelFlags (per-file flags), header hygiene, toolchains
scripts/                  build.py, validate.py, build_android.py, check_kernel_symbols.py,
                          gen_math_tables.py, gen_math_reference.py
tests/                    one regression program per area, Measurements, consumer project
examples/                 three programs that double as smoke tests
docs/                     this directory
```

Dependencies between the public modules go one way only:

```text
core -> simd -> linear -> conventions
                      \-> geom -> lwc -> batch
                      \-> random, extra (use geom and linear)
```

## Design rules

1. **Header-only where it can be, compiled where it must be.** Everything is `constexpr` inline
   code except the batch kernels (they need per-file compiler flags) and the version functions
   (they tell what the library was built with).
2. **One convention, written once.** Axes, handedness, matrix layout, sense of rotations and depth
   range are fixed ([Conventions.md](Conventions.md)); there is no switch to configure them.
   Other conventions are reached through explicit conversion functions.
3. **Bit-exact results.** Every function documents the order of its operations; SIMD paths,
   scalar paths, compile-time evaluation and every instruction-set tier perform the same IEEE
   operations in that order. No fast-math, no fused multiply-add, no approximate reciprocal, no
   C library transcendental.
4. **Compile time equals run time.** Everything is `constexpr`; where a faster run-time path
   exists, `std::is_constant_evaluated()` selects it and the tests compare both.
5. **f32 by default, f64 on request.** Types are templates on the scalar (`TVec3<T>`), with
   aliases (`Vec3`, `DVec3`). World-space types are f64; rendering types are f32.
6. **No hidden cost.** No allocation anywhere, no exception, no RTTI, no global state other
   than the selected kernel tier (one atomic pointer). Checks of preconditions are `CY_ASSERT`s:
   active in debug builds, absent in release builds.
7. **Errors.** Functions that can fail on valid-looking input have a `try` form returning
   `cysokl::Result<T>` with a `MathError` code in the range 0x8100-0x81FF (`tryInverse`).
   The others have total definitions (documented results for degenerate input) or assert.
8. **Nothing from the operating system.** No OS header in the public API; intrinsics only under
   `include/cyskalyr/simd/` and `src/kernels/`; no `CY_*` macro is redefined. `validate.py`
   enforces all three.
9. **Ordered float comparisons use `>` and `>=` only** in headers (MSVC evaluates `<` on NaN to
   true during constant evaluation), and classification functions never do arithmetic on NaN
   (Clang refuses it in constant expressions).

## Two SIMD stages

| Stage | Where | Width | Selection |
|---|---|---|---|
| Inline | `simd/Float4.h`, used by `Vec4`, `Quat`, `Mat4`, `Mat3x4`, `Transform` | 128 bits (SSE2, NEON) or scalar fallback | compile time: the baseline of the architecture |
| Batch kernels | `batch/Kernels.h`, `src/kernels/` | 128, 256 or 512 bits | run time: `cysokl::activeCpuBackend()` |

The inline stage costs nothing to use and needs no flag. The kernel stage is where wider
instruction sets pay off: whole arrays, structure-of-arrays layouts, one translation unit per
tier compiled with that tier's flags and isolated from the rest of the program (details and the
reasons in [SimdAndDeterminism.md](SimdAndDeterminism.md), sections 5 and 6).

## Runtime components

| Component | State | Thread safety |
|---|---|---|
| Everything inline | none | pure functions |
| Batch kernels | none | thread-safe, any number of concurrent calls |
| Kernel selection (`selectKernels`) | one atomic pointer to an immutable table | thread-safe, may race with running kernels |
| Random distributions | the generator passed by the caller | one generator per thread |

## Platforms

| Platform | Compilers | Status |
|---|---|---|
| Windows x64 | MSVC 19.40, clang-cl 19 | built, tested, sanitizers (ASan, UBSan), static and shared |
| Linux x64 | GCC 13 | built, tested, sanitizers (ASan, UBSan, TSan), static and shared |
| Linux x64 | Clang 18.1 | built and tested with libstdc++, Release and ASan + UBSan |
| Android ARM64 | NDK Clang 18 (r27) | cross-compiled by `scripts/build_android.py`; every test and example **run on a device** (Meta Quest 3), NEON paths included |
| Windows ARM64 | clang-cl | syntax check of every source only |
| macOS (x64, ARM64) | AppleClang | supported by the build, **never built or run** (no machine) |

The current, dated state of each line is in [Validation.md](Validation.md).
