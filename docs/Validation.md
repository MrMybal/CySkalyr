# Validation

## How to run

```bash
python scripts/validate.py                    # policies + host matrix + install/consumer
python scripts/validate.py --wsl              # Windows host: also the Linux matrix in WSL (Ubuntu-24.04)
python scripts/validate.py --quick            # policies + one Release config + install
python scripts/validate.py --only clangcl     # only the configurations whose name contains "clangcl"
python scripts/build_android.py --run-tests   # Android ARM64: cross-build, then run on the connected device
python scripts/build.py --measurements        # also builds cyskalyr_measurements (run it from the build directory)
ctest --test-dir build/validate/<name>        # a single configuration, already built
```

`validate.py` builds every configuration in `build/validate/<name>` with warnings as errors, runs
`ctest`, installs a Release build to `build/install` and `build/install-shared`
(`build/install-linux*` for the WSL leg), then configures the out-of-tree consumer
`tests/consumer` with `find_package(CySkalyr 0.2 CONFIG REQUIRED)` under `/W4 /WX` or
`-Wall -Wextra -Wpedantic -Wconversion -Wshadow -Werror`, builds it and runs it.

### CySokl variants

CySokl's installed prefixes only export the Release configuration. The MSVC Debug CRT cannot link
a Release static library, and sanitizer builds want an instrumented CySokl: `scripts/build.py`
builds those variants **out of CySokl's tree**, in `build/deps/cysokl-<variant>/` of this
repository, from the sources of the sibling checkout (read only: `git status` of CySokl stays
clean). The pre-installed prefixes are used for the Release configurations and for the
install + consumer step.

## Test inventory (CTest)

| Test | Jalon | Content |
|---|---|---|
| `cyskalyr_contracts` | 0 | CySokl linkage and version match, strict floating-point environment (no FMA contraction, in the test and in the library), error codes (0x8100 range), constants (bit patterns, relations, units), every scalar helper at compile time (`static_assert`, NaN included), rounding functions and `fmod` **bit for bit against the C library** (400 000 random bit patterns + edge values, per type), `mod` / `wrap` / `pingPong` properties, interpolation properties, ulp arithmetic against `nextafter`, angle helpers |
| `cyskalyr_scalar_math_regression` | 0 | `sqrt` on both paths against the C library (bit for bit); accuracy in ulps of every f32 function over a strided sweep of all 2^32 bit patterns; accuracy of every f64 function against `long double` (Linux) or the C library (Windows); 5 258 exact mpmath vectors; special values against the C library for all pairs of 34 special inputs; exact `pow` cases; compile-time results equal run-time results; cross-platform digests |
| `cyskalyr_simd_layer_regression` | 1 | every operation of `simd/Float4.h` against the same operation written lane by lane (300 000 random lane sets with special values): arithmetic, `sqrt`, `min` / `max` semantics (NaN, signed zeros), comparisons and masks, `select`, swizzles and shuffles, fixed-order horizontal sums, `dot3` / `dot4` / `cross3`, `mulAdd` without fusion; `load3` / `store3` / `load2` / `store2` on exact-size heap blocks (ASan) |
| `cyskalyr_linear_algebra_regression` | 1 | layout contracts and every vector operation at compile time (`static_assert`, frame handedness included); **Vec4 at run time (SIMD) equals the compile-time results** on 96 generated cases per operation, and equals scalar reference formulas on 200 000 random inputs with special values; dot / cross identities, normalisation accuracy, `normalizeOr` degenerate cases, geometry helpers, i32 and f64 vectors, hashing (`HashMap<IVec3, int>`), stable type names |
| `cyskalyr_rotation_and_matrix_regression` | 2 | conventions at compile time (sense of rotation, `a * b` applies `b` first, column vectors, Rotator signs and order, exact cardinal angles, layouts); **f32 run-time results (SIMD) equal the compile-time results** for 21 operations on 48 generated cases, and equal the documented scalar formulas on 100 000 random inputs; quaternion algebra against matrices, every branch of matrix -> quaternion, axis-angle and shortest-arc, slerp / nlerp (constant speed, shortest path), Rotator against its definition and against Unreal's closed form, gimbal lock, `sinCosDegrees`, matrix inverses (general, affine, rigid) and singular-matrix reporting, Transform composition against matrices, f64 world transforms 10 million km from the origin |
| `cyskalyr_conventions_regression` | 2 | `lookBasis` / `lookRotation` / `lookAt` / `viewMatrix` (view space is the camera frame), reversed-depth perspective with and without far plane (depth 1 on the near plane, `near / distance` beyond, field-of-view edges on the screen edges, `ClipSpaceY`), orthographic, depth precision at 10 km; frames glTF / Unity / Blender: axis mapping, handedness, units, and "converting commutes with rotating / transforming" |
| `cyskalyr_geometry_regression` | 3 | shapes at compile time (layouts, empty box as the neutral element, plane winding, exact ray casts); `Aabb` / `Sphere` operations against brute force on random points, `Sphere::fromPoints` always containing its points (radius measured against the optimum); closest points (plane, segment, ray, triangle, pair of segments) against sampled candidates and independent constructions; **oriented boxes: the 15 separating axes against an independent reference** (an edge of one box meets the other, evaluated on slightly grown and shrunk boxes: 20 000 random pairs); ray casts against plane / sphere / box / oriented box / triangle checked by re-evaluating the hit point, degenerate rays (parallel to a face, origin inside, grazing); frustum planes extracted from reversed-depth projections (finite and infinite far plane, both `ClipSpaceY`), against the clip-space definition on random points |
| `cyskalyr_lwc_regression` | 3 | world f64 to camera f32: error of at most 0.5 ulp of the relative vector at 1e12 cm and beyond, against up to 984 m when the subtraction is done in f32; camera-relative matrices and transforms; **bounds rounded outward** (the f32 box / sphere contains the f64 one, checked exactly); floating origin: exact shifts with power-of-two cells, rebasing without drift, resolution helpers |
| `cyskalyr_engine_tools_regression` | 7 | pixels, `worldToScreen`, `screenToWorld` and `screenRay` on the three projections and both clip-space Y directions (round trips, orientation, ray origin on the near plane, back to f64 world space); `decompose` / `tryDecompose` (rebuilt matrix, mirrors, zero scales, shear, non-finite input); `closestPoints(segment, triangle | box)` against a minimisation; the ten sphere and capsule sweeps and the box sweep against root finding on the gap between the shapes, in f64 and f32 (hit / miss, time, contact point, normal); `intersect(ray, capsule)`; closed-form cases at compile time; a cross-platform digest |
| `cyskalyr_random_and_extras_regression` | 5 | random distributions: ranges, then mean, variance and higher moments within five standard errors on 400 000 samples (uniform, normal, exponential), directions uniform over the circle, the sphere (ten equal-area bands, eight octants), the hemisphere, the cone (uniform in solid angle) and the cosine-weighted hemisphere, rotations uniform over the 3-sphere, points uniform in boxes, balls, triangles and segments, the 24 orders of a four-element shuffle equally often, weighted choice; digests of 2 000 rounds of every distribution for `Pcg32` and `Xoshiro256`; compile time equals run time. `Half`: all 65 536 values exact and round-tripping, float to half against an independent reference on every 1021st of the 2^32 floats and around every tie (all 2^32 with `CYSKALYR_TEST_EXHAUSTIVE=1`). Colours: sRGB curves against their definition in f64, monotonic, inverse of each other, **all 256 byte values round-trip**, HSV, premultiplication. Easing: the 30 functions exact at 0 and 1, relations between In / Out / InOut, monotonic families, continuity, f32 against f64. Splines: Bezier against De Casteljau, derivatives against finite differences, Hermite and Catmull-Rom end conditions |
| `cyskalyr_example_*` (3) | 6 | the programs of `examples/` return 0 only if their own checks pass (kernel against one-element function on 10 000 boxes, conventions, a cross-platform digest) |
| `cyskalyr_kernel_parity_regression` | 4 | every batch kernel on **every tier the machine can run**, forced in turn with `cysokl::setMaxCpuBackend`, against the one-element functions: 0 ulp, for every length from 0 to 67 plus 127 to 4099, five offsets, in place or not, on data with zeros of both signs, denormals, huge values, infinities and NaN; culling with points placed on the frustum planes; canaries after every output and exact-size inputs; digests of the expected results; dispatch follows CySokl; four threads running kernels while the tier is switched **Jalon 7:** the same kernels with `KernelArithmetic::Fused` against their fused formulas written with `std::fma` (0 ulp on the tiers that have a fused multiply-add, the exact results on the others), a digest, and a bound on the distance to the exact results |
| `cyskalyr_kernel_symbols` | 4 | object files of `src/kernels/`: each exports only its table accessor; no fused multiply-add instruction; 256-bit registers only in the AVX2 / AVX-512 units, 512-bit only in the AVX-512 unit **Jalon 7:** fused multiply-add instructions required in the three fused units (`Kernels*Fma.cpp`), still forbidden in the exact ones |
| `cyskalyr_no_exceptions_smoke` | 0 to 7 | the public API compiled with `-fno-exceptions -fno-rtti` / `/EHs-c- /GR-` |
| `cyskalyr_header_hygiene` | 0 | no OS header in `include/cyskalyr/`; intrinsics only under `include/cyskalyr/simd/` |
| `cyskalyr_header_check` (build) | 0 | every public header compiled alone, twice, without exceptions or RTTI, warnings as errors |

The library target itself is always compiled without exceptions and without RTTI.

## Jalon 0 — 2026-11-29

Machine: AMD Ryzen 9 7900X, Windows 10 LTSC 21H2 + WSL2 Ubuntu 24.04. `python scripts/validate.py --wsl`:
**every step passes.**

| Configuration | Compiler | Result |
|---|---|---|
| `msvc-debug` | MSVC 19.40 (VS 2022), `/W4 /WX`, CySokl Debug built in `build/deps` | 4/4 tests pass |
| `msvc-release` | MSVC 19.40 | 4/4 pass |
| `msvc-asan` | MSVC 19.40 `/fsanitize=address`, instrumented CySokl | 4/4 pass |
| `msvc-shared-debug` | MSVC 19.40, `cyskalyrd.dll` + `cysokld.dll` | 4/4 pass |
| `clangcl-release` | clang-cl 19.1.5, `-Wconversion -Wsign-conversion -Wshadow -Wold-style-cast` | 4/4 pass |
| `clangcl-asan-ubsan` | clang-cl 19.1.5 ASan + UBSan (`-fno-sanitize-recover=all`) | 4/4 pass |
| `clangcl-shared-asan-ubsan` | clang-cl 19.1.5, DLLs + ASan + UBSan | 4/4 pass |
| `g++-debug` | GCC 13.3, `-Wall -Wextra -Wpedantic -Wconversion -Wsign-conversion -Wshadow -Wold-style-cast -Wdouble-promotion ... -Werror` | 4/4 pass |
| `g++-release` | GCC 13.3 `-O3` | 4/4 pass |
| `g++-asan-ubsan` | GCC 13.3 ASan + UBSan | 4/4 pass |
| `g++-tsan` | GCC 13.3 ThreadSanitizer | 4/4 pass |
| `g++-shared-asan-ubsan` | GCC 13.3, `libcyskalyr.so` + `libcysokl.so`, ASan + UBSan | 4/4 pass |
| `g++-shared-tsan` | GCC 13.3, shared libraries + TSan | 4/4 pass |
| install + consumer (static) | MSVC (`build/install`) and GCC (`build/install-linux`) | `find_package(CySkalyr 0.1 CONFIG REQUIRED)` finds CySokl through `find_dependency`; the consumer runs and its own flags keep the floating-point environment strict |
| install + consumer (shared) | MSVC (`build/install-shared`) and GCC (`build/install-linux-shared`) | DLL / .so installed, `CYSKALYR_SHARED` and `CYSOKL_SHARED` propagated, consumer runs |
| Windows ARM64 (syntax) | clang-cl 19 `--target=aarch64-pc-windows-msvc /Zs /W4 /WX` | every source and test compiles (nothing linked or run) |
| policies | — | no OS header in the public API, intrinsics confined to the SIMD layer, no `CY_*` / `CYSOKL_*` macro redefined, no `-march=native`, no fast-math, no download, empty `third_party/manifest.json`, generated tables up to date |

**Not covered on this machine** (at the time of Jalon 0): macOS; Linux Clang (`clang++` was not
installed in the WSL distribution; covered since 0.2.0, see below); Android / NEON execution
(covered since Jalon 6); running on Windows ARM64.

### Accuracy of the elementary functions

f32 functions: error in ulps against the C library evaluated in f64, strided sweep of all bit
patterns (8.4 million inputs per function; 6 million random pairs for the two-argument ones).
f64 functions: error against `long double` (GCC, x86-64 Linux, 64-bit mantissa), 2 to 3 million
inputs per function, including arguments next to multiples of pi/2, values up to 2^1023, and `pow`
with a base next to 1 and exponents up to 2^44.

| Function | f32, max error (ulp) | f64, max error (ulp) |
|---|---|---|
| `sqrt` | 0 (correctly rounded, both paths) | 0 (correctly rounded, both paths) |
| `sin` | 0.5000 | 0.7715 |
| `cos` | 0.5000 | 0.7900 |
| `tan` | 0.5000 | 0.5889 |
| `asin` | 0.5000 | 0.5029 |
| `acos` | 0.5000 | 0.5020 |
| `atan` | 0.5000 | 0.5015 |
| `atan2` | 0.5000 | 0.5015 |
| `exp` | 0.5000 | 0.6714 |
| `log` | 0.5000 | 0.8027 |
| `pow` | 0.5000 | 0.6602 |

Exact vectors (mpmath, 3000 bits, `tests/MathReferenceVectors.h`), identical results on MSVC,
clang-cl and GCC: all 2 563 f32 vectors are correctly rounded; of the 2 695 f64 vectors, 2 663 are
correctly rounded and the other 32 are one representable value away.

On Windows the f64 functions are compared with the C library's own f64 results (no wider type
exists): at most one representable value apart, for every function.

### Identical results across toolchains

The digests of `ResultsAreIdenticalOnEveryPlatform` (23 functions, 40 000 inputs each, fixed
seeds) are the same on MSVC 19.40, clang-cl 19.1.5 and GCC 13.3, in Debug, Release and sanitizer
builds, with static and shared libraries: the functions give the same bits everywhere they were
run.

### Findings worth knowing

- **MSVC constant evaluation and NaN**: MSVC 19.40 evaluates `a < b` and `a <= b` to true when an
  operand is NaN, at compile time only. The headers write ordered comparisons with `>` / `>=`
  only; compile-time NaN checks guard the rule (see [SimdAndDeterminism.md](SimdAndDeterminism.md)).
- **Clang constant evaluation and NaN**: Clang refuses to constant-evaluate an arithmetic
  operation whose result is NaN. Classification and rounding functions avoid such operations;
  purely arithmetic helpers cannot (like any hand-written `nan + 1`).
- **clang-cl contracts by default**: with `/arch:AVX2`, clang-cl fuses `a * b + c` even under
  `/fp:precise`, and ignores `-ffp-contract=off` unless it is spelled `/clang:-ffp-contract=off`
  (the form CySkalyr uses and propagates). MSVC's `/fp:precise` does not contract.
- **clang-cl and RTTI**: `/GR-` only removes the RTTI data; `/clang:-fno-rtti` is needed to
  disable the feature.
- **The C library is not always right**: MSVC's f64 `pow` is off by up to 36 000 ulps when the
  base is next to 1 and the exponent is huge, and its `powf` returns 0 where the exact value
  rounds to the smallest subnormal. CySkalyr's results match mpmath in both cases.

## Jalon 1 — 2026-11-29

`python scripts/validate.py --wsl`: **every step passes**, with two more tests per configuration
(6 tests) and two more configurations.

| Scope | Result |
|---|---|
| `msvc-debug`, `msvc-release`, `msvc-asan`, `msvc-shared-debug`, `clangcl-release`, `clangcl-asan-ubsan`, `clangcl-shared-asan-ubsan` | 6/6 tests pass (inline backend: SSE2) |
| `g++-debug`, `g++-release`, `g++-asan-ubsan`, `g++-tsan`, `g++-shared-asan-ubsan`, `g++-shared-tsan` | 6/6 pass (inline backend: SSE2) |
| `msvc-release-scalar`, `g++-release-scalar` (`CYSKALYR_SIMD_FORCE_SCALAR=ON`) | 6/6 pass: the scalar fallback of `Float4` gives the same bits as the lane-by-lane reference, and Vec4 on top of it equals the compile-time results |
| install + `find_package` consumer (static and shared, MSVC and GCC) | pass; the consumer now also exercises Vec4 with its own flags |
| Windows ARM64 syntax check | pass: the **NEON** implementation of `Float4` compiles under `/W4 /WX` (not executed) |
| policies | pass (`<emmintrin.h>` / `<arm_neon.h>` appear only in `include/cyskalyr/simd/`) |

**Not verified**: the NEON backend has been compiled but never executed (no ARM64 device in this
run); it is covered by the same tests as soon as they run on ARM64. macOS and Linux Clang remain
unvalidated.

## Jalon 2 — 2026-11-29

`python scripts/validate.py --wsl`: **every step passes** (8 tests per configuration).

| Scope | Result |
|---|---|
| `msvc-debug`, `msvc-release`, `msvc-asan`, `msvc-shared-debug`, `msvc-release-scalar` | 8/8 tests pass |
| `clangcl-release`, `clangcl-asan-ubsan`, `clangcl-shared-asan-ubsan` | 8/8 pass |
| `g++-debug`, `g++-release`, `g++-asan-ubsan`, `g++-tsan`, `g++-shared-asan-ubsan`, `g++-shared-tsan`, `g++-release-scalar` | 8/8 pass |
| install + `find_package` consumer (static and shared, MSVC and GCC) | pass |
| Windows ARM64 syntax check, policies, generated tables | pass |

What the compile-time checks establish on all three compilers: the conventions of
[Conventions.md](Conventions.md) hold in constant expressions, and the scalar formulas are the
ones documented in the headers. What the run-time checks add: the SSE2 paths of `Quat`, `Mat4`,
`Mat3x4` and `Transform` give the same bits as those formulas, and so does the scalar fallback
(`*-release-scalar`).

**Not verified**: the NEON paths are compiled (ARM64 syntax check) but not executed. macOS and
Linux Clang remain unvalidated.

## Jalon 3 — 2026-11-29

`python scripts/validate.py --wsl`: **every step passes** (10 tests per configuration).

| Scope | Result |
|---|---|
| `msvc-debug`, `msvc-release`, `msvc-asan`, `msvc-shared-debug`, `msvc-release-scalar` | 10/10 tests pass |
| `clangcl-release`, `clangcl-asan-ubsan`, `clangcl-shared-asan-ubsan` | 10/10 pass |
| `g++-debug`, `g++-release`, `g++-asan-ubsan`, `g++-tsan`, `g++-shared-asan-ubsan`, `g++-shared-tsan`, `g++-release-scalar` | 10/10 pass |
| install + `find_package` consumer (static and shared, MSVC and GCC) | pass |
| Windows ARM64 syntax check, policies, generated tables | pass |

Measured (MSVC Release, identical on GCC):

| Quantity | Value |
|---|---|
| World f64 -> camera f32, 1e12 cm from the world origin | at most 0.500 ulp of the relative vector |
| Same subtraction done in f32 (what LWC avoids) | up to 984 m off |
| Model matrix built from an f64 transform | relative error 1.45e-07 of the rendered coordinates |
| `Sphere::fromPoints` (Ritter) | radius at most 1.398 x half the diameter of the set (optimum between 1 and 1.225) |

Finding worth knowing: the first reference written for the oriented-box test (distance between
the boxes by alternating projections) had not converged after 2 000 iterations on barely
overlapping pairs and reported a gap of 2e-4 where there is none (7e-14 after 200 000
iterations). The separating-axis code was right; the reference was replaced by an exact one
(an edge of one box meets the other).

**Not verified**: as before, NEON paths are compiled but not executed; macOS and Linux Clang
remain unvalidated. The shapes are scalar code (no SIMD path of their own): what the
`*-release-scalar` configurations add for this jalon is only the `Vec4` / `Mat4` code they call.

## Jalon 4 — 2026-11-29

`python scripts/validate.py --wsl`: **every step passes** (12 tests per configuration).

| Scope | Result |
|---|---|
| `msvc-debug`, `msvc-release`, `msvc-asan`, `msvc-shared-debug`, `msvc-release-scalar` | 12/12 tests pass |
| `clangcl-release`, `clangcl-asan-ubsan`, `clangcl-shared-asan-ubsan` | 12/12 pass |
| `g++-debug`, `g++-release`, `g++-asan-ubsan`, `g++-tsan`, `g++-shared-asan-ubsan`, `g++-shared-tsan`, `g++-release-scalar` | 12/12 pass |
| install + `find_package` consumer (static and shared, MSVC and GCC): calls a kernel and prints the tier (`kernels=avx512` here) | pass |
| Windows ARM64 syntax check (now with the NEON kernels and the dispatch), policies, generated tables | pass |

Tiers **executed** on this machine (Ryzen 9 7900X), under Windows and under WSL: scalar, SSE2,
SSE4.2, AVX2, AVX-512. All five return the same bits as the one-element functions, and the
digests of those results are the same with MSVC 19.40, clang-cl 19.1.5 and GCC 13.3:

| Kernel family | Digest of the expected results |
|---|---|
| transforms (points, vectors, clip positions) | `0xAF83FB852702F38A` |
| `Mat4` products | `0xE9EAD78B10BF7D95` |
| `Mat3x4` products | `0x2E97AB4E6300114F` |
| camera-relative positions | `0xC5C1E623292721FB` |
| culling (boxes and spheres) | `0xB5E0F0D9334342D0` |

Machine code of the kernel objects (MSVC and clang-cl with `dumpbin`, GCC with `objdump`): no
`vfmadd` / `vfmsub` / `vfnmadd` instruction anywhere; `ymm` registers in the AVX2 unit, `zmm` in
the AVX-512 unit, neither in the scalar, SSE2 and SSE4.2 units.

Findings worth knowing:

- GCC rejected the first tail loop of the scalar camera-relative kernel
  (`-Waggressive-loop-optimizations`, index `3 * i` proven to overflow for absurd counts); it is
  now written element by element.
- clang-cl needs `/clang:-ffp-contract=off` on the kernel units as everywhere else: `/arch:AVX2`
  enables FMA and clang contracts by default. The machine-code check would catch a regression.

**Not verified**: the NEON kernels are compiled (ARM64 syntax check with clang-cl) but **never
executed**: no ARM64 machine here. Their parity with the scalar reference is therefore expected
from the shared source (`KernelsImpl.inl`) but not measured. Performance is not measured yet
(Jalon 6). macOS and Linux Clang remain unvalidated.

## Jalon 5 — 2026-11-29

`python scripts/validate.py --wsl`: **every step passes** (13 tests per configuration), on the
same 15 configurations as Jalon 4, plus install + consumer and the Windows ARM64 syntax check.

| Check | Result |
|---|---|
| f32 to `Half`, **all 2^32 floats** and every tie (`CYSKALYR_TEST_EXHAUSTIVE=1`, MSVC Release, 144 s) | 4 295 094 272 conversions, 0 difference with the reference |
| `Half` to f32, all 65 536 values | exact |
| sRGB curves against their definition evaluated in f64 | at most 2.98e-08 (half an f32 ulp near 1) |
| sRGB byte round trip `toSrgb8(toLinear(c)) == c` | all 256 values of every channel |
| Statistical checks (fixed seeds, bound = five standard errors) | all within bounds |

Digests, identical with MSVC 19.40, clang-cl 19.1.5, GCC 13.3 and NDK Clang 18 on ARM64:

| Stream | Digest |
|---|---|
| 2 000 rounds of every distribution, `Pcg32` seed 2026 | `0x3AF35932F2090377` |
| same, `Xoshiro256` seed 2026 | `0x856BA1FAE019D120` |
| sRGB curves (4 097 points) and decoded bytes | `0xCBB1A2AE26EF749C` |
| the 30 easing functions, 4 097 points each, f64 and f32 | `0xF556DD3262841EDC` |

Findings worth knowing:

- The sRGB curves were first written in f32 (`pow` in f32): `srgbToLinear(1.0f)` was not exactly
  1 because `(1 + 0.055) / 1.055` is not exactly 1 in f32. They are now evaluated in f64 and
  rounded once, which makes the end points exact and the byte round trip hold for all values.
- GCC warns on `usize += condition ? 0 : 1` (sign conversion) where MSVC and clang-cl do not:
  check a new test with GCC before running the whole matrix.

**Not verified**: the statistical checks establish moments and coarse histograms, not a full
goodness-of-fit (no Kolmogorov-Smirnov or spectral test); the quality of the random bits is that
of CySokl's generators.

## Jalon 6 — 2026-11-29

`python scripts/validate.py --wsl`: **every step passes** (16 tests per configuration: the 13
of Jalon 5 and the three examples), `cyskalyr_measurements --quick` runs in the Release
configurations.

| Scope | Result |
|---|---|
| `msvc-debug`, `msvc-release`, `msvc-asan`, `msvc-shared-debug`, `msvc-release-scalar` | 16/16 tests pass |
| `clangcl-release`, `clangcl-asan-ubsan`, `clangcl-shared-asan-ubsan` | 16/16 pass |
| `g++-debug`, `g++-release`, `g++-asan-ubsan`, `g++-tsan`, `g++-shared-asan-ubsan`, `g++-shared-tsan`, `g++-release-scalar` | 16/16 pass |
| install + `find_package` consumer (static and shared, MSVC and GCC) | pass |
| Windows ARM64 syntax check, policies, generated tables | pass |
| **Android ARM64** (`python scripts/build_android.py --run-tests --measure`, NDK r27, Clang 18.0.3) | cross-compiled, kernel objects checked on the host, **15/15 programs pass on the device** |

### ARM64, executed for the first time

Device: Meta Quest 3 (Qualcomm SXR2230P, Android 14). The 11 test programs, the 3 examples and
the measurement program run from `/data/local/tmp/cyskalyr`, which the script removes afterwards.

- The NEON inline layer (`Float4`) and the NEON batch kernels return the same bits as the scalar
  code: `cyskalyr_simd_layer_regression`, the SIMD-against-compile-time checks of the linear
  algebra tests and `cyskalyr_kernel_parity_regression` (tiers scalar and neon) all pass.
- **Every digest is the same as on x86-64**: the 23 digests of the elementary functions, the
  five kernel digests, the distribution, colour and easing digests, the digest of the random
  example. The f64 accuracy measured there against a 128-bit `long double` (sin 0.7717, cos
  0.7898, tan 0.5891, log 0.8028 ulp) confirms the figures obtained on x86-64.

Finding worth knowing: the first run on the device failed one check, the culling digest. The
library was not involved: the test drew several random numbers inside the argument list of one
call (`Rotator::fromDegrees(random(), random(), random())`), and C++ leaves the evaluation order
of arguments unspecified: MSVC, clang-cl and GCC evaluate from right to left, Android's Clang
from left to right, so the test built different cameras there. A stage-by-stage comparison
(inputs, quaternion, view, projection, product, planes, closest points, distances, booleans)
gave identical digests on both platforms once the inputs were the same. The tests now draw one
random number per statement (rule 9 of `ExecutionPlan.md`, section 7).

### Speed of the batch kernels

`cyskalyr_measurements`, nanoseconds per element, 4096 elements per call (arrays in cache). The
"plain loop" calls the one-element function, which already uses the 128-bit inline stage. The
scalar tier is the reference implementation, never selected on these machines.

Windows 10, MSVC 19.40, AMD Ryzen 9 7900X 12-Core Processor:

| Kernel | plain loop | scalar | sse2 | avx2 | avx512 | best speed-up |
|---|---|---|---|---|---|---|
| `transformPoints (Mat3x4, AoS)` | 1.82 | 1.20 | 0.49 | 0.32 | 0.32 | x5.7 |
| `transformPoints (Mat3x4, SoA)` | 1.45 | 1.17 | 0.30 | 0.16 | 0.16 | x9.1 |
| `transformVectors (Mat3x4, AoS)` | 1.71 | 1.04 | 0.45 | 0.29 | 0.29 | x5.9 |
| `transformPointsToClip (Mat4)` | 1.13 | 1.51 | 0.61 | 0.42 | 0.42 | x2.7 |
| `multiply (Mat4 * Mat4[])` | 4.27 | 10.46 | 2.60 | 1.69 | 1.70 | x2.5 |
| `multiply (Mat3x4 * Mat3x4[])` | 2.58 | 6.39 | 2.24 | 1.78 | 1.75 | x1.5 |
| `worldToCameraRelative (AoS)` | 0.97 | 0.57 | 0.29 | 0.21 | 0.21 | x4.6 |
| `cullAabbs` | 4.38 | 5.74 | 1.43 | 0.68 | 0.64 | x6.8 |
| `cullSpheres` | 2.10 | 3.68 | 0.90 | 0.45 | 0.39 | x5.4 |

Linux (WSL 2, same machine), GCC 13.3:

| Kernel | plain loop | scalar | sse2 | avx2 | avx512 | best speed-up |
|---|---|---|---|---|---|---|
| `transformPoints (Mat3x4, AoS)` | 0.53 | 0.53 | 0.56 | 0.35 | 0.35 | x1.5 |
| `transformPoints (Mat3x4, SoA)` | 1.66 | 1.12 | 0.33 | 0.29 | 0.45 | x5.7 |
| `transformVectors (Mat3x4, AoS)` | 0.46 | 0.47 | 0.50 | 0.32 | 0.32 | x1.4 |
| `transformPointsToClip (Mat4)` | 0.75 | 0.58 | 0.67 | 0.47 | 0.47 | x1.6 |
| `multiply (Mat4 * Mat4[])` | 3.24 | 2.83 | 2.83 | 1.91 | 1.91 | x1.7 |
| `multiply (Mat3x4 * Mat3x4[])` | 2.33 | 4.83 | 2.49 | 1.97 | 1.97 | x1.2 |
| `worldToCameraRelative (AoS)` | 0.34 | 0.34 | 0.32 | 0.24 | 0.26 | x1.4 |
| `cullAabbs` | 3.79 | 6.13 | 1.69 | 0.77 | 0.57 | x6.6 |
| `cullSpheres` | 1.83 | 3.95 | 1.01 | 0.51 | 0.37 | x4.9 |

Android 14, NDK Clang 18, Qualcomm SXR2230P (Meta Quest 3):

| Kernel | plain loop | scalar | neon | best speed-up |
|---|---|---|---|---|
| `transformPoints (Mat3x4, AoS)` | 1.51 | 1.52 | 1.76 | x1.0 |
| `transformPoints (Mat3x4, SoA)` | 1.19 | 1.18 | 1.19 | x1.0 |
| `transformVectors (Mat3x4, AoS)` | 1.36 | 1.37 | 1.36 | x1.0 |
| `transformPointsToClip (Mat4)` | 2.17 | 2.13 | 2.16 | x1.0 |
| `multiply (Mat4 * Mat4[])` | 7.79 | 6.81 | 6.71 | x1.2 |
| `multiply (Mat3x4 * Mat3x4[])` | 7.60 | 10.84 | 6.10 | x1.2 |
| `worldToCameraRelative (AoS)` | 1.37 | 1.28 | 0.96 | x1.4 |
| `cullAabbs` | 17.76 | 23.18 | 6.06 | x2.9 |
| `cullSpheres` | 3.61 | 6.83 | 3.04 | x1.2 |

Reading:

- On x86-64 with MSVC the kernels are worth using everywhere: about x5 to x9 on points and
  culling with AVX2 or AVX-512, x1.5 to x2.5 on matrix products.
- With GCC the gain is smaller wherever GCC vectorises the plain loop by itself (interleaved
  points, camera-relative positions: x1.4 to x1.5; matrix products: x1.2 to x1.7), and stays
  large on separate arrays and culling (x5 to x7). The separate-array row of the Linux table was
  measured in an unfavourable placement of its arrays (0.29 / 0.45 ns, against 0.12 ns in the
  best placement, next table): what `std::vector` gives is not always the best case.
- SSE4.2 equals SSE2 (same algorithm). AVX-512 equals AVX2 on interleaved arrays and matrices
  (same 256-bit code) and is ahead on culling; this Zen 4 executes 512-bit instructions as two
  256-bit halves, an Intel core with full-width units may gain more.
- On the ARM64 device the NEON kernels are **not** faster than the plain loop, except for box
  culling: Clang vectorises the loop and the scalar tier by itself. They are not slower either,
  apart from interleaved points (`vld3q` / `vst3q`), a known follow-up.
- Compilers differ on the scalar tier and on the plain loop (GCC and Clang vectorise them, MSVC
  less), which is why the speed-up column varies between tables.

### Sensitivity to the placement of the arrays

Best and worst time over about a hundred placements of the input and output arrays (six
alignments, output from 0 to 256 bytes after a multiple of 64 KiB from the input). The cause is
described in [SimdAndDeterminism.md](SimdAndDeterminism.md), section 6.

| Machine, tier | `Mat4` product | points SoA | points AoS | to clip | camera-relative |
|---|---|---|---|---|---|
| Windows, sse2 | 2.46 .. 2.74 | 0.29 .. 0.55 | 0.48 .. 0.76 | 0.61 .. 0.64 | 0.29 .. 0.32 |
| Windows, avx2 | 1.46 .. 2.45 | 0.13 .. 0.62 | 0.31 .. 0.51 | 0.42 .. 0.46 | 0.21 .. 0.24 |
| Windows, avx512 | 1.46 .. 2.50 | 0.11 .. 0.63 | 0.31 .. 0.52 | 0.42 .. 0.46 | 0.19 .. 0.24 |
| Linux, sse2 | 2.65 .. 2.87 | 0.30 .. 0.42 | 0.50 .. 0.58 | 0.63 .. 0.67 | 0.30 .. 0.36 |
| Linux, avx2 | 1.80 .. 1.91 | 0.12 .. 0.58 | 0.34 .. 0.38 | 0.46 .. 0.47 | 0.23 .. 0.26 |
| Linux, avx512 | 1.81 .. 1.91 | 0.12 .. 0.61 | 0.34 .. 0.38 | 0.46 .. 0.47 | 0.21 .. 0.28 |
| Android, neon | 6.69 .. 7.74 | 1.21 .. 1.48 | 1.48 .. 1.75 | 2.14 .. 2.49 | 0.96 .. 1.11 |

Before the matrix kernels were restricted to 16-byte memory accesses, the worst `Mat4` product
was 6.6 ns (AVX2) and 8.0 ns (AVX-512) on the Windows machine.

### Elementary functions against the C library

Nanoseconds per call, inputs spread over a few periods / decades. The C library is neither
reproducible across platforms nor usable at compile time; this is the price of both.

| Function | Windows MSVC: ours / C library (ns) | Linux GCC | Android ARM64 Clang |
|---|---|---|---|
| `sin` f32 | 13.3 / 2.9 (x4.7) | 5.1 / 2.5 (x2.0) | 14.7 / 8.8 (x1.7) |
| `cos` f32 | 13.2 / 2.5 (x5.2) | 4.5 / 2.7 (x1.6) | 13.6 / 8.9 (x1.5) |
| `tan` f32 | 17.0 / 3.1 (x5.4) | 8.3 / 8.2 (x1.0) | 22.1 / 11.7 (x1.9) |
| `asin` f32 | 7.1 / 3.2 (x2.2) | 7.8 / 3.8 (x2.1) | 17.6 / 10.2 (x1.7) |
| `atan` f32 | 5.0 / 3.0 (x1.7) | 6.0 / 3.8 (x1.6) | 12.0 / 10.7 (x1.1) |
| `atan2` f32 | 6.8 / 5.1 (x1.3) | 6.2 / 7.3 (x0.8) | 13.2 / 19.1 (x0.7) |
| `exp` f32 | 9.2 / 1.7 (x5.4) | 10.1 / 2.5 (x4.0) | 23.3 / 4.2 (x5.6) |
| `log` f32 | 10.4 / 2.2 (x4.6) | 10.1 / 2.5 (x4.0) | 28.6 / 4.2 (x6.9) |
| `pow` f32 | 32.8 / 4.0 (x8.2) | 32.6 / 3.2 (x10.0) | 75.1 / 9.1 (x8.2) |
| `sqrt` f32 | 0.9 / 0.9 (x1.0) | 1.0 / 1.0 (x1.0) | 0.8 / 0.8 (x1.0) |
| `sin` f64 | 11.0 / 3.0 (x3.6) | 8.9 / 6.7 (x1.3) | 24.3 / 14.9 (x1.6) |
| `cos` f64 | 10.8 / 3.2 (x3.4) | 8.7 / 6.8 (x1.3) | 23.4 / 15.1 (x1.5) |
| `tan` f64 | 29.8 / 5.5 (x5.4) | 27.6 / 7.4 (x3.7) | 56.3 / 23.6 (x2.4) |
| `asin` f64 | 44.8 / 4.4 (x10.2) | 42.7 / 4.4 (x9.7) | 89.0 / 13.7 (x6.5) |
| `atan` f64 | 44.2 / 3.2 (x13.9) | 28.4 / 6.3 (x4.5) | 62.5 / 13.8 (x4.5) |
| `exp` f64 | 7.8 / 2.3 (x3.5) | 9.1 / 3.9 (x2.4) | 20.8 / 5.7 (x3.7) |
| `log` f64 | 7.8 / 2.9 (x2.7) | 7.9 / 3.5 (x2.3) | 23.8 / 5.4 (x4.4) |
| `pow` f64 | 59.1 / 11.5 (x5.2) | 62.0 / 7.8 (x8.0) | 115.1 / 15.9 (x7.3) |

### Other operations

| Operation (ns) | Windows MSVC | Linux GCC | Android ARM64 |
|---|---|---|---|
| `Mat4 * Mat4` | 4.0 | 3.4 | 8.1 |
| `inverse(Mat4)` | 16.7 | 9.6 | 35.4 |
| `Quat * Quat` | 1.8 | 1.6 | 4.8 |
| `rotate(Quat, Vec3)` | 6.3 | 1.9 | 9.0 |
| `slerp(Quat, Quat)` | 37.5 | 37.3 | 89.0 |
| `Transform * Transform` | 5.7 | 4.2 | 16.1 |
| `onUnitSphere` | 21.8 | 17.2 | 25.4 |
| `randomRotation` | 41.1 | 33.3 | 48.9 |
| `normal` | 29.8 | 25.0 | 47.2 |
| `f32 -> Half -> f32` | 2.3 | 2.2 | 4.3 |
| `toSrgb8(toLinear(Color8))` | 361.1 | 386.8 | 781.0 |

`toSrgb8(toLinear(...))` evaluates six f64 `pow`: for whole images, build a 256-entry table.

### What is verified at the end of Jalon 6

- Bit-exact results across MSVC, clang-cl, GCC and NDK Clang, x86-64 (scalar, SSE2, SSE4.2,
  AVX2, AVX-512) and ARM64 (scalar, NEON), compile time and run time.
- Accuracy: f32 functions 0.5000 ulp over all 2^32 inputs; f64 functions below 0.81 ulp on the
  sampled sweeps; `Half` conversion over all 2^32 inputs.
- Memory safety and data races: AddressSanitizer + UBSan (MSVC, clang-cl, GCC), ThreadSanitizer
  (GCC), static and shared builds.
- Packaging: install, `find_package` consumer, static and shared, Windows and Linux; Android
  package installed to `build/install-android-arm64-v8a`.

### What is not verified

- **macOS**: never built (no machine). **Linux Clang**: not installed in the WSL distribution;
  the only Itanium-ABI Clang that ran the tests is Android's.
- **Windows ARM64**: syntax check only (no ARM64 MSVC libraries, no machine).
- **ARM64 under sanitizers**, and ARM64 devices other than the one above.
- **Android shared build**: `build_android.py --shared` exists and was not run in this session.
- **AVX-512 on Intel**: only AMD Zen 4 was measured; relative speeds of the tiers may differ.
- The sanitizer configurations run the sampled sweeps with 16 times fewer samples.

## Jalon 7 — 2026-11-30

Engine tools (picking, matrix decomposition, swept tests) and fused arithmetic on request.
`python scripts/validate.py --wsl`: **every step passes** (17 tests per configuration: the 16 of
Jalon 6 and `cyskalyr_engine_tools_regression`).

| Scope | Result |
|---|---|
| `msvc-debug`, `msvc-release`, `msvc-asan`, `msvc-shared-debug`, `msvc-release-scalar` | 17/17 tests pass |
| `clangcl-release`, `clangcl-asan-ubsan`, `clangcl-shared-asan-ubsan` | 17/17 pass |
| `g++-debug`, `g++-release`, `g++-asan-ubsan`, `g++-tsan`, `g++-shared-asan-ubsan`, `g++-shared-tsan`, `g++-release-scalar` | 17/17 pass |
| install + `find_package` consumer (static and shared, MSVC and GCC), now calling a fused kernel, a sweep and a decomposition | pass |
| Windows ARM64 syntax check, policies, generated tables | pass |
| **Android ARM64** (`python scripts/build_android.py --run-tests --measure`, NDK r27, Clang 18.0.3, Meta Quest 3) | cross-compiled, kernel objects checked on the host (fused units included), **16/16 programs pass on the device** |
| `python scripts/build.py` with no `--compiler` (clang++ targeting Windows, outside the matrix) | 17/17 pass, after the fix described below |

Order of the runs, for the record: the full matrix passed twice (before and after the two fixes
listed under "Findings"). One constant of the new test was then tightened (the f64 tolerance of
the sweeps, from 1e-6 to 1e-9, the measured error being 1e-12); after that change
`validate.py --quick --wsl` (policies, `msvc-release`, `g++-release`, the four install + consumer
steps) and the Android run on the device were repeated, not the whole matrix. The other
configurations run the same test on fewer samples.

Digests, identical with MSVC 19.40, clang-cl 19.1.5, clang++ 19.1.5, GCC 13.3 and NDK Clang 18 on ARM64:

| Stream | Digest |
|---|---|
| 3 000 rounds of the eleven sweeps, two closest-point queries, a decomposition and a picking ray, in f32 | `0xF14F37F211D0B339` |
| fused kernels (`KernelArithmetic::Fused`): transforms, products and culling masks | `0x1DF7A5E827A606CA` |

The digests of the earlier milestones are unchanged: adding the fused units did not move one bit
of an exact result.

### Screen, decomposition, distances

| Check | f64 | f32 |
|---|---|---|
| point -> pixel -> point (`worldToScreen`, `screenToWorld`), relative to the distance | 6.5e-16 | 1.7e-05 |
| distance from the point to the ray of its pixel (`screenRay`) | 1.0e-15 | 7.8e-06 |
| ray origin on the near plane | 6.5e-16 | 6.5e-04 |
| matrix rebuilt from its decomposition, relative to its largest scale (scales over seven binary orders of magnitude, mirrors included) | 1.0e-15 | 5.2e-07 |
| `closestPoints(segment, triangle)` against a minimisation (883 crossing, 39117 apart), in cm | 4.7e-14 | 1.1e-05 |
| `closestPoints(segment, box)` against a minimisation (2092 crossing, 37908 apart), in cm | 4.3e-14 | 1.0e-05 |
| `intersect(ray, capsule)` against root finding (5383 hits, 18262 misses), in cm over up to 400 cm | 6.9e-12 | 2.3e-03 |

The three projections (infinite, finite far plane, orthographic) and both clip-space Y directions
are covered; "to the right is a larger pixel x, above is a smaller pixel y" is checked on every
sample. The f32 figure for the near plane comes from the orthographic projection, whose near
plane is `far - (far - near)` with a far plane up to 9 000 times further than the near one.

`decompose` is also checked on every combination of zero scales (finite result, unit rotation,
same matrix), on sheared matrices (the X axis keeps its direction, `tryDecompose` refuses them)
and on non-finite and non-affine input.

### Swept tests against an independent reference

The gap between two convex shapes in translation is a convex function of time. The reference
finds its first zero in f64 by a ternary search for the minimum followed by a bisection, using
only the static distance functions; it shares no code with the closed-form sweeps. Shapes are
1 to 30 cm in size, displacements up to a few hundred centimetres. Cases closer than 1e-3 cm (f64)
or 0.1 cm (f32) to changing their answer (grazing paths, contacts at the very end of the move)
are not compared: their answer legitimately depends on the last bits.

| Pair | hits / misses compared | time error f64 | time error f32 | contact error f64 (cm) | contact error f32 (cm) |
|---|---|---|---|---|---|
| sphere / plane | 13133 / 10865 | 3.7e-15 | 4.8e-06 | 4.0e-14 | 2.1e-05 |
| sphere / sphere | 2844 / 21156 | 5.1e-14 | 4.5e-06 | 4.8e-13 | 3.0e-04 |
| sphere / capsule | 3789 / 20211 | 3.6e-14 | 5.7e-06 | 8.5e-13 | 4.2e-04 |
| sphere / box | 6719 / 17279 | 2.2e-14 | 6.4e-06 | 9.9e-13 | 7.2e-04 |
| sphere / triangle | 4008 / 19990 | 9.1e-14 | 1.3e-05 | 1.4e-12 | 1.0e-03 |
| capsule / plane | 14251 / 9747 | 3.7e-15 | 1.9e-06 | 3.7e-14 | 2.2e-05 |
| capsule / sphere | 3800 / 20199 | 2.1e-14 | 5.1e-06 | 4.7e-13 | 2.1e-04 |
| capsule / capsule | 4982 / 19016 | 9.9e-14 | 9.8e-06 | 1.0e-12 | 3.4e-04 |
| capsule / box | 4046 / 7954 | 3.9e-14 | 7.1e-06 | 1.6e-12 | 6.2e-04 |
| capsule / triangle | 3407 / 12593 | 2.1e-14 | 9.2e-06 | 1.2e-12 | 5.2e-04 |
| box / box | 9171 / 14756 | 1.8e-15 | below 2e-3 (checked) | on both boxes within 1e-6 | - |

**No disagreement on hit / miss** in any compared case. "Contact error" is how far the reported
point is from the obstacle's surface and from the moving shape's surface at the reported time,
and how far the normal is from pointing at the moving shape's core.

### Fused arithmetic: what it changes and what it brings

- On the tiers with a fused multiply-add (AVX2 and AVX-512 on x86-64, NEON on the Android device)
  every kernel returns the bits of its fused formula written with `std::fma`: 0 ulp, for twenty
  array lengths from 0 to 1 000, in place and not, with special values in the inputs.
- On the tiers without one (scalar, SSE2, SSE4.2, and scalar on ARM64) `Fused` returns the exact
  results, bit for bit.
- The same digest comes out of the AVX2, AVX-512 and NEON kernels and of the five toolchains
  above: the fused mode is reproducible among the machines that have the instruction.
- Against the exact arithmetic, on values of ordinary magnitude: 299 results of 1 490 differ
  (20 %), by at most 2.66 rounding errors of the terms of the sum.
- `cyskalyr_kernel_symbols` now requires fused multiply-add instructions in the three fused units
  and still forbids them in the six exact ones.

Speed, `cyskalyr_measurements`, 4 096 elements per call (1 024 matrices), same machines as Jalon 6:

| Kernel (ns per element: exact, fused) | Windows MSVC, avx2 | Windows MSVC, avx512 | Linux GCC, avx2 | Linux GCC, avx512 | Android Clang, neon |
|---|---|---|---|---|---|
| `transformPoints (Mat3x4, AoS)` | 0.33, 0.28 (x1.18) | 0.32, 0.28 (x1.14) | 0.35, 0.31 (x1.13) | 0.35, 0.31 (x1.13) | 1.49, 1.41 (x1.06) |
| `transformPoints (Mat3x4, SoA)` | 0.17, 0.15 (x1.13) | 0.20, 0.20 (x1.00) | 0.25, 0.24 (x1.04) | 0.27, 0.27 (x1.00) | 1.18, 1.08 (x1.09) |
| `transformPointsToClip (Mat4)` | 0.43, 0.36 (x1.19) | 0.42, 0.35 (x1.20) | 0.47, 0.40 (x1.17) | 0.47, 0.39 (x1.21) | 2.15, 1.97 (x1.09) |
| `multiply (Mat4 * Mat4[])` | 1.73, 1.54 (x1.12) | 1.72, 1.55 (x1.11) | 1.97, 1.71 (x1.15) | 1.94, 1.70 (x1.14) | 6.72, 5.09 (x1.32) |
| `multiply (Mat3x4 * Mat3x4[])` | 1.76, 1.53 (x1.15) | 1.75, 1.52 (x1.15) | 2.02, 1.77 (x1.14) | 1.98, 1.77 (x1.12) | 5.30, 5.48 (x0.97) |
| `cullAabbs` | 0.69, 0.63 (x1.10) | 0.65, 0.65 (x1.00) | 0.82, 0.73 (x1.12) | 0.58, 0.59 (x0.98) | 5.83, 4.83 (x1.21) |
| `cullSpheres` | 0.47, 0.39 (x1.21) | 0.39, 0.39 (x1.00) | 0.55, 0.47 (x1.17) | 0.36, 0.36 (x1.00) | 3.04, 2.39 (x1.27) |

Reading: the fused kernels are x0.97 to x1.32 the speed of the exact ones. The gain is real on
interleaved points, clip-space positions and matrix products (10 to 20 % on x86-64), and absent
where the kernel is limited by memory or already saturated (separate arrays, culling on AVX-512).
On the ARM64 device it helps the `Mat4` product and culling (20 to 30 %), a little or not at all
elsewhere; figures on that device move by about 5 % from one run to the next. This is an option
for rendering-only work, not a reason to give up reproducibility.

### Cost of the engine tools

| One call (ns) | Windows MSVC | Linux GCC | Android ARM64 |
|---|---|---|---|
| `sweep(Sphere, Triangle)` | 76 | 72 | 186 |
| `sweep(Sphere, Aabb)` | 293 | 403 | 490 |
| `sweep(Capsule, Triangle)` | 254 | 290 | 700 |
| `sweep(Capsule, Aabb)` | 1518 | 2015 | 2588 |
| `sweep(Capsule, Capsule)` | 104 | 90 | 274 |
| `sweep(Aabb, Aabb)` | 18 | 31 | 26 |
| `sweep(Capsule, Triangle), far` | 18 | 18 | 31 |
| `sweep(Capsule, Aabb), far` | 22 | 24 | 33 |
| `closestPoints(Segment, Triangle)` | 60 | 83 | 151 |
| `closestPoints(Segment, Aabb)` | 322 | 314 | 587 |
| `intersect(Ray, Capsule)` | 20 | 9 | 27 |
| `decompose(Mat3x4)` | 46 | 30 | 58 |
| `screenRay` | 8 | 6 | 13 |

The two "far" lines are a capsule moving away from the obstacle: one bounding-box test. The other
sweep figures are paths aimed at the obstacle, most of which touch it: the expensive case. A
capsule against a box is the slow one (the box dragged along the capsule's axis is six grown
boxes, twenty-four faces, thirty-two cylinders and sixteen balls, and the contact then needs a
segment-against-box query, itself twelve segment pairs); it is a candidate for optimisation.

### Findings worth knowing

- **The NDK's Clang 18 crashes** (access violation in the front end) on a template template
  parameter constrained by a concept (`template <Real> class Shape`). MSVC, clang-cl 19 and GCC 13
  accept it. Only the new test file used the construct; it now uses plain overloads. The library
  headers never did.
- **`scripts/build.py` without `--compiler`** picks clang++ targeting Windows, a configuration
  outside the matrix. There CMake reports the symbols with `nm`, but they are mangled the
  Microsoft way: `check_kernel_symbols.py` looked for Itanium names and failed on correct object
  files. The script now accepts both manglings with either tool. This was already failing before
  Jalon 7.
- The first version of the box and triangle sweeps tested each corner ball three times (once per
  edge capsule). Splitting the capsules into cylinders and balls removed a quarter of the cost of
  a capsule-against-box contact (2.0 to 1.5 microseconds on the Windows machine), and a path that
  stays away from the obstacle is now rejected by one bounding-box test. The results are the same
  (the digest did not change).
- `Arithmetic` was already a concept of `core/Scalar.h`: the enumeration is `KernelArithmetic`.

### What is verified at the end of Jalon 7

- Everything listed at the end of Jalon 6, re-run on the new tree.
- Swept tests, closest points and ray / capsule against an independent f64 reference; screen
  round trips; decomposition; all of them at compile time too (`static_assert` on closed-form
  cases) and with a cross-platform digest.
- The fused kernels bit for bit against their formulas on AVX2, AVX-512 (x86-64, AMD Zen 4) and
  NEON (one Android device), and their absence from the exact units in the machine code.

### What is not verified

- Everything listed as not verified at the end of Jalon 6 (macOS, Linux Clang, Windows ARM64
  beyond a syntax check, ARM64 under sanitizers and on other devices, the Android shared build,
  AVX-512 on Intel).
- **`std::fma` is the reference of the fused tests**: on the five toolchains above it is correctly
  rounded and the digests agree, which the test would not show on a platform whose C library
  were wrong in the same way as the kernel (none is known).
- The fused kernels on an x86 CPU with AVX2 but without FMA3: cysokl does not select the Avx2 tier
  on such a CPU, so the case cannot arise, and it has not been simulated.
- Sweeps are compared on shapes of a few centimetres to a few tens of centimetres near the
  origin. At thousands of units from the origin f32 loses the corresponding digits: sweep in
  coordinates relative to the moving shape, as for rendering.
- The speed of the sweeps was measured on aimed paths only, not on a real scene.

## Version 0.2.0 and Linux Clang — 2026-11-30

Two changes after the commit of Jalon 7, and no change to the code of the library itself:

- **Version 0.2.0.** `CYSKALYR_VERSION_MINOR` goes from 1 to 2 (`core/Version.h`), because the
  exported kernel functions gained an argument in Jalon 7. The consumer test now asks for
  `find_package(CySkalyr 0.2 CONFIG REQUIRED)`; the shared library is `libcyskalyr.so.0.2`.
- **Clang on Linux.** Clang 18.1.3 (Ubuntu package, with GCC 13's libstdc++) was installed in the
  WSL distribution, and `validate.py` gained a second Clang configuration, `clang-asan-ubsan`,
  next to `clang-release`, which already ran whenever `clang++` was present.

`python scripts/validate.py --wsl` on that tree: **every step passes** (14 steps on Windows, the last
one being the 13 steps of the Linux matrix).

| Configuration | Result |
|---|---|
| `msvc-debug`, `msvc-release`, `msvc-asan`, `msvc-shared-debug`, `msvc-release-scalar` | 17/17 pass |
| `clangcl-release`, `clangcl-asan-ubsan`, `clangcl-shared-asan-ubsan` | 17/17 pass |
| `g++-debug`, `g++-release`, `g++-asan-ubsan`, `g++-tsan`, `g++-shared-asan-ubsan`, `g++-shared-tsan`, `g++-release-scalar` | 17/17 pass |
| `clang-release` (Clang 18.1.3, Linux, `-O3`) | 17/17 pass |
| `clang-asan-ubsan` (Clang 18.1.3, Linux, Debug, ASan + UBSan) | 17/17 pass |
| install + consumer, static and shared, Windows and Linux | the consumer reports CySkalyr 0.2.0 on CySokl 0.2.0 |
| Windows ARM64 (syntax) | 21 files compile |
| Android ARM64 on the device (`build_android.py --run-tests`) | the 15 test and example programs pass, same digests (the 16th program of the Jalon 7 run was the measurement program, not re-run) |

What the Clang run on Linux shows:

- Nothing had to be changed: no warning under `-Werror` with Clang's warning set on Linux, and
  no sanitizer report.
- The tests compare against fixed digests, so Linux Clang gives **the same bits** as the five
  other toolchains: exact kernels on the scalar, SSE2, SSE4.2, AVX2 and AVX-512 tiers, fused
  kernels, elementary functions, swept tests.
- `cyskalyr_kernel_symbols` passes on Clang's ELF objects: fused multiply-add instructions in
  the three fused units only, each unit exporting only its table accessor.

Still not verified: macOS; libc++ on Linux (Clang was run with libstdc++); Clang with
ThreadSanitizer or as a shared build on Linux; the other points listed at the end of Jalon 7.

## Exhaustive f32 sweep — 2026-11-29

`CYSKALYR_TEST_EXHAUSTIVE=1 cyskalyr_scalar_math_regression` (MSVC Release, 35 minutes) evaluates
the f32 functions on **every one of the 2^32 bit patterns** (every value of the domain for
`asin`, `acos`, `log`), and 400 million random pairs for `atan2` and `pow`:

| Function | Inputs | Max error against the C library evaluated in f64 |
|---|---|---|
| `sqrt` (run-time path and compile-time algorithm) | 4 294 967 296 | 0: bit-identical to `std::sqrt` |
| `sin`, `cos`, `tan` | 4 294 967 296 each | 0.5000 ulp |
| `asin`, `acos` | 2 130 706 434 each | 0.5000 ulp |
| `atan` | 4 294 967 296 | 0.5000 ulp |
| `exp` | 4 294 967 296 | 0.5000 ulp |
| `log` | 2 139 095 040 | 0.5000 ulp |
| `atan2`, `pow` | 400 000 000 pairs each | 0.5000 ulp |

The same run checks, for every input, that `sinCos` equals `sin` and `cos`, and the odd / even
symmetries, bit for bit. The asserted bound is 0.5001 ulp.
