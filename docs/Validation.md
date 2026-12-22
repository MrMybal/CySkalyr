# Validation

## How to run

```bash
python scripts/validate.py                    # policies + host matrix + install/consumer
python scripts/validate.py --wsl              # Windows host: also the Linux matrix in WSL (Ubuntu-24.04)
python scripts/validate.py --quick            # policies + one Release config + install
python scripts/validate.py --only clangcl     # only the configurations whose name contains "clangcl"
python scripts/validate.py --wsl --no-publish # check everything, leave the official prefixes alone
python scripts/validate.py --wsl --publish-only   # later: publish what that run checked
python scripts/build_android.py --run-tests   # Android ARM64: cross-build, then run on the connected device
python scripts/build.py --measurements        # also builds cyskalyr_measurements (run it from the build directory)
python scripts/validate_cyngine.py --wsl      # Cyngine's Clang 23.1.7 and its four tiers, Windows and Linux (docs/BuildManifest.md)
ctest --test-dir build/validate/<name>        # a single configuration, already built
```

`validate.py` builds every configuration in `build/validate/<name>` with warnings as errors, runs
`ctest`, installs a Release build into `build/staging/install` and `build/staging/install-shared`
(`install-linux*` for the WSL leg), then configures the out-of-tree consumer `tests/consumer`
with `find_package(CySkalyr 0.8 CONFIG REQUIRED)` under `/W4 /WX` or
`-Wall -Wextra -Wpedantic -Wconversion -Wshadow -Werror`, builds it and runs it.

### The official prefixes are published last

`build/install`, `build/install-shared`, `build/install-linux`, `build/install-linux-shared`,
`build/install-android-arm64-v8a` and `build/install-android-arm64-v8a-shared` are what the
other Cyngine libraries build against, at any
time, this validation included. They are never emptied:

- every script installs into `build/staging/<name>` and checks the package there;
- when **every** step has passed, the staging tree replaces the official one file by file
  (`publish_prefix` in `scripts/build.py`): headers first, the package version last, a file that
  does not change is not touched (its timestamp does not make the dependants rebuild), and a
  file held open by a compiler is retried for two minutes;
- a failed or partial run (`--quick`, `--only`) leaves the official prefixes as they were;
- `--no-publish` checks without publishing and records which sources were checked;
  `--publish-only` publishes that package later, and refuses if `CMakeLists.txt`, `cmake/`,
  `include/` or `src/` have changed since. `build_android.py` has the same two options.

Until 0.6.0 the install step removed the prefix before writing it again. On 2026-11-30 a compiler
of another project held one header open: the removal stopped half-way and left `build/install`
without its library for a few minutes (restored from the last commit).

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
| `cyskalyr_contracts` | 0 | CySokl linkage and version match, strict floating-point environment (no FMA contraction, in the test and in the library), error codes (0x8100 range), constants (bit patterns, relations, units), every scalar helper at compile time (`static_assert`, NaN included), rounding functions and `fmod` **bit for bit against the C library** (400 000 random bit patterns + edge values, per type), `mod` / `wrap` / `pingPong` properties, interpolation properties, ulp arithmetic against `nextafter`, angle helpers; (Jalon 13) the integer forms of the rounding functions at compile time and against the C library, around the ends of the i32 and i64 ranges |
| `cyskalyr_scalar_math_regression` | 0 | `sqrt` on both paths against the C library (bit for bit); accuracy in ulps of every f32 function over a strided sweep of all 2^32 bit patterns; accuracy of every f64 function against `long double` (Linux) or the C library (Windows); 5 258 exact mpmath vectors; special values against the C library for all pairs of 34 special inputs; exact `pow` cases; compile-time results equal run-time results; cross-platform digests **Jalon 9:** `cbrt` over the same f32 sweep and over 2 000 000 f64 values of every exponent (subnormal numbers included) against `long double`, 494 exact vectors, perfect cubes at every scale, oddness, monotonicity **Jalon 10:** `exp2`, `log2`, `log10`, `log1p`, `tanh` over the f32 sweep and over 2 000 000 f64 values against `long double`, 2 417 exact vectors, every power of two and of ten exact; `ldexp` and `frexp` against a reference built from the integer mantissa (not the C library, whose `ldexp` is wrong on subnormal results under MSVC) **Jalon 11:** the seventeen functions of `cyskalyr::fast` within 8 representable values of the exact ones on 60 000 arguments each, same special values, and equal to the exact ones in constant expressions; (Jalon 13) `truncToI64` / `floorToI64` / `ceilToI64` / `roundToI64` and the i32 forms against the C library: f32 sweep, f64 integers and halves at every scale |
| `cyskalyr_simd_layer_regression` | 1 | every operation of `simd/Float4.h` against the same operation written lane by lane (300 000 random lane sets with special values): arithmetic, `sqrt`, `min` / `max` semantics (NaN, signed zeros), comparisons and masks, `select`, swizzles and shuffles, fixed-order horizontal sums, `dot3` / `dot4` / `cross3`, `mulAdd` without fusion; `load3` / `store3` / `load2` / `store2` on exact-size heap blocks (ASan) |
| `cyskalyr_linear_algebra_regression` | 1 | layout contracts and every vector operation at compile time (`static_assert`, frame handedness included); **Vec4 at run time (SIMD) equals the compile-time results** on 96 generated cases per operation, and equals scalar reference formulas on 200 000 random inputs with special values; dot / cross identities, normalisation accuracy, `normalizeOr` degenerate cases, geometry helpers, i32 and f64 vectors, hashing (`HashMap<IVec3, int>`), stable type names |
| `cyskalyr_rotation_and_matrix_regression` | 2 | conventions at compile time (sense of rotation, `a * b` applies `b` first, column vectors, Rotator signs and order, exact cardinal angles, layouts); **f32 run-time results (SIMD) equal the compile-time results** for 21 operations on 48 generated cases, and equal the documented scalar formulas on 100 000 random inputs; quaternion algebra against matrices, every branch of matrix -> quaternion, axis-angle and shortest-arc, slerp / nlerp (constant speed, shortest path), Rotator against its definition and against Unreal's closed form, gimbal lock, `sinCosDegrees`, matrix inverses (general, affine, rigid) and singular-matrix reporting, Transform composition against matrices, f64 world transforms 10 million km from the origin; (Jalon 15) rigid transforms: the bits of a `Transform` of scale one in f32, the matrices in f64, `relativeTo` far from the origin; (audit of 2026-12-22) `relativeTo` under stretched parents, `slerp` in f64 on angles down to 1e-14, `toRotator` up to the poles and at every half turn, `fromTo` up to the opposite vector |
| `cyskalyr_conventions_regression` | 2 | `lookBasis` / `lookRotation` / `lookAt` / `viewMatrix` (view space is the camera frame), reversed-depth perspective with and without far plane (depth 1 on the near plane, `near / distance` beyond, field-of-view edges on the screen edges, `ClipSpaceY`), orthographic, depth precision at 10 km; frames glTF / Unity / Blender: axis mapping, handedness, units, and "converting commutes with rotating / transforming" |
| `cyskalyr_geometry_regression` | 3 | shapes at compile time (layouts, empty box as the neutral element, plane winding, exact ray casts); `Aabb` / `Sphere` operations against brute force on random points, `Sphere::fromPoints` always containing its points (radius measured against the optimum); closest points (plane, segment, ray, triangle, pair of segments) against sampled candidates and independent constructions; **oriented boxes: the 15 separating axes against an independent reference** (an edge of one box meets the other, evaluated on slightly grown and shrunk boxes: 20 000 random pairs); ray casts against plane / sphere / box / oriented box / triangle checked by re-evaluating the hit point, degenerate rays (parallel to a face, origin inside, grazing); frustum planes extracted from reversed-depth projections (finite and infinite far plane, both `ClipSpaceY`), against the clip-space definition on random points |
| `cyskalyr_lwc_regression` | 3 | world f64 to camera f32: error of at most 0.5 ulp of the relative vector at 1e12 cm and beyond, against up to 984 m when the subtraction is done in f32; camera-relative matrices and transforms; **bounds rounded outward** (the f32 box / sphere contains the f64 one, checked exactly); floating origin: exact shifts with power-of-two cells, rebasing without drift, resolution helpers; (Jalon 15) world poses of rigid bodies: the f32 path against the f64 one, the same bits wherever the pair is in the world, world bounds that contain every transformed point; (Jalon 16) world bounds turned in f32 that still contain every point, poses in a frame with f64 translations there and back 10 000 km from its centre, `normalizedOr` |
| `cyskalyr_engine_tools_regression` | 7 | pixels, `worldToScreen`, `screenToWorld` and `screenRay` on the three projections and both clip-space Y directions (round trips, orientation, ray origin on the near plane, back to f64 world space); `decompose` / `tryDecompose` (rebuilt matrix, mirrors, zero scales, shear, non-finite input); `closestPoints(segment, triangle | box)` against a minimisation; the ten sphere and capsule sweeps and the box sweep against root finding on the gap between the shapes, in f64 and f32 (hit / miss, time, contact point, normal); `intersect(ray, capsule)`; closed-form cases at compile time; a cross-platform digest; (audit of 2026-12-22) rays, sweeps, distances and overlaps from 50 m to 1 km, f32 against f64; shapes at rest that walk, climb, slide along walls and leave, and that never go through what they touch; mirrors at every scale; rays along the faces of a box |
| `cyskalyr_physics_tools_regression` | 8 | `raySlabs` and `intersect(RaySlabs, Aabb, maxDistance)` in f64 and f32 against a slab test written with divisions, evaluated on a grown and a shrunk box (120 000 rays, a third of them parallel to one or two pairs of faces); 24 exact cases (rays lying in a face, along an edge, through corners, zeros of both signs, flat and empty boxes, `maxDistance` reached exactly or one ulp short) whose **run-time result equals the compile-time result bit for bit**; `swingTwist` on rotations built from a known swing and a known twist, which must come back; `integrateRotation` against the rotation built with the C library, sixteen small steps against one, body-space velocity, non-finite and vanishing velocities; `orthonormalBasis` orthonormal and oriented on 200 000 normals, the seam `z == 0` and the poles included; a cross-platform digest; (Jalon 12) `stableOrthonormalBasis` orthonormal and continuous away from its seam, `normalizeOr` with a tolerance, angular velocities across the six frames, and a second cross-platform digest |
| `cyskalyr_migration_tools_regression` | 10 | box helpers against the same quantities written from centres and half extents, and a grid of cells in which every point has exactly one owner; `overlaps(triangle, box)` against the distance between the two (closest-point functions of Jalon 7), 40 000 pairs with the grazing ones set aside, degenerate triangles; `intersect(segment, box | triangle)` and `raySlabs(segment)` against the ray queries; `rotationVector` / `fromRotationVector` round trips and their agreement with `integrateRotation`; dual quaternions against the rotation and translation they were built from, products, blends that preserve lengths; sectors that tile the world up to 7e13 cm; every code of the normalised formats, octahedral vectors within 6.4e-5 rad in 32 bits; `CounterRng` independent of the order of the draws, Halton stratification; `kOpenXrFrame`; a cross-platform digest; (Jalon 13) `sectorOf` against its definition written with the C library, sizes that are not powers of two included; (audit of 2026-12-22) local positions below the size of their sector |
| `cyskalyr_random_and_extras_regression` | 5 | random distributions: ranges, then mean, variance and higher moments within five standard errors on 400 000 samples (uniform, normal, exponential), directions uniform over the circle, the sphere (ten equal-area bands, eight octants), the hemisphere, the cone (uniform in solid angle) and the cosine-weighted hemisphere, rotations uniform over the 3-sphere, points uniform in boxes, balls, triangles and segments, the 24 orders of a four-element shuffle equally often, weighted choice; digests of 2 000 rounds of every distribution for `Pcg32` and `Xoshiro256`; compile time equals run time. `Half`: all 65 536 values exact and round-tripping, float to half against an independent reference on every 1021st of the 2^32 floats and around every tie (all 2^32 with `CYSKALYR_TEST_EXHAUSTIVE=1`). Colours: sRGB curves against their definition in f64, monotonic, inverse of each other, **all 256 byte values round-trip**, HSV, premultiplication. Easing: the 30 functions exact at 0 and 1, relations between In / Out / InOut, monotonic families, continuity, f32 against f64. Splines: Bezier against De Casteljau, derivatives against finite differences, Hermite and Catmull-Rom end conditions |
| `cyskalyr_example_*` (3) | 6 | the programs of `examples/` return 0 only if their own checks pass (kernel against one-element function on 10 000 boxes, conventions, a cross-platform digest) |
| `cyskalyr_array_math_regression` | 17 | the elementary functions over arrays (`batch/ArrayMath.h`) on **every tier the machine can run**: the exact ones against the f32 functions of `core/Math.h`, **0 ulp**, on 5.4 million inputs per function (every 1021st bit pattern of the f32 range, dense random values at the kernels' thresholds and domain edges, special values and their neighbours, integers and multiples of pi/2); the fast ones within their documented bound of the f64 functions on the same inputs, and equal to the scalar `cyskalyr::fast` function outside their domain; every length from 0 to 67 at four offsets, canaries after the outputs, in place; a fast result does not depend on the lane or the length |
| `cyskalyr_register_and_wide_regression` | 22 | `Vec3A` at compile time and at run time against the `Vec3` function of the same name, **0 ulp**, on 200 000 random triples with special values (arithmetic, compound operators, `dot`, `cross`, lengths, `normalize`, `normalizeOr`, `fast::normalize`, `min`, `max`, `clamp`, `abs`, `lerp`, `reflect`, `projectOnPlane`, comparisons, hash), `rotate` / `inverseRotate` by a quaternion and `Mat3 * Vec3A` on 200 000 more, the padding float never part of a result (zero, NaN or infinity there); `overlaps` / `overlapsInterior` of f32 and f64 boxes against the comparisons written one by one on 400 000 pairs from a small set of coordinates (equal faces, empty boxes, infinities, NaN); `transpose4`, `loadTransposed`, `storeTransposed`; every lane of `Vec3Wide` and `Mat3Wide` against `Vec3` and `Mat3`, `gather` / `scatter` (12-byte stores write 12 bytes), `load` / `store`; a contact row solved four at a time equal to the same row solved alone, with `Vec3`, `Vec3A` and `Vec3Wide` |
| `cyskalyr_kernel_parity_regression` | 4 | every batch kernel on **every tier the machine can run**, forced in turn with `cysokl::setMaxCpuBackend`, against the one-element functions: 0 ulp, for every length from 0 to 67 plus 127 to 4099, five offsets, in place or not, on data with zeros of both signs, denormals, huge values, infinities and NaN; culling with points placed on the frustum planes; canaries after every output and exact-size inputs; digests of the expected results; dispatch follows CySokl; four threads running kernels while the tier is switched **Jalon 7:** the same kernels with `KernelArithmetic::Fused` against their fused formulas written with `std::fma` (0 ulp on the tiers that have a fused multiply-add, the exact results on the others), a digest, and a bound on the distance to the exact results **Jalon 8:** `intersectAabbs` and `overlapAabbs` against `intersect(RaySlabs, Aabb)` and `overlaps(Aabb, Aabb)`, 0 ulp, for every length, through the public functions (inline up to 64 boxes) **and** through the kernel of every tier; rays parallel to faces they start on, arbitrary and special values, empty boxes, boxes touching the query box; canaries after the entry distances and the masks **Jalon 9:** `cullSpheresAndCones` against `overlaps(frustum, sphere) && !facesAway(...)` in exact mode and against the same formula written with `std::fma` in fused mode, with clusters placed exactly on the edge of their cone; `boundsOfPoints` and `maxDistanceSquared` against a loop, with NaN, infinities and zeros of both signs in the data **Jalon 10:** `translatePoints` against the addition, in place or not; (Jalon 12) `boundsOfPointRanges` against a reference written without the library and against the two single-cloud functions; (Jalon 14) the two culling kernels on records of four floats in three layouts, the visibility mask as bytes and as a list, and the bounds of clouds that hold a signalling NaN or infinities of both signs |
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
  (the form CySkalyr uses and propagates). MSVC's `/fp:precise` does not contract. The
  spelling depends on the *consumer's* compiler, so the installed `CySkalyrConfig.cmake` chooses
  it in the consumer's project (`cmake/CySkalyrFpContract.cmake`). Up to 0.10.0 it was chosen when
  CySkalyr was configured, and a clang-cl consumer of a package built by another compiler received
  `-ffp-contract=off`, ignored it and contracted under `/arch:AVX2` (found by
  `benchmarks/versus`). `scripts/validate.py` now configures the consumer with every compiler
  of the host, checks the option in its compile command and runs it built for AVX2 + FMA.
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
| 2 000 rounds of every distribution, `Pcg32` seed 2026 | `0x3AF35932F2090377` (until 0.12.1: see the audit of 2026-12-22) |
| same, `Xoshiro256` seed 2026 | `0x856BA1FAE019D120` (until 0.12.1) |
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
  coordinates relative to the moving shape, as for rendering. (Since the audit of 2026-12-22 the
  far cases are tested too: see that section.)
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

## Jalons 8 and 9 — 2026-11-30 (version 0.3.0)

What the first two libraries that moved to CySkalyr asked for: the physics engine (Jalon 8:
bounding-volume queries, swing-twist, integration of an angular velocity, orthonormal basis) and
the meshlet library (Jalon 9: cube root, culling with a cone of normals, bounds of a cloud of
points). Additions only: every digest of the earlier milestones is unchanged.

`python scripts/validate.py --wsl`, then `python scripts/build_android.py --run-tests --measure`:
**every step passes.**

| Configuration | Result |
|---|---|
| `msvc-debug`, `msvc-release`, `msvc-asan`, `msvc-shared-debug`, `msvc-release-scalar` | 18/18 pass |
| `clangcl-release`, `clangcl-asan-ubsan`, `clangcl-shared-asan-ubsan` | 18/18 pass |
| `g++-debug`, `g++-release`, `g++-asan-ubsan`, `g++-tsan`, `g++-shared-asan-ubsan`, `g++-shared-tsan`, `g++-release-scalar` | 18/18 pass |
| `clang-release`, `clang-asan-ubsan` (Clang 18.1.3, Linux) | 18/18 pass |
| install + consumer, static and shared, Windows and Linux | the consumer reports CySkalyr 0.3.0 and calls the new functions |
| Windows ARM64 (syntax) | every source compiles |
| Android ARM64 on the device (Meta Quest 3) | 17/17 programs pass, same digests |

New digests, identical on the six toolchains and on ARM64: physics tools `0xB76AE17B2B95E39C`,
bounding-volume queries `0x53FA02CE4F0F02A1`, clusters `0xF907FADA6E1290D4`, `cbrt(f32)`
`0x3526A54309AD0D36`, `cbrt(f64)` `0x3D7A62EBD4FFCAF1`.

### Accuracy

| Function | Reference | Result |
|---|---|---|
| `intersect(RaySlabs, Aabb)` f64 | slab test with divisions, on a grown and a shrunk box | 60 000 rays, no disagreement, distance error 1.1e-13 |
| `intersect(RaySlabs, Aabb)` f32 | the same in f64 on the rounded inputs | no disagreement outside 14 grazing rays set aside, distance error 9.9e-5 (distances up to 1 000) |
| the 24 exact cases (faces, edges, corners, zeros of both signs) | compile-time evaluation | run time equals compile time, bit for bit |
| `intersectAabbs`, `overlapAabbs` | the one-box functions | 0 ulp, every length, inline path and kernel of every tier |
| `swingTwist` | the swing and the twist the rotation was built from | components within 8.9e-16 (f64), 2.4e-7 (f32) |
| `integrateRotation` | the rotation built with the C library; sixteen steps against one | 4.4e-16 in both cases (f64) |
| `orthonormalBasis` | lengths, right angles, orientation | 5.5e-16 (f64), 2.9e-7 (f32); exact on the axes |
| `cbrt` f32 | the C library's f64 cube root, one f32 in 509 | 0.5000 ulp |
| `cbrt` f64 | `long double` (Linux, Android), 2 000 000 values | 0.5000 ulp; 247 of 247 exact vectors correctly rounded |
| `cullSpheresAndCones`, `boundsOfPoints`, `maxDistanceSquared` | their formulas, and `std::fma` in fused mode | 0 ulp on every tier |

On Windows the f64 cube root is 2 representable values away from the C library's at worst: the
C library is the one that is off there (the exact vectors and the 80-bit reference agree with
CySkalyr).

### Speed

One call, in ns (Zen 4 Windows / Zen 4 Linux / Quest 3):

| Operation | Windows | Linux | Android |
|---|---|---|---|
| `intersectAabbs`, node of 4 boxes | 6.2 | 4.3 | 9.6 |
| `intersectAabbs`, node of 8 boxes | 7.0 | 6.0 | 19.6 |
| `intersectAabbs`, node of 16 boxes | 9.7 | 10.1 | 37.9 |
| eight `intersect(RaySlabs, Aabb)` | 18.9 | 20.3 | 60.3 |
| the dispatched kernel on 8 boxes | 16.3 | 19.4 | 58.6 |
| `overlapAabbs`, node of 8 boxes | 4.6 | 3.1 | 13.8 |
| eight `overlaps(Aabb, Aabb)` | 8.9 | 10.7 | 65.7 |
| `swingTwist` | 7.5 | 6.3 | 21.8 |
| `integrateRotation` | 15.1 | 17.0 | 45.8 |
| `orthonormalBasis` | 2.9 | 2.2 | 6.4 |
| `cbrt` f32 (C library) | 17.4 (23.5) | 28.9 (13.2) | 63.7 (9.9) |
| `cbrt` f64 (C library) | 14.3 (30.8) | 23.6 (13.9) | 63.9 (15.7) |

Arrays of 4 096 elements, ns per element, plain loop then the best tier:

| Kernel | Windows | Linux | Android |
|---|---|---|---|
| `intersectAabbs` | 2.29 / 0.22 (x10) | 3.26 / 0.40 (x8) | 7.14 / 2.34 (x3.0) |
| `overlapAabbs` | 1.12 / 0.17 (x6.5) | 1.43 / 0.26 (x5.4) | 6.32 / 1.57 (x4.0) |
| `cullSpheresAndCones` | 5.25 / 0.49 (x10.7) | 4.89 / 0.58 (x8.5) | 22.0 / 6.40 (x3.4) |
| `boundsOfPoints` | 1.75 / 0.08 (x21) | 0.65 / 0.10 (x6.8) | 3.94 / 2.82 (x1.4) |
| `maxDistanceSquared` | 0.73 / 0.08 (x9.1) | 0.72 / 0.09 (x7.8) | 3.40 / 0.91 (x3.7) |

### Findings worth knowing

- **A dispatched kernel costs about 16 ns per call**, whatever it does (20 ns on Linux, 60 ns on
  the ARM64 device): the selection, the call through the table, the registers the Windows calling
  convention makes it save. That is nothing on an array and more than the work itself on the
  eight boxes of a node. The two bounding-volume queries are therefore inline up to 64 boxes, on
  the 128-bit layer; the kernels take over beyond. A node of eight boxes costs 6 to 7 ns that
  way, against 16 to 19 ns through the kernel or with eight one-box tests.
- **MSVC evaluates NaN comparisons wrongly in constant expressions** (already known, section 2 of
  SimdAndDeterminism.md) and the other compilers reject a NaN produced there: the ray lying in a
  face (`0 * infinity`) takes a branch of its own at compile time, with the same result as the
  NaN at run time. Without it six `static_assert` failed under MSVC only.
- **MSVC reports "potential divide by 0" (C4723)** on a guarded division once it is inlined with
  a constant zero (`raySlabs` of an axis-aligned ray): the warning is disabled around that one
  function.
- **The symbol check caught a real mistake**: the scalar kernel first took its square root from
  `<cmath>`, and unoptimised builds emitted `std::sqrt` in the kernel object file. Seven Debug
  configurations failed on it; the scalar unit now uses the compiler's own square root.
- **The measurement program was measuring itself**: a test reached through a second function was
  not inlined by MSVC and paid ten register saves per call. Each loop is now written out.
- `cbrt` needs four divisions: it is faster than the C library on Windows, 1.7 to 2.2 times
  slower on Linux, 4 to 6 times slower on the ARM64 device. It is the price of the same bits
  everywhere and of a correct rounding.
- On the ARM64 device `boundsOfPoints` brings little over the plain loop (x1.4): Clang already
  vectorises the loop.

### What is verified at the end of Jalons 8 and 9

- Everything listed at the end of Jalon 7 and of version 0.2.0, re-run on the new tree.
- The functions of the table "Accuracy" above, on the six toolchains, on x86-64 (scalar, SSE2,
  SSE4.2, AVX2, AVX-512) and on ARM64 (scalar, NEON), under ASan, UBSan and TSan.
- The inline path and the kernels of the bounding-volume queries give the same bits.

### What is not verified

- Everything listed as not verified before (macOS, libc++ on Linux, Windows ARM64 beyond a syntax
  check, ARM64 under sanitizers and on other devices, AVX-512 on Intel).
- **The new functions inside Cyphys and Cyprism**: they are tested here against their
  definitions, not yet in the tree traversal or in the culling of those libraries, where the data
  layout and the call sites decide the real cost.
- `cbrt(f32)` on all 2^32 inputs: the sweep covers one input in 509. A misrounded f32 result
  would need the f64 root to fall within 2^-29 of a rounding boundary; none was found.
- The scalar kernel's square root under MSVC for ARM64 (the syntax check uses clang-cl, which
  takes the built-in).
- `boundsOfPoints` and `maxDistanceSquared` skip NaN values by design; whether Cyprism's refit
  expects exactly that convention is for its migration to confirm.

## Jalon 10 — 2026-11-30 (version 0.4.0)

What the ten migration audits asked for (Cyphys, Cyprism, Cyveyl, CyVekyr, CyPylor, CyPhonyr,
CyOrbe, CyNodyr, CyNebyr, CyKine), blocks A and B of the plan: five elementary functions and exact
`ldexp` / `frexp`, box helpers, triangle against box, segment queries, rotation vectors, dual
quaternions, sectors, GPU packing, counter-based random numbers, Halton, the OpenXR frame, a
translation kernel. Additions only: every digest of the earlier milestones is unchanged.

`python scripts/validate.py --wsl`, then `python scripts/build_android.py --run-tests --measure`:
**every step passes.**

| Configuration | Result |
|---|---|
| `msvc-debug`, `msvc-release`, `msvc-asan`, `msvc-shared-debug`, `msvc-release-scalar` | 19/19 pass |
| `clangcl-release`, `clangcl-asan-ubsan`, `clangcl-shared-asan-ubsan` | 19/19 pass |
| `g++-debug`, `g++-release`, `g++-asan-ubsan`, `g++-tsan`, `g++-shared-asan-ubsan`, `g++-shared-tsan`, `g++-release-scalar` | 19/19 pass |
| `clang-release`, `clang-asan-ubsan` (Clang 18.1.3, Linux) | 19/19 pass |
| install + consumer, static and shared, Windows and Linux | the consumer reports CySkalyr 0.4.0 and calls the new functions |
| Windows ARM64 (syntax) | every source compiles |
| Android ARM64 on the device (Meta Quest 3) | 18/18 programs pass, same digests |

New digests, identical on the six toolchains and on ARM64: migration tools
`0xD13EFA2E650322EF`, translation `0x2E732A3616A2618C`, and ten for the elementary functions
(`exp2`, `log2`, `log10`, `log1p`, `tanh`, in f32 and f64) in `tests/ScalarMathRegression.cpp`.

### Accuracy

| Function | Reference | Result |
|---|---|---|
| `exp2`, `log2`, `log10`, `log1p`, `tanh` f32 | the C library's f64 functions, one f32 in 509 | 0.5000 ulp each; 1 207 of 1 207 exact vectors correctly rounded |
| `exp2` f64 | `long double`, 2 000 000 values | 0.68 ulp; exact for every integer from -1074 to 1023 |
| `log2` f64 | idem | 0.50 ulp; exact for every power of two |
| `log10` f64 | idem | 0.50 ulp; exact for 10^0 to 10^22 |
| `log1p` f64 | idem | 0.66 ulp |
| `tanh` f64 | idem | 0.80 ulp |
| `ldexp`, `frexp` | a reference built from the integer mantissa | exact, 400 000 bit patterns, shifts of +-2200 |
| box helpers | centres and half extents, face by face | exact (`depthInside`), 1e-9 (`distanceSquared`); a point of a grid has exactly one owner |
| `overlaps(triangle, box)` | the distance between the two shapes | 40 000 pairs (6 870 overlapping), no disagreement, 1 grazing pair set aside |
| `intersect(segment, box / triangle)`, `raySlabs(segment)` | the ray queries | 60 000 cases, no disagreement; parameters within 1e-9 |
| `rotationVector`, `fromRotationVector` | the axis and angle they were built from | 1.1e-15; agree with `integrateRotation` |
| dual quaternions | the rotation and translation they were built from | 1e-9; blends preserve lengths |
| sectors | the position must come back | exact with a power-of-two size, up to 7e13 cm |
| normalised integers | every code | all 131 584 codes round-trip; error 0.5 step |
| octahedral unit vectors | the vector itself | 3.0e-7 rad unpacked, 6.4e-5 rad in 32 bits (0.004 degree) |
| `CounterRng`, `halton` | the hash of the counter; the fraction in f64 | independent of the order of the draws; one point per interval for 2^k points |
| `translatePoints` | the addition | 0 ulp on every tier, in place or not |

On Windows the f64 functions are compared with the C library, which is itself up to 2
representable values away: the 80-bit reference of Linux and Android is the one that measures.

### Speed

One call, in ns (Zen 4 Windows / Zen 4 Linux / Quest 3); the C library in parentheses:

| Function | Windows | Linux | Android |
|---|---|---|---|
| `exp2` f32 | 14.0 (29.5) | 19.7 (2.8) | 32.9 (3.9) |
| `log2` f32 | 11.0 (15.5) | 12.6 (3.0) | 29.4 (4.2) |
| `log10` f32 | 13.3 (3.5) | 13.3 (6.2) | 28.6 (11.9) |
| `log1p` f32 | 12.3 (5.7) | 16.0 (10.2) | 29.2 (16.3) |
| `tanh` f32 | 15.7 (5.5) | 22.5 (19.1) | 34.1 (15.6) |
| `exp2` f64 | 12.2 (30.0) | 17.3 (4.2) | 29.9 (4.4) |
| `log2` f64 | 42.3 (4.8) | 55.8 (6.0) | 97.7 (6.4) |
| `tanh` f64 | 25.2 (8.6) | 33.1 (16.0) | 52.1 (30.9) |
| `rotationVector` | 16.0 | 11.5 | 29.3 |
| `overlaps(Triangle, Aabb)` | 29.8 | 35.7 | 77.4 |
| `intersect(Segment, Aabb)` | 20.7 | 12.0 | 18.2 |
| `octEncode` + `octDecode` | 13.4 | 7.9 | 13.3 |
| `packOctSnorm16` | 13.2 | 8.5 | 15.0 |
| `DualQuat` from parts + `transformPoint` | 8.6 | 6.8 | 21.5 |
| `sectorOf` | 15.8 | 7.8 | 16.8 |
| `pcgHash` of four values | 1.5 | 1.7 | 2.1 |
| `halton`, base 3 | 11.0 | 11.0 | 21.2 |

### Findings worth knowing

- **The C library of MSVC rounds `ldexp` wrongly when the result is subnormal**: 2 384 of 800 000
  random cases differ from the exact value (none under glibc or bionic). CySkalyr's `ldexp` is
  checked against a reference built from the integer mantissa instead.
- **The f32 logarithms first cost 45 ns**: they went through the double-double evaluation the f64
  overloads need. A plain f64 path gives the same rounded f32 result (the digests did not change)
  in 10 to 13 ns. The f64 `log2` and `log10` keep the double-double (40 to 55 ns): that is the
  price of an error below one ulp.
- The elementary functions are slower than the C library everywhere but `exp2` and `log2` on
  Windows (1.2 to 7 times, 2 to 8 times on the ARM64 device). They buy the same bits on every
  machine and at compile time; where neither matters and speed does, the C library remains.
- A test threshold written as an absolute count failed in the eleven Debug and sanitizer
  configurations, which run a sixteenth of the cases: thresholds on "how many cases of each kind"
  are now divided by `kWorkDivisor`. The checks of substance passed everywhere from the first run.
- `overlaps(triangle, box)` costs 30 to 36 ns (thirteen axes): a voxeliser should reject by
  bounds first.

### What is verified at the end of Jalon 10

- Everything listed at the end of Jalons 8 and 9, re-run on the new tree.
- The functions of the table "Accuracy" above, on the six toolchains, on x86-64 and on ARM64,
  under ASan, UBSan and TSan, at compile time (closed-form cases) and at run time.

### What is not verified

- Everything listed as not verified before (macOS, libc++ on Linux, Windows ARM64 beyond a syntax
  check, ARM64 under sanitizers and on other devices, AVX-512 on Intel).
- **The new functions inside the libraries that asked for them.** In particular `pcgHash` is the
  formula read in CyNebyr's C++ code; its Slang copies were not run here.
- The animation kernels asked for by CyKine (skinning, TRS to `Mat3x4`, quaternion arrays): **not
  done**, see the plan.
- The f32 elementary functions on all 2^32 inputs: the sweep covers one input in 509.
- `halfUlp` and `packHalf2x16` follow Cyveyl's code; their intended signatures were not in its
  report. `halton` is correctly rounded, which Cyveyl's loop in f32 is not: its jitter sequence
  changes in the last bit.

## Jalon 11 — 2026-11-30 (version 0.5.0)

Determinism becomes a choice of the caller for the elementary functions too: `cyskalyr::fast`
(`core/FastMath.h`) gives the functions of the platform's C library, call by call, beside the
exact ones. Headers only; no existing result changes.

`python scripts/validate.py --wsl`, then `python scripts/build_android.py --run-tests --measure`:
**every step passes** (17 configurations on Windows and Linux with 19 tests each, install and
consumer reporting CySkalyr 0.5.0, 18 of 18 programs on the Android ARM64 device).

### How far the fast functions are from the exact ones

Largest distance, in representable values, over 60 000 arguments per function (angles up to 20,
exponents up to 30, arguments of logarithms from 2^-40 to 2^40):

| Platform | f32 | f64 |
|---|---|---|
| Windows, MSVC 19.40 and clang-cl 19 (UCRT) | 2 | 2 |
| Linux, GCC 13 and Clang 18 (glibc 2.39) | 2 | 3 |
| Android ARM64, NDK r27 (bionic) | 2 | 2 |

The test asserts 8 at most, to leave room for another C library. The special values agree
everywhere, and in a constant expression the fast function is the exact one.

### What the choice is worth

One call, in ns, exact then fast (Zen 4 Windows / Zen 4 Linux / Quest 3), f32 unless noted:

| Function | Windows | Linux | Android |
|---|---|---|---|
| `sin` | 16.4 / 5.5 | 6.8 / 3.3 | 17.1 / 10.1 |
| `tan` | 26.1 / 7.0 | 9.6 / 9.3 | 26.2 / 13.1 |
| `atan2` | 15.4 / 11.8 | 9.1 / 10.4 | 14.6 / 20.7 |
| `exp` | 14.5 / 3.3 | 13.6 / 3.2 | 26.9 / 4.5 |
| `exp2` | 21.7 / 35.7 | 16.3 / 2.7 | 35.9 / 4.3 |
| `log` | 24.0 / 4.6 | 13.9 / 3.1 | 31.5 / 4.5 |
| `log10` | 16.5 / 4.5 | 11.9 / 4.9 | 31.1 / 13.4 |
| `pow` | 56.1 / 7.7 | 36.1 / 4.7 | 83.3 / 10.2 |
| `tanh` | 22.8 / 9.0 | 17.3 / 10.4 | 38.7 / 17.3 |
| `cbrt` | 24.6 / 28.9 | 20.5 / 7.6 | 64.0 / 8.1 |
| `log2` f64 | 52.5 / 8.1 | 46.3 / 3.7 | 97.6 / 7.4 |
| `pow` f64 | 98.5 / 23.4 | 76.1 / 14.3 | 126.0 / 17.2 |
| `sqrt` | 1.1 / 1.1 | 1.1 / 1.1 | 0.9 / 0.9 |

(The Windows column was measured while other work ran on the machine: read it as ratios.)

- The fast functions are usually 2 to 7 times faster, up to 13 times for the f64 logarithms on
  ARM64. They are **not always** faster: `exp2` and `cbrt` under MSVC, `atan2` on Linux and on the
  ARM64 device are slower than the exact ones. "Fast" names the choice of the platform's function,
  not a promise.
- `sqrt` is the same instruction on both sides: it has no fast variant.

### What is verified, and what is not

- Verified: the seventeen fast functions on the six toolchains, on x86-64 and ARM64, under ASan,
  UBSan and TSan; their distance to the exact functions; their special values; their value in
  constant expressions.
- Not verified: other C libraries (macOS, musl, older MSVC runtimes), whose functions may be
  farther from the exact ones than 3 representable values; arguments beyond the ranges above
  (huge angles, where C libraries differ most in quality); the fast functions inside the
  libraries that will use them.

## Jalon 12 — 2026-11-30 (version 0.6.0)

What the ten libraries still asked for after checking 0.5.0 against their own code:
`boundsOfPointRanges` (Cyprism), `normalizeOr` with a tolerance for quaternions (CyKine), angular
velocities across frames (CyPylor, CyNebyr), `stableOrthonormalBasis` and the f64 aliases of the
ray results (Cyphys), a `CounterRng` named by three values (CyNebyr). One result changes: the
numbers of `CounterRng`. The digests of every earlier test are unchanged, including those of
`boundsOfPoints` and `maxDistanceSquared`, whose kernels were rewritten.

`python scripts/validate.py --wsl`, then `python scripts/build_android.py --run-tests --measure`:
**every step passes** (17 configurations on Windows and Linux with 19 tests each, install and
consumer reporting CySkalyr 0.6.0, 18 of 18 programs on the Android ARM64 device).

| What | Reference | Result |
|---|---|---|
| `boundsOfPointRanges` | minima, maxima and the farthest point written without the library; then `boundsOfPoints` and `maxDistanceSquared(.., box.center())` range by range | 1 798 ranges of 0 to 256 points (249 empty), special values included, on every tier and five placements: no difference, nothing written outside the outputs; digest `0x3E1301B383F0D061` |
| `stableOrthonormalBasis` | unit lengths, right angles, `cross(tangent, bitangent) == normal` in f64 | worst error 5.2e-16 (f64), 2.5e-7 (f32), on the seam included; exact on the axes at compile time |
| the same, continuity | the basis of a neighbouring normal | a step of 1e-4 moves the basis by at most 1.9e-4 away from the seam; across the horizontal (a vertical wall) 2.4e-7, where `orthonormalBasis` jumps by 2 |
| `normalizeOr(q, fallback, minLength)` | the rule written on its own, 100 000 quaternions around the tolerance | no difference; not-finite inputs and tolerances give the fallback |
| `angularVelocityToFrame` / `FromFrame` | the axis of `rotationToFrame` / `rotationFromFrame`; `cross(spin, arm)` computed in each frame; the rotation made in one second | exact for the first two (60 000 draws, six frames); rotations agree within 6.7e-16 |
| `CounterRng` | `pcgHash(seed, key, subkey, n)` | every draw, in any order, from any starting draw |
| all of them | cross-platform digest | `0x1CA54103AB8879FC` on the six toolchains and on ARM64 |

### Speed

Refit of 4 096 points in clusters, ns per cluster (box and squared radius), reference machine
(x86-64, MSVC, AVX-512 tier):

| Points per cluster | plain loop | `boundsOfPoints` + `maxDistanceSquared` | `boundsOfPointRanges` |
|---|---|---|---|
| 16 | 36.8 | 23.1 | 9.3 |
| 64 | 150.9 | 29.3 | 17.1 |
| 128 | 300.6 | 38.4 | 25.8 |
| 256 | 599.5 | 55.4 | 43.9 |

The same on the Android ARM64 device (NEON):

| Points per cluster | plain loop | two calls | `boundsOfPointRanges` |
|---|---|---|---|
| 16 | 89.7 | 47.4 | 32.5 |
| 64 | 347.1 | 113.6 | 94.6 |
| 128 | 681.7 | 197.9 | 178.1 |
| 256 | 1336.7 | 364.7 | 344.4 |

Cyprism measured 44.1 ns per cluster with the two calls and 18.6 ns with its own kernels; one call
for all the clusters removes the difference. `boundsOfPoints` alone went from 0.28 to 0.17 ns per
point on SSE2 and from 0.14 to 0.08 on AVX2 (one pass over the three coordinates, lanes folded in
halves).

### Findings worth knowing

- **MSVC removes `x + 0.0f` when it packs stores.** Four of the six bounds written by the new
  kernel kept a negative zero, although the same inlined lines gave +0 in `boundsOfPoints`: the
  compiler merged four scalar stores into one vector store and dropped the additions of zero on
  the way. The parity test caught it on its first run (a box whose lower bound is a zero of the
  wrong sign). Zeros are now normalised by `v == 0.0f ? 0.0f : v`. Details in
  [SimdAndDeterminism.md](SimdAndDeterminism.md).
- **A digest may not depend on the amount of work.** The first version of the new parity test
  scaled its number of rounds with the reduced-work divisor of the Debug and sanitizer
  configurations, and its digest with it: those configurations failed on the digest alone. The
  number of rounds is now fixed.
- `orthonormalBasis` really flips on walls (a change of 2 in the tangent between two normals 2e-9
  apart): the request from Cyphys was founded.

### What is verified, and what is not

- Verified: everything above on MSVC, clang-cl, GCC, Clang (Linux) and NDK Clang, on the scalar,
  SSE2, SSE4.2, AVX2, AVX-512 and NEON tiers, under ASan, UBSan and TSan, static and shared, and
  through the installed package.
- Not verified: the new functions inside the libraries that asked for them (Cyprism's refit with
  its real meshes and its own timing harness; Cyphys's friction with `stableOrthonormalBasis`);
  `CounterRng` against CyNebyr's shaders (same formula, shaders not run here); the refit timing
  on Linux (not measured again) and on Intel processors; macOS; Windows ARM64 beyond syntax.

## Jalon 13 — 2026-11-30 (version 0.7.0)

What the first libraries to migrate asked for or ran into: an integer rounding that does not go
through the rounded float (Cyprism), a `sectorOf` that costs no more than the code it replaces
(CyOrbe), a shared library that finds CySokl by itself on Linux (Cyprism), and install prefixes
that stay usable while the validation runs (every library). **No result changes**: the digests of
every earlier test are the same.

`python scripts/validate.py --wsl --no-publish`, then
`python scripts/build_android.py --run-tests --measure --no-publish`: **every step passes** (17
configurations on Windows and Linux with 19 tests each, install and consumer reporting CySkalyr
0.7.0, 18 of 18 programs on the Android ARM64 device).

| What | Reference | Result |
|---|---|---|
| `truncToI64`, `floorToI64`, `ceilToI64`, `roundToI64` (f32) | `std::trunc`, `std::floor`, `std::ceil`, `std::round`, converted by hand (ends of the range beyond it, 0 for NaN) | a strided sweep of every f32 bit pattern (8 438 050 values; all of them with `CYSKALYR_TEST_EXHAUSTIVE`): no difference |
| the same (f64) | the same | 2 000 000 random bit patterns, then 2 000 000 integers and halves with their neighbours at every scale up to 2^64: no difference; the ends of the i32 and i64 ranges, 2^52 and 2^53 one by one |
| the same, at compile time | values written by hand | halves, 0.49999999999999994, 2^52 + 1, saturation, infinities, NaN (`static_assert`) |
| `floorToInt`, `ceilToInt`, `roundToInt` | the C library, for every value whose result fits | no difference (same sweeps) |
| `sectorOf` | `std::floor(world / size)` saturated by hand | 400 000 positions (random bit patterns, magnitudes from 1e-4 to 1e70, on the faces of sectors and one step on each side), seven sizes of which five are not powers of two: no difference |
| the ARM64 path | the tests above, run on the device | no difference: the four conversion instructions give the values of the portable code |
| run path of `libcyskalyr.so` | `ldd` on the installed library | finds `libcysokl.so.0.2` by itself (`$ORIGIN`, then the CySokl it was linked with) |
| publication of a prefix | a tree with a changed, an unchanged and a stale file, one of them held open for two seconds | replaced, left alone (same timestamp), removed; the held file is waited for |

### Speed

ns per value, a plain loop over 4 096 values (the old way is `static_cast<i64>(round(x))`, and
for `sectorOf` the code of 0.6.0). The x86-64 machine was shared with other builds: the range of
three passes is given.

| | x86-64, MSVC: before | after | ARM64, NDK Clang: before | after |
|---|---|---|---|---|
| `round` (f64) to an i64 | 2.7 to 3.9 | 1.2 to 2.2 | 1.86 | 0.53 |
| `floor` (f64) to an i64 | 1.8 to 2.9 | 1.3 to 2.1 | 1.35 | 0.54 |
| `round` (f32) to an i32 | 2.5 to 4.0 | 0.9 to 1.6 | 1.09 | 0.55 |
| `sectorOf`, three axes | 14.5 to 23.0 | 5.3 to 6.5 | 12.8 | 2.0 |

`packOctSnorm16`, which calls `roundToInt` twice: 11.3 to 17.9 ns with 0.6.0, 6.5 to 11.0 ns
with 0.7.0 on the same machine, the two programs run one after the other three times.

### Findings worth knowing

- **A range test written as a branch cost more than it saved on ARM64.** The first version of the
  i64 functions returned early for values out of range. On x86-64 it was twice as fast as the old
  way; on the ARM64 device it was 35 to 60 % **slower** (2.6 ns against 1.9 for `round`): the
  compiler vectorised the old expression and could not vectorise the new one. Found by the
  measurement run on the device, before anything was published. The functions now select values
  instead of jumping, and on ARM64 they use the instruction that does the whole work (`FCVTAS`,
  `FCVTMS`, `FCVTPS`, `FCVTZS`: saturating, 0 for NaN, which is exactly their contract).
- **A helper namespace `simd::detail` broke `Quat.h` and `Mat4.h` on ARM64 only**: those headers
  write `detail::` after a `using namespace simd`. The code is compiled on ARM64 alone, so the
  x86-64 matrix was green; the device build caught it. The namespace is `simd::hardware`.
- **The shared library did not find CySokl on Linux.** `libcyskalyr.so` named `libcysokl.so.0.2`
  as a dependency without a run path. The consumer test did not see it because it calls CySokl
  itself; a program that only calls CySkalyr, linked by GCC with `--as-needed`, failed to start
  (reported by Cyprism). The validation now runs `ldd` on the installed library.
- **The install step emptied the official prefix before writing it.** A compiler of another
  project held one header open, the removal stopped half-way, and `build/install` stayed without
  its library for a few minutes (restored from the last commit). Packages are now installed and
  checked in `build/staging/` and published file by file, last, when everything has passed.
- Multiplying by the inverse of the sector size instead of dividing gives nothing measurable
  (the compiler does it for a constant power of two) and would be exact for those sizes only:
  not done.

### What is verified, and what is not

- Verified: everything above on MSVC, clang-cl, GCC, Clang (Linux) and NDK Clang, under ASan,
  UBSan and TSan, static and shared, through the installed package, and on the Android device.
- Not verified: the new functions inside the libraries that asked for them (Cyprism's weld keys
  and its `extractCollisionSource` timing; CyOrbe's `syncEntitySectors`); the ARM64 conversion
  path under GCC and on Linux ARM64 (same intrinsics, never built here); Windows ARM64, where the
  portable code is used (syntax check only); the run path on macOS (`@loader_path`, never built);
  a shared Android package (none is produced).

## Jalon 14 — 2026-11-30 (version 0.8.0)

What Cyprism measured when it moved its meshlets onto the kernels: its bounds are 32-byte records
(the layout its GPU reads) and had to be copied into separate arrays before `cullSpheresAndCones`
could test them, and on ARM64 the refit of a cluster was 9 % slower than its own NEON loops.
**No result changes**: the digests of every earlier test are the same.

`python scripts/validate.py --wsl --no-publish`, then
`python scripts/build_android.py --run-tests --measure --no-publish`: **every step passes** (17
configurations on Windows and Linux with 19 tests each, install and consumer reporting CySkalyr
0.8.0, 18 of 18 programs on the Android ARM64 device).

| What | Reference | Result |
|---|---|---|
| `cullSpheresAndCones` on records | `overlaps(frustum, sphere) && !facesAway(cone, sphere, viewpoint)` cluster by cluster, and the fused formula written with `std::fma` | 7 761 clusters (edge cases of the cone, NaN, zeros of both signs) in three layouts: 32-byte records, two arrays of 16-byte records, two fields of a 44-byte structure; every tier, five placements, exact and fused: no difference, unused bits zero, nothing written outside the mask |
| `cullSpheres` on records | the mask of `cullSpheres` on separate arrays | word for word the same, same layouts and tiers |
| reads | blocks of the exact size of the records | no read past the fourth float of the last record (ASan on Windows and Linux) |
| `visibilityToBytes`, `visibleIndices` | the expected visibility, element by element | no difference; nothing written outside the outputs |
| `boundsOfPoints`, `maxDistanceSquared`, `boundsOfPointRanges` | the digests and references of Jalon 12 | unchanged on every tier, the rewritten NEON path included |
| the same, with a signalling NaN and with infinities of both signs | bounds and distances written by hand | clouds of 9, 16, 33 and 70 points, on every tier: exact (the NEON path notices them and walks the cloud again) |

### Speed

Frustum and cone culling of 65 536 clusters kept as 32-byte records, ns per cluster. The x86-64
machine was shared with other builds: the range of two passes is given.

| | one at a time | copied to arrays, then the kernel | the kernel on the records | then one byte each | or the list |
|---|---|---|---|---|---|
| x86-64, SSE2 | 13.9 to 15.1 | 5.9 to 7.6 | 1.8 to 2.7 | | |
| x86-64, AVX2 | | 5.0 to 6.1 | 1.0 to 1.4 | | |
| x86-64, AVX-512 | | 4.2 to 5.7 | 0.8 to 1.0 | 1.0 to 1.2 | 1.2 to 1.6 |
| ARM64, NEON | 8.4 to 9.6 | 8.2 to 8.3 | 5.7 to 6.0 | 5.9 | 5.7 |

Cyprism measured 0.85 ns (AVX-512) and 5.6 ns (NEON) with its own kernels on this layout, and
2.9 ns with CySkalyr 0.7 after its own transposition.

Bounds of points on the ARM64 device, before (0.7.0) and after, two passes:

| | 0.7.0 | 0.8.0 |
|---|---|---|
| `boundsOfPoints`, ns per point | 0.64 | 0.49 and 0.49 |
| `maxDistanceSquared`, ns per point | 0.66 | 0.58 and 0.57 |
| refit of a cluster of 16 points (`boundsOfPointRanges`), ns | 32.4 | 30.1 and 33.3 |
| 64 points | 109.3 | 80.8 and 95.2 |
| 128 points | 178.1 | 148.2 and 148.0 |
| 256 points | 344.4 | 284.0 and 283.0 |

The second pass ran while another project used the device (its plain loop took 379 ns for 64
points instead of 337): both are given. On x86-64 these kernels are unchanged (their minima were
one instruction already): 17 to 19 ns for a cluster of 64 points before and after.

### Findings worth knowing

- **The NEON loop was bounded by the number of operations, not by their latency.** A first
  attempt split the vectors between two independent sets of running bounds: no change on the
  device (110 ns for 64 points, as before) and none on x86-64. It was removed. A comparison and
  a selection are two operations on NEON where x86 has `minps`: twelve per vector of four points
  against six. `FMINNM` / `FMAXNM` are one operation each but return a NaN for a signalling NaN
  where the contract is to skip it; Cyprism's former kernel used them unchecked. The kernels now
  use them and sum the coordinates on the way (three more operations): a NaN sum sends the cloud
  back to the comparisons. Nine operations instead of twelve, and the same bits on every input.
- **Copying records into arrays costs more than the test.** On AVX-512 the copy takes four of
  the five nanoseconds. Reading the records where they are costs only the transposition in the
  registers.
- On NEON the record kernel gains less (5.7 ns against 8.2): the test itself, six planes and a
  cone on four lanes, is most of the time there.

### What is verified, and what is not

- Verified: everything above on MSVC, clang-cl, GCC, Clang (Linux) and NDK Clang, on the scalar,
  SSE2, SSE4.2, AVX2, AVX-512 and NEON tiers and their fused units, under ASan, UBSan and TSan,
  static and shared, through the installed package, and on the Android device.
- Not verified: the new kernels inside Cyprism (its `cullMeshletsBatch` on `GpuMeshletBounds`,
  its refit on the device with its own timing harness); the speed on Linux and on Intel
  processors; a scene sorted in space, where whole blocks are outside the frustum (the measured
  scene is random); Windows ARM64 beyond syntax; macOS.

## Shared Android prefix, consumer on the device — 2026-12-01 (version 0.8.0, no source change)

Cyprism and Cyveyl both reported that CySkalyr had no shared package for Android. The build script
could already produce one (`--shared`); it had never been run to the end, and no Android package,
static or shared, had ever been used through `find_package`.

`python scripts/build_android.py --shared --run-tests --no-publish`, then the same without
`--shared`: **every step passes**, 18 of 18 programs on the Android ARM64 device in both flavours.

| What | Result |
|---|---|
| the 17 test and example programs, linked to `libcyskalyr.so` and `libcysokl.so` | all pass on the device; the 18 digests they print are the ones of the static build |
| `tests/consumer`, cross-compiled against the **installed** package (`CySkalyr_DIR` in the prefix, nothing from the build tree), `-Wall -Wextra -Wpedantic -Wconversion -Wshadow -Werror` | builds; on the device, beside the libraries of the prefix: `CySkalyr 0.8.0 (shared) on CySokl 0.2.0 (shared) consumer OK`, NEON kernels |
| the same against the static package | `CySkalyr 0.8.0 (static) on CySokl 0.2.0 (static) consumer OK` |
| `libcyskalyr.so` | needs `libcysokl.so`, `libm.so`, `libdl.so`, `libc.so` only; soname `libcyskalyr.so`; no copy of CySokl in the package |
| the static prefix after this run | 58 files unchanged, none replaced |

`build/install-android-arm64-v8a-shared` is published. `build_android.py` now builds the consumer
at every run and runs it on the device with `--run-tests`.

### What is verified, and what is not

- Verified: the above, on one device (Meta Quest 3, Android 14), API level 28, NDK 27.2.
- Not verified: the package inside an application (an APK that loads the two libraries from its
  own `lib/arm64-v8a`): the programs ran from `/data/local/tmp` with `LD_LIBRARY_PATH`; the
  `x86_64` ABI; another API level.
- **A dependency that is not there yet**: the shared Android package of CySokl
  (`<CySokl>/build/install-android-arm64-v8a-shared`) holds version 0.1.0, its static one 0.2.0.
  CySkalyr was built against a CySokl 0.2.0 shared library built out of tree from CySokl's last
  commit (`build/deps/cysokl-android-arm64-v8a-shared/prefix`, rebuilt at every run: not a prefix
  to build against). A consumer of the shared Android package needs CySokl's own prefix in 0.2.0.
  **Done on 2026-12-01**: CySokl's own script rebuilt that prefix in 0.2.0 (9 of 9 of its tests on
  the device), and the shared Android package of CySkalyr 0.10.0 was rebuilt against it: 18 of 18
  programs, the consumer reporting `CySkalyr 0.10.0 (shared) on CySokl 0.2.0 (shared)`.

## Jalon 15 — 2026-12-01 (version 0.9.0)

What Cyphys found missing when it moved its public interface onto the shared types: a pose
without a scale, and the pose of a body whose position is an f64. An addition: nothing that
existed is touched, and **no result changes** (the digests pinned in the tests are the same, and
the 18 digests printed on the Android device are those of 0.8.0).

`python scripts/validate.py --wsl --no-publish`, then `python scripts/build_android.py --run-tests
--no-publish` with and without `--shared`: **every step passes** (17 configurations on Windows
and Linux with 19 tests each, install and consumer reporting CySkalyr 0.9.0, 18 of 18 programs on
the Android ARM64 device in both flavours).

| What | Reference | Result |
|---|---|---|
| `RigidTransform`, every function, f32 | the same function on a `Transform` whose scale is one | 20 000 random cases, bit for bit: points and directions both ways, product, inverse, `lerp`, `toMat4`, `toMat3x4`, bounds of a box and of a sphere, oriented box, change of frame |
| the same, run time against compile time | the value the compiler computes (`constexpr`) | 48 cases of six operations, the same bits (the SIMD path and the scalar one) |
| `DRigidTransform` | the 4x4 matrices in f64 | 20 000 cases: `parent * local` is the matrix product, `inverse` is the inverse of the matrix on both sides, associativity, `relativeTo` gives the local pose back, lengths are kept |
| `relativeTo` on f32 poses 1 m apart, 10 km from the origin | the same in f64, from the f32 poses | off by 3.4e-5 cm at most; `inverse(parent) * world` is off by 0.41 cm |
| `WorldRigidTransform`, a local point in the world | the rotation widened to f64 and brought back to unit length | 50 000 bodies up to 10 million km from the origin: the point rotated in f32 is within 5.2e-7 of its distance to the centre; the f64 overload is that reference exactly |
| back to local space, a shape in its body, `relativeTo` | the local point, the local pose | within 3e-6 of the distance plus three spacings of the f64 positions |
| the same pair of bodies, moved 10 million km | the pair near the origin | 20 000 pairs on a lattice of 1/64 cm: `relativeTo`, `inverseTransformPoint` and `toCameraRelative` give the same bits |
| `toCameraRelative` / `toWorld`, `cameraRelativeMatrix` | the position alone, the matrix of the relative pose | the rotation is untouched; the position comes back within one f32 rounding |
| `WorldRigidTransform(rigidPart(DTransform))`, `widened()` | the transform of the entity | the position is kept, the scale dropped, the rotation of unit length and the same rotation |
| `transformed(WorldRigidTransform, Aabb)` | every corner and eight inner points of 20 000 boxes (1 cm to 160 m), computed on the f32 path and on the f64 path | all 640 000 results inside; never more than the documented growth on any side |
| the same, without the growth | the box computed in f64 | points rotated in f32 leave it by 4.2e-7 of its reach at most: the growth (2e-6) is 4.7 times that |

### Findings worth knowing

- **A rigid transform is a `Transform` of scale one, to the bit.** Multiplying by one and
  dividing by one are exact, so a library that replaces one by the other changes no result. What
  it saves is 16 bytes per pose and a scale that could be set by mistake.
- **`inverse(parent) * world` is the wrong way to make a pose relative.** The inverse moves the
  translation of the parent through its rotation, and the difference of two large numbers is
  taken afterwards. `relativeTo` subtracts first: four orders of magnitude between the two, 10 km
  from the origin in f32.
- **An f32 rotation moves a point by 5e-7 of its distance to the centre, not by 6e-8.** The
  quaternion is of unit length only to one rounding, and the formula that rotates with it is
  exact for a unit quaternion only. This is what the growth of the world bounds is sized on.
- **Two random draws in one call are not the same inputs on every compiler.** A first version of
  the bounds test passed both draws as the arguments of one call: MSVC measured 4.28e-7 and the
  other compilers 4.21e-7, on different boxes. The library gave the same bits throughout; the
  draws are now one per statement, and the three measured figures are the same on MSVC, clang-cl,
  GCC, Clang and the Android device.

### What is verified, and what is not

- Verified: everything above on MSVC, clang-cl, GCC, Clang (Linux) and NDK Clang, with the SIMD
  layer and with the scalar fallback, under ASan, UBSan and TSan, static and shared, through the
  installed package, and on the Android device.
- Not verified: the types inside the libraries that asked for them (Cyphys has not been built
  against 0.9.0; its fingerprints will move where its own product renormalised a rotation);
  CyVekyr's moving frames on `DRigidTransform`; a schema of these types in CyKive (none exists);
  the speed of these functions (they are the inline functions of `Transform` without the scale:
  no measurement was added); Windows ARM64 beyond syntax; macOS.

## Jalon 16 — 2026-12-01 (version 0.10.0)

What Cyphys measured when it put the rigid poses of 0.9.0 in its hot paths: the world bounds of a
body cost twice its former code, the f64 point two and a half times, its frames with f64
translations were still written by hand, and its profile of a 6 % loss on sweeps pointed at
`Vec3::operator+=`. **Two results change**, both of functions introduced in 0.9.0
(`transformed(WorldRigidTransform, Aabb)`, `transformPoint(WorldRigidTransform, DVec3)`); the
digests pinned in the tests are the same, and the 18 digests printed on the Android device are
those of 0.9.0.

`python scripts/validate.py --wsl --no-publish`, then `python scripts/build_android.py --run-tests
--measure --no-publish` with and without `--shared`: **every step passes** (17 configurations on
Windows and Linux with 19 tests each, install and consumer reporting CySkalyr 0.10.0, 19 of 19
programs on the Android ARM64 device in the static flavour and 18 of 18 in the shared one).

| What | Reference | Result |
|---|---|---|
| `transformed(WorldRigidTransform, Aabb)` | every corner and eight inner points of 20 000 boxes (1 cm to 160 m), on the f32 path and on the f64 path | all 640 000 results inside; the box computed entirely in f64 with the rotation of unit length is inside as well; never more than the documented growth |
| the same, without the growth | the box turned in f32 and placed in f64 | points leave it by 1.9e-7 of its reach at most: the growth (2e-6) is ten times that |
| `transformPoint(WorldRigidTransform, DVec3)` | the matrix of the f32 rotation, widened, applied in f64 | the same bits; within 4.5e-7 of the distance to the centre of what the rotation of unit length gives |
| `frame * local`, `relativeToFrame` | the point of the frame in f64, the product of the rotations in f64 rounded once | the same bits; the frame prepared once gives the bits of the frame prepared at each call |
| into a frame and back, 10 000 km from its centre | the pose | off by 0.0001 cm through `widened()`; by 915 cm through the f32 rotation as it is |
| near the centre of the frame | `body * shape`, the f32 form | within 1e-6 of the distance |
| `normalizedOr` | a rotation that is zero, faint, or valid | the fallback, the fallback under the tolerance, the normalised rotation; the three types |
| `Vec2`, `Vec3`: `+=`, `-=`, `*=`, `/=` | every earlier test (they are used throughout) | no result changes |

### Speed

ns per body or per point. x86-64 with MSVC unless noted, the machine quiet; the ARM64 device was
shared, the range of the passes is given.

| | 0.9.0 | 0.10.0 | written by hand |
|---|---|---|---|
| world bounds of a local box, x86-64 | 30.6 | 16.9 | 14.1, not grown: does not contain every point |
| the same with GCC | | 12.7 | 7.8 |
| the same, ARM64 | 51 to 59 | 31 to 35 | 18 to 20 |
| a local point given in f64, x86-64 | 7.5 | 5.6 | 4.1 with a quaternion, 5.7 with the matrix |
| the same with GCC | | 3.7 | 11.6 with a quaternion |
| the same, ARM64 | | 6.8 | 6.2 with a quaternion |
| a pose in a frame, the frame prepared once, x86-64 | | 12.1 | 16.3 prepared at each call |
| the same, ARM64 | | 15.6 | 38 to 42 |
| a world pose seen from a frame, x86-64 | | 10.6 | 19.3 prepared at each call |
| the same, ARM64 | | 16.2 | 34 |
| sum of three points with `+=`, MSVC | 7.0 | 6.05 | 6.05 with three scalars |
| the same, ARM64 | | 3.0 | 3.0 |

### Findings worth knowing

- **Bringing a rotation back to unit length in f64 is for frames, not for bodies.** 0.9.0 did it
  in the two functions a simulation calls for every body, at the cost of a square root and four
  divisions each. For a point of the body the gain is of the order of the error an f32 rotation
  has anyway. For a frame it is what matters: going there and back 10 000 km from its centre is
  off by 9 m without it. A first plan for this milestone removed it from `widened()` as well; the
  measurement showed why it must stay.
- **`*this = *this + other` is not free with MSVC.** In a short loop on an accumulator the
  temporary is written to the stack and read back at each turn. Written component by component
  the accumulator stays in registers. Cyphys found it by profiling; none of the measurements of
  CySkalyr had such a loop.
- **With GCC, a loop that widens an f32 quaternion at each turn can be six times slower.**
  11.6 ns for `rotate(DQuat(q), p)` against 3.7 for the matrix form, which is why the f64 point
  of a world pose goes through the matrix. Looked at afterwards (GCC 13.3, `-O2` and `-O3`):
  `rotate(DQuat, DVec3)` is not the cause, it costs 1.8 ns on a stored `DQuat`. The loop
  vectoriser of GCC takes two iterations at a time and assembles the widened values through the
  stack, eight bytes written and sixteen read back at once, which makes the processor wait at
  each turn: 12.0 ns, and 3.2 with `-fno-tree-loop-vectorize`. The function alone, outside a
  loop, is compiled without that. Clang compiles the same loop at 1.7 ns, MSVC at 4.1.
- **A function that returns a box through memory can make its caller wait on ARM64.** The box
  was written float by float and read back two floats at a time to be widened: 36 ns against 27
  once `transformAabb` is always inlined.
- **Not explained**: the growth of the world bounds costs 13 ns on the ARM64 device, 5 with GCC
  and 3 with MSVC, for the same few operations. Ruled out by measurement on the device: the
  absolute values, the return through memory, the call out of line, the number of f64 operations
  (growing the box in f32 before placing it costs the same).
- **A measurement of 5 ns moves by 2 ns with where the code lands.** The same expression timed
  in two places of the program gave 4.1 and 6.1 ns with MSVC. The figures above are those of the
  final build; differences of that size are not conclusions.

### What is verified, and what is not

- Verified: everything above on MSVC, clang-cl, GCC, Clang (Linux) and NDK Clang, with the SIMD
  layer and with the scalar fallback, under ASan, UBSan and TSan, static and shared, through the
  installed package, and on the Android device. The four figures the tests print are the same
  on the seven of them.
- Not verified: Cyphys built against 0.10.0 (its two measurements, its frames moved to
  `frame * local`, its sweeps after the change of `+=`); the speed with clang-cl and with Clang
  under Linux (no measurement program is built in those configurations); whether other loops
  that widen f32 values to f64 at each turn (a `Mat3` to a `DMat3`: 6.2 ns with GCC against 2.1
  with Clang) meet the same vectoriser; Windows ARM64 beyond syntax; macOS.

## Jalon 17 — 2026-12-03 (version 0.11.0)

The elementary functions over arrays of `batch/ArrayMath.h`: `sin`, `cos`, `sinCos`, `exp`,
`exp2`, `log`, `log2` on f32 arrays, exact (the bits of the scalar function, on every tier) and
`cyskalyr::fast::` (f32 polynomials, a bound in ulps). No earlier result changes.

`python scripts/validate.py --wsl --no-publish`, then `python scripts/build_android.py --run-tests
--measure --no-publish`: **every step passes** (17 configurations on Windows and Linux with 20
tests each, install and consumer, 20 of 20 programs on the Android ARM64 device).

| What | Reference | Result |
|---|---|---|
| exact functions, every tier forced | the scalar function, on 5.4 million inputs per function (every bit pattern by steps of 1021, dense ranges around 0, the multiples of π/2 and the limits of the domain, special values) | the same bits on every tier, NaN for NaN |
| exact and fast, every length 0 to 70, every alignment, in place | the same function on whole arrays | the same bits; `sinCos` refuses the same array for the sines and the cosines |
| fast functions, out of their domain | the scalar `cyskalyr::fast` function | the same bits (those lanes are computed by it) |
| fast functions, in their domain | the exact function, in ulps of f32 | inside the bound on the test inputs: 1.5 ulp, 2 for `log2` |

Every f32 of the domain, measured once on x86-64 outside the tests (the largest error in ulps
against the f64 function rounded to f32):

| | domain | without FMA | with FMA |
|---|---|---|---|
| `fast::sin` | \|x\| ≤ 8192 | 1.255 | 1.255 |
| `fast::cos` | \|x\| ≤ 8192 | 1.247 | 1.248 |
| `fast::exp` | \|x\| ≤ 86 | 0.990 | 1.010 |
| `fast::exp2` | \|x\| ≤ 124 | 1.227 | 0.952 |
| `fast::log` | FLT_MIN to FLT_MAX | 0.893 | 0.879 |
| `fast::log2` | FLT_MIN to FLT_MAX | 1.941 | 1.029 |

### Speed

ns per element, 4096 elements per call. x86-64: AMD Ryzen 9 7900X with MSVC; ARM64: the Android
device. "Loop" is the scalar function called on each element (for `fast::`, the C library).

| | loop x86-64 | AVX2 | AVX-512 | loop ARM64 | NEON |
|---|---|---|---|---|---|
| `sin` | 13.3 | 1.65 | 1.52 | 17.3 | 10.9 |
| `sinCos` | 13.7 | 2.01 | 1.78 | 19.4 | 11.8 |
| `exp` | 10.7 | 1.83 | 1.35 | 23.6 | 11.3 |
| `log` | 10.1 | 2.03 | 1.30 | 28.6 | 12.6 |
| `log2` | 9.9 | 2.09 | 1.34 | 28.7 | 12.9 |
| `fast::sin` | 3.16 | 0.61 | 0.45 | 10.4 | 5.2 |
| `fast::sinCos` | 5.57 | 0.72 | 0.53 | 9.0 | 5.5 |
| `fast::exp` | 1.93 | 0.26 | 0.18 | 4.5 | 2.2 |
| `fast::exp2` | 29.6 | 0.20 | 0.12 | 4.2 | 1.6 |
| `fast::log` | 2.60 | 0.48 | 0.28 | 4.5 | 3.5 |
| `fast::log2` | 14.8 | 0.47 | 0.28 | 4.5 | 3.7 |

`benchmarks/versus` (clang-cl, AVX-512, on a development package, ns per value): exact `sin`
1.26, `exp` 1.39, `log` 1.38; `fast::sin` 0.35, `fast::exp` 0.18, `fast::log` 0.29; Eigen 0.28,
0.20, 0.43; the deterministic `sin` of Jolt 0.82.

### Findings worth knowing

- **The exact functions are exact because they run the scalar algorithm in f64 lanes.** Each
  element goes through the same operations as `cyskalyr::sin`, so its bits are those of the
  scalar function by construction; the cost is that an AVX-512 register holds eight elements
  and not sixteen. On the scalar tier one f64 lane was slower than the scalar function itself,
  so that tier calls it.
- **MSVC 19.4x produced a wrong sign in AVX-512 without `/EH`.** After the comparison that set
  one `__mmask8`, the compiler copied another mask register over it (`kmovb k2, k1`), and the
  sine of the elements in the tail of an array took the sign of another quadrant. Bisected to
  `/EHs-c-` alone on a small program; the same code with `/EHsc` is correct. The kernels now keep
  the quadrant as 0 or 1 values in f64 registers, not as masks held across several operations.
- **The fast functions on the scalar tier are slower than the C library** (x0.3 to x0.6 on both
  machines): the polynomials are written for lanes. That tier is chosen only on a processor
  without SSE2 or NEON.
- **`exp2f` and `log2f` of the Microsoft C library cost 29.6 and 14.8 ns**, against 1.9 and 2.6
  for `expf` and `logf`; the array functions do not depend on them.
- **The last two steps of the reduction by π/2 need TwoSum in f32.** Without it, `fast::sin`
  reached 2.34 ulp near the multiples of π/2; grouping the two last pieces made it 3.7 near 0.
- **Two sanitizer findings in the new kernels**, both fixed: GCC refused the AVX-512
  `roundscale` intrinsic under `-Wsign-conversion` in unoptimised builds (truncation goes through
  a conversion to int32 and back, exact on the range used), and UBSan reported the load of two
  floats through a `double*` aligned on 4 bytes (now a 64-bit integer load).

### What is verified, and what is not

- Verified: everything above on MSVC, clang-cl, GCC, Clang (Linux) and NDK Clang, every exact
  tier forced, with the SIMD layer and with the scalar fallback, under ASan, UBSan and TSan,
  static and shared, through the installed package, and on the Android device (4 test cases,
  14 243 checks).
- Not verified: the exhaustive accuracy on ARM64 (measured on x86-64 only; the tests check the
  bound on their inputs on the device); the speed with clang-cl and Clang under Linux beyond
  `benchmarks/versus`; `benchmarks/versus/RESULTS.md` against a published package; Windows ARM64
  beyond syntax; macOS.

## Jalon 18 — 2026-12-03 (version 0.11.0)

Faster with the same bits, and fast variants of the rotation operations (convention 4.14 of the
execution plan). **No exact result changes**: every digest of the regression tests is the one of
Jalon 17, on x86-64 and on the ARM64 device.

`python scripts/validate.py --wsl --no-publish`, then `python scripts/build_android.py --run-tests
--measure --no-publish`: **every step passes** (17 configurations on Windows and Linux, install
and consumer, Windows ARM64 syntax check, 20 of 20 programs on the Android ARM64 device).

| What | Reference | Result |
|---|---|---|
| `exp`, `exp2`, `log`, `log2`, `sin`, `cos`, `acos` (f32), short kernel and rounding test | the installed headers of Jalon 17, on all 2^32 f32 arguments (a digest of each function, outside the tests) | the same bits on every argument |
| `pow` (f32) | the earlier algorithm, on 2.4 billion random pairs (any bits, bases near 1, integer and small exponents, negative bases); the margin covers the measured largest gap between the two logarithms (2^-52, on every positive normal f32) | the same bits |
| the four arguments where the earlier `sin(f32)` is not correctly rounded (±0x1.c847eap+8, ±0x1.c716dcp+12) | their earlier bits, pinned in the tests | the same bits, at compile time and at run time |
| `slerp(Quat)` (three sines in f64 lanes) | the earlier version on 40 million random pairs (SSE2, AVX2, AVX-512 builds, outside the tests); in the tests, the compile-time result, for t = 0, 1/4, 1/2, 15/16, 1, 5/4, a negative dot and `slerp(q, q)` | the same bits |
| `sinLanes` (`simd/SinLanes.h`) | `sin(f32)` on every f32 of [-2.25, 2.25] once, a stride of 4093 patterns in the tests | the same bits on every backend |
| `fast::sin`, `fast::cos` (f32) | the exact functions, every f32 of \|x\| ≤ 2^13 | 0.6025 ulp at most, with and without FMA; the sign of zero kept |
| `fast::normalize` (`Vec3`, `Quat`), relative per component | `normalize` | 2.12 and 2.20 × 2^-23 (x64), 1.99 and 2.00 (ARM64); bound 5 × 2^-23 |
| `fast::slerp` | `slerp` | 4.00 × 2^-24; bound 6 × 2^-24 |
| `fast::inverse(Mat4)` | `inverse` | 1 ulp; bound 2 |
| refined reciprocal square root (`simd/Estimate.h`) | 1 / sqrt in f64 | 1.71 × 2^-23 (x64), 1.10 (ARM64); bound 4 × 2^-23 |

### Speed

`benchmarks/versus`, ns per value, 1024 values, AMD Ryzen 9 7900X, clang-cl and AVX-512, on a
development package; best of three runs. "Best other" is the fastest of DirectXMath, Eigen, GLM,
Jolt, fpm, lyah and rtm on that line.

| | before (Jalon 17) | exact | fast | best other |
|---|---|---|---|---|
| `exp` | 8.3 | 2.82 | 1.72 | rtm 3.38 |
| `log` | 10.2 | 2.64 | 2.54 | rtm 4.69 |
| `pow` | 32.9 | 11.04 | 4.31 | fpm 18.6 |
| `sin` | 4.2 | 3.29 | 1.53 | DirectXMath 1.84 |
| `cos` | 3.8 | 3.57 | 1.89 | DirectXMath 1.66 |
| `atan2` | 5.3 | 5.24 | 4.33 | rtm 3.89 |
| `quat.slerp` | 32 | 16.67 | 6.26 | rtm 11.06 |
| `vec3.normalize` | — | 1.53 | 1.28 | GLM simd 1.40 |
| `mat4.inverse` | — | 6.48 | 6.33 | Jolt det 6.40 |

The same programs under Linux (Clang 18, AVX-512, WSL): exact `exp` 2.97, `log` 2.89, `pow`
11.5, `slerp` 17.3; fast `slerp` 7.14 against 11.5 for rtm.

On the ARM64 device (measurement program, ns per call of the f32 function, Jalon 17 in
brackets): `exp` 9.03 (23.6), `log` 8.65 (28.6), `log2` 10.4 (28.7), `sin` 12.2 (17.3).

### Findings worth knowing

- **The rounding test is what makes a shorter kernel free.** The f32 functions round an f64
  value: a kernel with a relative error of 2^-51 instead of 2^-60 gives the same f32 unless its
  value falls within that error of the middle of two f32, which the 29 dropped bits tell
  exactly. The earlier algorithm then runs, about once in 2^24 arguments.
- **The earlier `sin(f32)` is not correctly rounded on four arguments.** A first margin of 16
  f64 ulps returned the correctly rounded value there, which is a change of bits; the margin is
  now 256, and those four keep the earlier result. `asin` was left as it was for the same reason
  (a new form changed the result at ±1).
- **With two f64 lanes the exact array kernels became slower than the scalar function** for
  `exp`, `exp2`, `log` and `log2` (x0.5 to x0.9 on SSE2, SSE4.2 and NEON), since the scalar
  function now uses a table the lanes do not: those tiers call the scalar function. AVX2 and
  AVX-512 keep the kernels (x1.5 to x3).
- **`r + r^3 P` turns -0 into +0.** The first form of the `fast::sin` polynomial did; it is now
  `r (1 + r^2 P)`, the same number of operations, the same bound.
- **What stays behind another library, and why**: `atan2` exact (5.2 ns against 3.9 for rtm and 4.0
  for Jolt deterministic, which are not correctly rounded; not reworked in this jalon); `slerp`
  exact (16.7 against 11.1 for rtm: an arc cosine and three sines with the bits of the exact
  functions);
  `quat.toMatrix`, `vec3.cross`, `vec3.dot` (0.1 to 0.6 ns: the 12-byte `Vec3` is loaded in two
  parts, a layout fixed by convention 4.6); DirectXMath's scalar `sin` and `cos` loops are
  vectorized by Clang under Linux (0.25 ns), ours call a function that the compiler does not
  vectorize.

### What is verified, and what is not

- Verified: everything above on MSVC, clang-cl, GCC, Clang (Linux) and NDK Clang, with the SIMD
  layer and with the scalar fallback, under ASan, UBSan and TSan, static and shared, through the
  installed package, and on the Android device.
- Not verified: the exhaustive bit identity on ARM64 (checked on x86-64; the device runs the
  digests and the pinned cases); `pow` on all pairs (2^32 random pairs and the bound);
  `benchmarks/versus/RESULTS.md` against a published package; Windows ARM64 beyond syntax; macOS.

## Audit of 2026-12-22 (not released yet, version 0.13.0 to come)

Thirteen defects and one missing kind of test, listed by an audit of the version 0.12.1. Every
defect was reproduced by a test before it was corrected; the results change, see `VERSION.md`.

| | Before | After |
|---|---|---|
| B1: rays aimed at a sphere of 10 cm from 500 m, f32 | 35 % missed, 23 % false hits | none, up to 1 km; distance within 0.03 cm |
| B2: capsule or box resting on the ground, 600 steps of 5 cm | 0 cm travelled | the whole way, on planes, boxes, triangles, tiles and meshes, flat or tilted, up to 1 km from the origin |
| B3: `relativeTo(Transform)`, stretched parent | off by as much as the parent is far | 1e-4 cm at 1 km |
| A1: sphere pushed again into a triangle it touches | goes through in 5 % of the cases | never (200 000 pushes) |
| B4: `slerp(DQuat)`, two rotations 0.063 rad apart | 1.0e-6 rad | 1e-15 |
| B5: `toRotator` and back | 0.088 degree near a pole, a roll of -180 | 1.5e-5 degree (f64), 5.7e-5 (f32) |
| B6: `fromTo`, nearly opposite vectors | 0.23 degree (f32), 1.7e-7 rad (f64) | 8.4e-7 rad, 1.6e-15 rad |
| B7: `localInSector` within a rounding of the upper face | the size itself | below the size, for any size |
| B8: boxes of which a transformed point is outside, f32 | 76 % with `transformed` | none with `transformedBounds`; no corner outside `Sphere::fromAabb` |
| B9: `closestPoint` on a flat triangle of 1 m | up to 1 m off | 0.002 cm |
| B10: `inCone`, half angle 0.01 degree, f32 | the axis only | uniform (100 rings, 355 to 456 draws for 400) |
| B11: nearly parallel segments, f32 | 5e-4 of their length too far | 1e-7 of their length |
| B12: ray along a face; mirror at 1e-16 | NaN; lost | as `RaySlabs`; found from 1e-17 to 1e17 (f32) and 1e-150 to 1e150 (f64) |

Digests, identical with MSVC, clang-cl, GCC and Clang, and with NDK Clang on the ARM64 device:

| Stream | Digest |
|---|---|
| engine tools (sweeps, closest points, decomposition, screen) | `0x0C99266DCA8B2FE9` |
| 2 000 rounds of every distribution, `Pcg32` seed 2026 | `0x543CE79B2F9F8948` |
| same, `Xoshiro256` seed 2026 | `0x4A169AEF55526EFF` |
| `examples/DeterministicRandomAndCurves` | `0x0AB3AC9E9AFE623D` |

The other digests are those of 0.12.1.

### Cost

One call in ns, 0.12.1 then now, best of several runs on the same machine (x86-64):

| | clang-cl | MSVC | GCC |
|---|---|---|---|
| `closestPoints(Segment, Segment)` | 5.3, 6.9 | 9.1, 11.0 | 5.9, 7.6 |
| `closestPoint(Triangle)`, above the face | 9.0, 10.8 | 9.3, 11.7 | 9.6, 12.1 |
| `Sphere::fromAabb` | 1.1, 2.7 | 1.1, 2.7 | 1.0, 2.8 |
| `localInSector` | 0.6, 0.8 | 0.6, 2.2 | 0.6, 0.9 |
| `Quat::fromTo` | 2.7, 2.8 | 4.2, 5.5 | 3.3, 3.7 |
| `intersect(Ray, Aabb)` | 2.0, 2.2 | 4.1, 4.4 | 2.5, 2.6 |
| `transformed`, then `transformedBounds` (`Transform`, `Aabb`) | 3.2, 15.6 | 9.3, 17.7 | 3.9, 10.9 |

`intersect(Ray, Capsule)` costs 1 to 7 ns more. The sweeps take 0.9 to 1.15 times as long;
`closestPoints(Segment, Triangle / Aabb)` 1.02 to 1.27. `slerp`, `toRotator`, `inCone` and `decompose`
cost the same within the noise of the measurement. The batch kernels did not change.

On the ARM64 device, now, beside the figures of Jalon 7 (another day, another version):
`intersect(Ray, Capsule)` 40 ns (27), `sweep(Sphere, Triangle)` 189 (186), `sweep(Sphere, Aabb)` 575
(490), `sweep(Capsule, Triangle)` 680 (700), `sweep(Capsule, Aabb)` 2686 (2588),
`closestPoints(Segment, Triangle)` 165 (151); `transformed(Mat3x4, Aabb)` 17, `transformedBounds` 28.

### Findings worth knowing

- **A discriminant is not the only way to a distance.** `b * b - c` and `a * e - b * b` subtract
  two large numbers to find a small one; the same quantity written with the perpendicular part, or
  with a cross product, has no cancellation. It replaced the thresholds the audit suggested (B1, B11).
- **`cross()` is slow in short scalar functions under GCC and MSVC**: it goes through a register that
  is written to memory and read back. By components it gives the same bits.
- **An incremental MSVC build may be stale on a French Windows.** Ninja looks for the English text of
  `/showIncludes`, finds none and records no header dependency: after a change in a header, remove the
  object files. `validate.py` always starts from empty directories.
- **`isNaN(x)` is `x != x`**: a file compiled with fast math folds it to false. `isFinite`, `isInf` and
  `clampFinite` look at the bits and keep working there.

### What is verified, and what is not

- Verified: `python scripts/validate.py --wsl --no-publish`, every step passes, 23 of 23 tests in each
  of the 17 configurations (MSVC, clang-cl, GCC, Clang; Debug and Release; static and shared; scalar
  fallback; ASan, UBSan, TSan), the installed package and its consumer; then
  `python scripts/build_android.py --run-tests --no-publish` on the Android device (NEON), static and
  shared, 0 failures; and `python scripts/validate_cyngine.py --wsl` (the engine's compiler, its four
  tiers, Windows and Linux), 23 of 23 each.
- Not verified: the libraries that use CySkalyr have not been rebuilt against it; the speed before and
  after on ARM64 in one same run; Windows ARM64 beyond syntax; macOS.
- Known limit: a sphere whose centre, or a capsule whose axis, is inside the obstacle has no way out to
  report. Every motion then hits at time 0 and the depth is less than the real one.

## Jalon 22 — 2026-12-04 (version 0.12.0)

What an audit of the library found under the engine's conditions (Clang 23.1.7, Windows, Linux,
Android, large worlds, use by Cyphys): costs of organisation, not of arithmetic. Types that
compute in registers (`Vec3A`, `Vec3Wide`, `Mat3Wide`), loads that let Clang keep a temporary
`Vec3` in registers, a `cross` by components on NEON, an overlap test of f32 boxes without a
branch. **No result changes**: every digest of the regression tests is the one of Jalon 17, and
every row of the before / after programs has the same digest.

| What | Result |
|---|---|
| `python scripts/validate.py --wsl --no-publish` | Every step passes: 17 configurations at 23 tests each (MSVC, clang-cl, GCC, Clang; Debug, Release, ASan, UBSan, TSan, shared, scalar fallback), install and consumer, static and shared, Windows ARM64 syntax check. |
| `python scripts/validate_cyngine.py --wsl` (Clang 23.1.7, the engine's toolchain files) | Debug, Development, Test, Shipping on Windows and on Linux: 23 of 23 tests in each of the 8. |
| `python scripts/build_android.py --run-tests --measure --no-publish`, then `--shared --run-tests --no-publish` | 21 of 21 and 20 of 20 programs on the Quest 3. |
| New suite `cyskalyr_register_and_wide_regression` | 10 test cases, 12 095 571 checks, 0 failures in the optimised builds, the same count on x86-64 and on the device (755 896 where the tests divide their work: Debug, sanitizers, assertions on). |

The first run of the matrix failed one configuration (`msvc-release-scalar`, see the findings);
the figures above are those of the second run, on the final sources. Those runs carried the
version number 0.11.1. The release then changed the number alone (`core/Version.h`, the
contracts test, the consumer project), checked by `python scripts/validate.py --quick
--no-publish` (policies, `msvc-release` at 23 tests, install and consumer, static and shared);
the published packages are built from the released sources.

| What | Reference | Result |
|---|---|---|
| `Vec3A`, every function | the `Vec3` function of the same name, 200 000 random triples (ordinary magnitudes, special values, random bit patterns), and the compile-time results | 0 ulp; the padding float is never part of a result (zero, NaN or infinity there) |
| `rotate`, `inverseRotate`, `Mat3 * Vec3A` | `rotate(Quat, Vec3)`, `inverseRotate`, `Mat3 * Vec3`, 200 000 random inputs, the last matrix of an array included (36 bytes read, no more) | 0 ulp |
| `Vec3Wide`, `Mat3Wide`, every function | lane by lane, the `Vec3` / `Mat3` function, 100 000 groups of four | 0 ulp; `scatter` to 12-byte vectors writes 12 bytes each |
| a contact row solved four at a time | the same row solved alone with `Vec3`, and with `Vec3A` | the same bits |
| `overlaps`, `overlapsInterior`, f32 and f64 boxes | the comparisons written one by one, 400 000 pairs from a small set of coordinates (equal faces, empty boxes, infinities, NaN) | the same answer |
| `transpose4`, `loadTransposed`, `storeTransposed` | the 16 floats moved one by one | the same bits |
| existing functions, before and after (program outside the repository, 29 rows over the public API) | `36cf785` | the same digests under Clang 23.1.7 (SSE2 and `x86-64-v3`), GCC 13, MSVC 19.40 and NDK Clang 18 |

### Speed

**Existing functions, before → after, the same bits** (program outside the repository, ns per
call, AMD Ryzen 9 7900X and Meta Quest 3; the engine's Clang 23.1.7 with
`-O2 -ffp-contract=off -fno-fast-math`, smallest of five interleaved runs; NDK Clang 18 on the
device, four runs). Rows within the noise are not listed.

| | x86-64 SSE2 | x86-64-v3 | Quest 3 |
|---|---|---|---|
| `cross(a - b, c - d)` | 1.66 → 1.03 (x1.62) | x1.58 to 1.71 | x2.76 |
| `cross(a, b)` on two arrays | equal | equal | x3.16 |
| `v = rotate(q[i], v)`, a chain | 6.42 → 5.03 (x1.28) | x1.34 | x1.53 |
| `rotate(q, v)` on arrays | equal | equal | x1.90 (`fast::rotate` x2.1) |
| `transformPoint(RigidTransform, p)` | equal | equal | x1.84 |
| `v = normalize(cross(c[i], v) + c[i])`, a chain | 12.6 → 9.2 (x1.37) | x1.34 | x1.13 |
| `determinant(Mat3)`, `inverse(Mat3)` | equal | equal | x1.69, x1.22 |
| `M = orthonormalize(M[i] * M)`, a chain | 14.8 → 13.6 (x1.09) | x1.14 | x1.05 |
| contact rows written with `Vec3` | x1.04 to 1.07 | x1.06 to 1.10 | x1.03 to 1.08 |
| GCC 13 (WSL), MSVC 19.40: every row | 0.96 to 1.02 | | |

**`cyskalyr_measurements --only registers`**, ns, the same computation with `Vec3` → with the
type in a register (the same bits):

| | clang-cl (SSE2) | MSVC | GCC 13 (WSL) | Quest 3 |
|---|---|---|---|---|
| `cross(a - b, c)` | 1.19 → 0.84 | 1.51 → 1.05 | 1.10 → 0.50 | 1.49 → 2.18 |
| `normalize(cross(a - b, c))` | 2.44 → 1.63 | 3.14 → 1.66 | 2.83 → 1.62 | 7.00 → 5.96 |
| `rotate(q, a)` | 1.34 → 1.09 | 1.65 → 1.25 | 1.44 → 1.19 | 5.18 → 4.30 |
| `Mat3 * cross(a, b)` | 1.61 → 1.20 | 2.27 → 1.43 | 1.79 → 1.14 | 4.00 → 5.51 |
| contact row, `Vec3A` stored | 6.76 → 4.47 (x1.51) | 8.85 → 7.74 (x1.14) | 8.47 → 4.62 (x1.83) | 24.8 → 15.0 (x1.65) |
| contact row, `Vec3A` computed from 12-byte data | 6.76 → 5.99 (x1.13) | 8.85 → 15.8 (x0.56) | 8.41 → 6.13 (x1.37) | 27.1 → 17.6 (x1.54) |
| contact row, full inverse inertia, `Mat3 * Vec3A` | 9.66 → 6.45 (x1.50) | 12.6 → 9.87 (x1.27) | 12.1 → 6.85 (x1.77) | 28.5 → 21.1 (x1.35) |
| four rows per pair of bodies, `Vec3A` stored | 9.69 → 7.78 (x1.25) | 12.2 → 11.7 (x1.04) | 13.6 → 7.84 (x1.73) | 27.8 → 20.3 (x1.37) |
| four independent rows at a time, `Vec3Wide` | 6.54 → 4.29 (x1.53) | 8.74 → 4.63 (x1.89) | 8.18 → 4.26 (x1.92) | 24.7 → 13.0 (x1.91) |
| four independent rows, `Mat3Wide * Vec3Wide` | 9.46 → 5.21 (x1.82) | 12.5 → 6.00 (x2.09) | 11.7 → 5.20 (x2.25) | 28.5 → 16.6 (x1.72) |
| `overlaps` (f32), one box against the others, half overlap | 1.75 → 0.73 | 2.30 → 0.78 | 1.75 → 0.75 | 4.36 → 2.81 |
| the same, almost all overlap | 1.62 → 0.73 | 2.58 → 0.78 | 1.86 → 0.75 | 4.26 → 2.81 |
| the same, almost none | 0.62 → 0.73 | 0.58 → 0.78 | 0.63 → 0.75 | 3.83 → 2.81 |
| `overlaps` (f32), pairs of an array, half overlap | 1.84 → 1.04 | 2.00 → 1.10 | 1.71 → 1.44 | 5.23 → 4.68 |
| the same, almost none | 0.62 → 1.04 | 0.70 → 1.11 | 0.61 → 1.44 | 3.04 → 4.67 |

### Findings worth knowing

- **A 12-byte `Vec3` that one function computes and the next one reads is where the time goes.**
  With integer-typed 8-byte loads, Clang kept such a temporary in memory, and the load waited for
  the two 4-byte stores before it (a store-forwarding stall, 10 to 12 cycles). Float-typed halves
  (`_mm_loadl_pi`, `_mm_storel_pi`) let it promote the temporary to registers: the same
  instructions for a value at rest, the same bits.
- **The same change is slower under GCC and MSVC**, which compile `_mm_loadl_pi` as a merge
  into a register: `cross` on two arrays 0.68 → 0.93 ns, `inverse(Mat3)` 2.64 → 4.08 ns under
  GCC 13; `cross(a - b, c - d)` 2.0 → 12.5 ns and the contact rows 8.4 → 11.8 ns under MSVC. The
  first validation run was green and the first measurements, made with Clang only, showed
  nothing: the comparison under the two other compilers did. The float-typed halves are now
  taken under Clang only (`simd/Float4.h`); GCC and MSVC are back to their times of `36cf785`.
- **A product in lanes is not a gain for 12-byte operands.** `Mat3 * Mat3` in lanes: x1.22 at
  rest, 0.78 in `R * diag * Rᵗ`, 0.75 in `orthonormalize(M * N)` (bound by the shuffles).
  `Mat3 * Vec3` in lanes: x1.42 at rest, 0.71 (SSE2) and 0.54 (AVX2) after a scalar product
  (`(M * N) * v`), 0.14 to 0.31 with one load per column of a temporary matrix (Clang widens
  such loads to 16 bytes when 16 bytes can be read, which defeats the promotion). `Mat3.h` is
  unchanged; the product in lanes exists where the operand is already in a register,
  `Mat3 * Vec3A`, which reads the matrix as floats 0..3, 4..7 and 8.
- **On NEON a cross product of 12-byte vectors is faster by components**: 1.1 against 2.5 ns in
  a loop over two arrays (the compiler vectorises it across iterations), 12.8 against 19.5 ns
  when the operands were just written. For values already in a register (`rotate`, `Vec3A`) the
  rotation of three lanes is now one table lookup (`vqtbl1q_u8`) instead of two instructions:
  `rotate(Quat, Vec3)` x1.90 on the device.
- **An overlap test without a branch costs the same whatever the answer**, which is a gain when
  the answer cannot be guessed (a box tree) or is yes, and a loss when it is almost always no
  (0.6 → 0.75 ns against one query box, 0.6 → 1.0 to 1.4 ns for pairs of an array; on the
  device 3.0 → 4.7 ns for pairs, while one query box gains in the three populations). Taken for
  f32 boxes. For f64 boxes the comparisons joined by `&` gave 1.05 → 0.73 ns under Clang (SSE2)
  and x1.3 on the device, but 3.4 ns under MSVC (0.6 to 3.1 before) and 1.15 ns under Clang with
  AVX2 (0.6 to 1.6 before): `overlaps(DAabb, DAabb)` is unchanged.
- **`Vec3A` is for chains, not for loops of one operation.** A loop that applies one operation to
  arrays of `Vec3` is vectorised across elements by GCC (`length` and `distance` over two arrays:
  0.72 ns with `Vec3`, 1.82 ns with `Vec3A`; `a / s + a / b` 0.93 against 1.11; `clamp` 0.34
  against 0.47) and by NDK Clang 18 on the device (`dot` 0.80 against 1.19 ns, `cross(a, b)`
  1.17 against 1.68, `length` and `distance` 2.26 against 3.19, `Mat3 * cross(a, b)` 4.00
  against 5.51); the rows of a solver, where each operation feeds the next, gain x1.04 to x2.3
  under every compiler and on the device once the data is stored as `Vec3A` or taken four at a
  time.
- **Under MSVC, `Vec3A(v)` on 12-byte data just written is slow** (the row computed from 12-byte
  data: 8.9 → 15.8 ns): there, store the hot data as `Vec3A` (x1.14) or take four rows at a time
  (x1.9 to 2.1).
- **MSVC refused the scalar fallback** (`msvc-release-scalar`, warning C4723, potential division
  by zero): the fourth lane of `Vec3A / Vec3A` divided the padding of one operand by the padding
  of the other. It now divides by `b.z`; no function of `Vec3A` divides by the padding.

### What is verified, and what is not

- Verified: everything above on MSVC, clang-cl, GCC, Clang (Linux) and NDK Clang, with the SIMD
  layer and with the scalar fallback, under ASan, UBSan and TSan, static and shared, through the
  installed package, under the engine's Clang 23.1.7 in its four tiers, and on the Android
  device.
- Not verified: the new types inside Cyphys (its solver still uses `Vec3` and its own
  `Wide4.h`; `docs/CyphysAuditInput.md` lists what to try and what to measure there); x86-64
  figures on another processor than a Zen 4, ARM64 figures on another device than the Quest 3;
  the speed of the new types under MSVC with `/arch:AVX2`; Windows ARM64 beyond syntax; macOS.

## Jalon 21 — 2026-12-04 (version 0.11.0)

Cyngine's handoff (`CyngineCore/docs/libraries/handoff/CySkalyr.md`): build and test under the
engine's conditions, against CySokl `2648905` (0.3.0). **No result changes**: the same bits as
`2c30d13`, the revision Cyngine copied.

| What | Result |
|---|---|
| Starting point, before any change | CySokl 0.3.0 (clean tree, `2648905`); the Windows and Linux matrix had already run against it (same source fingerprint in `build/deps`); Android rebuilt CySokl 0.3.0 into `build/deps` and passed. |
| Bits against `2c30d13` (program outside the repository, 29 groups of exact functions, two million inputs each, half of them random bit patterns: sin, cos, tan, sinCos, atan, atan2, asin, acos, exp, exp2, log, log2, log10, log1p, tanh, pow, sqrt, rsqrt, cbrt, f64 trigonometry, Vec3, Quat products, rotations, slerp, nlerp, axis-angle, Mat3 / Mat4 from quaternions, Mat4 products and inverse, Mat3 inverse, Transform composition, DVec3 / DQuat) | The same digests in all 12 builds: clang-cl 23.1.7 on Windows, Clang 23.1.7 and GCC 13 on Linux, each for SSE2 alone and for AVX2 + FMA (`/arch:AVX2 -mfma`, `-march=x86-64-v3`), old and new headers. Windows and Linux agree. |
| `python scripts/validate_cyngine.py --wsl` (Clang 23.1.7, the engine's toolchain files, CySokl compiled for each tier) | Debug, Development, Test, Shipping on Windows and on Linux: 22 of 22 tests in each of the 8. |
| `python scripts/validate.py --wsl --no-publish` | Every step passes (17 configurations, install and consumer, Windows ARM64 syntax check). |
| `python scripts/build_android.py --run-tests --measure --no-publish`, then `--shared` | 20 of 20 and 19 of 19 programs on the Quest 3, against CySokl 0.3.0. |

Found on the way:

- The first Shipping run failed `cyskalyr_kernel_symbols`: with ThinLTO the object files are LLVM
  bitcode, which `llvm-objdump` cannot disassemble. The script now checks only the symbols of
  bitcode objects.
- Measured in the engine's conditions (headers compiled for SSE2 alone), `sinCos(f32)` had become
  slower than before Jalon 18: 10.6 ns against 6.0. Its two short kernels, each with its own
  reduction, only win where the target fuses; Clang also paired them in two f64 lanes, which
  made it worse. It now takes them only when `CYSKALYR_SCALAR_FMA` is 1: 6.0 ns with SSE2 alone,
  4.6 with AVX2 + FMA (5.6 before). Same bits.

`cyskalyr_measurements` of `2c30d13` and of this tree, both built with the engine's clang-cl
23.1.7 (Release, `/O2`, no `/arch`: the inline functions compiled for SSE2, the batch kernels
selected at run time), against the same CySokl 0.3.0, run alternately on an idle AMD Ryzen 9
7900X, best of four runs, ns per call:

| Function | 2c30d13 | Now | |
|---|---|---|---|
| `exp` (f32) | 9.00 | 2.58 | x3.5 |
| `exp2` (f32) | 13.60 | 2.45 | x5.6 |
| `log` (f32) | 10.23 | 2.67 | x3.8 |
| `log2` (f32) | 10.91 | 3.34 | x3.3 |
| `pow` (f32) | 28.92 | 7.42 | x3.9 |
| `sin` (f32) | 3.83 | 3.56 | x1.08 |
| `cos` (f32) | 3.72 | 3.79 | x0.98 |
| `atan2` (f32) | 4.75 | 4.60 | x1.03 |
| `sinCos` (f32), arrays of 4096 values in [-100, 100] | 6.03 | 6.01 | x1.00 |
| `inverse(Mat4)` | 9.38 | 6.55 | x1.43 |
| `slerp(Quat, Quat)` | 30.94 | 15.32 | x2.0 |
| `Transform -> Mat3x4` | 2.62 | 2.11 | x1.24 |
| `normal` (random) | 21.62 | 14.42 | x1.50 |
| `onUnitSphere` (random) | 13.59 | 12.37 | x1.10 |
| `randomRotation` | 24.62 | 23.72 | x1.04 |
| `Quat * Quat`, `rotate(Quat, Vec3)`, `Mat4 * Mat4`, `Transform * Transform`, the f64 functions, `tan`, `asin`, `atan`, `cbrt`, `log10`, `log1p`, `tanh` | unchanged within 2 % | | |

Not verified: unity builds (the kernel files are excluded from grouping; the three other files
were not tried grouped); the trace-on tiers (`--cyinsight-source`).

## Jalon 20 — 2026-12-04 (version 0.11.0)

The gaps left by Jalon 19: `atan2` and `quat.toMatrix` under Linux, `quat.mul`, `quat.rotate`,
`fast::cos`, `fast::normalize`, `mat4.inverse`, `mat4.mulVec4`, `vec3.cross`. **No exact result
changes**: every digest of the regression tests is the one of Jalon 17.

`python scripts/validate.py --wsl --no-publish`, then `python scripts/build_android.py --run-tests
--measure --no-publish` and `--shared --run-tests --no-publish`: **every step passes** (17
configurations on Windows and Linux, install and consumer, Windows ARM64 syntax check, 20 of 20
and 19 of 19 programs on the Android ARM64 device). A first run failed on GCC and Clang under
Linux only: the new accuracy test promoted f32 to f64 implicitly (`-Wdouble-promotion`); fixed.

| What | Reference | Result |
|---|---|---|
| `atan2` (f32), degree-3 kernel, margin 2^19 | the earlier algorithm, outside the tests: 4 billion random pairs (bit patterns, half of them with close exponents, an eighth with tiny or subnormal y), the integer grid -2048..2048 squared, 18.9 billion pairs within 4096 ulps of the ratios tan(π/16), tan(3π/16), tan(π/8), 1 and their inverses; in the tests, the pairs of Jalon 19 | the same bits; gap between the short kernel and the earlier algorithm at most 147 403 f64 ulps (2^17.17) on 2.1 billion pairs, bound 2^17.5 |
| `fast::atan2` (f32) | `std::atan2` in f64, 4 billion pairs | 0.5383 ulp; the same f32 as `atan2` for 99.83 % of them |
| `fast::multiply(Quat, Quat)` | `a * b`, unit quaternions | 3.00 x 2^-24 (x64 FMA, 2 million pairs), 2.00 on the device; bound 6 |
| `fast::rotate(Quat, Vec3)` | `rotate`, unit quaternions | 8.09 x 2^-24 \|v\| (x64 FMA), 7.21 on the device, the same bits without FMA; bound 12 |
| `fast::multiply(Mat4, Vec4)` | `m * v`, relative to the sum of the absolute terms | 3.91 x 2^-24 (x64 FMA), 3.76 on the device; bound 6 |
| `fast::inverse(Mat4)` | the f64 inverse, relative to k max\|inverse\| (k the condition number in the infinity norm), entries in [-4, 4], \|det\| > 10^-3 | 2.65 x 2^-24 (x64 FMA; `inverse` itself 4.25), 1.88 on the device; bound 8; without FMA within 1 ulp of `inverse` (bound 2) |

### Speed

`benchmarks/versus`, ns per value, 1024 values, AMD Ryzen 9 7900X, AVX-512, smallest of six
interleaved runs (Windows, clang-cl) and of five (Linux, Clang 18, WSL).

| | Jalon 19 | exact | fast | best other (Windows) | Linux exact / fast | best other (Linux) |
|---|---|---|---|---|---|---|
| `atan2` | 3.85 / 3.73 | 3.50 | 2.82 | rtm 3.86 | 3.47 / 2.86 | Jolt 3.26 |
| `sin` | 3.3 / 1.6 | 3.15 | 1.49 | DirectXMath 1.50 | 3.13 / 1.62 | DirectXMath 0.23 (loop vectorized by Clang) |
| `cos` | — / 1.72 | 3.45 | 1.70 | DirectXMath 1.50 | 3.46 / 1.89 | DirectXMath 0.25 (the same) |
| `quat.mul` | 0.96 | 0.95 | 0.88 | Jolt 0.83 (det 0.92) | 1.08 / 0.89 | Jolt 0.89 |
| `quat.rotate` | 1.38 | 1.35 | 1.11 | Jolt 1.14 | 1.46 / 1.14 | Jolt 1.00 (det 1.15) |
| `quat.toMatrix` | 1.37 | 1.39 | — | DirectXMath 1.48 | 1.37 | Jolt 1.20 |
| `mat4.mulVec4` | 1.28 | 1.30 | 1.25 | DirectXMath 1.24 | 1.25 / 1.24 | Eigen 1.24 |
| `mat4.inverse` | 6.28 / 6.11 | 6.34 | 5.55 | Eigen 5.84 | 6.11 / 5.63 | Jolt 5.11 |
| `vec3.normalize` | 1.52 / 1.18 | 1.52 | 1.17 | GLM simd 1.09 | 1.54 / 1.17 | GLM simd 1.08 |
| `vec3.cross` | 0.98 | 0.95 | — | rtm 0.72 | 1.05 | GLM simd 0.74 |

### Findings worth knowing

- **A shorter polynomial under the same rounding test still gives the same bits**: the test only
  needs a bound on the gap to the earlier algorithm. One coefficient less in `atan2` (2^-40.5 →
  2^-35.6) moves 0.13 % of the pairs to the earlier algorithm and saves 10 %; one test of the
  domain on max(|y|, |x|) and min(|y|, |x|) instead of two, and the sign or-ed in, another 5 %.
- **`fast::atan2` was slow for its branches, not its arithmetic**: three tests of the domain
  (two transfers to integer registers each) took about a third of its time; one test on the
  maximum of the bits, then a degree-2 polynomial: 3.6 → 2.8 ns.
- **The bench reloads its pointers on every turn**, so a form that loads less wins there: four
  broadcasts of `a` cost `quat.mul` the gap to Jolt. `fast::multiply` uses two loads and six
  shuffles instead; the exact product keeps the order that fixes its bits (rewriting the
  broadcasts as shuffles changes nothing: Clang folds them back into loads).
- **With fused minors, an inverse is no longer within a few ulps of the other one**: on badly
  conditioned matrices the elements differ by millions of ulps, both being that far from the true
  inverse. Measured against the f64 inverse and the condition number, the fused one is the more
  accurate (2.65 against 4.25), which is the contract `fast::inverse` now states.
- **What stays behind**: the formats (`Vec3` of 12 bytes, `Mat3` of 36, against 16-byte vectors
  and an aligned 4 x 4 matrix in Jolt, DirectXMath and rtm; GLM, with the same formats, is
  behind): `vec3.cross`, `quat.rotate` exact, `quat.toMatrix` under Linux; `fast::cos` (two
  additions more than `fast::sin`, DirectXMath computes in f32); `fast::normalize` against GLM
  simd (no Newton step, 12 bits); under Linux `fast::inverse` against Jolt (5.63 against 5.11),
  and the loops of DirectXMath's `sin` and `cos`, which Clang vectorizes.

### What is verified, and what is not

- Verified: everything above on MSVC, clang-cl, GCC, Clang (Linux) and NDK Clang, with the SIMD
  layer and with the scalar fallback, under ASan, UBSan and TSan, static and shared, through the
  installed package, and on the Android device.
- Not verified: `atan2` on all pairs (about 27 billion checked); the new fast functions under
  MSVC with `/arch:AVX2` (compiled in the matrix without it: the unfused path); Windows ARM64
  beyond syntax; macOS.

## Jalon 19 — 2026-12-04 (version 0.11.0)

The last gaps of Jalon 18 behind another library: `atan2` and `slerp` exact, `quat.toMatrix`, and
the fast functions over arrays. **No exact result changes**: every digest of the regression
tests is the one of Jalon 17.

`python scripts/validate.py --wsl --no-publish`, then `python scripts/build_android.py --run-tests
--measure --no-publish`: **every step passes** (17 configurations on Windows and Linux, install
and consumer, Windows ARM64 syntax check, 20 of 20 programs on the Android ARM64 device). A first
run failed on two points, both fixed (see the findings): GCC on `simd/SinLanes.h`, and
`fast::log2` under MSVC on the AVX-512 tier.

| What | Reference | Result |
|---|---|---|
| `atan2` (f32), short kernel and rounding test | the earlier algorithm, on about 2.4 billion (y, x) pairs outside the tests (random bit patterns, ratios near the boundaries of the octants and of the reductions, integer grids); in the tests, 400 000 random pairs, ratios near 1, tan(π/8) and tan(3π/8), zeros, subnormals, FLT_MIN, FLT_MAX, infinities and NaN in every sign combination | the same bits |
| `atan` (f32) | the earlier algorithm, on all 2^32 arguments | the same bits |
| the sines and the arc cosine inside `slerp` | the earlier algorithm on all 2^32 arguments of their ranges; the short `acos` against `acos` in the tests | the same bits |
| `Mat3::fromQuat` (f32, SIMD lanes) | the formula written with the exact `add`, `mul`, `sub`, also on random bit patterns | the same bits |
| `fast::sin`, `fast::cos`, `fast::sinCos` over arrays | the exact function, every f32 of \|x\| ≤ 8192, every tier | 1.3848 and 1.3706 ulp without FMA (scalar, SSE2, SSE4.2), 1.1505 and 1.1455 with (AVX2, AVX-512); were 1.255 and 1.248; bound 1.5 |
| `fast::exp`, `exp2`, `log`, `log2` over arrays (select removed; logarithms reduced without a mask) | the same, every f32 of their domains, every tier | unchanged: 0.990 / 1.010, 1.227 / 0.952, 0.893 / 0.879, 1.941 / 1.029 |

### Speed

`benchmarks/versus`, ns per value, 1024 values, AMD Ryzen 9 7900X, clang-cl and AVX-512, on a
development package; best of three runs (the arrays: the smallest of ten interleaved runs).

| | before (Jalon 18) | exact | fast | best other |
|---|---|---|---|---|
| `atan2` | 5.24 | 3.85 | 3.73 | rtm 3.91 |
| `quat.slerp` | 16.67 | 10.26 | 5.92 | rtm 11.16 |
| `quat.toMatrix` | — | 1.37 | — | Jolt det 1.43 |
| `array.sin` | 0.35 | 1.44 | 0.216 | Eigen 0.189 |
| `array.cos` | — | 1.32 | 0.218 | Eigen 0.189 |
| `array.exp` | 0.18 | 1.34 | 0.141 | Eigen 0.141 |
| `array.log` | 0.29 | 1.26 | 0.200 | Eigen 0.340 |

The same programs under Linux (Clang 18, AVX-512, WSL; best of three runs): `atan2` exact 4.49
and fast 3.95 against 3.54 for Jolt; `slerp` 11.16 against 11.52 for rtm; `quat.toMatrix` 1.52
against 1.35 for Jolt; over arrays, fast `sin` 0.269, `cos` 0.285, `exp` 0.201, `log` 0.330
against 0.229, 0.231, 0.154 and 0.362 for Eigen; the loop of DirectXMath's `sin`, which Clang
vectorizes, 0.253.

On the ARM64 device (NEON, ns per element, Jalon 17 in brackets): `fast::sin` 2.49 (5.2),
`fast::cos` 2.61, `fast::exp` 1.85 (2.2), `fast::log` 2.92 (3.5).

### Findings worth knowing

- **A select at the head of a dependency chain costs about 10 %.** The fast array kernels used
  to replace the lanes outside the domain by 0 before computing; they now compute every lane
  and let the scalar function overwrite those, out of line (`unaryPartialF`), so the main loop
  holds no call.
- **One compensated rounding is enough for the reduction by π/2.** With a fused multiply-add,
  x - q (π/2)_f32 is exact; the next piece is added with one rounding, whose error is kept with
  Fast2Sum, and the last piece goes into the correction term instead of into r: 1.15 ulp. The
  Jalon 17 form (TwoSum on the last two steps) reached 1.26 and cost more.
- **Eigen is faster on sin and cos over arrays because it keeps no correction term** (three
  fused multiply-adds, 1.495 ulp over the same domain). Measured here: the same reduction gives
  0.191 ns, equal to Eigen; the correction term costs about 17 %, the domain test about 10 %.
  Kept at 1.15 ulp by decision of 2026-12-04.
- **MSVC 19.4x mixed up two AVX-512 masks again.** Once the select of the inputs was gone,
  `fast::log2` (MSVC release, AVX-512 tier only) took the exponent of the wrong lanes near
  2^-126: the mask `above`, used by two selects, was replaced by the domain mask. The
  logarithms now reduce the significand with integer additions on the bits (the form of musl),
  which needs no mask and gives the same m and e (0.24 → 0.20 ns); `sinCos` takes the cosine's
  value with two exclusive ors instead of a second select on the same mask.
- **GCC refuses a forward declaration that is both `inline` and `noinline`** (`-Werror=attributes`,
  in `simd/SinLanes.h`); the definitions now come first.
- **Shorter dependency chains did not help the throughput** (Estrin forms of the polynomials,
  two vectors per loop turn): the Horner forms were as fast or faster.
- **What stays behind**: under Linux, `atan2` and `quat.toMatrix` (Jolt is ahead there with
  Clang 18, behind with clang-cl); `vec3.cross` and `vec3.dot` (0.1 to 0.25 ns, the 12-byte `Vec3`,
  convention 4.6); `sin` and `cos` over arrays (above); operations 0.03 to 0.35 ns behind the
  best in this run, not part of this jalon: `fast::cos` (1.85 against 1.51 for DirectXMath),
  `quat.mul` (1.01 against 0.87 for Jolt),
  `quat.rotate` (1.38 against 1.19 for Jolt), `fast::normalize(Vec3)` (1.20 against 1.10 for
  GLM simd), `mat4.inverse` (6.28 against 6.15 for GLM simd), `mat4.mulVec4` (1.28 against
  1.25 for DirectXMath).

### What is verified, and what is not

- Verified: everything above on MSVC, clang-cl, GCC, Clang (Linux) and NDK Clang, with the SIMD
  layer and with the scalar fallback, under ASan, UBSan and TSan, static and shared, through the
  installed package, and on the Android device.
- Not verified: the exhaustive accuracy of the fast array functions on ARM64 (measured on
  x86-64; the tests check the bound on their inputs on the device); `atan2` on all pairs;
  `benchmarks/versus/RESULTS.md` against a published package; Windows ARM64 beyond syntax; macOS.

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
