# What the comparison shows (2026-12-03)

Read with [RESULTS.md](RESULTS.md) (figures) and [README.md](README.md) (method). Machine: AMD
Ryzen 9 7900X (Zen 4, 12 cores / 24 threads, AVX-512). The focus is the use CySkalyr is designed
for: **Clang** (clang-cl 19 on Windows, Clang 18 on Linux), **AVX2 / AVX-512**, batch kernels and
threads. MSVC and GCC builds are in RESULTS.md for reference; they tell the same story.

Ratios below are "CySkalyr ÷ other", over the four Clang AVX2 / AVX-512 builds; > 1 means CySkalyr
is slower. Single-thread figures move by about 15 % between runs: a ratio within 1.25 is a tie.

Two comparisons, because CySkalyr has two modes:

- **exact** (the default) against the libraries that *also* give the same bits on all twelve
  builds. Only one does on every operation: Jolt with `JPH_CROSS_PLATFORM_DETERMINISTIC`.
- **fast** (`KernelArithmetic::Fused`, `cyskalyr::fast`) against the fastest library, whatever
  its results.

## Where CySkalyr leads: the batch kernels

| Workload | CySkalyr exact | CySkalyr fast | Best other | Lead |
|---|---:|---:|---:|---:|
| transform 1024 points by one matrix | 0.30-0.34 ns | 0.26-0.29 ns | 0.95-1.09 ns (loops) | 3.0-3.8× |
| frustum culling, 1024 spheres | 0.34-0.35 ns | 0.32-0.34 ns | 1.91-2.07 ns | 5.5-6.1× |
| transform 1M points, 24 threads (Windows) | 0.055-0.058 ns | 0.048 ns | 0.150-0.165 ns | 2.8-3.2× |
| 1024 matrix products | 1.86-2.65 ns | 1.59-2.65 ns | 2.74-4.36 ns | 1.2-1.9× |

The kernels choose AVX2 or AVX-512 at run time, read structure-of-arrays inputs and write
whole vectors; the other libraries can only be called one element at a time. The lead holds with
threads: the same thread pool and the same split are used for every library, so the 3× is the
kernel's. The exact kernels give the same bits on all twelve builds; so do the Fused ones,
because they always use FMA (dispatched at run time), whatever the compiler flags.

The threaded figures of the Linux builds are not usable: in WSL they vary 5-10× from one run to
the next (Windows: within 15 %). RESULTS.md marks them ⚪.

## Where CySkalyr is level

`vec3.dot`, `quat.mul`, `mat4.mulVec4`, `sqrt` on Windows. In exact mode the scalar `sin`, `cos`,
`atan2` and `exp` are level with Jolt det and fpm (the other reproducible ones) while being
correctly rounded (0.5 ulp, Jolt 1.2-2.4 ulp, fpm 10^4-10^6 ulp); `log` is 1.3-1.7× faster
than fpm. In fast mode `exp`, `log` and `pow` (C library) are 1.4-7× faster than anyone else.

## Where CySkalyr is behind

| Operation | exact vs Jolt det | fast vs fastest | Cause |
|---|---:|---:|---|
| `array.sin` / `cos` over 1024 floats | 4.4-5.2× | 6.5-12× (Eigen, DirectXMath) | No array function: one scalar call per element. The others evaluate 4, 8 or 16 lanes at once. |
| `array.exp` / `log` | no other reproducible | 3.4-15× (Eigen) | Same. |
| `quat.slerp` | 1.3-1.4× | 2.6-3.1× (rtm) | `acos` + three correctly-rounded `sin`; there is no fast slerp. |
| `mat4.inverse` | 1.6-1.8× | 1.7-2.2× (GLM simd, Jolt) | Scalar code, 16 divisions; the others are SIMD with one reciprocal. |
| `vec3.normalize`, `vec3.cross`, `quat.rotate`, `quat.toMatrix` | 1.0-1.4× | 1.3-1.9× | `Vec3` is 12 bytes (fixed for all of Cyngine); the 16-byte libraries keep it in one register. |
| Linux Clang: `sqrt`, fast `sin` / `cos` in a loop | – | 8-9.6× (rtm, DirectXMath) | Clang vectorizes their *inline* scalar code over the loop. `cyskalyr::sqrt` calls `std::sqrt`, which keeps a call to `sqrtf` for errno under Linux's default `-fmath-errno` and blocks vectorization; `cyskalyr::fast::sin` is a C library call. clang-cl does not set errno, which is why Windows is level. |

## Big gains still available

| Change | exact mode | fast mode | Keeps the bits? |
|---|---|---|---|
| SIMD array kernels `sin cos exp log` (and `atan2`, `pow`), runtime-dispatched like `transformPoints`; correctly rounded evaluation in f64 lanes for exact, a Fused polynomial for fast | ~4-8× (0.6-1 ns per element, ahead of Jolt det) | ~8-12× (0.2-0.3 ns, Eigen's level) | exact: yes |
| `mat4.inverse` in SIMD, same operations lane by lane | ~2× | ~2.5× with one reciprocal (`fast`) | exact: yes |
| `fast::slerp` (polynomial, or nlerp with correction), and one shared `sinCos` reduction in the exact slerp | ~1.3× | ~3× | exact: yes |
| SoA batch kernels for `normalize`, `rotate`, `toMatrix`, as `cullSpheres` does | 3-6× on arrays | 3-6× | yes |
| `sqrt` through the instruction (`_mm_sqrt_ss` or `__builtin_sqrtf` with no errno) | up to 8× in loops on Linux Clang | same | yes (IEEE sqrt is correctly rounded) |

Single `Vec3` operations will stay a little behind the 16-byte libraries: that is the price of the
12-byte layout every Cyngine library shares, and the batch kernels are the answer to it.

## Same bits everywhere

On all twelve builds (clang-cl, Clang, MSVC, GCC × SSE2, AVX2, AVX-512), only CySkalyr exact and
Jolt det give identical bits on every operation. GLM, DirectXMath, rtm, Eigen and lyah give 2 to 5
different results per operation depending on the compiler and the instruction set, and Jolt's
default mode 2 to 5. `CySkalyr fast` differs between Windows and Linux on the elementary
functions only (they are each platform's C library), as documented.

**Bug found in CySkalyr's 0.10.0 package, fixed since** (VERSION.md, "Unreleased"): the
installed `CySkalyrTargets.cmake` exported

    $<$<AND:...,$<CXX_COMPILER_ID:Clang>,$<NOT:$<BOOL:>>>:-ffp-contract=off>
    $<$<AND:...,$<CXX_COMPILER_ID:Clang>,$<BOOL:>>:/clang:-ffp-contract=off>

`${MSVC}` in `CMakeLists.txt` is expanded when CySkalyr is configured, not when a consumer
compiles, so a clang-cl consumer receives `-ffp-contract=off`, which clang-cl ignores
("unknown argument ignored in clang-cl"), and contracts into FMA under `/arch:AVX2`: `vec3.dot`,
`vec3.cross`, `vec3.normalize` and `mat4.inverse` then lose their reproducibility. The installed
`CySkalyrConfig.cmake` now chooses the spelling in the consumer's project
(`cmake/CySkalyrFpContract.cmake`), and `scripts/validate.py` builds the consumer with every
compiler of the host for AVX2 + FMA. With an older package the benchmark adds
`/clang:-ffp-contract=off` to `vs_cyskalyr` itself (a fixed package marks its target with
`CYSKALYR_FP_CONTRACT_DONE`). Either way every CySkalyr exact result is identical on all twelve
builds; checked against the fixed package without the work-around on clang-cl AVX2.

## About the other libraries

- **Jolt det** is the only other library reproducible everywhere, at no measurable cost compared
  with Jolt's default mode. Its scalar `sin` / `cos` are 1.2 ulp, `atan2` 2.4 ulp; it has no
  `exp`, `log` or `pow`.
- **Eigen** has the fastest array functions (AVX-512: 0.15-0.38 ns per element, about 1 ulp), but
  2 to 4 different results across builds.
- **DirectXMath** and **rtm** `sin` / `cos` are 670-1500 ulp off; DirectXMath `exp` / `log` 38-83 ulp.
- **lyah**: its quaternion-to-matrix constructor returns the matrix for column vectors while its
  other matrices (`rotation`, `translation`, `v * M`) are for row vectors: used as is, it rotates
  the wrong way. It does not build against libstdc++ 13 (GCC or Clang on Linux: `std::sinf` and
  similar are not declared). Its `mat4.inverse` loses precision (1.6e-5 relative error).
- **fpm** is reproducible but limited to Q16.16 (range ±32768, resolution 1.5e-5).
- **libdecimal** is exact and reproducible in base 10: a library for money, not for 3D.
- **GLM** in its default configuration is the slowest for matrices; its SIMD configuration is the
  fastest `mat4.inverse`.
