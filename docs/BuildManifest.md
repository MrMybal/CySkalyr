# Build manifest

What a project that compiles CySkalyr's sources with its own build system (Cyngine does) must
know. `CMakeLists.txt` and `cmake/KernelFlags.cmake` are the reference; this file says the same
thing in words and must be kept in step with them.

## Sources

C++20. Include directory: `include/`. Public headers never include an operating-system header;
intrinsics headers only under `include/cyskalyr/simd/`.

### Compiled with the options of the module

```text
src/core/Version.cpp         linked versions, strict floating-point check
src/batch/Dispatch.cpp       run-time choice of the kernel table (cysokl::activeCpuBackend())
src/kernels/KernelsScalar.cpp  the portable kernels, on every platform
```

`src/kernels/KernelTable.h`, `Wide.h`, `KernelsImpl.inl` and `ArrayMath.inl` are included by the
kernel files and are not compiled on their own.

### Kernel files: each with options of its own

One translation unit per instruction-set tier. They never get an option from another tier, and
never a global `/arch` or `-march`: the rest of the library is compiled for the baseline of the
architecture (SSE2 on x86-64), and `Dispatch.cpp` selects the tier at run time.

| File | x86-64, `clang-cl` (and MSVC) | x86-64, `clang++` / `g++` | ARM64 |
|---|---|---|---|
| `KernelsSse2.cpp` | none (baseline) | none (baseline) | excluded |
| `KernelsSse42.cpp` | `-msse4.2 -mpopcnt` (MSVC: none) | `-msse4.2 -mpopcnt` | excluded |
| `KernelsAvx2.cpp` | `/arch:AVX2` | `-mavx2 -mf16c -mbmi -mbmi2 -mlzcnt` | excluded |
| `KernelsAvx2Fma.cpp` | `/arch:AVX2 -mfma` (MSVC: `/arch:AVX2`) | the Avx2 options plus `-mfma` | excluded |
| `KernelsAvx512.cpp` | `/arch:AVX512` | the Avx2 options plus `-mavx512f -mavx512cd -mavx512bw -mavx512dq -mavx512vl` | excluded |
| `KernelsAvx512Fma.cpp` | `/arch:AVX512 -mfma` (MSVC: `/arch:AVX512`) | the Avx512 options plus `-mfma` | excluded |
| `KernelsNeon.cpp` | excluded | excluded | none |
| `KernelsNeonFma.cpp` | excluded | excluded | none |

Other architectures (and a macOS universal build) compile `KernelsScalar.cpp` only, with neither
`CYSKALYR_KERNELS_X64` nor `CYSKALYR_KERNELS_NEON`.

The `Fma` files hold the same kernels written with explicit fused multiply-add intrinsics
(`KernelArithmetic::Fused`); the other files contain no FMA and give the same bits on every tier.
Contraction stays off in all of them (`-ffp-contract=off`): only the intrinsics fuse.

The test `cyskalyr_kernel_symbols` (`scripts/check_kernel_symbols.py`) checks the object files:
each kernel file exports only its table accessor, FMA appears only in the `Fma` files, 256-bit
and 512-bit registers only in the AVX2 / AVX-512 files. With link-time optimisation (Shipping,
`-flto=thin`) the object files hold LLVM bitcode: the exported symbols are still checked, the
machine code is not (there is none before the link).

No file is C, no file is generated.

## Definitions

| Definition | Where | Value |
|---|---|---|
| `CYSKALYR_BUILDING=1` | CySkalyr's sources only, never its users | Needed for the shared build (exports); harmless in the static one. |
| `CYSKALYR_KERNELS_X64=1` | CySkalyr's sources (read by `Dispatch.cpp`) | x86-64: the kernel files of the table above are compiled. |
| `CYSKALYR_KERNELS_NEON=1` | CySkalyr's sources (read by `Dispatch.cpp`) | ARM64: `KernelsNeon.cpp` and `KernelsNeonFma.cpp` are compiled. |
| `CYSKALYR_SHARED=1` | CySkalyr and every user | Only when CySkalyr is a shared library (then CySokl must be shared too). |
| `CYSKALYR_TRACE_ENABLED` | CySkalyr and every user | When not defined: follows `CYINSIGHTLIB_ENABLED`, else 0. Set to 1, `Dispatch.cpp` includes `<cyinsight/...>` and must be linked with the shared CyInsightLib runtime. The inline mathematics are never instrumented. |
| `CYSKALYR_SIMD_FORCE_SCALAR=1` | optional, CySkalyr and every user | Testing only: the inline SIMD layer uses its scalar path. Same bits either way. |

The build sets no `CYSKALYR_HAS_...` macro. CPU features are detected at run time through CySokl.

`CYSKALYR_SCALAR_FMA` (`simd/ScalarFma.h`) is not a build definition: the headers derive it from
the compiler's own macros (`__FMA__`, or `__AVX2__` with MSVC; always 1 on ARM64 with GCC or
Clang). A module compiled for the baseline (SSE2) gets 0. The exact functions give the same bits
with 0 and with 1 (their short kernels keep a fused result only when a rounding test proves it
rounds to the same f32); only the `cyskalyr::fast` functions may change with it, within their
documented accuracy.

## Compiler options

- Exceptions and RTTI: the library is compiled without them (`/EHs-c- /GR- /clang:-fno-rtti`
  with `_HAS_EXCEPTIONS=0`, or `-fno-exceptions -fno-rtti`). Its public headers work in both
  modes.
- Floating point: **no contraction, no fast math**, for CySkalyr's sources and for every module
  that includes its headers (`-ffp-contract=off -fno-fast-math`, with `clang-cl`
  `/clang:-ffp-contract=off /clang:-fno-fast-math`, MSVC `/fp:precise`). Never `/fp:precise` next
  to `-ffp-contract=off` with Clang 23 (`-Woverriding-option`). Without this, the inline functions
  of the headers may be fused differently from one module or machine to the next.
- Warnings: clean under `/W4 /WX` (clang-cl), `-Wall -Wextra -Wpedantic -Werror` (Clang, GCC),
  plus `-Wconversion -Wsign-conversion -Wshadow -Wold-style-cast -Wcast-qual` and, with GCC,
  `-Wdouble-promotion -Wnull-dereference -Wformat=2`.
- `__COUNTER__`: one test (`NoExceptionsSmoke.cpp`) uses CySokl's `CY_TRY_ASSIGN`, which Clang 23
  reports under `-Wpedantic` as a C2y extension. The build adds `-Wno-c2y-extensions` when the
  compiler knows the option. The library's own sources do not use it.

## Shader programs

None.

## System libraries

None. The library itself needs only CySokl and the C++ runtime. On Linux, the test
`cyskalyr_kernel_parity_regression` and the trace runtime use `pthread` (`Threads::Threads`).

## Dependencies

| Library | Version | Revision validated | Needed |
|---|---|---|---|
| CySokl | 0.4.0 or later (`find_package(CySokl 0.4.0)`) | `13c1011ae2cc3517fa9eafcfdfc5ba9bfc91cf00` (0.4.0) | always |
| CyInsightLib | 0.1.1 | `bc844721f2c1be0d037cc506be4f7d0d921329a4` | only when `CYSKALYR_TRACE_ENABLED` is 1, as one shared runtime for the whole process |

## Grouping sources (unity build)

The kernel files must never be grouped: each needs its own options, and each defines the same
names in its own namespace (`CYSKALYR_KERNEL_NAMESPACE`). CMake marks them
`SKIP_UNITY_BUILD_INCLUSION`. The three other files (`Version.cpp`, `Dispatch.cpp`,
`KernelsScalar.cpp`) are too few for grouping to matter.

## Threads, allocations, process

- CySkalyr creates no thread and keeps no allocation: nothing is allocated, at any time, by the
  library itself (`batch/` works on the caller's arrays).
- Nothing runs before `main`. The kernel tables are constant; `Dispatch.cpp` builds its small
  table of selections (pointers only, trivially destructible) on first use, then publishes the
  choice through one atomic pointer.
- The host can check at start-up the linked versions (`linkedVersion()`,
  `builtAgainstCySoklVersion()`), the strict floating-point build (`libraryFloatEnvironmentIsStrict()`)
  and the active tier (`activeKernelBackend()`).
- No process is started, nothing is downloaded at configuration or at run time (the trace option
  fetches CyInsightLib only when `CYSKALYR_TRACE_FETCH` is on and no package is found).

## Tests

One executable per suite; run each in its own process.

| Suite | Source |
|---|---|
| `cyskalyr_contracts` | `tests/Contracts.cpp` |
| `cyskalyr_scalar_math_regression` | `tests/ScalarMathRegression.cpp` (with `tests/MathReferenceVectors.h`, expected bits) |
| `cyskalyr_simd_layer_regression` | `tests/SimdLayerRegression.cpp` |
| `cyskalyr_linear_algebra_regression` | `tests/LinearAlgebraRegression.cpp` |
| `cyskalyr_rotation_and_matrix_regression` | `tests/RotationAndMatrixRegression.cpp` |
| `cyskalyr_conventions_regression` | `tests/ConventionsRegression.cpp` |
| `cyskalyr_geometry_regression` | `tests/GeometryRegression.cpp` |
| `cyskalyr_lwc_regression` | `tests/LwcRegression.cpp` |
| `cyskalyr_engine_tools_regression` | `tests/EngineToolsRegression.cpp` |
| `cyskalyr_physics_tools_regression` | `tests/PhysicsToolsRegression.cpp` |
| `cyskalyr_migration_tools_regression` | `tests/MigrationToolsRegression.cpp` |
| `cyskalyr_random_and_extras_regression` | `tests/RandomAndExtrasRegression.cpp` |
| `cyskalyr_kernel_parity_regression` | `tests/KernelParityRegression.cpp`: every kernel table against the scalar one, bit for bit (`pthread` on Linux) |
| `cyskalyr_array_math_regression` | `tests/ArrayMathRegression.cpp` |
| `cyskalyr_register_and_wide_regression` | `tests/RegisterAndWideRegression.cpp`: `Vec3A`, `Vec3Wide`, `Mat3Wide` against `Vec3` and `Mat3`, bit for bit |
| `cyskalyr_no_exceptions_smoke` | `tests/NoExceptionsSmoke.cpp`, compiled without exceptions and RTTI |
| `cyskalyr_trace_disabled` | `tests/TraceDisabled.cpp`, `CYSKALYR_TRACE_ENABLED=0` |
| `cyskalyr_header_hygiene` | `cmake/CheckHeaderHygiene.cmake` (CMake script) |
| `cyskalyr_kernel_symbols` | `scripts/check_kernel_symbols.py` on the kernel object files (Python 3, `nm`/`llvm-nm` or `dumpbin`) |

`tests/TestHarness.h` and `tests/TestSupport.h` are included by the suites.

## Building under Cyngine's conditions

`CYSKALYR_CYNGINE_STRICT=ON` applies the engine's options to every CySkalyr target (Clang only):
`/W4 /WX /Zi /clang:-ffp-contract=off /clang:-fno-fast-math`, `/MD`, `_ITERATOR_DEBUG_LEVEL=0`
with clang-cl; `-Werror -g -fno-omit-frame-pointer -ffp-contract=off -fno-fast-math
-fuse-ld=lld` and a static libstdc++ in executables with Clang.
`CYSKALYR_CYNGINE_TIER=Debug|Development|Test|Shipping` adds the tier's optimisation and
definitions (`CYNGINE_BUILD_<TIER>`, `CYNGINE_ASSERTS`, `NDEBUG` in Test and Shipping, ThinLTO in
Shipping) and implies the strict options.

`scripts/validate_cyngine.py` configures, builds and tests the four tiers with the engine's
toolchain file, on Windows and (with `--wsl`) on Linux. It compiles CySokl for each tier with the
same toolchain into `build/deps/` (nothing is written into the CySokl checkout). The engine must
have been prepared on the machine (`CyngineCore/Scripts/Setup.ps1`).
