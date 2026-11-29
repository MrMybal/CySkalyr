# SIMD and determinism

CySkalyr specifies its results **bit for bit**: the same inputs give the same bits on every
compiler, operating system and CPU, at compile time and at run time. This document states the
rules that make it true, the two SIMD stages built on them, and how all of it is verified.

## 1. Why results are reproducible

IEEE-754 guarantees that `+ - * /` and `sqrt` are *correctly rounded*: one operation has one
possible result. A computation made only of those operations, **applied in a fixed order**, has
therefore a single possible result. Everything else is a consequence:

| Rule | Reason |
|---|---|
| No `-ffast-math`, `-Ofast`, `/fp:fast` | they let the compiler reorder and replace operations |
| No implicit FMA contraction (`-ffp-contract=off`; MSVC `/fp:precise` does not contract) | `a * b + c` rounds once when fused, twice otherwise |
| No `rsqrtps` / `rcpps` approximations | their results differ between CPU vendors; `rsqrt(x)` is `1 / sqrt(x)` |
| No `-march=native` | the same binary must run the same code everywhere; wider SIMD is selected at run time |
| No C library transcendental function | `sin`, `pow`... differ between platforms; CySkalyr has its own (section 3) |
| The order of operations of each function is part of its contract | scalar, SSE2, AVX2, AVX-512 and NEON paths execute the same operations |

Exceptions, by design:

- A **NaN** result is a NaN everywhere, but its sign and payload are unspecified (x86 and ARM
  generate different default NaNs).
- `std::fmod` and `std::sqrt` are used at run time: both are exact by definition, and the tests
  compare them bit for bit with CySkalyr's own compile-time algorithms.

### What the consumer must do

The inline functions of the public headers are compiled with the **consumer's** flags.
`CySkalyr::CySkalyr` propagates `-ffp-contract=off` to GCC and Clang (the only option it
propagates; disable with `CYSKALYR_PROPAGATE_FP_CONTRACT=OFF`). Do not compile code that calls
CySkalyr with fast-math. `cyskalyr::floatEnvironmentIsStrict()` (in `core/Approx.h`) probes the
flags of the translation unit that calls it; `cyskalyr::libraryFloatEnvironmentIsStrict()` does
the same for the compiled library. Both are checked by the tests and by the package consumer test.

## 2. Compile time equals run time

Every function is `constexpr`. Where a faster run-time path exists it is selected with
`std::is_constant_evaluated()` and gives the same bits:

| Function | Run time | Compile time |
|---|---|---|
| `sqrt` | hardware square root | exact integer digit-recurrence (`detail::sqrtExact`) |
| `fmod` | `std::fmod` | exact long division on the mantissas (`detail::fmodExact`) |
| everything else in `core/` | the same code | the same code |

### Compiler pitfall: NaN comparisons in MSVC constant evaluation

MSVC 19.4x evaluates `a < b` and `a <= b` to **true** when an operand is NaN *during constant
evaluation* (the run-time code is correct). `>` and `>=` are evaluated correctly. Rule for every
CySkalyr header: **ordered floating-point comparisons are written with `>` and `>=` only**
(`b > a` instead of `a < b`). The compile-time NaN checks in `tests/Contracts.cpp` and
`tests/ScalarMathRegression.cpp` fail to compile if the rule is broken.

### Calling the functions

`cyskalyr::sin`, `sqrt`, `floor`... are ordinary overloads on `f32` / `f64`, not templates. After
a global `using namespace cyskalyr;`, an unqualified `sin(x)` on a built-in type is ambiguous with
`<cmath>`'s `::sin` and does not compile. This is deliberate: the compiler can never silently
choose the C library's non-deterministic function. Write `cyskalyr::sin(x)`, use
`using cyskalyr::sin;`, or call from inside a namespace nested in `cyskalyr`.

## 3. Elementary functions (`core/Math.h`)

`sqrt`, `sin`, `cos`, `sinCos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `exp`, `log`, `pow`, for
`f32` and `f64`.

- **f32** functions are evaluated in f64 and rounded once to f32. The error is 0.5 ulp plus the
  f64 evaluation error (about 2^-20 ulp): the result is the correct rounding except in
  astronomically rare ties.
- **f64** functions keep their intermediate steps as "double-double" pairs (error-free sums and
  Dekker products, no FMA), so that the error stays below one ulp:
  - argument reduction: Cody-Waite with four pieces of pi/2 up to 2^20, Payne-Hanek in integer
    arithmetic (192 bits of 2/pi selected by the exponent) beyond;
  - `tan` = compensated division of the sine and cosine kernels;
  - `asin`, `acos`, `atan`, `atan2` share one kernel, `atan(y/x)` around the nearest multiple of
    1/8, with the quotient formed in double-double;
  - `pow` multiplies a double-double logarithm (relative error 2^-65) by the exponent before the
    exponential, so that the error does not grow with the exponent.
- Special values follow IEEE-754 / C Annex F: signed zeros, infinities, NaN, domain errors, and the
  whole table of `pow` corner cases.
- The constants (pi in pieces, ln 2, polynomial coefficients, `atan(i/8)`) are generated by
  `scripts/gen_math_tables.py` as exact hexadecimal literals in `core/detail/MathTables.h`; no
  decimal literal is ever parsed by a compiler.

## 4. Tolerances

| Family | Tolerance | How it is verified |
|---|---|---|
| `sqrt`, `fmod`, rounding functions | 0 ulp (exact / correctly rounded) | bit-for-bit against the C library and against the compile-time algorithms |
| f32 elementary functions | <= 0.5 ulp + 2^-20 | sweep of the f32 bit patterns against the C library in f64; exact mpmath vectors must be correctly rounded |
| f64 elementary functions | < 1 ulp | against `long double` where it is wider than f64 (x86-64 Linux); exact mpmath vectors within one representable value everywhere |
| Inline SIMD (`Vec4`, `Quat`, `Mat4`, `Mat3x4`, `Transform`) against the scalar formulas | 0 ulp | run-time results against compile-time results and against the formulas written lane by lane |
| Batch kernels, every tier against the one-element functions | 0 ulp | `cyskalyr_kernel_parity_regression`, every tier forced in turn (section 6) |
| Any platform against any other | 0 ulp | digests of fixed input sets, identical on every toolchain |

The measured values are in [Validation.md](Validation.md).

Note on references: the C library is not always the more accurate side. MSVC's `pow` is off by
tens of thousands of ulps when the base is next to 1 and the exponent is huge, and its `powf`
underflows to 0 where the exact value rounds to the smallest subnormal. The exact vectors of
`tests/MathReferenceVectors.h` (generated with mpmath by `scripts/gen_math_reference.py`) are the
authority.

## 5. The two SIMD stages

**Stage 1: inline, 128 bits** (`simd/Float4.h`). `Float4` / `Mask4` on SSE2 (x86-64), NEON
(ARM64) or a scalar fallback (other architectures, or `CYSKALYR_SIMD_FORCE_SCALAR`). It is the
baseline of each architecture: no dispatch, no special flag, usable in every header. `Vec4`,
`Quat`, `Mat4`, `Mat3x4` and `Transform` use it at run time and plain scalar code at compile
time, with the same operations in the same order.

**Stage 2: batch kernels** (`batch/Kernels.h`, `src/kernels/`). Whole arrays at once, 4, 8 or 16
elements per instruction:

| Tier (`cysokl::CpuBackend`) | Elements per step | Translation unit | Flags (GCC / Clang; MSVC, clang-cl) |
|---|---|---|---|
| `Scalar` | 1 | `KernelsScalar.cpp` | baseline |
| `Sse2` | 4 | `KernelsSse2.cpp` | baseline of x86-64 |
| `Sse42` | 4 | `KernelsSse42.cpp` | `-msse4.2 -mpopcnt`; MSVC: baseline (no switch exists) |
| `Avx2` | 8 | `KernelsAvx2.cpp` | `-mavx2 -mf16c -mbmi -mbmi2 -mlzcnt`; `/arch:AVX2` |
| `Avx512` | 16 (8 for interleaved arrays and matrices) | `KernelsAvx512.cpp` | Avx2 flags + `-mavx512f -mavx512cd -mavx512bw -mavx512dq -mavx512vl`; `/arch:AVX512` |
| `Neon` | 4 | `KernelsNeon.cpp` | baseline of ARM64 |

The AVX-512 unit uses 512-bit vectors where they pay: separate arrays (structure of arrays),
culling, f64 to f32 conversion. Interleaved `Vec3` arrays and matrix products stay on 256-bit
vectors there: measured on a Zen 4, assembling 512-bit vectors from the 16-byte pieces of such
data was slower than the AVX2 code (0.45 ns per point against 0.32). No tier is slower than the
one below it. The scalar tier is the reference implementation: on x86-64 and ARM64 it is never
selected automatically, and it is slower than a plain loop over the one-element functions
(which use the inline SIMD stage).

The kernels are written **once** (`src/kernels/KernelsImpl.inl`) on a small set of vector
operations (`src/kernels/Wide.h`) and compiled once per tier. The SSE4.2 unit runs the same
algorithm as the SSE2 unit: these kernels need nothing SSE4 offers, the unit only exists so that
every tier of CySokl maps to code built for it. FMA is part of the AVX2 tier but its flag is not
even passed: no fused multiply-add can appear.

### Dispatch

`cysokl::activeCpuBackend()` reports the best tier the CPU **and the operating system** support
(AVX needs the OS to save the wide registers). The first kernel call picks the matching table of
function pointers; `cyskalyr::selectKernels()` picks again after a
`cysokl::setMaxCpuBackend()`; `cyskalyr::activeKernelBackend()` tells which tier runs and
`cyskalyr::hasKernelBackend()` which ones can. The environment variable
`CYSOKL_MAX_CPU_BACKEND=scalar|sse2|sse42|avx2|avx512|neon` limits the tier without recompiling.
An ARM64 machine with SVE runs the NEON kernels.

The selection is one atomic pointer: kernels may run on any number of threads while another
thread switches tier, and since every tier returns the same bits the switch is invisible.

### Isolation of the wide translation units

A unit built with `-mavx2` must not emit any inline function that the rest of the program also
emits: the linker keeps a single copy, and if it kept the AVX-encoded one, baseline code would
execute AVX instructions on a CPU that has none. Therefore the kernel units include **no public
header and no standard-library template**; their helpers have internal linkage and are
force-inlined; each unit exports exactly one symbol, `cyskalyr::kernels::<tier>::table()`.
`scripts/check_kernel_symbols.py` (CTest `cyskalyr_kernel_symbols`) verifies it on the object
files, and checks their machine code as well: no fused multiply-add instruction in any unit,
256-bit registers only in the AVX2 / AVX-512 units, 512-bit registers only in the AVX-512 unit.

## 6. Contract of the batch kernels

Each kernel returns, element by element, the bits of the one-element function it is named after:

| Kernel | Equals | Operations |
|---|---|---|
| `transformPoints` (`Mat3x4`, affine `Mat4`) | `transformPoint(m, p)` | `(m_i0*x + m_i1*y) + (m_i2*z + m_i3)` |
| `transformVectors` | `transformVector(m, v)` | `(m_i0*x + m_i1*y) + m_i2*z` |
| `transformPointsToClip` | `m * Vec4(p, 1)` | `(c0*x + c1*y) + (c2*z + c3)` |
| `multiply` (`Mat4`) | `a * b` | column j: `(a.c0*b_j.x + a.c1*b_j.y) + (a.c2*b_j.z + a.c3*b_j.w)` |
| `multiply` (`Mat3x4`) | `a * b` | `(a_i0*b_0j + a_i1*b_1j) + a_i2*b_2j`, last column `(...) + (a_i2*b_23 + a_i3)` |
| `worldToCameraRelative` | `toCameraRelative(world, origin)` | `float(world - origin)`, subtraction in f64, one rounding |
| `cullAabbs` | `overlapsBox(frustum, centre, extents)` | per plane: `0 > (((n.x*c.x + n.y*c.y) + n.z*c.z) + d) + ((|n.x|*e.x + |n.y|*e.y) + |n.z|*e.z)` culls |
| `cullSpheres` | `overlaps(frustum, sphere)` | per plane: `0 > (((n.x*c.x + n.y*c.y) + n.z*c.z) + d) + radius` culls |

Arrays may have any length and any alignment. The tail of an array (fewer elements than one
vector) goes through a zero-padded copy on the stack and the same vector code: nothing is read
or written past the arrays. In-place use is supported where the element types match.

### Speed depends on where the arrays are (results never do)

A property of current processors, not of this library: a load or a store that straddles a
64-byte cache line, issued while the other array has an access in flight at an address with the
same low 16 bits, is several times slower than normal. It happens when the output array starts
a multiple of 64 KiB plus a few bytes after the input array, which is exactly what two
consecutive heap blocks of 64 KiB give.

- **Matrix kernels are built to avoid it**: a `Mat4` / `Mat3x4` is aligned to 16 bytes, so the
  kernels read and write matrices 16 bytes at a time (such an access never straddles a line)
  whatever the width of the arithmetic. Before that change the AVX2 and AVX-512 products went
  from 1.3 ns to 6.6 - 8 ns per matrix in the bad placement; now 1.5 ns typical, 2.5 ns worst.
- **Float-array kernels cannot avoid it** for arbitrarily placed arrays (a `Vec3` array has a
  12-byte stride; an `f32` array may start anywhere). Their worst case is 2 to 5 times their
  best case (table in [Validation.md](Validation.md)). To stay on the fast side: align large
  structure-of-arrays buffers to 64 bytes, or transform in place, or do not allocate the output
  right after an input of exactly 64 KiB.

`cyskalyr_measurements` prints the best and worst times over 100 placements per kernel.

How it is verified (`tests/KernelParityRegression.cpp`): for every tier the machine can run,
forced in turn with `cysokl::setMaxCpuBackend`; every array length from 0 to 67, then 127, 128,
129, 1000 and 4099; five offsets inside the heap block; inputs with zeros of both signs,
denormals, huge values, infinities and NaN; inputs end exactly at the end of their heap block
(AddressSanitizer catches any read past it) and outputs are followed by canaries. For culling,
about a third of the objects are points placed **on** a frustum plane, where the outcome depends on the
last bit of every operation. Digests of the expected results are compared with constants, so the
values are also identical between compilers and operating systems.
