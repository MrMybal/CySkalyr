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
- A batch kernel called with `KernelArithmetic::Fused` uses fused multiply-adds. It is an explicit
  request made at the call site, never a default, and it has its own, weaker contract (section 7).

### What the consumer must do

The inline functions of the public headers are compiled with the **consumer's** flags.
`CySkalyr::CySkalyr` propagates `-ffp-contract=off` to GCC and Clang, `/clang:-ffp-contract=off`
to clang-cl (the only option it propagates; disable with `CYSKALYR_PROPAGATE_FP_CONTRACT=OFF`).
The spelling is chosen for the consumer's compiler by the installed `CySkalyrConfig.cmake`. Do not compile code that calls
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

`sqrt`, `cbrt`, `sin`, `cos`, `sinCos`, `tan`, `tanh`, `asin`, `acos`, `atan`, `atan2`, `exp`,
`exp2`, `log`, `log2`, `log10`, `log1p`, `pow`, for `f32` and `f64`; `ldexp` and `frexp`, exact.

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
    exponential, so that the error does not grow with the exponent;
  - `cbrt` reduces the exponent modulo 3, runs three steps of Halley's iteration on [1, 8), then
    subtracts the exact residual `a - t^3` formed in double-double: the result is the correctly
    rounded cube root (0.5 ulp measured against an 80-bit reference; every exact vector matches).
    It accepts negative numbers, which `pow(x, 1/3)` does not, and gives perfect cubes exactly;
  - `exp2` splits x into its nearest integer k and a fraction f, and returns `2^k * exp(f ln 2)`
    with `f ln 2` carried as a double-double: exact for an integer x. `log2` and `log10` multiply
    the double-double logarithm by `1 / ln 2` or `1 / ln 10` held as pairs: exact for the powers
    of two and of ten. `log1p` forms `1 + x` exactly as a pair and adds the part the rounding
    lost. `tanh` is `e / (e + 2)` with `e = exp(2|x|) - 1` formed without cancellation and divided
    in double-double. Measured against an 80-bit reference: 0.68 ulp (`exp2`), 0.50 (`log2`,
    `log10`), 0.66 (`log1p`), 0.80 (`tanh`).
  - In f32, `log2`, `log10`, `log1p` and `tanh` take a plain f64 path: its error is 2^-29 of an
    f32 ulp, so the rounded result is the same, four times faster.
- `ldexp` and `frexp` are exact (one rounding when the result of `ldexp` is subnormal). The C
  library of MSVC does not round that case correctly: the test builds its own reference from the
  integer mantissa.
- Special values follow IEEE-754 / C Annex F: signed zeros, infinities, NaN, domain errors, and the
  whole table of `pow` corner cases.
- The constants (pi in pieces, ln 2, polynomial coefficients, `atan(i/8)`) are generated by
  `scripts/gen_math_tables.py` as exact hexadecimal literals in `core/detail/MathTables.h`; no
  decimal literal is ever parsed by a compiler.

### Short kernels with a rounding test (since Jalon 18)

The f32 functions `exp`, `exp2`, `log`, `log2`, `pow`, `sin`, `cos` and `sinCos` compute an f64
value and round it to f32 once. Since Jalon 18 they first compute that f64 value by a shorter
kernel (a table of 32 or 128 entries and a short polynomial, relative error below 2^-51), then
look at the 29 bits the f32 rounding drops: when they are farther than the kernel's error from the
pattern of a midpoint, the true value, the earlier (more accurate) f64 value and this one all
round to the same f32, which is returned. Otherwise, about once in 2^24 arguments (2^17 for `pow`),
the earlier algorithm runs. **The bits are those of the earlier versions**, on every argument:
checked on all 2^32 f32 arguments for the functions of one argument; for `pow`, the margin covers
the measured largest gap between the two logarithms (2^-52 relative, measured on every positive
normal f32) times the largest exponent product of the domain. For `sin`, the margin also leaves
to the earlier algorithm the four arguments where it is not correctly rounded, so that those keep
their earlier bits too. `acos(f32)` now evaluates one `asin` polynomial (Estrin scheme, no
division) instead of two branches, again with the same bits, and `slerp(Quat)` evaluates its three
sines in f64 SIMD lanes (`simd/SinLanes.h`, the operations of `sin(f32)` without its branches).

Jalon 19 extends the scheme: `atan2(f32)` (normal arguments: one division and a degree-4
polynomial in t^2, error below 2^-40.5; degree 3 since Jalon 20, error below 2^-35.6, with a
margin of 2^19 f64 ulps), the sines of `slerp` in lanes (the short `sin` kernel,
then the earlier lane algorithm), and the arc cosine inside `slerp` (with a fused multiply-add:
the `acos` polynomial in Estrin form; without it, `acos` itself). The short kernels may use a
fused multiply-add (`simd/ScalarFma.h`): the bound of the rounding test covers the kernel with or
without it. Same bits again: against the earlier algorithm on all 2^32 arguments of `atan` and of
the sines and arc cosine of `slerp` in their ranges, and on about 2.4 billion (y, x) pairs for
`atan2` (random bit patterns, ratios near the boundaries of the octants and of the reductions,
integer grids). `Mat3::fromQuat(f32)`
evaluates its nine products and six sums in SIMD lanes, with the same operations.

### Fast elementary functions, on request (`cyskalyr::fast`)

`core/FastMath.h` offers the same functions in the namespace `cyskalyr::fast`. At run time each is
the function of the platform's C library, except `sin`, `cos`, `sinCos` and `atan2` of an f32: a
short polynomial in f64 (within 0.61 ulp of the exact function, measured on every f32 of
|x| <= 2^13, with and without a fused multiply-add), the C library beyond and for the special
values. In a constant expression, where no C library exists, it is the exact function.

The same choice exists for operations on vectors, quaternions and matrices: `fast::normalize`
(`Vec3`, `Quat`: the reciprocal square root estimate of the CPU and one Newton step, within
5 x 2^-23 relative), `fast::slerp(Quat)` (short f32 polynomials, within 6 x 2^-24 of `slerp`),
and, with fused multiply-adds where the target has them, `fast::multiply` (`Quat` by `Quat`,
`Mat4` by `Vec4`: within 6 x 2^-24 of the exact product), `fast::rotate(Quat, Vec3)` (within
12 x 2^-24 |v|) and `fast::inverse(Mat4)` (also one division and sixteen multiplications: within
8 x 2^-24 k max|inverse| for k the condition number, 2 ulp of `inverse` without fusion). The
estimate and fused instructions differ between targets: they live in `simd/Estimate.h` and
`simd/ScalarFma.h` (namespace `simd::hardware`), outside the IEEE-only contract of `Float4`.

- **What it gives up**: the bits. A result may differ from one C library, one compiler or one
  platform to the next, from the exact function, and between a constant and the same call at run
  time. Measured against the exact functions on 60 000 arguments per function: at most 2 (f32) and
  2 (f64) representable values under MSVC, 2 and 3 under glibc, 2 and 2 on the ARM64 device.
- **What it brings**: the speed of the platform, usually 2 to 7 times the exact functions
  (figures in Validation.md). Not always: under MSVC `exp2` and `cbrt` are slower than ours.
- **What it keeps**: the special values (infinities, NaN, domain errors) and the name: switching a
  call site is adding or removing `fast::`.
- It is the same choice as `KernelArithmetic::Fused` for the batch kernels (section 7): exact by
  default, fast where the caller says so, never implicitly. No build option turns it on globally.
- `sqrt` has no fast variant: the exact one is already the hardware instruction.

### Over arrays (`batch/ArrayMath.h`)

`sin`, `cos`, `sinCos`, `exp`, `exp2`, `log`, `log2` also take arrays of f32, in both families.

- **Exact**: the f32 functions compute in f64 with additions, subtractions, multiplications (and
  one division for the logarithms) before one rounding to f32. Those operations are the same in
  a SIMD lane: the kernels evaluate the scalar algorithm in 2, 4 or 8 f64 lanes, in the same order,
  and each element gets the bits of the scalar function on every tier (no fused multiply-add,
  not even in the fused units). Elements outside a kernel's domain (|x| > 2^20 for the
  trigonometric functions, NaN, infinities, results that over- or underflow) are computed by the
  scalar function itself.
- **Fast** (`cyskalyr::fast::`): f32 lanes (4, 8 or 16), short polynomials (Cephes), the
  argument reduction exact by construction (Cody-Waite pieces whose products with the quotient
  are exact; for sin and cos, the one rounded subtraction compensated and the last piece of pi/2
  carried in the correction term), and a fused multiply-add in the fused units.
  The bound in ulps is measured on every f32 of each kernel's domain, with and without the fused
  multiply-add; outside the domain, the scalar `cyskalyr::fast` function (the C library).

## 4. Tolerances

| Family | Tolerance | How it is verified |
|---|---|---|
| `sqrt`, `fmod`, rounding functions | 0 ulp (exact / correctly rounded) | bit-for-bit against the C library and against the compile-time algorithms |
| f32 elementary functions | <= 0.5 ulp + 2^-20 | sweep of the f32 bit patterns against the C library in f64; exact mpmath vectors must be correctly rounded |
| f64 elementary functions | < 1 ulp | against `long double` where it is wider than f64 (x86-64 Linux); exact mpmath vectors within one representable value everywhere |
| Inline SIMD (`Vec4`, `Quat`, `Mat4`, `Mat3x4`, `Transform`) against the scalar formulas | 0 ulp | run-time results against compile-time results and against the formulas written lane by lane |
| Batch kernels, every tier against the one-element functions | 0 ulp | `cyskalyr_kernel_parity_regression`, every tier forced in turn (section 6) |
| Batch kernels with `KernelArithmetic::Fused`, every tier that has a fused multiply-add against the fused formulas | 0 ulp | same program, against the formulas written with `std::fma` (section 7) |
| The same against the exact kernels | a few rounding errors of the terms; not specified bit for bit | measured, bounded by the test (section 7) |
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

`Vec3A` (three f32 in a register, `linear/Vec3A.h`) and `Vec3Wide` / `Mat3Wide` (four vectors or
matrices side by side, `linear/Vec3Wide.h`) are built on the same stage, under the same rule:
each function performs the operations of the `Vec3` / `Mat3` function of the same name, in the
same order, so its x, y, z (or each of its four lanes) have the same bits on SSE2, NEON, the
scalar fallback and in constant expressions (`Vec3A`; the wide types are run time only). A
caller may therefore move a computation between `Vec3`, `Vec3A` and `Vec3Wide`, or change how
many rows it batches, without changing a result. Two things are not part of any result: the
fourth float of a `Vec3A`, and the order in which a caller applies its rows.

**Temporaries and the 12-byte `Vec3`.** A `Vec3` computed by one function and read by the next
has no register of its own. Whether the compiler keeps it in registers depends on how the next
function reads it. Under Clang, `load3` and `store3` use float-typed halves (`_mm_loadl_pi`,
`_mm_storel_pi`) because the integer-typed forms made such a temporary go through memory, where
an 8-byte load then waited for two 4-byte stores (`cross(a - b, c - d)`: 1.66 ns, 1.03 ns since
Jalon 22, the same bits). GCC and MSVC keep the integer-typed forms: they compile the float
form as a merge into a register and lose time with it. The same effect is why `Mat3 * Vec3` is
not written in lanes, and why `cross(Vec3)` uses its components on NEON.

The same directory holds `simd/ScalarRounding.h`: the conversion of one f64 to an i64 in the four
rounding directions. ARM64 has an instruction for each (`FCVTZS`, `FCVTMS`, `FCVTPS`, `FCVTAS`)
that saturates at the ends of the range and gives 0 for NaN, which is the contract of
`truncToI64`, `floorToI64`, `ceilToI64` and `roundToI64`; they use it at run time. x86-64 has
none (its conversion gives one "indefinite" value for every input out of range), so the portable
code runs there, written without a branch so that loops over it still vectorise. Both paths give
the same integers, and so does constant evaluation.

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
files, and checks their machine code as well: no fused multiply-add instruction in the exact
units, at least one in each fused unit (section 7), 256-bit registers only in the AVX2 / AVX-512
units, 512-bit registers only in the AVX-512 units.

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
| `intersectAabbs` | `intersect(raySlabs, box, maxDistance)` | per axis: `entry = max((first - origin) * inverse, entry)`, `exit = min((last - origin) * inverse, exit)`, from 0 and `maxDistance`; hit when `exit >= entry` |
| `overlapAabbs` | `overlaps(query, box)` | per axis: `query.upper >= lower`, `upper >= query.lower`, `upper >= lower` |
| `cullSpheres`, `cullSpheresAndCones` on records (`ConstFloat4Records`) | the same one-element functions | the same operations as the two kernels on separate arrays, after a transposition of the records in the registers |
| `cullSpheresAndCones` | `overlaps(frustum, sphere) && !facesAway(cone, sphere, viewpoint)` | the planes of `cullSpheres`, then with `d = centre - viewpoint`: hidden when `(d.x*a.x + d.y*a.y) + d.z*a.z >= cutoff * sqrt((d.x*d.x + d.y*d.y) + d.z*d.z) + radius` |
| `boundsOfPoints` | the box grown coordinate by coordinate | minima and maxima that skip NaN values; a zero bound is returned as +0 |
| `maxDistanceSquared` | the largest `(dx*dx + dy*dy) + dz*dz` | a maximum that skips NaN values; always exact, in the fused units too |
| `boundsOfPointRanges` | `boundsOfPoints` then `maxDistanceSquared` from the centre of the box, range by range | the two rows above; the centre is `(lower + upper) * 0.5` |
| `translatePoints` | `in + offset` | one addition per coordinate |

Arrays may have any length and any alignment. The tail of an array (fewer elements than one
vector) goes through a zero-padded copy on the stack and the same vector code (a masked load and
store for the two bounding-volume queries on AVX2 and AVX-512): nothing is read or written past
the arrays. In-place use is supported where the element types match.

### The two bounding-volume queries: a NaN that is part of the contract

`intersectAabbs` and `overlapAabbs` test one ray, or one box, against boxes given by their corners
(`ConstBoundsSoa`): the node of a bounding-volume hierarchy, or a whole array.

- The ray is prepared once (`raySlabs`): `inverseDirection` is `1 / direction`, and **+infinity
  where the direction is zero, of either sign**. On each axis the ray then meets one face first
  and the opposite one last: the upper face first when `0 > inverseDirection`.
- `max(t, e)` is `t > e ? t : e` and `min(t, e)` is `e > t ? t : e`: the semantics of `maxps` /
  `minps`, of `simd/Float4.h`, and of the scalar code. When the ray is parallel to a face and
  starts exactly on it, `(face - origin) * inverse` is `0 * infinity`, a NaN, and the NaN leaves
  `entry` or `exit` unchanged: the box is a closed set, the ray lying in a face hits it. NEON's
  own `vmaxq` / `vminq` would return the NaN: the kernel compares and selects instead.
- At compile time the same function skips that product instead of forming a NaN (a constant
  expression may not produce one, and see the MSVC pitfall in section 2). The test compares the
  two paths bit for bit on rays lying in faces, along edges and through corners.
- An empty box (`lower > upper` on an axis, the unused slot of a node) is never hit and overlaps
  nothing, with no test of its own in the ray kernel: its `entry` is +infinity.
- Neither query has an `a * b + c` step: there is no fused variant, and no `KernelArithmetic`
  argument.

**Minima and maxima over an array.** `boundsOfPoints` and `maxDistanceSquared` reduce an array to
a few numbers, and every tier combines the elements in a different order. That is harmless for a
minimum or a maximum, with one exception: +0 and -0 compare equal, so the order would decide which
of the two comes out. A zero bound is therefore always returned as +0, and the squared
distances are never -0. A NaN is skipped rather than propagated (`min(v, m)` keeps `m` when `v`
is NaN), because a propagated NaN would also depend on where it sits in the array.

Because the order does not matter, the lanes are folded in halves (`reduceMinF` / `reduceMaxF`
in `src/kernels/Wide.h`) rather than stored and compared one by one, and the last, partial vector
of an array is replaced by its last full vector, which reads a few elements twice: a minimum does
not mind. Arrays shorter than one vector are walked element by element.

**A zero is normalised by a comparison, not by `x + 0.0f`.** The addition is the textbook way
(`-0 + 0` is `+0`, every other `x + 0` is `x`), and MSVC 19.40 removes it in one situation: when
it packs several scalar stores into one vector store, it treats the addition of a vector of zeros
as the identity. The six bounds of a box were written that way, and in the kernel of
`boundsOfPointRanges` four of them kept a negative zero while the same lines inlined into
`boundsOfPoints` did not. The kernels now write `v == 0.0f ? 0.0f : v`. Found by the parity test
of Jalon 12 before any release; no other place of the library relied on the addition.

**Records instead of separate arrays.** `cullSpheres` and `cullSpheresAndCones` also read bounds
kept as records of four floats (an array of structures). Each record is one unaligned load of 16
bytes, and as many records as the vector has lanes are turned into four vectors by a four-by-four
transposition in the registers; the test that follows is the code of the kernels on separate
arrays, hence the same bits. A copy of the records into separate arrays would cost four to five
times the test itself.

**One-instruction minima on NEON.** `a > b ? a : b` is one instruction on x86 (`maxps`) and two
on NEON (a comparison, a selection): the bounds of a cloud ran at the speed of twelve vector
operations per four points. NEON has `FMINNM` / `FMAXNM`, which keep the number when the other
operand is a quiet NaN, as the kernels want, but return a NaN for a signalling one. The bounds
kernels use them and also add the coordinates up: if the sum is a NaN (a NaN of either kind
among the points, or infinities of both signs), the cloud is walked again with the comparisons.
The result is therefore the same for every input, and the usual cloud costs nine operations per
vector instead of twelve. The distances of `maxDistanceSquared` are results of additions, never
signalling: `FMAXNM` is exact there without any check.

**Many small arrays.** A call through the dispatch costs as much as the bounds of about a hundred
points. `boundsOfPointRanges` takes all the ranges of a mesh in one call and loops inside the
kernel; its results are, bit for bit, those of the two single-cloud functions.

**Square roots in a kernel.** `cullSpheresAndCones` takes one square root per element: `sqrtps`
and its NEON and scalar equivalents are correctly rounded, like the additions and the
multiplications, and never replaced by an approximate reciprocal square root.

**Where the test runs.** A call through the dispatch costs about 16 ns on the reference machine,
whatever the count, and the test of eight boxes about 7 ns. Up to `kInlineBoundsQueryCount` (64)
boxes, `intersectAabbs` and `overlapAabbs` therefore run inline on the 128-bit layer, four boxes
at a time, without any call; longer arrays go to the kernel of the active tier. The two paths give
the same bits: `tests/KernelParityRegression.cpp` runs every length through both.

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

## 7. Fused arithmetic, on request (`KernelArithmetic::Fused`)

A fused multiply-add computes `a * b + c` with **one** rounding instead of two. It is a little
faster and a little more accurate, and it gives other bits: this is why the library never uses it
on its own. Every batch kernel that multiplies takes a last argument for the callers who want it:

```cpp
cullAabbs(frustum, boxes, visibleBits, count);                            // KernelArithmetic::Exact
cullAabbs(frustum, boxes, visibleBits, count, KernelArithmetic::Fused);   // fused multiply-adds
```

**The choice is made per call**, not at build time and not through a global switch: the same
program can keep `Exact` for what must be reproduced (simulation, networking, replays, anything
saved) and pass `Fused` for what is only drawn (culling, particles, debug geometry), at the same
time on different threads.

What `Fused` guarantees:

- **Where the CPU has the instruction** (the Avx2, Avx512 and Neon tiers;
  `fusedKernelsAvailable()` tells), the kernels return the bits of these formulas, in which
  `fma(a, b, c)` is the correctly rounded `a * b + c`:

  | Kernel | Fused formula |
  |---|---|
  | `transformPoints`, `transformPointsToClip` | `fma(m0, x, m1*y) + fma(m2, z, m3)` |
  | `transformVectors` | `fma(m2, z, fma(m0, x, m1*y))` |
  | `multiply` (`Mat4`) | column j: `fma(a.c0, b_j.x, a.c1*b_j.y) + fma(a.c2, b_j.z, a.c3*b_j.w)` |
  | `multiply` (`Mat3x4`) | `fma(a_i0, b_0j, a_i1*b_1j) + a_i2*b_2j`, last column `fma(a_i0, b_03, a_i1*b_13) + fma(a_i2, b_23, a_i3)` |
  | `cullAabbs`, `cullSpheres` | distance `fma(n.z, c.z, fma(n.x, c.x, n.y*c.y)) + d`, reach `fma(|n.z|, e.z, fma(|n.x|, e.x, |n.y|*e.y))` |

  The fusions are written by hand with intrinsics, at the same places in every fused unit, and the
  compiler is still forbidden to contract anything else. So **the fused result is itself the same
  on every machine that has the instruction and with every compiler**: an AVX2 PC, an AVX-512 PC
  and an ARM64 device agree bit for bit.
- **Where it has not** (the Scalar, Sse2 and Sse42 tiers: x86 processors older than about 2013, or
  a limit set with `cysokl::setMaxCpuBackend`), the call runs the exact kernel. Nothing fails; the
  result is simply the `Exact` one.
- Against `Exact`, a fused result differs by rounding only: about one result in five differs, by
  at most a few rounding errors of the terms of the sum (measured: 2.7; the test allows 4). For
  culling, an object exactly on the edge of the frustum may be classified the other way.
- `worldToCameraRelative` has no such argument: it does not multiply.

What is deliberately **not** offered:

- A fused multiply-add in the inline code of the headers (`Float4`, one `Mat4 * Mat4`, the
  elementary functions). That code is compiled by the consumer for the baseline of the
  architecture, which has no such instruction on x86-64, and it must return the same result at
  compile time (`constexpr`) and at run time.
- A build option that would turn it on everywhere: a consumer could then lose reproducibility
  without one line of its code saying so.

Implementation: `src/kernels/KernelsAvx2Fma.cpp`, `KernelsAvx512Fma.cpp` and `KernelsNeonFma.cpp`
compile the same `KernelsImpl.inl` with `CYSKALYR_KERNEL_FUSED`, which turns the three helpers
`mulAddF`, `addMulF` and `mulAddQ` of `Wide.h` into one instruction each. FMA3 is part of
cysokl's Avx2 tier, so any CPU that selects the AVX2 kernels can run the fused ones; no CPU
detection is added.

How much it brings is measured, not assumed: see the Jalon 7 section of
[Validation.md](Validation.md). On the development machine the gain is 0 to 20 % depending on the
kernel.
