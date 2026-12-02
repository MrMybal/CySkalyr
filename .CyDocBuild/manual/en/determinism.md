---
id: determinism
title: Determinism and SIMD
description: Preserve reproducible results and choose exact or fast arithmetic.
section: CySkalyr
order: 50
revision: 1
parent: overview
---

## The exact contract {#exact}

The default APIs execute operations in a fixed order, including elementary functions and all
SIMD tiers. The same supported inputs produce the same result bits under strict floating-point
rules. NaN sign and payload are unspecified. This contract does not cover calculations performed
with `std::sin`, standard random distributions, or the explicitly fast alternatives below.

Do not enable `-ffast-math`, `-Ofast`, `/fp:fast` or implicit fused multiply-add contraction.
Keep the CMake target's `-ffp-contract=off` on GCC and Clang; use `/fp:precise` on MSVC. Avoid
`-march=native` for portable builds. Check `floatEnvironmentIsStrict()` in each calling module
and `libraryFloatEnvironmentIsStrict()` for the compiled library.

Qualify scalar calls (`cyskalyr::sin(angle)`): an unqualified `sin` after a global
`using namespace cyskalyr` is intentionally ambiguous with the C library.

## Exact and fast paths {#fast}

| Choice | Use |
| --- | --- |
| `cyskalyr::sin`, `cos`, `exp`, `log`, etc. | Replays, simulation, persistent data and hashes |
| `cyskalyr::fast::sin`, etc. | Platform C library at run time; results may vary |
| `KernelArithmetic::Exact` | Default batch arithmetic, reproducible across tiers |
| `KernelArithmetic::Fused` | Explicit per-call FMA request where available |

A fast elementary function uses the exact implementation in a constant expression, so its
compile-time and run-time bits need not match. Fused batch results may differ from Exact and
from hardware without FMA. Keep one arithmetic policy throughout any reproducible calculation.

## Two SIMD stages {#simd}

The inline layer uses SSE2, NEON or scalar fallback at compile time. Array kernels select
SSE2, SSE4.2, AVX2, AVX-512 or NEON at run time, with separately compiled instruction-set units.
No global architecture flag is required to use them. `selectKernels()` refreshes selection
after changing CySokl's CPU backend limit. Normal first use selects automatically.

Reproducibility does not mean every mathematical expression is exact: elementary functions
have documented accuracy bounds, and equivalent quaternion and matrix formulas may round
differently. Use a consistent API path and tolerances suited to the problem.
