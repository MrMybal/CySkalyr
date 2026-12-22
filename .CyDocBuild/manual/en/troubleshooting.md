---
id: troubleshooting
title: Troubleshooting and limits
description: Resolve build, precision, assertion and platform issues.
section: CySkalyr
order: 100
revision: 1
parent: overview
---

## Build or link fails {#build}

| Symptom | Check and remedy |
| --- | --- |
| CySokl package not found | Set `--cysokl-prefix` or add both installed prefixes to `CMAKE_PREFIX_PATH`. |
| MSVC runtime mismatch | Use a matching Debug/Release dependency; the helper builds missing variants in `build/deps/`. |
| Shared configuration rejected | Build CySokl shared too; keep one flavor per process. |
| Ambiguous `sin` or `sqrt` | Qualify the call with `cyskalyr::`. |
| C4324 with warnings as errors | Reorder aligned members, or suppress padding warnings for your own target after review. |
| Android cannot find packages | Supply `CySkalyr_DIR` and `CySokl_DIR` explicitly under their installed `lib/cmake/` directories. |

## Incorrect or unstable values {#values}

Zero-vector normalization needs `normalizeOr`; unit-axis quaternion construction needs a
normalized axis. An empty `Aabb` has no useful centre. A radians/degrees mix or transposed
`at(row, column)` arguments can compile correctly and still produce a wrong result.

A value that comes from outside (network message, file, setting) may be NaN or infinite, and
`std::clamp` lets NaN through. `clampFinite(value, low, high, fallback)` always gives a finite
result: `fallback` for NaN, the nearer bound for an infinity.

For divergent replay results, inspect floating-point flags in every calling module and avoid
mixing Exact, Fused and `fast::` paths. For jitter far from the origin, keep f64 world positions
and subtract the origin before conversion to f32. See [determinism](doc:determinism) and
[large worlds](doc:large-worlds).

## Platform and feature limits {#platforms}

The project's existing validation covers Windows x64 (MSVC, clang-cl), Linux x64 (GCC, Clang)
and one Android ARM64 device. macOS has not been built; Windows ARM64 has only had syntax
checks. These are limits of validation, not a promise for every device or toolchain.

There are no 32-bit or SVE kernels, batch skinning or batch quaternion kernels. Sweeps translate
without rotation. Fast math gives up the exact-result contract. Performance varies with CPU,
compiler, workload and memory layout.

Report a reproducible problem through the [issue tracker](https://github.com/MrMybal/CySkalyr/issues),
including library/dependency versions, compiler, flags and a small input case. Consult the
[version history](https://github.com/MrMybal/CySkalyr/blob/main/VERSION.md) for compatibility changes.
