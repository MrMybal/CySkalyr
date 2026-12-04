# CySkalyr versus

A performance comparison of CySkalyr with other C++ math libraries, on the same inputs, with the
same loops, checked against the same double-precision reference. Results: [RESULTS.md](RESULTS.md);
what they show: [FINDINGS.md](FINDINGS.md).

This folder is a standalone CMake project. It is not part of the CySkalyr build and adds nothing
to the library: it links the **installed** CySkalyr package, as an application does.

## Libraries

| Library | Revision | What is measured |
|---|---|---|
| CySkalyr 0.10.0 | installed package | `Vec3`, `Quat`, `Mat3`, `Mat4`, batch kernels (`transformPoints`, `multiply`, `cullSpheres`), deterministic scalar functions; `cyskalyr::fast` and `KernelArithmetic::Fused` as "CySkalyr fast" |
| [GLM](https://github.com/g-truc/glm) | `6f14f47` | default configuration, and "GLM simd" (`GLM_FORCE_INTRINSICS` + `GLM_FORCE_DEFAULT_ALIGNED_GENTYPES`) |
| [DirectXMath](https://github.com/microsoft/DirectXMath) | `df93130` | `XMVECTOR` / `XMMATRIX`, `XMScalarSin` / `XMScalarCos` |
| [Jolt Physics](https://github.com/jrouwe/JoltPhysics) math | `a307256` | headers only (`Vec3`, `Quat`, `Mat44`, `Sin`, `Cos`, `ATan2`), default and `JPH_CROSS_PLATFORM_DETERMINISTIC` ("Jolt det") |
| [rtm](https://github.com/nfrechette/rtm) | `443e894` | `vector4f`, `quatf`, `matrix4x4f`, `scalar_*` |
| [Eigen](https://gitlab.com/libeigen/eigen) 3.4.0 | `3147391` | fixed-size `Vector3f`, `Quaternionf`, `Matrix4f` |
| [lyah](https://github.com/atalantestudio/lyah) | `f7afa82` | SSE3 `vec`, `quat`, `mat` (no slerp, no quaternion-vector rotation) |
| [fpm](https://github.com/MikeLankamp/fpm) | `b46537f` | fixed point Q16.16, scalar functions only |
| [libdecimal](https://github.com/vargalabs/libdecimal) | `44c0d8b` | decimal64 (Intel LIBBID), scalar functions only (no `atan2`, no `pow`) |

GLM and Eigen use the C library for scalar functions, so they have no scalar row.

## Method

- **One executable per library** (`vs_<library>`): two configurations of one header-only library in
  the same program would break the one-definition rule.
- **Same inputs everywhere**: generated with integer arithmetic from a fixed seed in
  `src/Harness.cpp`, compiled without floating-point contraction; every executable starts from the
  same bits on every compiler.
- **Native types, converted before timing.** Each library works on its own types (`Vec3` is 12
  bytes in CySkalyr and GLM, 16 bytes in DirectXMath, Jolt, rtm and lyah). The results are
  converted back to floats after timing.
- **The same loop** for every library (`src/Suite.h`): `out[i] = op(a[i], b[i])` over 1024 elements;
  `mat4.transformPoints` is one matrix and 1024 points, through the library's batch function when it
  has one (CySkalyr) and as a loop otherwise ("CySkalyr loop" shows CySkalyr's loop).
- **SIMD and thread workloads**, the use CySkalyr is designed for:
  - `cull.spheres`: 1024 spheres against a 6-plane frustum. CySkalyr through its `cullSpheres`
    kernel (spheres as separate x / y / z / radius arrays, one bit per sphere), the others with a
    loop over their own plane-sphere test on 16-byte vectors;
  - `array.sin` / `cos` / `exp` / `log` over 1024 floats: the library's own array or 4-wide
    function where it has one (DirectXMath `XMVector*`, rtm `vector_*`, Jolt `Vec4::SinCos`, Eigen
    `ArrayXf`), a loop over the scalar function otherwise (CySkalyr has no array function);
  - `mt.transformPoints`: 1M points (12 MB in, 12 MB out: larger than L2, within the 64 MB L3) split over every hardware thread by the
    same thread pool (`vs::ThreadPool`), each thread calling the library's batch function or loop.
- **Timing**: the loop is called through a volatile function pointer (it cannot be hoisted), calibrated
  to at least 1 ms per batch, best of five runs of 50 ms; nanoseconds per element.
- **Each library with its own options**: CySkalyr with those its CMake target propagates (no FMA
  contraction; on clang-cl the harness adds `/clang:-ffp-contract=off` itself, see FINDINGS.md), Jolt with those of its own CMake (`/fp:fast` on MSVC by default, `/fp:precise` and
  no contraction when deterministic), the others with the compiler defaults (`/O2`, `-O2`).
- **Instruction sets**: each toolchain is built three times, `VS_ISA=sse2` (the compiler's
  default), `avx2` (`/arch:AVX2`, `-march=x86-64-v3`) and `avx512` (`/arch:AVX512`,
  `-march=x86-64-v4`). CySkalyr's kernels choose their SIMD path at run time anyway; the flag
  changes what the compiler may use in inline code and in the other libraries.
- **Checks**: every result is compared with a double-precision reference (`src/Harness.cpp`);
  a mismatch means an adaptor bug (a transposed matrix, a reversed product) and is reported. The
  maximum error is reported for every operation, and a hash of the result bits shows whether a
  library gives the same bits on every build.

Conventions are mapped per adaptor: DirectXMath, rtm and lyah use row vectors (`v * M`), so their
matrices are the transpose of the logical column-vector matrix and their products are reversed;
`XMQuaternionMultiply(a, b)` and `rtm::quat_mul(a, b)` are the Hamilton product `b * a`.

lyah needs two adaptations, both reported in RESULTS.md: its quaternion-to-matrix constructor
returns the column-vector form while its other matrices are in row-vector form (the adaptor reads
it transposed), and it calls `std::sinf`-style names that libstdc++ 13 does not declare (a
three-line shim for GCC and Clang on Linux).

## Running

Requirements: the CySkalyr package installed in `build/install` (Windows) or
`build/install-linux` (Linux), CySokl's matching prefix in `../CySokl/build/`, CMake, Ninja, git.

```sh
python benchmarks/versus/run.py                       # clang-cl + MSVC, then Clang + GCC in WSL; SSE2, AVX2, AVX-512
python benchmarks/versus/run.py --toolchains clang-cl --isa avx2 --quick
python benchmarks/versus/run.py --report-only         # rebuild RESULTS.md from saved results
```

The checkouts go to `build/versus-deps/` at the pinned revisions, builds and raw results
(`*.jsonl`, one JSON object per measurement) to `build/versus/`. libdecimal builds Intel LIBBID once
per toolchain; `--no-decimal` leaves it out.
