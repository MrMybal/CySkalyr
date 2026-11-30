# CySkalyr — Version history

The version is defined once in `include/cyskalyr/core/Version.h`
(`CYSKALYR_VERSION_MAJOR/MINOR/PATCH`) and read by `CMakeLists.txt`. The installed package uses
`SameMajorVersion` compatibility. While the major version is 0, every minor release may change
the ABI (the shared library's SOVERSION is `MAJOR.MINOR`). A change in the bits of any result is
a breaking change.

## 0.2.0 — engine tools and fused arithmetic

Requires CySokl 0.2. Additions only: no result of a 0.1.0 function changed, and the result digests
of 0.1.0 are unchanged. The minor version moves because the exported kernel functions gained an
argument, which breaks binary compatibility: code built against 0.1.0 must be recompiled. The
shared library becomes `libcyskalyr.so.0.2`.

- **Jalon 7** — `conventions/Screen.h` (`Viewport`, pixels to and from normalised device
  coordinates, `worldToScreen`, `screenToWorld`, `screenRay`) and `toWorld(Ray, origin)`;
  `linear/Decomposition.h` (`decompose`, `tryDecompose`); `geom/Sweeps.h` (moving sphere or capsule
  against plane, sphere, capsule, box and triangle; moving box against box), with
  `closestPoints(segment, triangle | box)`, `overlaps(capsule | sphere, triangle)`,
  `overlaps(capsule, box)` and `intersect(ray, capsule)`; `KernelArithmetic::Fused`, an optional
  last argument of the batch kernels that multiply, and `fusedKernelsAvailable()`.

## 0.1.0 — first version

Requires CySokl 0.2.

- **Jalon 0** — CMake package (`CySkalyr::CySkalyr`, static or shared), build and validation
  scripts, test harness; `core/`: `Config.h`, `Version.h`, `Errors.h` (codes from 0x8100),
  `Constants.h`, `Scalar.h`, `Approx.h`, `Angle.h`, `Math.h` (deterministic, constexpr `sqrt`,
  `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `exp`, `log`, `pow`).
- **Jalon 1** — `simd/`: `Float4`, `Mask4` on SSE2, NEON or a scalar fallback; `linear/`: `Vec2`,
  `Vec3`, `Vec4` and their integer and f64 forms.
- **Jalon 2** — `Quat`, `Mat3`, `Mat4`, `Mat3x4`, `Transform`, `Rotator`; `conventions/`: view
  matrices, reversed-depth projections, conversions to other coordinate frames.
- **Jalon 3** — `geom/`: `Aabb`, `Sphere`, `Plane`, `Ray`, `Segment`, `Triangle`, `Capsule`, `Obb`,
  `Frustum`, ray casts and closest points; `lwc/`: world f64 to camera f32, conservative bounds,
  floating origin.
- **Jalon 4** — `batch/`: array kernels (point and vector transforms, clip-space positions, `Mat4`
  and `Mat3x4` products, camera-relative positions, box and sphere frustum culling) built per
  instruction set (scalar, SSE2, SSE4.2, AVX2, AVX-512, NEON) and dispatched at run time from
  `cysokl::activeCpuBackend()`; bit-identical on every tier.
- **Jalon 5** — `random/Distributions.h` (scalars, directions, rotations, points in shapes,
  shuffle, weighted choice); `extra/`: `Color` / `Color8` / `Hsv`, `Half` and `HalfVec2/3/4`,
  easing functions and Bezier / Hermite / Catmull-Rom splines.
- **Jalon 6** — measurement program, examples, Android build script, documentation.
