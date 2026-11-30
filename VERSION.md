# CySkalyr — Version history

The version is defined once in `include/cyskalyr/core/Version.h`
(`CYSKALYR_VERSION_MAJOR/MINOR/PATCH`) and read by `CMakeLists.txt`. The installed package uses
`SameMajorVersion` compatibility. While the major version is 0, every minor release may change
the ABI (the shared library's SOVERSION is `MAJOR.MINOR`). A change in the bits of any result is
a breaking change.

## 0.6.0 — what the ten readiness reports asked for

Requires CySokl 0.2. The ten Cyngine libraries checked 0.5.0 against their own code before
migrating; this version adds what they still missed. **One result changes**: the numbers drawn
from `CounterRng` (see below). Every other result of 0.5.0 is unchanged, and the result digests
are the same.

- **Jalon 12**
  - `boundsOfPointRanges`: the box and the squared radius of many small clouds of points in one
    call (the refit of the clusters of a mesh). The same bits as `boundsOfPoints` followed by
    `maxDistanceSquared` for each range, without their two dispatched calls per range.
    `boundsOfPoints` itself reads the three coordinates in one pass (about 1.6 times faster).
  - `normalizeOr(v, fallback, minLength)` for `Quat`, `Vec2` and `Vec4` (`Vec3` had it).
  - `angularVelocityToFrame` / `angularVelocityFromFrame`: angular velocities and rotation
    vectors across coordinate systems (the axis is reversed when the handedness changes).
  - `stableOrthonormalBasis`: a tangent basis that does not flip on vertical walls, floors or
    ceilings (`orthonormalBasis` jumps across `normal.z == 0`).
  - `DRayHit`, `DRayInterval`, `DTriangleHit`: the f64 aliases of the ray results.
  - **Changed**: `CounterRng` has a fourth field, `subkey`, and draw `n` is now
    `pcgHash(seed, key, subkey, n)` (it was `pcgHash(seed, key, n, 0)`): the stream can be named
    by three values (emitter, particle, tick) and agrees with a shader that hashes the same four
    numbers. `CounterRng{seed, key}` still compiles and gives other numbers than in 0.5.0.
  - Fixed before release: the lower bounds of the boxes written by the new kernel kept a negative
    zero under MSVC, which drops `x + 0.0f` when it packs several stores together. Zero bounds
    are now normalised by a comparison (see docs/SimdAndDeterminism.md).

## 0.5.0 — fast elementary functions, as a choice

Requires CySokl 0.2. Additions only (headers): no result of a 0.4.0 function changed.

- **Jalon 11** — `core/FastMath.h`: namespace `cyskalyr::fast`, the elementary functions of the
  platform's C library (`sin`, `cos`, `sinCos`, `tan`, `tanh`, `asin`, `acos`, `atan`, `atan2`,
  `exp`, `exp2`, `log`, `log2`, `log10`, `log1p`, `pow`, `cbrt`), chosen call by call instead of
  the exact ones. Determinism stays the default; it is no longer the only option.

## 0.4.0 — what the ten migration audits asked for

Requires CySokl 0.2. Additions only: no result of a 0.3.0 function changed, and the result digests
of 0.3.0 are unchanged. The shared library becomes `libcyskalyr.so.0.4`.

- **Jalon 10** — `core/Math.h`: `exp2`, `log2`, `log10`, `log1p`, `tanh` (f32 and f64), `ldexp`
  and `frexp`; `geom/Aabb.h`: `containsHalfOpen`, `overlapsInterior`, `distanceSquared(box, box)`,
  `depthInside`; `geom/`: `overlaps(triangle, box)`, `intersect(segment, triangle)`,
  `intersect(segment, box)`, `raySlabs(segment)`; `linear/Quat.h`: `rotationVector` and
  `fromRotationVector`; `linear/Vec3.h`: `projectOnPlane`, `normalizeOr` with a minimum length;
  `linear/DualQuat.h`: `DualQuat`; `lwc/Sectors.h`: `SectorCoord` (64-bit) and its conversions;
  `extra/Packing.h`: normalised integers and octahedral unit vectors; `extra/Half.h`:
  `packHalf2x16`, `halfUlp`; `random/Sequences.h`: `pcgHash`, `CounterRng`, `halton`;
  `conventions/CoordinateSystems.h`: `kOpenXrFrame`; `batch/Kernels.h`: `translatePoints`.

## 0.3.0 — what the first Cyngine libraries asked for

Requires CySokl 0.2. Additions only, asked for by the physics engine (Cyphys) and the meshlet
library (Cyprism) when they moved to CySkalyr: no result of a 0.2.0 function changed, and the
result digests of 0.2.0 are unchanged. The shared library becomes `libcyskalyr.so.0.3`.

- **Jalon 8** — `geom/Ray.h`: `RaySlabs`, a ray prepared for many box tests, and `raySlabs()`;
  `geom/Intersections.h`: `intersect(RaySlabs, Aabb, maxDistance)`, without a division;
  `batch/Kernels.h`: `ConstBoundsSoa` (boxes by their corners), `intersectAabbs` (one ray against
  many boxes: hit mask and entry distances) and `overlapAabbs` (one box against many), inline up
  to 64 boxes for the nodes of a hierarchy and dispatched to the SSE2 / AVX2 / AVX-512 / NEON
  kernels beyond; `linear/Quat.h`: `swingTwist` and `integrateRotation`; `linear/Vec3.h`:
  `orthonormalBasis`.
- **Jalon 9** — `core/Math.h`: `cbrt` (f32 and f64, correctly rounded, any sign);
  `geom/NormalCone.h`: `NormalCone` and `facesAway` (back-face test of a cluster of triangles);
  `batch/Kernels.h`: `ConstConeSoa`, `cullSpheresAndCones` (frustum and cone of normals in one
  pass, exact or fused), `boundsOfPoints` (box of a cloud of points, NaN skipped) and
  `maxDistanceSquared` (squared radius about a centre).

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
