# Consumer handoff — Cyngine Core

Contract offered by **CySkalyr 0.12.1** to the layer built on top of it. Everything listed here is
implemented, tested (see [Validation.md](Validation.md)) and installed by
`cmake --install <build> --prefix <prefix>`.

## 1. Getting CySkalyr

### Installed package (recommended)

```cmake
find_package(CySkalyr 0.12 CONFIG REQUIRED)    # finds CySokl 0.4.0 itself (find_dependency)
target_link_libraries(CyngineCore PUBLIC CySkalyr::CySkalyr)
```

```bash
python scripts/build.py --install-prefix build/install            # static, Release
python scripts/build.py --shared --install-prefix build/install-shared
cmake -S CyngineCore -B CyngineCore/build \
      -DCMAKE_PREFIX_PATH="<abs>/CySkalyr/build/install;<abs>/CySokl/build/install"
```

**Building against these prefixes while CySkalyr changes.** The prefixes hold the Release
configuration only, and they change only when a validated version is published (file by file,
never emptied: a build that reads them at that moment sees a complete package). For the
configurations they do not provide (MSVC Debug, sanitizers), build CySkalyr and CySokl into your
own `build/deps/` from their **last commit** (`git archive HEAD`, or a `git worktree`), never
from their working tree, which may be half-way through a change.

`python scripts/validate.py` leaves the same prefixes behind: `build/install`,
`build/install-shared` (Windows), `build/install-linux`, `build/install-linux-shared` (Linux),
and `scripts/build_android.py` writes `build/install-android-arm64-v8a` and, with `--shared`,
`build/install-android-arm64-v8a-shared` (`lib/libcyskalyr.so`, no version suffix: Android loads
libraries by their plain name from the `lib/<abi>` directory of the application).

On Android the NDK toolchain restricts `find_package` to its sysroot: name both packages,
`-DCySkalyr_DIR=<prefix>/lib/cmake/CySkalyr -DCySokl_DIR=<cysokl prefix>/lib/cmake/CySokl`, and
keep one flavour per process (a shared CySkalyr goes with a shared CySokl 0.4.0, API level 28).

Installed tree:

```text
<prefix>/include/cyskalyr/...                      public headers
<prefix>/lib/cyskalyr.lib | libcyskalyr.a          (cyskalyrd.lib / libcyskalyrd.a in Debug)
<prefix>/bin/cyskalyr.dll | lib/libcyskalyr.so.0.12 shared build only
<prefix>/lib/cmake/CySkalyr/CySkalyrConfig.cmake   + CySkalyrConfigVersion.cmake, CySkalyrTargets*.cmake
<prefix>/share/doc/CySkalyr/LICENSE, README.md
```

`CySkalyr::CySkalyr` propagates: the include directory, `cxx_std_20`, `CySokl::CySokl`, the
definition `CYSKALYR_SHARED` when built shared, and **one compile option**:
`-ffp-contract=off` for GCC / Clang (`/clang:-ffp-contract=off` for clang-cl), chosen for your
compiler when your project calls `find_package(CySkalyr)`. See section 3.

### One copy per process

CySkalyr keeps one piece of state, the selected kernel tier, and CySokl keeps more (name table,
assert handler). A shared CySkalyr therefore requires a shared CySokl (the configuration fails
otherwise), and a process must not mix a static and a shared copy.

### Include

```cpp
#include <cyskalyr/CySkalyr.h>     // everything
// or the headers you need: <cyskalyr/linear/Mat4.h>, <cyskalyr/geom/Frustum.h>, ...
using namespace cyskalyr;          // or qualify
```

Scalar functions (`sin`, `sqrt`, `floor`...) are overloads, not templates: after a global
`using namespace cyskalyr;` the unqualified call `sin(x)` is ambiguous with `<cmath>` **on
purpose** (the C library function is not deterministic). Write `cyskalyr::sin(x)`, or call from
a namespace nested in `cyskalyr`.

## 2. Conventions Cyngine Core inherits

Full text with the reasons: [Conventions.md](Conventions.md). The short version:

| Topic | Convention |
|---|---|
| Axes | +X forward, +Y right, +Z up; **left-handed**; 1 unit = 1 cm |
| Triangles | normal = `cross(b - a, c - a)`, out of the surface: the front shows its vertices **clockwise** |
| Vectors, matrices | column vectors, column-major storage, `M * v`; `A * B` applies `B` first |
| Transforms | `world = parent * local`; `Transform` = scale, then rotation, then translation |
| Quaternions | `(x, y, z, w)`, Hamilton product, `a * b` applies `b` first |
| Sense of rotation | left-hand rule: +90 degrees about +Z takes +X to +Y (a positive yaw turns right) |
| Angles | radians everywhere; `Rotator` (pitch, yaw, roll) in degrees, Unreal's signs and order |
| View space | the camera's own frame, same axes (X forward) |
| Clip space | reversed depth in [0, 1] (1 = near), infinite far plane by default, explicit `ClipSpaceY` |
| Precision | f32 types (`Vec3`...), f64 twins (`DVec3`...); world positions in f64 |

## 3. Determinism: what Core gets and what it must do

Every result is specified bit for bit: same inputs, same bits on every compiler, operating
system and CPU, at compile time and at run time, whatever SIMD tier runs
([SimdAndDeterminism.md](SimdAndDeterminism.md)). This is what replays, lockstep networking and
content hashing need.

It holds for Core's own code **only if Core is compiled with the same rules**:

- never `-ffast-math`, `-Ofast`, `/fp:fast`;
- no FMA contraction: keep the propagated `-ffp-contract=off`; with MSVC use `/fp:precise`
  (the default) and, before Visual Studio 2022, avoid `/arch:AVX2` on code that must be
  reproducible;
- no `-march=native` on code whose results must match other machines.

`cyskalyr::floatEnvironmentIsStrict()` returns false when the calling translation unit was
compiled with contraction or fast-math: call it once at start-up (or in a test) in each module.
`cyskalyr::libraryFloatEnvironmentIsStrict()` does the same for the compiled library.

Not covered by the guarantee: the sign and payload of NaN results; anything computed with the
C library (`std::sin`...) or the standard `<random>` distributions.

### Exact or fast: a choice, call by call

Determinism is the default, not an obligation. Two families of functions exist, and a call site
picks one:

| | Exact (default) | Fast (on request) |
|---|---|---|
| Elementary functions | `cyskalyr::sin(x)` ... (`core/Math.h`) | `cyskalyr::fast::sin(x)` ... (`core/FastMath.h`) |
| Batch kernels | `KernelArithmetic::Exact` | `KernelArithmetic::Fused` |
| Elementary functions over arrays | `cyskalyr::sin(in, out, count)` ... (`batch/ArrayMath.h`) | `cyskalyr::fast::sin(in, out, count)` ... |
| Vectors, quaternions, matrices | `normalize`, `a * b`, `rotate`, `slerp`, `inverse` | `fast::normalize` (`Vec3`, `Quat`), `fast::multiply` (`Quat` by `Quat`, `Mat4` by `Vec4`), `fast::rotate`, `fast::slerp`, `fast::inverse(Mat4)` |
| Same bits on every machine | yes | no (the C library, a fused multiply-add, or a CPU estimate instruction) |
| Same at compile time and run time | yes | no for `fast::` (a constant gets the exact value) |
| Cost | 1.2 to 8 times the fast one (elementary functions) | the speed of the platform |

Proposed rule for every Cyngine library: **exact** for what another machine or another run must
reproduce (simulation, networking, replays, saved or cooked data, hashes); **fast** for what is
consumed where it was computed and forgotten (audio samples, effects, interface, debug shapes,
what is only drawn). Results of the two families must never meet in one reproducible computation.
The fast functions stay within a few representable values of the exact ones (2 to 3 measured on
the platforms of the matrix), so switching a call from one to the other changes last bits, not
behaviour.

## 4. What Core builds on

### Linear algebra

`Vec2/3/4`, `IVec2/3/4`, `Quat`, `Mat3`, `Mat4`, `Mat3x4` (affine, 48 bytes, the layout of GPU
instance data), `Transform`, `RigidTransform` (rotation and translation, no scale), `Rotator`, and
their `D` twins. All trivially copyable, sizes and alignments pinned by `static_assert` (`Vec3`
12 bytes; `Vec4`, `Quat` 16 bytes aligned to 16; `Mat4` 64; `Transform` 48; `RigidTransform` 32). Every type has `hash()` for `cysokl::hashOf` / `HashMap` keys and a
stable name (`cysokl::typeName<Vec3>() == "CySkalyr.Vec3"`).

**Types for the computation of a hot loop** (Jalon 22). `Vec3` is the type of the data: 12 bytes,
no padding, and therefore no register of its own, so a chain of `Vec3` operations is compiled
component by component. Two types compute in registers and give **the same bits**:

- `Vec3A` (`linear/Vec3A.h`): three f32 in one SIMD register, 16 bytes aligned on 16. Build it
  from a `Vec3` (`Vec3A(v)`), compute (`+ - * /`, `dot`, `cross`, `length`, `normalize`,
  `normalizeOr`, `min`, `max`, `clamp`, `abs`, `lerp`, `reflect`, `projectOnPlane`,
  `rotate(q, v)`, `inverseRotate(q, v)`, `Mat3 * Vec3A`, `fast::normalize`), store it back with
  `xyz()`, or keep it as the 16-byte storage of a solver. Its fourth float, `padding`, belongs
  to no result: never compare or hash the 16 raw bytes. Rows of a contact solver (two cross
  products, a dot product, four updates): 6.9 ns with `Vec3`, 4.3 ns with `Vec3A` stored as
  such, 5.7 ns with `Vec3A` computed from 12-byte data (x86-64, SSE2, Clang 23); 24 against 15
  to 17 ns on a Quest 3. It is the type of a chain of dependent operations: a loop that applies
  one operation to whole arrays is still best written on `Vec3` arrays, which compilers
  vectorise across elements (or on the batch kernels). With MSVC, convert at the edges of the
  loop, not per row: `Vec3A(v)` on freshly written 12-byte data is slow there (rows computed
  from 12-byte data: 8.9 -> 15.8 ns, against 7.7 ns with `Vec3A` stored).
- `Vec3Wide` and `Mat3Wide` (`linear/Vec3Wide.h`): four vectors, or four 3 x 3 matrices, side by
  side (a structure of arrays over `simd::Float4`), with `gather` / `scatter` from and to four
  `Vec3` or `Vec3A`, `load` / `store` for data already kept as three arrays, and
  `simd::loadTransposed` / `storeTransposed` / `transpose4` for other records. Lane k of
  every function has the bits of the `Vec3` / `Mat3` function on the k-th input, so a solver
  that takes four independent rows at a time gives the result of the same rows taken one by one.

A matrix product does not have a faster form for 12-byte operands: `Mat3 * Vec3` and
`Mat3 * Mat3` stay as they are (the forms in lanes were measured and lost in chains, see
`docs/Validation.md`, Jalon 22). In a hot loop write `M * (N * v)` rather than `(M * N) * v`,
and take `Mat3 * Vec3A`.

### Camera and projection

```cpp
const Quat rotation = lookRotation(forward);                        // or toQuat(Rotator::fromDegrees(p, y, r))
const Mat4 view = viewMatrix(eyeRelative, rotation);
const Mat4 projection = perspectiveReversedZ(verticalFov, aspect, nearPlane, ClipSpaceY::Up);
const Frustum frustum = Frustum::fromViewProjection(projection * view);
```

Reversed depth needs a floating-point depth buffer, a depth clear value of 0 and a
greater-or-equal depth test. `ClipSpaceY::Down` is Vulkan's default viewport.

### Large world coordinates

World positions are `DVec3` / `DTransform`; the renderer receives f32 data relative to an origin
near the camera ([LargeWorldCoordinates.md](LargeWorldCoordinates.md)):
`toCameraRelative`, `cameraRelativeMatrix`, `toCameraRelativeBounds` (conservative),
`snapOrigin` / `needsRebase` / `rebase` for a floating origin. The pose of a rigid body is a
`WorldRigidTransform` (f64 position, f32 rotation): see "Rigid poses" below.

### Batch kernels and dispatch

```cpp
#include <cyskalyr/batch/Kernels.h>
worldToCameraRelative(worldPositions, origin, relativePositions, count);
const usize visible = cullAabbs(frustum, boxesSoa, visibleBits, count);   // one bit per box
multiply(viewProjection, modelMatrices, clipMatrices, count);
transformPoints(model, localPositions, worldPositions, count);
```

- The tier is chosen at the first call from `cysokl::activeCpuBackend()`. Core has nothing to
  initialise. After `cysokl::setMaxCpuBackend()` call `cyskalyr::selectKernels()`.
- `activeKernelBackend()` is worth logging at start-up, next to `cysokl::cpuInfo().brand`.
- Arrays may have any length and alignment; outputs may alias inputs exactly; the kernels are
  thread-safe: a job system can call them on disjoint ranges.
- Culling wants structure-of-arrays data (centres and half extents in six arrays): store bounds
  that way in the scene.
- Results are the same bits on every tier and equal to the one-element functions: a kernel can
  replace a loop anywhere without changing behaviour.
- **Fused multiply-add is an explicit, per-call choice**: pass `KernelArithmetic::Fused` as the
  last argument of a kernel that multiplies. Proposed rule for Core: `Exact` (the default) for
  everything that feeds simulation, networking, replays or saved data; `Fused` only for what is
  drawn and thrown away (culling, particles, debug shapes). Expose it to the game as a setting of
  the renderer, not of the engine. `fusedKernelsAvailable()` is worth logging next to
  `activeKernelBackend()`. Contract and measured gain:
  [SimdAndDeterminism.md](SimdAndDeterminism.md), section 7.

### Elementary functions over arrays

```cpp
#include <cyskalyr/batch/ArrayMath.h>
cyskalyr::sinCos(angles, sines, cosines, count);    // the bits of cyskalyr::sinCos, element by element
cyskalyr::fast::exp(levels, gains, count);          // a few ulps, for what is only heard or drawn
```

- `sin`, `cos`, `sinCos`, `exp`, `exp2`, `log`, `log2` on f32 arrays, with the same dispatch as
  the kernels above. The exact ones give each element the bits of the scalar function: a loop
  over `cyskalyr::sin(x)` can become one call without changing any result (3 to 8 times faster
  with AVX-512, 2 to 5 with AVX2).
- The `fast::` ones run in f32 lanes with a fused multiply-add where the CPU has one: a few ulps
  (bounds in `batch/ArrayMath.h`), and results that may differ between machines. Same rule as
  `fast::` and `Fused`: never in what another machine must reproduce.
- Out-of-domain elements (NaN, infinities, large angles, results that overflow) get the scalar
  function's result; outputs may be the inputs.

### Picking and screen positions

```cpp
#include <cyskalyr/conventions/Screen.h>
const Viewport viewport{0.0f, 0.0f, width, height};                 // pixels, origin top-left, +y down
const Mat4 viewProjection = projection * view;                      // camera-relative
const Ray ray = screenRay(inverse(viewProjection), viewport, ClipSpaceY::Up, mousePixel);
const DRay worldRay = toWorld(ray, cameraOrigin);                   // back to f64 world space
const ScreenPoint label = worldToScreen(viewProjection, viewport, ClipSpaceY::Up, relativePoint);
```

`screenRay` works with the infinite, finite and orthographic projections; the ray starts on the
near plane. `clipY` must be the value the projection was built with. Keep the matrices
camera-relative: in f32 the inverse of a view-projection matrix built far from the origin loses
the precision picking needs.

### Matrix decomposition

```cpp
#include <cyskalyr/linear/Decomposition.h>
const Decomposition parts = decompose(importedMatrix);              // Mat3x4, affine Mat4 or Mat3
cysokl::Result<Transform> strict = tryDecompose(importedMatrix);    // fails on shear, NaN, infinity
```

`decompose` never fails: a zero scale gives a valid rotation, a mirror comes back as a negative
X scale, and a matrix with shear gives the closest `Transform` with `parts.shear` telling how far
it was (the largest cosine between two axes). Asset import should use `tryDecompose` and keep a
`Mat3x4` for the nodes it refuses.

### Swept tests

```cpp
#include <cyskalyr/geom/Sweeps.h>
const SweepHit hit = sweep(capsule, displacement, triangle);        // also Plane, Sphere, Capsule, Aabb
```

Moving sphere or capsule against plane, sphere, capsule, box and triangle; moving box against
box. Translation only. `time` is the fraction of the displacement at the first contact, `point` is
on the obstacle, `normal` points from the obstacle to the moving shape. Closed form, no iteration
and no tolerance to tune; results are the same bits everywhere.

Shapes in contact before moving (since 0.13): they hit at time 0 only when the motion pushes them
into each other, with `startedInContact` set and the overlap in `depth`. Moving away, or along the
surface, is no hit: a body resting on the ground walks and jumps. Without motion the sweep is an
overlap test. A character's move is then this loop, with the smallest `time` over the obstacles:

```cpp
for (int i = 0; i < 4 && lengthSquared(move) > tiny; ++i) {
    const SweepHit hit = firstHit(shapeAt(position), move);         // smallest time
    const Vec3 step = move * (hit ? hit.time : 1.0f);
    position += step + hit.normal * hit.depth;                      // the depth takes it out of an overlap
    if (!hit) { break; }
    move -= step;
    move -= hit.normal * dot(move, hit.normal);                     // slide with what is left
}
```

A sphere or a capsule whose centre or axis is inside a box, a triangle or on a plane has no way out
to propose: every motion hits, the normal is the opposite of the motion.
Also new: `closestPoints(segment, triangle | box)`, `overlaps(capsule, triangle | box)`,
`overlaps(sphere, triangle)`, `intersect(ray, capsule)`.

These are narrow-phase tests: a path that stays away from the obstacle is rejected by one
bounding-box test, but a contact costs up to a microsecond and a half for a capsule against a box
(figures in [Validation.md](Validation.md)). Core's broad phase must select the candidates.

### Bounding-volume hierarchies

```cpp
#include <cyskalyr/batch/Kernels.h>
const RaySlabs slabs = raySlabs(ray);                               // once per ray: the divisions
// One box: the broad phase of a binary tree.
if (const RayInterval span = intersect(slabs, node.bounds, nearestSoFar)) { ... span.entry ... }
// The eight boxes of a node, stored by corners in six arrays.
const ConstBoundsSoa children{node.lowerX, node.lowerY, node.lowerZ, node.upperX, node.upperY, node.upperZ};
f32 entries[8];
u64 mask = 0;
intersectAabbs(slabs, nearestSoFar, children, entries, &mask, 8);   // bit i: child i is hit
overlapAabbs(queryBox, children, &mask, 8);                         // bit i: child i overlaps
```

- `maxDistance` is the nearest hit found so far: boxes beyond it are not reported.
- `entries[i]` is where the ray enters child i, and +infinity when it misses it: the nearest child
  is the smallest value, without looking at the mask.
- Fill the unused slots of a node with empty boxes (`Aabb{}`: lower +infinity, upper -infinity).
  They are never hit and never overlap.
- Up to 64 boxes the test is inline (no call, four boxes at a time on the 128-bit layer): pass the
  count as a constant. Longer arrays go through the kernels, like culling.
- The results are those of `intersect(RaySlabs, Aabb)` and `overlaps(Aabb, Aabb)`, bit for bit,
  on every machine. `intersect(RaySlabs, Aabb)` may differ in the last bit from
  `intersect(Ray, Aabb)`, which divides: use one of them consistently along a traversal.

### Joints and rigid bodies

```cpp
const SwingTwist parts = swingTwist(relativeRotation, Vec3::forward()); // rotation == swing * twist
const f32 twistAngle = 2.0f * cyskalyr::atan2(dot(parts.twist.xyz(), Vec3::forward()), parts.twist.w);
body.rotation = integrateRotation(body.rotation, body.angularVelocity, dt);
const OrthonormalBasis tangents = orthonormalBasis(contactNormal);  // cross(tangent, bitangent) == normal
```

- `swingTwist`: the swing always has `w >= 0`; the twist keeps the sign of the quaternion, so
  give it `w >= 0` (negate the quaternion otherwise) to read a twist angle in [-pi, pi]. A half
  turn about an axis perpendicular to the twist axis has no defined twist: the identity is
  returned.
- `integrateRotation` is exact for a constant angular velocity (the exponential map), takes the
  velocity in world space (`rotate(q, w)` for a body-space velocity) and renormalises.
- `orthonormalBasis` has no square root and no branch on the direction, hence the same contact
  tangents on every machine; it is not continuous across `normal.z == 0`.

### Clusters of triangles (meshlets)

```cpp
#include <cyskalyr/batch/Kernels.h>
const ConstSphereSoa bounds{centerX, centerY, centerZ, radius};
const ConstConeSoa cones{axisX, axisY, axisZ, cutoff};
cullSpheresAndCones(frustum, bounds, cones, cameraPosition, visibleBits, count); // frustum + back faces
const Aabb box = boundsOfPoints(ConstVec3Soa{x, y, z}, count);                    // refit
const f32 radius = cyskalyr::sqrt(maxDistanceSquared(ConstVec3Soa{x, y, z}, count, box.center()));
boundsOfPointRanges(ConstVec3Soa{x, y, z}, offsets, counts, clusterCount, boxes, radiiSquared); // every cluster
const f32 scale = cyskalyr::cbrt(volumeRatio);                                    // deterministic cube root
```

- A cluster is hidden when `dot(d, axis) >= cutoff * |d| + radius`, `d = centre - cameraPosition`
  (the convention of meshoptimizer's meshlet bounds); `facesAway()` in `geom/NormalCone.h` is the
  one-cluster form. The camera position must be in the space of the spheres: camera-relative
  data wants `Vec3::zero()`.
- `cullSpheresAndCones` takes `KernelArithmetic::Fused` like the other culling kernels (it only
  decides what is drawn). `boundsOfPoints` and `maxDistanceSquared` produce stored data and are
  always exact.
- A NaN coordinate is skipped by `boundsOfPoints` (coordinate by coordinate) and makes
  `maxDistanceSquared` skip the point; a zero bound is +0.
- **Refit many clusters with `boundsOfPointRanges`**, not with a `boundsOfPoints` /
  `maxDistanceSquared` pair per cluster. Range `r` is `counts[r]` points from index `offsets[r]`;
  `boxes[r]` and `radiiSquared[r]` hold the same bits as the pair (the radius is taken from
  `boxes[r].center()`), and the dispatch is paid once instead of twice per cluster: 17 ns against
  29 ns per cluster of 64 points, 9 ns against 23 ns for 16 points, on the reference machine.
- `cbrt` is correctly rounded, accepts negative numbers and is the same at compile time:
  `pow(x, 1.0f / 3.0f)` is neither (one third is not a float, and a negative base gives NaN).

**Bounds kept as an array of structures (0.8).** The bounds a GPU reads are records, not separate
arrays. The two culling kernels take them as they are:

```cpp
struct MeshletBounds { f32 sphere[4]; f32 cone[4]; };          // 32 bytes: centre, radius; axis, cutoff
const ConstFloat4Records spheres{bounds[0].sphere, sizeof(MeshletBounds)};
const ConstFloat4Records cones{bounds[0].cone, sizeof(MeshletBounds)};
cullSpheresAndCones(frustum, spheres, cones, cameraPosition, visibleBits, count);
cullSpheres(frustum, recordsOf(sphereArray), visibleBits, count);   // an array of cyskalyr::Sphere

visibilityToBytes(visibleBits, count, visibleFlags);                // one byte per cluster
const usize drawn = visibleIndices(visibleBits, count, drawList);   // or the list of the visible ones
```

- A record is four floats; `stride` is the distance in bytes from one record to the next (a
  multiple of four). Sixteen bytes are read per record, never more: the last structure of a
  buffer may end right after its fourth float.
- The visibility bits are those of the kernels on separate arrays, on every instruction set, with
  `KernelArithmetic::Fused` as well.
- Do not copy records into separate arrays to call the other kernels: the copy costs four to
  five times the test (measured on 65 536 clusters: 0.9 ns per cluster on the records against
  4.2 after a copy, AVX-512; 5.7 against 8.2 on NEON).
- Data that is only ever read by these kernels is still best kept as separate arrays (the SoA
  kernels read less memory per test). Records are for data that must have that layout anyway.

### What the migration audits added (0.4)

**One frame and one unit for every Cyngine library**: +X forward, +Y right, +Z up, left-handed,
1 unit = 1 cm (Unreal's). A library adopts it inside and converts only where data enters or
leaves: `kGltfFrame` (assets), `kOpenXrFrame` (headset and controller poses), `kUnityFrame`,
`kBlenderFrame`, or a `FrameConvention` of its own for a third-party library, through
`pointFromFrame` / `rotationFromFrame` / `matrixFromFrame` and their `ToFrame` twins.

Elementary functions: `exp2`, `log2`, `log10`, `log1p`, `tanh`, `cbrt`, and exact `ldexp` /
`frexp`, beside `sin`, `exp`, `pow`... Same bits everywhere, same at compile time. Qualify them
(`cyskalyr::log10(x)`).

```cpp
// Zones that tile space (replication, streaming): a point on a shared face has one owner.
if (containsHalfOpen(zone, position)) { ... }
if (overlapsInterior(zoneA, zoneB)) { /* they claim the same volume */ }
const f64 gap = cyskalyr::sqrt(distanceSquared(zoneA, zoneB));       // 0 when they touch
if (-margin > depthInside(zone, position)) { /* left the zone, with hysteresis */ }

// Voxelisation, lines of sight: parameters in [0, 1], not lengths.
if (overlaps(triangle, voxel)) { ... }
const RayInterval span = intersect(Segment{from, to}, box);          // entry and exit in [0, 1]
const TriangleHit hit = intersect(Segment{from, to}, triangle);      // hit.distance in [0, 1]
intersectAabbs(raySlabs(Segment{from, to}), 1.0f, children, entries, &mask, 8);

// Orientations as vectors: inertialisation, PD controllers, angular velocities.
const Vec3 error = rotationVector(target * conjugate(current));     // axis * angle, shortest way
const Quat step = fromRotationVector(angularVelocity * dt);

// Skinning that keeps its volume.
DualQuat sum = DualQuat::zero();
sum = accumulate(sum, bone0, weight0, bone0);                        // same reference for all
sum = accumulate(sum, bone1, weight1, bone0);
const Vec3 skinned = transformPoint(normalize(sum), vertex);

// An exact, hashable name for a region of a huge world.
const SectorCoord sector = sectorOf(worldPosition);                  // i64 x 3, cubes of 2^16 cm
const Vec3 local = localInSector(worldPosition, sector);

// What a vertex or a texel stores; the header gives the formulas to copy in the shader.
const u32 normal = packOctSnorm16(unitNormal);                       // 4 bytes
const u32 spot = packHalf2x16(direction.x, direction.y);

// A random number that is a function of what it is for: same on CPU and GPU, in any order.
const f32 u = unitFloat(pcgHash(emitterSeed, particleId, tick, stream));
CounterRng rng{emitterSeed, particleId};                             // feeds every distribution
const Vec2 jitter = halton2D(frameIndex);

// A floating origin that moves: every position of an array at once.
translatePoints(positions, originShift(oldOrigin, newOrigin), positions, count);
```

- Sectors do not replace the floating origin (`snapOrigin`, `rebase`): they name regions, for
  streaming, replication zones, files and maps. One definition for every library: `floor(position
  / size)`, i64, lower faces included. Keep a power-of-two size (the default is the cell of the
  floating origin): everything is then exact.
- `normalizeOr(v, fallback, minLength)` is the form for a tolerance of your own; the two-argument
  form only refuses what cannot be normalised at all.
- `halton` returns the correctly rounded value, not the sum a loop in f32 accumulates: the last
  bit may differ from a hand-written version.

### What the readiness reports added (0.6)

```cpp
const Quat blended = normalizeOr(weightedSum, Quat::identity(), 1.0e-6f);          // a tolerance of your own
const Vec3 spin = angularVelocityFromFrame(kOpenXrFrame, trackerAngularVelocity);  // rad/s
const OrthonormalBasis tangents = stableOrthonormalBasis(contactNormal);           // keeps still on walls
CounterRng rng{emitterSeed, particleId, tick};                                     // draw n == pcgHash(seed, id, tick, n)
const DRayInterval span = intersect(raySlabs(DRay(origin, direction)), worldBox);  // f64 aliases
```

- `normalizeOr(q, fallback, minLength)` exists for `Quat`, `Vec2`, `Vec3` and `Vec4`. With three
  arguments the fallback of a quaternion is explicit (the two-argument form defaults to the
  identity).
- An angular velocity is an axis times a rate: `angularVelocityToFrame` / `FromFrame` remap the
  axes and reverse the vector when the frame has the other handedness, exactly as the axis of
  `rotationToFrame`; there is no unit to convert. A **linear** velocity is a length per unit of
  time and converts like a position (`pointFromFrame`, which has no origin to add).
- `orthonormalBasis` is discontinuous across `normal.z == 0`: in a Z-up world, on every vertical
  wall. `stableOrthonormalBasis` has the same contract and moves the discontinuity to the two
  circles `|normal.x| == 1 / sqrt(3)`, away from floors, ceilings and the walls that face X or Y.
  No basis is continuous on the whole sphere: what must persist from one step to the next (a
  friction impulse) is safest stored as a vector and projected again.
- `CounterRng` now has `{seed, key, subkey, counter}`; draw `n` is `pcgHash(seed, key, subkey, n)`.
  **Its numbers are not those of 0.5.0.**

### What the first migrations added (0.7)

```cpp
const i64 weldKey = roundToI64(position.x * inverseWeldDistance);   // not static_cast<i64>(round(..))
const i64 cell = floorToI64(world.x / cellSize);                     // not static_cast<i64>(floor(..))
```

- `truncToI64`, `floorToI64`, `ceilToI64`, `roundToI64` give the value of `trunc`, `floor`, `ceil`
  and `round` as an `i64` in one conversion. `round` and its siblings return a float and keep the
  sign of a zero result, which costs a second conversion and a sign copy; when the next step is a
  cast, that work is wasted (about half of the time of the call).
- They are defined for **every** input: beyond the range of an `i64` they saturate at its ends,
  and NaN gives 0. A plain `static_cast<i64>` of such a value is undefined in C++ and does not
  give the same number on x86 and on ARM: do not write it on a value that is not known to fit.
- `(i64)(x + 0.5)` is not a rounding: it is wrong for 0.49999999999999994, for negative values,
  and above 2^52. Replace it by `roundToI64`.
- `floorToInt`, `ceilToInt`, `roundToInt` (i32, the result must fit) and `sectorOf` convert once
  as well since 0.7.0, with the same values as before.
- Measured: `roundToI64` 1.2 ns against 2.7 on x86-64 and 0.5 against 1.9 on ARM64; `sectorOf`
  5.3 ns against 14.5 and 2.0 against 12.8.
- The shared library on Linux now carries a run path to the CySokl it was linked with: a program
  that calls CySkalyr only starts without `LD_LIBRARY_PATH`. Remove any workaround.

### Rigid poses (0.9, 0.10)

```cpp
WorldRigidTransform body{worldPosition, rotation};                  // f64 position, f32 rotation, 48 bytes
RigidTransform shapeInBody{Vec3{0.0f, 0.0f, 40.0f}, Quat::identity()}; // f32, no scale, 32 bytes
const WorldRigidTransform shapeInWorld = body * shapeInBody;       // parent * local
const RigidTransform jointFrame = relativeTo(childBody, body);     // the child seen from the body
const RigidTransform inIsland = toCameraRelative(body, islandOrigin); // f32, for a solver
const DAabb bounds = transformed(body, shapeLocalBounds);          // contains every transformed point
const WorldRigidTransform drawn = lerp(previous, current, alpha);  // between two simulation steps

const DRigidTransform frame = grid.widened();                      // a pose as a frame, prepared once
const WorldRigidTransform bodyInWorld = frame * bodyInGrid;        // both translations in f64
const WorldRigidTransform bodyInGridAgain = relativeToFrame(bodyInWorld, frame);
```

Which type:

| Type | Holds | For |
|---|---|---|
| `RigidTransform` | f32 rotation, f32 translation | anything local: a joint frame, a shape in its body, a body in its island, a tracked device |
| `WorldRigidTransform` | f64 position, f32 rotation | a rigid body, a character, a camera in the world |
| `DRigidTransform` | f64 rotation, f64 translation | a frame with a large lever arm: a moving platform, a planet |
| `Transform` / `DTransform` | the same with a scale | what is drawn or placed in a scene, bones |

- A body is small, so its rotation is an f32: the error of an f32 quaternion is 0.06 micrometre
  one metre from the centre. A frame on which things stand far from its centre keeps an f64
  rotation (`DRigidTransform`): the same error is 0.6 mm at 10 km.
- **No product renormalises.** `a * b` is the plain product of the two rotations, here as for
  `Quat` and `Transform`. Code that chains thousands of them (an integrator) calls
  `normalized()` where it chooses to pay for it; `integrateRotation` already renormalises.
- `relativeTo(world, parent)` subtracts the translations first; prefer it to
  `inverse(parent) * world`, which loses the difference of two poses that are far from the origin
  (0.4 cm against 3e-5 cm, measured 10 km out in f32).
- There is no `inverse` of a `WorldRigidTransform`: the inverse of a pose that is far away is not
  a pose in the world. Use `relativeTo` and `inverseTransformPoint`.
- `inverseTransformPoint(WorldRigidTransform, DVec3)` returns an f32 local point. For an f64
  result, hoist `const DRigidTransform wide = body.widened();` and use the f64 functions.
- **A pose used as a frame goes through `widened()`.** When the poses expressed in a pose have f64
  translations (the bodies of a grid, the bones under a root), use `frame * local` and
  `relativeToFrame(world, frame)`, not `relativeTo`, whose result is f32. `widened()` brings the
  rotation back to unit length in f64, which makes the frame an isometry: 10 000 km from its
  centre, there and back is off by 0.0001 cm, against 9 m with the f32 rotation as it is. It costs
  a square root: prepare the frame once per loop (12 ns per pose against 16).
- `transformPoint(WorldRigidTransform, DVec3)` is for a point of the body given in f64: it uses
  the matrix of the f32 rotation and costs what the f32 form costs. Far from the centre, that is
  a frame: `transformPoint(pose.widened(), p)`.
- Several f64 points under one rotation: build `DMat3::fromQuat(q)` once.
- **GCC, loops that widen at each turn.** A loop over an array whose body converts an f32
  quaternion or matrix to f64 (`DQuat(q)`, `DMat3(m)`) and computes with it can be several times
  slower with GCC than the same body called once: 12 ns against 1.8 for `rotate(DQuat(q[i]),
  p[i])`. GCC's loop vectoriser is the cause, not the functions. Keep the f64 value instead of
  converting it in the loop, or compile that function with
  `__attribute__((optimize("no-tree-loop-vectorize")))`. Measure before and after: Clang and MSVC
  do not show it.
- **Many points under one pose**: build the matrix once and use it for the single point and for
  the batch alike, `const Mat3x4 m = pose.toMat3x4();` then `transformPoint(m, p)` and
  `transformPoints(m, ...)`. The two give the same bits by contract, at 0.3 ns per point. The
  quaternion form (`transformPoint(pose, p)`) gives other bits than the matrix, and has no batch
  kernel: do not mix the two on the same data.
- `normalizedOr(pose, fallback)` for poses that come from data: `normalized` asserts on a rotation
  that has no direction.
- Between the transform of an entity and the pose of its body, one function each way, never a
  hand-written copy: `WorldRigidTransform(rigidPart(entityTransform))` drops the scale and rounds
  the rotation; `body.widened().toTransform()` goes back with a scale of one.
- In f32 every function of `RigidTransform` gives the bits of the same function on a `Transform`
  whose scale is one: replacing one by the other changes no result.
- `transformed(WorldRigidTransform, Aabb)` is grown by 2e-6 of the reach of the box (the sum of
  its largest coordinates on the three axes: 6 micrometres for a box that reaches one metre on
  each) so that it contains the points however they were computed. 17 ns per body on x86-64 and
  31 to 35 on ARM64, against 14 and 18 to 20 for the box turned in f32 and placed in f64 without the growth,
  which does not contain them all.
  `transformed(RigidTransform, Aabb)` is the plain f32 box, as tight as the arithmetic allows: a
  corner may be a few ulps outside. `transformedBounds(transform, Aabb)` is the f32 box that
  contains every transformed point, for the boxes of a tree or a culling test.

### Pitfalls when a library replaces its own maths

Found by the ten libraries that compared their code with CySkalyr before migrating. None is a
defect; each is a place where a home-made helper was more lenient, or simply different.

| Where | What CySkalyr does | What to do |
|---|---|---|
| `Quat::fromAxisAngle(axis, angle)` | requires a unit axis (asserted in debug builds) | normalise first (`normalizeOr(axis, fallback)`); a rotation given as axis times angle goes to `fromRotationVector` |
| `normalize(v)` | asserts on a zero or NaN vector; divides by zero in release | `normalizeOr` wherever zero can happen |
| `normalizeOr(v, fallback)` | falls back only when the squared length is below the smallest normal number (about 1e-38), infinite or NaN | pass your tolerance: `normalizeOr(v, fallback, 1.0e-6f)` |
| `Aabb{}` | the empty box is `lower = +infinity`, `upper = -infinity` (the neutral element of `expand` and `merge`), not a box of size zero at the origin | test `isEmpty()` before `center()`, `extents()` or `size()`: they are NaN or negative on an empty box |
| `clamp(NaN, low, high)` | returns `low`; `min(a, b)` and `max(a, b)` return `b` when either is NaN | check what the old helper returned if NaN can reach it. For a value that comes from outside (network, file, setting), `clampFinite(value, low, high, fallback)`: always a finite result, where `std::clamp` lets NaN through |
| `wrapAngle(angle)` | wraps into `(-pi, pi]`: `wrapAngle(-pi)` is `+pi` | compare angles through `deltaAngle`, not with `==` |
| `orthonormalBasis(n)` | jumps across `n.z == 0` | `stableOrthonormalBasis` for contact tangents |
| `cullSpheresAndCones`, `cullSpheres` | read separate arrays (`ConstSphereSoa`) or records of four floats (`ConstFloat4Records`, since 0.8) | bounds in a GPU layout: pass them as records, do not copy them |
| `boundsOfPoints`, `boundsOfPointRanges` | read separate arrays (`ConstVec3Soa`) | store the positions as structure of arrays; an array of structures must be copied first |
| `sectorOf(position)` | default sector size 65 536 cm (655.36 m), lower faces included | pass the same size everywhere; a power of two keeps every conversion exact |
| a pose of your own (`position`, `rotation`) | `RigidTransform`, `WorldRigidTransform` (the member is `translation`); their products do not renormalise | if your product normalised the rotation, call `normalized()` where you integrate, and expect the last bit of some results to move |
| `Quat`, `Vec4` (f32) | aligned on 16 bytes | see below |
| `Mat4::at(row, column)` | the row comes first, as in a formula; storage is by columns (`m[column][row]`) | a helper that took `(column, row)` compiles unchanged and reads the transpose: check every call |
| a structure of yours with CySkalyr members | the members have default values, yours may not | give them `{}` (`Vec3 position{};`): without it, designated initialisers that skip a member warn under GCC (`-Wmissing-field-initializers`), in your clients' code too |
| `static_cast<i64>(round(x))`, `(i64)(x + 0.5)` | the first costs twice what it should; the second is not a rounding (wrong for 0.49999999999999994, for negative values and above 2^52) | `roundToI64`, `floorToI64`, `ceilToI64`, `truncToI64` |
| triangles | the front shows its vertices clockwise: the normal is `cross(b - a, c - a)` | reverse the vertex order of meshes that come from a right-handed frame |
| test inputs built with `std::sin` / `std::cos` | the C library differs from one platform to the next: so do the inputs, and every digest after them | build them with `cyskalyr::sin` / `cos` |

**Alignment and MSVC warning C4324.** `Quat` and `Vec4` are aligned on 16 bytes so that the
128-bit layer can load them directly. A structure of yours that holds one after smaller members is
padded, and MSVC reports it ("structure was padded due to alignment specifier") at `/W4`: with
`/WX` the build stops. The padding is harmless. Either order the members from the most aligned to
the least (`Quat`, `Vec4`, `Transform` first; `Vec3`, scalars and flags after), which also makes
the structure smaller, or disable the warning for the target that defines such structures:
`target_compile_options(MyLib PRIVATE $<$<CXX_COMPILER_ID:MSVC>:/wd4324>)`. Do not disable it in a
public header with `#pragma warning(disable)` without `push` / `pop`.

**Units.** One unit is one centimetre, for every library, and every derived quantity follows:
gravity is 981 cm/s^2; a moment of inertia in kg.cm^2 is 10^4 times its value in kg.m^2; a density
is in kg/cm^3 (water: 10^-3); a force is in kg.cm/s^2 (1 N = 100). Convert once, at the boundary
with tools and file formats that use metres (`pointFromFrame`), never inside a simulation.

### Errors

`cysokl::Result<T>` with `MathError` codes, range 0x8100-0x81FF (`core/Errors.h`):
`SingularMatrix` 0x8100, `NonFiniteInput` 0x8101, `DegenerateInput` 0x8102, `NotNormalized`
0x8103, `OutOfDomain` 0x8104. `isMathError(code)` and `toString(MathError)` are provided. Core's
own codes must stay out of that range (and out of CySokl's).

Preconditions (unit vectors, non-empty boxes, affine matrices) are checked by `CY_ASSERT_MSG`:
they reach the handler Core installs with `cysokl::setAssertHandler` in debug builds and cost
nothing in release builds.

### Random

`random/Distributions.h` on `cysokl::Pcg32` / `Xoshiro256`: one generator per thread or per
system, seeded by Core. Same seed, same values everywhere. Use these, not `<random>`, for
anything that must replay.

### Extras

`extra/Color.h` (`Color` linear f32, `Color8` sRGB bytes, exact conversions), `extra/Half.h`
(`Half`, `HalfVec2/3/4`), `extra/Curves.h` (easing, Bezier, Hermite, Catmull-Rom).

## 5. Thread-safety summary

| API | Guarantee |
|---|---|
| All inline functions | pure: no shared state |
| Batch kernels | thread-safe, re-entrant |
| `selectKernels` | thread-safe; may be called while kernels run |
| `KernelArithmetic::Exact` and `Fused` | may be mixed freely between calls and between threads |
| Random distributions | not thread-safe per generator (the generator is the state) |

## 6. ABI and stability guarantees (0.x)

- Semantic versioning; while the major version is 0, a minor release may break source or binary
  compatibility. The package uses `SameMajorVersion`; the shared library's SOVERSION is
  `MAJOR.MINOR`.
- `linkedVersion() == kCySkalyrVersion` checks headers against the linked library;
  `builtAgainstCySoklVersion()` tells which CySokl the library was built with.
- Frozen within 0.12: the conventions of section 2, the layouts and sizes of the public types,
  the `MathError` values, the stable type names, and **the bits of every result** (a change of
  result is a breaking change and bumps the minor version).

## 7. Limits

- ARM64: every test and example passes on one Android device (Meta Quest 3, NDK r27), with the
  same digests as on x86-64. Windows ARM64 is only checked for syntax. Re-run
  `python scripts/build_android.py --run-tests` on the devices Core targets.
- On that ARM64 device the batch kernels bring little over a plain loop (x1.0 to x1.4, x2.9 for
  box culling): Clang already vectorises the loop. The large gains are on x86-64 (x3 to x10).
- macOS has never been built. Linux Clang (18.1) runs the tests with GCC's standard library
  (libstdc++), in Release and under ASan + UBSan; libc++ has only been run on Android.
- No SVE kernels (an SVE machine runs the NEON kernels) and no 32-bit targets.
- The kernels cover the operations listed above only: there is no batch quaternion, skinning
  or matrix-inverse kernel yet.
- No kernel for animation yet: skinning (linear or dual-quaternion), TRS to `Mat3x4` on a pose,
  quaternion arrays. They depend on the layout of a pose, which belongs to the animation library:
  to be designed with it, not before it. No procedural noise either: a library that needs noise
  on both CPU and GPU keeps its own until a second one asks for the same.
- `log2`, `log10`, `log1p` and `tanh` in f64 keep a double-double evaluation (25 to 55 ns): use
  the f32 overloads (10 to 15 ns) where f32 is enough, or `cyskalyr::fast::` where the result need
  not be reproduced.
- The types use the exact functions (`Quat::fromAxisAngle`, `rotationVector`, `Rotator`...).
  Only `normalize`, the quaternion product, `rotate`, `Mat4` by `Vec4`, `slerp` and `Mat4`
  `inverse` have a fast variant (`fast::normalize`, `fast::multiply`, `fast::rotate`,
  `fast::slerp`, `fast::inverse`); another hot path that wants one calls
  `cyskalyr::fast::sinCos` and builds the value itself.
- The bounding-volume queries are f32 only (`intersect(RaySlabs, Aabb)` exists in f64, one box at
  a time), take one ray or one box per call (no packet of rays), and report boxes, not triangles.
  A call through the dispatch costs about 16 ns whatever the kernel: batch kernels pay off on
  arrays, not on a handful of elements, which is why these two run inline up to 64 boxes.
- `KernelArithmetic::Fused` is reproducible among CPUs that have a fused multiply-add, not with
  the others, and never equal to `Exact`. Its gain is small (0 to 20 % measured on one x86-64
  machine). Do not use it for anything that leaves the frame.
- The swept tests translate, they do not rotate, and there is no moving box against a triangle
  nor any oriented box. A capsule against a box is the slow one (about sixty to eighty
  elementary tests when the path comes near). With a zero radius the contact normal is not
  meaningful: cast a ray instead.
- Kernel speed depends on where the arrays are in memory (results never do): see "Speed depends
  on where the arrays are" in [SimdAndDeterminism.md](SimdAndDeterminism.md). Align large
  structure-of-arrays buffers to 64 bytes.
- `Color` conversions cost a `pow` each: for whole images, build a 256-entry table first.
- f64 elementary functions favour accuracy and determinism over speed
  (see the measurements in [Validation.md](Validation.md)).

## 8. Proposed follow-ups

In rough order of value for Core: batch skinning (`Mat3x4` palettes), batch quaternion
operations (`slerp`, `rotate`), a faster capsule-against-box sweep (only the pieces that face the
motion), sweeps against oriented boxes, a 256-entry sRGB table helper, damping helpers
(`smoothDamp`, critically damped spring), sphere and cone light culling against clusters, a
faster NEON path for interleaved `Vec3` arrays, SVE kernels, an ARM64 and a macOS runner in CI.
