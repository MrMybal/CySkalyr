# Consumer handoff — Cyngine Core

Contract offered by **CySkalyr 0.2.0** to the layer built on top of it. Everything listed here is
implemented, tested (see [Validation.md](Validation.md)) and installed by
`cmake --install <build> --prefix <prefix>`.

## 1. Getting CySkalyr

### Installed package (recommended)

```cmake
find_package(CySkalyr 0.2 CONFIG REQUIRED)     # finds CySokl 0.2 itself (find_dependency)
target_link_libraries(CyngineCore PUBLIC CySkalyr::CySkalyr)
```

```bash
python scripts/build.py --install-prefix build/install            # static, Release
python scripts/build.py --shared --install-prefix build/install-shared
cmake -S CyngineCore -B CyngineCore/build \
      -DCMAKE_PREFIX_PATH="<abs>/CySkalyr/build/install;<abs>/CySokl/build/install"
```

`python scripts/validate.py` leaves the same prefixes behind: `build/install`,
`build/install-shared` (Windows), `build/install-linux`, `build/install-linux-shared` (Linux),
and `scripts/build_android.py` writes `build/install-android-arm64-v8a[-shared]`.

Installed tree:

```text
<prefix>/include/cyskalyr/...                      public headers
<prefix>/lib/cyskalyr.lib | libcyskalyr.a          (cyskalyrd.lib / libcyskalyrd.a in Debug)
<prefix>/bin/cyskalyr.dll | lib/libcyskalyr.so.0.2  shared build only
<prefix>/lib/cmake/CySkalyr/CySkalyrConfig.cmake   + CySkalyrConfigVersion.cmake, CySkalyrTargets*.cmake
<prefix>/share/doc/CySkalyr/LICENSE, README.md
```

`CySkalyr::CySkalyr` propagates: the include directory, `cxx_std_20`, `CySokl::CySokl`, the
definition `CYSKALYR_SHARED` when built shared, and **one compile option**:
`-ffp-contract=off` for GCC / Clang (`/clang:-ffp-contract=off` for clang-cl). See section 3.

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

## 4. What Core builds on

### Linear algebra

`Vec2/3/4`, `IVec2/3/4`, `Quat`, `Mat3`, `Mat4`, `Mat3x4` (affine, 48 bytes, the layout of GPU
instance data), `Transform`, `Rotator`, and their `D` twins. All trivially copyable, sizes and
alignments pinned by `static_assert` (`Vec3` 12 bytes; `Vec4`, `Quat` 16 bytes aligned to 16;
`Mat4` 64; `Transform` 48). Every type has `hash()` for `cysokl::hashOf` / `HashMap` keys and a
stable name (`cysokl::typeName<Vec3>() == "CySkalyr.Vec3"`).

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
`snapOrigin` / `needsRebase` / `rebase` for a floating origin.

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
if (hit) { position += displacement * hit.time; slideAlong(hit.normal); }
```

Moving sphere or capsule against plane, sphere, capsule, box and triangle; moving box against
box. Translation only. `time` is the fraction of the displacement at the first contact (0 when
already overlapping), `point` is on the obstacle, `normal` points from the obstacle to the moving
shape. Closed form, no iteration and no tolerance to tune; results are the same bits everywhere.
Also new: `closestPoints(segment, triangle | box)`, `overlaps(capsule, triangle | box)`,
`overlaps(sphere, triangle)`, `intersect(ray, capsule)`.

These are narrow-phase tests: a path that stays away from the obstacle is rejected by one
bounding-box test, but a contact costs up to a microsecond and a half for a capsule against a box
(figures in [Validation.md](Validation.md)). Core's broad phase must select the candidates.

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
- Frozen within 0.2: the conventions of section 2, the layouts and sizes of the public types,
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
