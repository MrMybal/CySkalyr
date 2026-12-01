# CySkalyr

SIMD 3D/4D mathematics library of the **Cyngine** ecosystem, built on [CySokl](../CySokl) and
nothing else.

```text
CySokl -> CySkalyr -> Cyngine Core
```

*[Version française](README.fr.md)*

- **One convention**: left-handed, Z up, +X forward, +Y right; 1 unit = 1 cm; column vectors;
  reversed depth. See [docs/Conventions.md](docs/Conventions.md).
- **Large worlds**: world positions in f64, rendering in f32 relative to the camera.
- **Deterministic**: every result is specified bit for bit, on every compiler, operating system
  and CPU, at compile time and at run time (no fast-math, no FMA contraction, its own `constexpr`
  elementary functions).
- **SIMD in two stages**: 128-bit inline types (SSE2 / NEON), and batch kernels dispatched at run
  time on SSE2, SSE4.2, AVX2, AVX-512 or NEON, all returning the same bits.
- C++20, CMake 3.24+, MIT licence. No exception, no RTTI, no allocation.

## A taste

```cpp
#include <cyskalyr/CySkalyr.h>
using namespace cyskalyr;

// Conventions
static_assert(cross(Vec3::forward(), Vec3::right()) == Vec3::up());       // left-handed, Z up
const Quat turnRight = toQuat(Rotator::fromDegrees(0.0f, 90.0f, 0.0f));   // pitch, yaw, roll
const Transform world = parent * local;                                   // applies `local` first

// A camera far from the origin
const DVec3 origin = snapOrigin(cameraWorldPosition);
const Mat4 view = viewMatrix(toCameraRelative(cameraWorldPosition, origin), cameraRotation);
const Mat4 projection = perspectiveReversedZ(radians(70.0f), aspect, 10.0f, ClipSpaceY::Up);
const Frustum frustum = Frustum::fromViewProjection(projection * view);

// Whole arrays, on the widest instruction set of the machine
worldToCameraRelative(worldPositions, origin, relativePositions, count);
const usize visible = cullAabbs(frustum, boxes, visibleBits, count);

// Reproducible randomness
cysokl::Pcg32 rng(seed);
const Vec3 direction = inCone(rng, Vec3::up(), radians(25.0f));
```

## What is inside

| Module | Content |
|---|---|
| `core/` | scalars, angles, comparisons in ulps, deterministic `sin` `cos` `tan` `asin` `acos` `atan` `atan2` `exp` `exp2` `log` `log2` `log10` `log1p` `pow` `sqrt` `cbrt` `tanh`, exact `ldexp` / `frexp`; `cyskalyr::fast::` for the platform's faster, unspecified versions |
| `simd/` | `Float4`, `Mask4`: SSE2, NEON or scalar, same results |
| `linear/` | `Vec2/3/4`, `IVec2/3/4`, `Quat`, `Mat3`, `Mat4`, `Mat3x4`, `Transform`, `RigidTransform` (no scale), `Rotator` and their f64 twins; matrix decomposition, swing-twist, rotation vectors, integration of an angular velocity, dual quaternions |
| `conventions/` | view matrices, reversed-depth projections, pixels and picking rays, conversions to glTF / Unity / Blender / Unreal frames |
| `geom/` | `Aabb`, `Sphere`, `Plane`, `Ray`, `Segment`, `Triangle`, `Capsule`, `Obb`, `Frustum`, ray casts (also with a ray prepared for many boxes), closest points, swept sphere / capsule / box, cone of normals of a meshlet |
| `lwc/` | world f64 to camera f32, conservative bounds, floating origin, 64-bit sector coordinates, `WorldRigidTransform` (the pose of a rigid body: f64 position, f32 rotation) |
| `batch/` | array kernels (transforms, matrix products, camera-relative positions, frustum culling with or without a cone of normals, bounds of a cloud of points, one ray or one box against many boxes) with run-time dispatch; fused multiply-add on request, per call |
| `random/` | uniform, normal, exponential, directions, rotations, points in shapes, shuffle, weighted choice; stateless counter hash (the same in a shader), Halton |
| `extra/` | `Color` / `Color8` (exact sRGB), `Half` floats, easing functions and splines |

## Build

```bash
python scripts/build.py                          # Release build + tests (CySokl located automatically)
python scripts/build.py --install-prefix build/install
python scripts/validate.py --wsl                 # full matrix: Windows + WSL, sanitizers, install, consumer
python scripts/build_android.py [--run-tests]    # Android ARM64 with the NDK
```

Or with CMake directly:

```bash
cmake -S . -B build/release -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=<CySokl prefix>
cmake --build build/release && ctest --test-dir build/release
```

Use it from another project:

```cmake
find_package(CySkalyr 0.10 CONFIG REQUIRED)
target_link_libraries(app PRIVATE CySkalyr::CySkalyr)
```

Options: `CYSKALYR_BUILD_TESTS`, `CYSKALYR_BUILD_EXAMPLES`, `CYSKALYR_BUILD_MEASUREMENTS`,
`CYSKALYR_BUILD_SHARED`, `CYSKALYR_SANITIZE_ADDRESS`, `CYSKALYR_SANITIZE_THREAD`,
`CYSKALYR_WARNINGS_AS_ERRORS`, `CYSKALYR_SIMD_FORCE_SCALAR`, `CYSKALYR_PROPAGATE_FP_CONTRACT`,
`CYSKALYR_INSTALL`.

## Documentation

| Document | Subject |
|---|---|
| [docs/Conventions.md](docs/Conventions.md) | axes, matrices, rotations, projections, units |
| [docs/SimdAndDeterminism.md](docs/SimdAndDeterminism.md) | why results are reproducible, the SIMD stages, tolerances |
| [docs/LargeWorldCoordinates.md](docs/LargeWorldCoordinates.md) | f64 worlds, camera-relative rendering, floating origin |
| [docs/Architecture.md](docs/Architecture.md) | layout, design rules, platforms |
| [docs/ConsumerHandoff.md](docs/ConsumerHandoff.md) | the contract for Cyngine Core |
| [docs/Validation.md](docs/Validation.md) | what is tested, measured accuracy and speed, what is not verified |
| [docs/ExecutionPlan.md](docs/ExecutionPlan.md) | plan and state of the project (French) |

## Status

Version 0.10.0. Verified on Windows x64 (MSVC, clang-cl) and Linux x64 (GCC, Clang), with
sanitizers, static and shared, and on one Android ARM64 device (NEON), with the same result
digests everywhere. Not verified: macOS (never built), Windows ARM64 beyond a syntax check.
The exact state is in [docs/Validation.md](docs/Validation.md).

MIT licence — Copyright (c) 2026 MrMybal CyberAlien.
