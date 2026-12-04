---
id: api
title: Public API map
description: Find public headers, errors, versions and ownership rules.
section: CySkalyr
order: 90
revision: 2
parent: overview
---

## Includes {#headers}

Use `<cyskalyr/CySkalyr.h>` for the umbrella header, or include only the public module you need.
All types and math APIs use namespace `cyskalyr`; scalar aliases and foundation facilities
come from CySokl.

| Module under `cyskalyr/` | Public entry points |
| --- | --- |
| `core/` | `Scalar.h`, `Math.h`, `FastMath.h`, `Angle.h`, `Approx.h`, `Constants.h`, `Errors.h`, `Version.h` |
| `simd/` | `Float4.h`, `Simd.h`, `ScalarRounding.h` |
| `linear/` | `Vec2/3/4.h`, `Vec3A.h`, `Vec3Wide.h`, `Quat.h`, `Rotator.h`, `Mat3.h`, `Mat4.h`, `Mat3x4.h`, `Transform.h`, `RigidTransform.h`, `DualQuat.h`, `Decomposition.h` |
| `conventions/` | `Projection.h`, `Screen.h`, `CoordinateSystems.h` |
| `geom/` | Shape headers, `Intersections.h`, `Sweeps.h`, `NormalCone.h` |
| `lwc/` | `WorldCoords.h`, `Sectors.h`, `WorldRigidTransform.h` |
| `batch/` | `Kernels.h`, `ArrayMath.h`, `Dispatch.h` |
| `random/` | `Distributions.h`, `Sequences.h` |
| `extra/` | `Color.h`, `Half.h`, `Curves.h`, `Packing.h` |

The installed public headers define overloads and preconditions. Internal `detail/` helpers
and `src/kernels/` implementation types are not application extension points.

## Errors and versions {#errors}

Fallible `try` operations return `cysokl::Result<T>`. Math errors occupy 0x8100–0x81FF:
`SingularMatrix`, `NonFiniteInput`, `DegenerateInput`, `NotNormalized`, `OutOfDomain`.
Use `isMathError` and `toString(MathError)` when classifying errors. Debug precondition checks
reach the CySokl assert handler; release builds do not validate every caller input.

`kCySkalyrVersion` describes headers, `linkedVersion()` the linked library,
`builtAgainstCySoklVersion()` its dependency, and `versionString()` its printable version.
Compare versions when diagnosing mixed installations.

## Ownership and threading {#ownership}

Value types own their components. Array views borrow caller-owned storage. Inline calculations
are stateless; batch dispatch and kernels support concurrent calls. Random generators require
separate state or caller synchronization. Align structures containing `Quat` or `Vec4` correctly;
their f32 forms have 16-byte alignment.
