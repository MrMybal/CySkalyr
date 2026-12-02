---
id: transforms
title: Vectors and transforms
description: Choose precision and compose local, rigid and world poses.
section: CySkalyr
order: 30
revision: 1
parent: overview
---

## Choose a type {#types}

| Type | Use |
| --- | --- |
| `Vec2/3/4`, `DVec2/3/4` | f32 / f64 vectors |
| `Quat`, `DQuat` | Unit rotations |
| `Transform`, `DTransform` | Translation, rotation, scale |
| `RigidTransform`, `DRigidTransform` | Translation and rotation, no scale |
| `WorldRigidTransform` | f64 translation, f32 rotation (48 bytes) |
| `Mat3`, `Mat4`, `Mat3x4` | Linear, homogeneous and affine matrices |

Use `normalizeOr(v, fallback)` on potentially degenerate data. `normalize(v)` asserts when the
vector cannot be normalized. `Quat::fromAxisAngle` requires a unit axis. Prefer `tryInverse`
when a matrix may be singular, and inspect its `cysokl::Result` before using the value.

## Compose a hierarchy {#composition}

```cpp
const Quat yaw = toQuat(Rotator::fromDegrees(0.0f, 90.0f, 0.0f));
const Transform parent{Vec3{1000.0f, 0.0f, 0.0f}, yaw, Vec3::one()};
const Transform local{Vec3{200.0f, 0.0f, 50.0f}, Quat::identity(), Vec3::one()};
const Transform world = parent * local;
const Vec3 point = transformPoint(world, Vec3{100.0f, 0.0f, 0.0f});
```

Scale applies first, then rotation, then translation. A nonuniform parent scale with a rotated
child can create shear: use matrix composition (`Mat3x4`) when the exact affine result matters.
`inverse(Transform)` represents the inverse only with uniform scale; `inverseTransformPoint`
performs the inverse operation directly, provided the scale is invertible.

## Rigid bodies and frames {#rigid}

Prefer `relativeTo(child, parent)` to `inverse(parent) * child`: it subtracts translations
before rotating. Products do not renormalize quaternions. Call `normalized()` where your
integrator needs it, or `normalizedOr(pose, fallback)` for untrusted pose data.

Use `WorldRigidTransform` for a small body far from the origin. A large frame needs f64 rotation:
prepare `const DRigidTransform frame = body.widened();`, then compose `frame * local` or call
`relativeToFrame(world, frame)` to preserve f64 translations. `relativeTo` instead returns an
f32 local pose. There is no inverse world rigid pose; use relative or inverse-point operations.

For many points, prepare `pose.toMat3x4()` once. Its scalar point transform and batch transform
agree bit for bit; the quaternion and matrix paths may round differently.
