---
id: large-worlds
title: Large world coordinates
description: Keep world precision and convert near the camera.
section: CySkalyr
order: 40
revision: 1
parent: transforms
---

## Retain world precision {#precision}

Keep absolute positions in `DVec3`, entity transforms in `DTransform`, and world bounds in
`DAabb` or `DSphere`. Subtract the origin in f64 before rounding the small difference to f32.
Converting absolute coordinates to f32 first loses information that subtraction cannot restore.

```cpp
const DVec3 origin = cameraWorldPosition;
const Mat3x4 model = cameraRelativeMatrix(entityWorldTransform, origin);
const Mat4 view = viewMatrix(Vec3::zero(), Quat(cameraWorldRotation));
const Aabb bounds = toCameraRelativeBounds(entityWorldBounds, origin);
```

`toCameraRelativeBounds` rounds outward. Use it for culling so a volume does not shrink during
conversion. `toWorld` adds the origin back. Keep the same origin for camera, objects and bounds
within one frame; retain the world-space originals independently.

## Floating origin {#origin}

```cpp
if (needsRebase(cameraWorldPosition, origin)) {
    const DVec3 newOrigin = snapOrigin(cameraWorldPosition);
    for (Vec3& p : cachedRelativePositions) p = rebase(p, origin, newOrigin);
    origin = newOrigin;
}
```

The default grid is 65,536 cm (655.36 m). A power-of-two grid keeps its origin shifts exactly
representable. Rebase cached relative values together; do not subtract a new origin from
values that are already relative to the old one. Sector helpers use 64-bit coordinates and
include lower cell faces; the local position in the sector that contains the point is always below
the sector size. Supply the same sector size to every participating system.

## Body or large frame? {#frames}

`WorldRigidTransform` retains a body's f64 position and f32 rotation. Use `body.widened()`
when it becomes a frame with a long lever arm; it normalizes the rotation in f64. Prepare this
frame once outside loops. `frame * local` and `relativeToFrame` retain f64 translations.
See [rigid poses](doc:transforms#rigid) and [batch conversion](doc:batch).
