---
id: conventions
title: Coordinate conventions
description: Axes, units, products, rotations and reversed depth.
section: CySkalyr
order: 20
revision: 1
parent: overview
---

## Frame and units {#frame}

| Property | Convention |
| --- | --- |
| Handedness | Left-handed |
| Axes | +X forward, +Y right, +Z up |
| Length | One unit = one centimetre |
| Angles | Radians; `Rotator` stores degrees |
| Triangle front | Clockwise vertex order |
| World position | f64 (`DVec3`) |

Use `cross(b - a, c - a)` for the scaled triangle normal. Convert metres at import/export
boundaries. Derived physical quantities follow centimetres too: gravity is about 981 cm/s².

## Matrices and rotations {#products}

Vectors are columns: `M * v`. The right operand applies first in matrix, quaternion and
transform products. Store matrices by columns; `at(row, column)` takes the row first. `Mat4`
translation occupies floats 12, 13 and 14. `Mat3x4` stores three rows of four floats (48 bytes).

Quaternions store `(x, y, z, w)` and default to identity. A positive rotation around +Z turns
+X toward +Y. `Rotator::fromDegrees(pitch, yaw, roll)` uses Unreal-compatible signs: positive
yaw turns right, pitch raises the nose. Rotation order is roll, pitch, yaw.

## Camera and depth {#camera}

The camera looks along +X in its own frame. `viewMatrix` forms the rigid inverse; projection
performs the axis permutation. Reversed depth maps near to 1 and infinity to 0. Clear depth to
0 and use a GREATER comparison. Supply `ClipSpaceY::Up` or `ClipSpaceY::Down` explicitly.
Pixels start at the top left with Y downward; pixel centres are `(i + 0.5, j + 0.5)`.

## Import another coordinate system {#conversion}

```cpp
const Vec3 inCyngine = pointFromFrame(kGltfFrame, Vec3{-1.0f, 2.0f, 3.0f});
// inCyngine == Vec3{300.0f, 100.0f, 200.0f}
const Vec3 exported = pointToFrame(kGltfFrame, inCyngine);
```

Use dedicated direction, rotation, scale, transform and matrix conversions rather than
swapping components yourself. Presets cover Cyngine, Unreal, Unity, glTF, Blender and OpenXR.
Reverse triangle winding when handedness changes. [Large worlds](doc:large-worlds) explains
where to retain f64 precision.
