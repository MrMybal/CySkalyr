# Conventions

Every convention below is fixed by `static_assert` or by a test: see
`tests/RotationAndMatrixRegression.cpp` and `tests/ConventionsRegression.cpp`.

## Frame and units

| | |
|---|---|
| Handedness | left-handed |
| Axes | **+X forward, +Y right, +Z up** (`Vec3::forward()`, `right()`, `up()`) |
| Unit | **1.0 = 1 centimetre** (`kCmPerMeter = 100`, `metersToCm`, `cmToMeters`) |
| World positions | `DVec3` (f64); f32 is for directions and camera-relative positions |

```cpp
static_assert(cross(Vec3::forward(), Vec3::right()) == Vec3::up());
```

The cross product is the usual formula; only its geometric reading is left-handed. This is the
frame of Unreal Engine.

## Front of a triangle

The normal of the triangle `(a, b, c)` is `normalize(cross(b - a, c - a))`, and it points out of
the surface. In this left-handed frame the front is the side from which the vertices are seen in
**clockwise** order (the default of Direct3D; the opposite of glTF and OpenGL, whose frames are
right-handed).

```cpp
// A floor seen from above: forward, then right. Its normal is up.
static_assert(Triangle{Vec3::zero(), Vec3::forward(), Vec3::right()}.scaledNormal() == Vec3::up());
```

Every library that stores, cooks, draws or collides triangles follows this one rule: a mesh
converted from another frame by `conventions/CoordinateSystems.h` must have its vertex order
reversed when the handedness changes, a renderer declares clockwise triangles as front-facing,
and `geom/Plane.h`, `geom/Triangle.h` and the ray tests return normals on that side.

## Angles

- **Every angle taken or returned as `f32` / `f64` is in radians.** `radians()`, `degrees()` and
  the literals `90.0_deg`, `1.5_rad` convert; `sinCosDegrees()` takes degrees and is exact for the
  multiples of 90.
- **`Rotator` is the only type that stores degrees.** It is built through `Rotator::fromDegrees`
  or `Rotator::fromRadians`, so that the unit is visible at the call site.

## One rule for every product: the right operand applies first

| Expression | Meaning |
|---|---|
| `M * v` | the column vector `v` transformed by `M` |
| `A * B` (matrices) | apply `B`, then `A` |
| `a * b` (quaternions) | apply `b`, then `a` (Hamilton product) |
| `parent * local` (transforms) | apply `local`, then `parent` |

`toMat3(a * b) == toMat3(a) * toMat3(b)`, and `Mat4::fromTRS(t, r, s)` is `T * R * S`: scale
first, then rotation, then translation.

This differs from Unreal's row-vector matrices (`v * M`, `Local * Parent`) in the *reading order
only*. The memory layout is the same: see below.

## Matrices

- Column vectors, stored by columns: `m[c]` is column `c`, `m.at(row, col)` one element.
- `Mat4` is 64 bytes aligned on 16; **the translation is in floats 12, 13, 14**, exactly as in
  row-vector, row-major libraries (Unreal, DirectXMath) and in glTF. Uploading a `Mat4` to a GPU
  does not depend on the convention.
- The columns of a rotation matrix are the images of the axes: `m[0]` is where +X (forward) goes.
- `Mat3x4` is the affine form: the top three rows of the `Mat4`, stored as three rows of four
  (48 bytes), the layout of instance buffers, skinning palettes and `VkTransformMatrixKHR`. Its
  results equal those of the `Mat4` it stands for.
- The default value of every matrix is the identity.

## Quaternions and the sense of rotation

- Components `(x, y, z, w)`, `w` last (glTF, Unreal, DirectXMath order). The default is the
  identity `(0, 0, 0, 1)`.
- `Quat::fromAxisAngle(axis, angle)` is the usual `(axis * sin(angle/2), cos(angle/2))`. In the
  left-handed frame this is the **left-hand rule**: a positive angle looks clockwise when the axis
  points toward the viewer.

| Positive rotation about | takes | toward |
|---|---|---|
| +Z (up) | +X (forward) | +Y (right): turning right |
| +Y (right) | +Z (up) | +X (forward) |
| +X (forward) | +Y (right) | +Z (up) |

## Rotator (pitch, yaw, roll in degrees)

Identical to Unreal's `FRotator`:

| Angle | Positive value | In terms of the axis rotations above |
|---|---|---|
| yaw | turns right | `Rz(yaw)` |
| pitch | raises the nose | `Ry(-pitch)` |
| roll | rolls clockwise seen from behind (right side down) | `Rx(-roll)` |

Order: roll, then pitch, then yaw: `R = Rz(yaw) * Ry(-pitch) * Rx(-roll)`. The forward vector is
`(cos(yaw) cos(pitch), sin(yaw) cos(pitch), sin(pitch))`.

`toQuat(Rotator)` is exact for the cardinal angles (a yaw of 180 degrees is the quaternion
`(0, 0, 1, 0)`). `toRotator(q)` returns pitch in [-90, 90] and yaw, roll in (-180, 180]; at the
poles (gimbal lock) it returns roll = 0 and puts the whole turn in yaw.

## Transforms and large world coordinates

- `Transform` (f32, 48 bytes) and `DTransform` (f64, 80 bytes) hold a rotation, a translation and
  a scale: `transformPoint(t, p) = rotate(t.rotation, p * t.scale) + t.translation`.
- **The world transform of an entity is a `DTransform`**: f64 translation *and* rotation. An f32
  quaternion has an angular error of about 6e-8 rad: 40 cm at the end of a planet-sized lever arm.
- `parent * local` equals the matrix product when the parent's scale is uniform. With a
  non-uniform parent scale and a rotated child the true product has shear, which a transform
  cannot hold: use `Mat3x4` there.
- `inverseTransformPoint` is always exact; `inverse(Transform)` is the inverse transform only for
  a uniform scale.

## View space and projection

- **View space is the camera's own frame in Cyngine's axes**: the camera looks along +X, +Y is to
  its right, +Z is up. `viewMatrix(eye, rotation)` is the plain rigid inverse of the camera
  transform; no axis permutation is hidden in it.
- The projection performs the permutation: `clip.x <- view.Y`, `clip.y <- view.Z`,
  `clip.w <- view.X`.
- **Reversed depth in [0, 1]**: the near plane maps to 1, infinity (or the far plane) to 0.
  `perspectiveReversedZ(fovY, aspect, near, clipY)` has no far plane: depth is `near / distance`.
  Use a GREATER depth test and clear the depth buffer to 0.
- **The Y axis of clip space is an explicit argument**: `ClipSpaceY::Up` (Direct3D, Metal, WebGPU,
  Vulkan with a flipped viewport) or `ClipSpaceY::Down` (Vulkan's native clip space).
- **Pixels** (`conventions/Screen.h`): origin at the top-left corner of the window, +x to the
  right, **+y downward**, continuous coordinates (the centre of pixel (i, j) is (i + 0.5,
  j + 0.5)). A point above the view axis has a smaller pixel y whatever `ClipSpaceY` is. A picking
  ray starts on the near plane.

## Other frames (`conventions/CoordinateSystems.h`)

| Frame | Handedness | Right | Up | Forward | Unit |
|---|---|---|---|---|---|
| `kCyngineFrame`, `kUnrealFrame` | left | +Y | +Z | +X | cm |
| `kUnityFrame` | left | +X | +Y | +Z | m |
| `kGltfFrame` | right | -X | +Y | +Z | m |
| `kBlenderFrame` | right | +X | +Z | +Y | m |
| `kOpenXrFrame` | right | +X | +Y | -Z | m |

`pointToFrame`, `directionToFrame`, `scaleToFrame`, `rotationToFrame`, `transformToFrame`,
`matrixToFrame` and their `...FromFrame` inverses.

- The axis permutation and the sign changes are exact. The change of unit is one correctly
  rounded operation per component: a round trip is exact whenever `value * 100` is exactly
  representable, within one ulp otherwise (0.01 has no exact binary form).
- Rotations are converted so that the converted quaternion, used with the same formulas in the
  other frame, moves converted points to converted results. Between frames of opposite handedness
  the rotation axis is flipped: a yaw to the right, `(0, 0, s, c)` in Cyngine, is `(0, -s, 0, c)`
  in glTF (a negative turn about +Y).

## Calling the scalar functions

`cyskalyr::sin`, `sqrt`, `floor`... are overloads on `f32` / `f64`, not templates. After a global
`using namespace cyskalyr;` an unqualified `sin(x)` on a built-in type is ambiguous with
`<cmath>` and does not compile, on purpose: the compiler can never silently pick the C library's
non-deterministic function. Qualify the call, use a using-declaration, or call from a namespace
nested in `cyskalyr`. Functions on CySkalyr's own types (`dot`, `normalize`, `rotate`...) are not
affected.
