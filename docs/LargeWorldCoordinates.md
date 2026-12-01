# Large world coordinates

How CySkalyr keeps positions precise in worlds much larger than a 32-bit float can describe.
API: [`lwc/WorldCoords.h`](../include/cyskalyr/lwc/WorldCoords.h); batch version:
`worldToCameraRelative` in [`batch/Kernels.h`](../include/cyskalyr/batch/Kernels.h).

## 1. The problem, in numbers

One unit is one centimetre. A float has 24 bits of mantissa, a double 53:

| Distance from the origin | f32 resolution | f64 resolution |
|---|---|---|
| 10 m | 0.0006 mm | 1.1e-12 mm |
| 1 km | 0.08 mm | 1.5e-10 mm |
| 10 km | 0.6 mm | 1.2e-9 mm |
| 168 km (2^24 cm) | 2 cm, and worse beyond | 3.7e-8 mm |
| 10 000 km | 64 cm | 1.2e-6 mm |
| 3 astronomical units (4.5e13 cm) | 42 km | 0.08 mm |

`worldResolution(distance)` and `relativeResolution(distance)` return these spacings;
`maxWorldDistance(resolution)` and `maxRelativeDistance(resolution)` return the largest distance
that keeps a given resolution.

## 2. The rule

* **The simulation stores world positions in f64**: `DVec3`, `DTransform` (rotation and scale
  included: one scalar type per transform), `DAabb`, `DSphere`, `DRay`.
* **What is rendered is relative to an origin near the camera, in f32.** The subtraction
  `world - origin` is done in f64, where it is exact or nearly so; only the small difference is
  rounded to f32, once.

```cpp
const DVec3 origin = cameraWorldPosition;
const Mat3x4 model = cameraRelativeMatrix(entityWorldTransform, origin); // T*R*S in f64, then relative
const Mat4 view = viewMatrix(Vec3::zero(), Quat(cameraWorldRotation));   // no translation left
const Aabb bounds = toCameraRelativeBounds(entityWorldBounds, origin);   // rounded outward
```

Measured by `cyskalyr_lwc_regression` 10 million km from the world origin: the camera-relative
vector is within 0.5 ulp of the exact one, where the same subtraction in f32 is off by up to
984 m.

## 3. Conversions

| Function | Result |
|---|---|
| `toCameraRelative(DVec3, origin)` | `Vec3(world - origin)`, one rounding |
| `toWorld(Vec3, origin)` | `origin + DVec3(relative)` |
| `toCameraRelative(DMat3x4 / DMat4, origin)` | linear part rounded to f32, translation subtracted in f64 first |
| `toCameraRelative(DTransform, origin)` | f32 transform, rotation renormalised |
| `cameraRelativeMatrix(DTransform, origin)` | the model matrix: built in f64, then made relative |
| `toCameraRelative(DRay, origin)` | f32 ray, direction renormalised |
| `toCameraRelativeBounds(DAabb / DSphere, origin)` | **conservative**: the f32 volume contains the f64 one |

Conservative bounds matter for culling: the lower corner is rounded down and the upper corner
up, and a sphere's radius is grown by the rounding error of its centre, so a test on the f32
volume never rejects something visible.

## 4. Choosing the origin

Two schemes are supported.

**The camera position, every frame.** The simplest: nothing persists between frames, the view
matrix has no translation.

**A floating origin snapped to a grid.** Camera-relative data computed once (static geometry,
cached matrices) then stays valid from frame to frame, and is shifted only when the camera
leaves its cell:

```cpp
if (needsRebase(cameraWorldPosition, origin)) {
    const DVec3 newOrigin = snapOrigin(cameraWorldPosition);     // grid of 2^16 cm = 655.36 m
    const Vec3 shift = originShift(origin, newOrigin);           // exact for snapped origins
    for (Vec3& p : cachedRelativePositions) { p = rebase(p, origin, newOrigin); }
    origin = newOrigin;
}
```

With the default cell (`kDefaultOriginCell`, 2^16 cm) and the default threshold (one cell), the
camera stays within one cell, 655 m, of the origin on every axis, where f32 still resolves
0.08 mm. A power-of-two cell makes every grid point exactly representable, so the shift between
two origins is exact and a rebase adds no error other than the rounding of its result. The test
rebases a position 2 000 times in a row and gets it back bit for bit, and follows a camera over
10 million km (20 000 rebases) with the objects next to it exact to the last bit.

## 5. What stays in f32

Directions, rotations of rendered objects, scales, local-space geometry, everything that is
already relative to something close. Only absolute world positions need f64: converting more
than that costs memory and bandwidth for nothing.

## 6. The pose of a rigid body

`WorldRigidTransform` (`lwc/WorldRigidTransform.h`) is that rule applied to a body: its position
is an f64, its rotation an f32, 48 bytes in all.

```cpp
WorldRigidTransform body{DVec3{4.0e12, -1.5e11, 250.0}, rotation};
const DVec3 anchor = transformPoint(body, Vec3{0.0f, 0.0f, 40.0f});   // rotated in f32, placed in f64
const Vec3 local = inverseTransformPoint(body, contactInWorld);      // subtracted in f64, then un-rotated
const RigidTransform inIsland = toCameraRelative(body, islandOrigin); // what a solver in f32 works on
body = toWorld(solved, islandOrigin);
```

A rotation only moves points that lie within the body, and an f32 quaternion is off by about
6e-8 rad: 0.06 micrometre one metre from the centre. Measured over 50 000 bodies up to 10 million
km from the origin, a local point rotated in f32 lands within 5.2e-7 of its distance to the
centre of where the same rotation puts it in f64.

- `relativeTo(child, parent)` gives the f32 pose of one body seen from another. The two
  positions are subtracted in f64, so the result has the same bits wherever the pair is in the
  world (tested 10 million km out).
- `transformed(body, localBox)` gives world bounds in f64 that contain every transformed point of
  the box, on the f32 path and on the f64 one. The box is turned in f32, placed in f64 and grown
  by 2e-6 of its reach (the sum of its largest coordinates on the three axes), ten times what
  the points were measured to need, plus a few spacings of the f64 positions at that place.
- **A pose as a frame.** When poses are expressed in a pose and may be far from its centre (the
  bodies of a moving grid), `frame * local` and `relativeToFrame(world, frame)` keep their
  translations in f64. The frame is `grid.widened()`: the rotation brought back to unit length
  in f64. With the f32 rotation as it is, whose length is 1 only to a rounding or two, lengths are
  scaled by a few 1e-7 each way: measured 10 000 km from the centre of the frame, a position comes
  back 9 m away, against 0.0001 cm through `widened()`.
- A frame on which things stand far from its centre (a platform, a planet) needs an f64 rotation:
  `DRigidTransform`. `body.widened()` and `WorldRigidTransform(dRigid)` go from one to the other;
  the rotation is brought back to unit length on the way.
- An entity that has a scale keeps a `DTransform`; `WorldRigidTransform(rigidPart(transform))` is
  the pose its body starts from.
