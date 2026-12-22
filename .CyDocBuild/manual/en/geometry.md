---
id: geometry
title: Geometry and queries
description: Use shapes, bounds, ray queries and translational sweeps.
section: CySkalyr
order: 70
revision: 1
parent: overview
---

## Shapes and bounds {#shapes}

The `geom/` headers provide `Aabb`, `Sphere`, `Plane`, `Ray`, `Segment`, `Triangle`, `Capsule`,
`Obb` and `Frustum`, with f64 aliases where offered by each header. A default `Aabb` is empty:
its lower corner is positive infinity and upper corner negative infinity. This is the neutral
value for expansion, not a zero-size box. Test `isEmpty()` before asking for centre or extents.

Use `transformed` to bound transformed shapes. World rigid bounds are conservative and include
a small expansion for arithmetic error; do not remove it to reproduce a hand-written tight box.
[Camera-relative bounds](doc:large-worlds#precision) also round outward. For an ordinary transform,
`transformed` is rounded to nearest and may leave a corner a few ulps outside; `transformedBounds`
contains every transformed point, for the boxes of a tree or a culling test.

## Rays and visibility {#rays}

`Intersections.h` supplies ray casts and overlap queries; `RaySlabs` prepares a ray used
against many AABBs. Read the selected overload's hit interval and normal contract. Its parameter
is distance only when the direction is unit length. Check for a hit before using hit data.
`Triangle.h` includes closest-point and barycentric helpers.

Build `Frustum::fromViewProjection(projection * view)` from the same camera and origin used
for rendering. `Screen.h` provides projection to pixels and picking rays; a picking ray starts
on the near plane. Keep clip-space Y explicit. For many bounds use [batch culling](doc:batch#visibility).

## Sweeps and meshlets {#sweeps}

`Sweeps.h` queries translating spheres, capsules and AABBs. These sweeps do not rotate shapes.
They do not supply a moving box against a triangle or an oriented box. With a zero-radius swept
shape, a contact normal may not be meaningful; use a ray for a point cast.

Shapes that touch or overlap before moving hit at time 0 only when the motion pushes them into each
other; `startedInContact` is then set and `depth` is the overlap along `normal`. Moving away from
the obstacle or along its surface is not a hit, so a body resting on the ground can walk and jump.
Without motion a sweep is an overlap test. To move a character: advance to the first hit, add
`normal * depth`, remove from the remaining motion its part along `normal`, and sweep again.

`NormalCone` describes a meshlet's triangle normals and can reject a wholly back-facing cluster
in addition to sphere/frustum culling. It is not a mesh hierarchy or a collision solver. Keep
triangle winding consistent with the [left-handed convention](doc:conventions#frame).
