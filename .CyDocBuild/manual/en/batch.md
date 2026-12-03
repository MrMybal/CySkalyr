---
id: batch
title: Batch operations
description: Transform arrays, convert world positions and consume visibility masks.
section: CySkalyr
order: 60
revision: 2
parent: overview
---

## Prepare the data {#layout}

Include `cyskalyr/batch/Kernels.h`. Structure-of-arrays views such as `ConstVec3Soa` describe
separate X, Y and Z arrays; mutable `Vec3Soa` describes the output. Views borrow buffers: the
caller owns their storage, capacity and lifetime. Follow each overload's aliasing contract.
The header also supplies contiguous-array overloads for several operations.

For camera-relative positions, a contiguous array needs only:

```cpp
worldToCameraRelative(worldPositions, origin, relativePositions, count);
```

Here the input is `const DVec3*`, output is `Vec3*`, origin is `DVec3`, and each buffer has
at least `count` elements. The subtraction stays in f64 and rounds once to f32.

## Visibility {#visibility}

`cullAabbs` consumes `ConstAabbSoa`; sphere and sphere/cone culling also accept
`ConstFloat4Records`. `recordsOf(spheres)` or `recordsOf(cones)` adapts contiguous public types
without copying. A custom record view supplies a byte stride and four float components.

Allocate `(count + 63) / 64` words for the `u64` visibility mask. Bit `i % 64` in word `i / 64`
represents element `i`; the return value is the number of visible elements. Use
`visibilityToBytes` or `visibleIndices` to convert a mask for downstream consumers. Allocate
the destination for the documented maximum count before calling; kernels do not allocate.

## Choose the operation {#operations}

The batch API covers point/direction transforms, matrix multiplication, world-relative
conversion, bounds of points and point ranges, frustum culling, and one ray or one box against
many boxes. It does not provide batch skinning or batch quaternion operations.

Selection and kernels are thread-safe; each call must still have valid, non-racing buffers.
Use [Exact arithmetic](doc:determinism#exact) for persistent or replayed results. Performance
depends on array size and memory placement; align large SoA buffers to 64 bytes when practical.
For a few elements, a simple inline operation can avoid dispatch overhead.

## Elementary functions over arrays {#array-math}

Include `cyskalyr/batch/ArrayMath.h` to apply `sin`, `cos`, `sinCos`, `exp`, `exp2`, `log` or
`log2` to an array of `f32`:

```cpp
cyskalyr::sinCos(angles, sines, cosines, count);  // exact
cyskalyr::fast::exp(levels, gains, count);        // fast
```

The exact overloads give each element the same bits as the scalar function, on every machine,
so a loop over `cyskalyr::sin(x)` can become one call without changing results. The
`cyskalyr::fast` overloads are faster and accurate to a few ulps, but their bits may differ
between machines: use them only for results that are not reproduced elsewhere. Elements such as
NaN, infinities or very large angles get the scalar function's result. An output may be the
input array; `sines` and `cosines` must be different arrays.
