---
id: random-extras
title: Randomness, colors and curves
description: Generate repeatable samples and use compact numeric helpers.
section: CySkalyr
order: 80
revision: 1
parent: overview
---

## Reproducible samples {#random}

Pass a CySokl generator (`Pcg32` or `Xoshiro256`) to `random/Distributions.h`. Each generator
owns its state: give each thread or system its own instance, with an explicit seed. Reproducible
results also require the same call order; a seed alone does not make concurrent sharing safe.

```cpp
cysokl::Pcg32 rng(42);
const Vec3 direction = inCone(rng, Vec3::up(), radians(25.0f));
```

The distribution API covers uniform, normal and exponential samples, directions, rotations,
points in shapes, shuffle and weighted choice. `random/Sequences.h` supplies stateless counter
hashes and Halton sequences. Standard `<random>` distributions are outside CySkalyr's bit contract.

## Colors and storage {#colors}

`Color` stores linear f32 components; `Color8` stores sRGB bytes. Use the supplied conversions
when crossing that boundary rather than treating linear and sRGB values as interchangeable.
For whole images, consider a precomputed conversion table instead of evaluating a power for
each component. `Half`, `HalfVec2/3/4` pack half-precision values; this reduces storage, not
calculation error. Keep f32 or f64 for calculations needing that precision.

## Curves and packing {#curves}

`extra/Curves.h` provides easing, Bezier, Hermite and Catmull-Rom functions. `extra/Packing.h`
provides compact encodings for engine data. Respect the input range and normalization contract
of the chosen function; retain original values when a quantized round trip is insufficient.
The library supplies mathematical helpers, not an animation state machine or curve asset system.
