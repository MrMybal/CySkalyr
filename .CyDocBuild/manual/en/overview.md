---
id: overview
title: CySkalyr
description: Deterministic mathematics for the Cyngine ecosystem.
section: CySkalyr
order: 0
revision: 2
---

CySkalyr 0.12.1 is a C++20 mathematics library for engine developers. It supplies vectors,
rotations, matrices, geometric queries, large world coordinates and SIMD array operations.
Its required library dependency is CySokl 0.4.0 or later. Normal math builds use no allocation,
exceptions or RTTI. Optional [CyInsightLib tracing](doc:tracing) records compiled batch operations.

## Start here {#start}

1. [Build and integrate the library](doc:quickstart).
2. Learn the fixed [coordinate conventions](doc:conventions).
3. Choose [local and world transform types](doc:transforms).
4. Keep [reproducible computations](doc:determinism) consistent across modules.

The library uses a left-handed frame: +X forward, +Y right, +Z up; one unit is one centimetre.
Matrices multiply column vectors and `parent * local` applies the local transform first.

## Choose a task {#tasks}

| Task | Guide |
| --- | --- |
| Place objects and rigid bodies | [Transforms](doc:transforms) |
| Render far from the origin | [Large worlds](doc:large-worlds) |
| Cull or transform arrays | [Batch operations](doc:batch) |
| Profile application and batch calls | [CyInsightLib tracing](doc:tracing) |
| Cast rays and query shapes | [Geometry](doc:geometry) |
| Generate repeatable content | [Randomness and extras](doc:random-extras) |
| Find the right header | [Public API map](doc:api) |
| Resolve an integration problem | [Troubleshooting](doc:troubleshooting) |

## Version and compatibility {#version}

During the 0.x series, a minor version may change the API, ABI or result bits. Version 0.11.0
changes no result of 0.10.0; it requires CySokl 0.3 and adds elementary functions over arrays and
fast variants of the rotation operations. Version 0.11.1 changes no result either; it requires
CySokl 0.3.1 and, for optional tracing, CyInsightLib 0.1.1. Version 0.12.0 changes no result
of 0.11; it adds `Vec3A`, `Vec3Wide` and `Mat3Wide`, vectors that compute in SIMD registers.
Version 0.12.1 changes no result and no interface; it requires CySokl 0.4.0.
Read the [version history](https://github.com/MrMybal/CySkalyr/blob/main/VERSION.md) before updating.
See [platform limits](doc:troubleshooting#platforms) and [licenses](doc:licenses).
