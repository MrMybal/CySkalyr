---
id: quickstart
title: Build and integrate
description: Build CySkalyr and link a CMake consumer.
section: CySkalyr
order: 10
revision: 2
parent: overview
---

## Requirements {#requirements}

Use a C++20 compiler and CMake 3.24+. The helper scripts require Python 3.10+ and use Ninja
when available. Install CySokl 0.4.0+ or place its checkout next to CySkalyr. Windows scripts
load the Visual Studio 2022 developer environment automatically when needed.

## Build from source {#build}

```sh
git clone https://github.com/MrMybal/CySokl.git
git clone https://github.com/MrMybal/CySkalyr.git
cd CySkalyr
python scripts/build.py --install-prefix build/install
```

The script finds a compatible sibling CySokl installation, or builds a matching dependency
inside CySkalyr's own `build/deps/`. It builds Release, runs the tests and installs the library.
For an existing CySokl package, add `--cysokl-prefix` followed by its prefix directory.

For shared libraries use `--shared --install-prefix build/install-shared`. Both libraries
must be shared in that configuration. For Android ARM64, use `python scripts/build_android.py`
with an NDK installation; `--run-tests` needs a connected device. It is not a desktop test run.

For application and batch timing, enable the optional [CyInsightLib tracing integration](doc:tracing).

## Link your application {#cmake}

Add both installed prefixes to your application's `CMAKE_PREFIX_PATH`:

```cmake
find_package(CySkalyr 0.11 CONFIG REQUIRED)
target_link_libraries(app PRIVATE CySkalyr::CySkalyr)
```

The target propagates C++20, includes, CySokl and the floating-point contraction option.
Deploy shared libraries alongside your application as required by the target platform. Keep
one copy of each library in the process. Do not mix static and shared variants.

## First calculation {#first-calculation}

```cpp
#include <cyskalyr/CySkalyr.h>

int main() {
    using namespace cyskalyr;
    static_assert(cross(Vec3::forward(), Vec3::right()) == Vec3::up());
    const Quat yaw = toQuat(Rotator::fromDegrees(0.0f, 90.0f, 0.0f));
    const Vec3 direction = rotate(yaw, Vec3::forward());
    return nearlyEqual(direction, Vec3::right(), 1.0e-6f, 0.0f) ? 0 : 1;
}
```

This returns zero when a positive yaw turns forward toward the right. Continue with
[conventions](doc:conventions) and [transform composition](doc:transforms#composition).
