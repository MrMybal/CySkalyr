---
id: tracing
title: Debug with CyInsightLib
description: Capture application and batch timings with one shared runtime.
section: CySkalyr
order: 95
revision: 1
parent: quickstart
---

## Enable tracing {#enable}

Tracing is optional and disabled by default. Normal builds require only CySokl and do not
resolve or download CyInsightLib. To build an instrumented library:

```sh
python scripts/build.py --trace --build-dir build/trace --install-prefix build/install-trace
```

This resolves a shared CyInsightLib 0.1.1 package, or fetches revision
`bc844721f2c1be0d037cc506be4f7d0d921329a4` from its repository. For an offline build, pass
`--cyinsight-prefix <installed-prefix> --no-trace-fetch`, or
`--cyinsight-source <checkout-of-the-pinned-revision>`. `--cysokl-prefix` selects an existing
CySokl package. Add `--shared` when using shared CySokl and CySkalyr.

| CMake option | Default | Effect |
| --- | --- | --- |
| `CYSKALYR_TRACE` | `OFF` | Instrument compiled batch entry points. |
| `CYSKALYR_TRACE_FETCH` | `ON` | Allow the pinned source fallback when tracing is enabled and no common runtime exists. |

The earlier experimental `CYSKALYR_INSIGHT` option remains a deprecated initialization alias.
Use `CYSKALYR_TRACE` for new configurations. The exported `CYSKALYR_TRACE_ENABLED` macro and
`CySkalyr_TRACE_ENABLED` package variable describe how the library was built; changing a
consumer macro cannot instrument an already compiled library.

## Share the application's runtime {#runtime}

Every instrumented library, DLL and plugin must use the same shared
`CyInsightLib::CyInsightLib` runtime. CySkalyr reuses a parent-provided target before looking
for a package or fetching source. A static CyInsightLib runtime is rejected.

For source composition, provide the common runtime before adding CySokl and CySkalyr, then
enable each library's tracing option. For installed packages, put their prefixes and the
common runtime's prefix in `CMAKE_PREFIX_PATH`:

```cmake
find_package(CySkalyr 0.11 CONFIG REQUIRED)
find_package(CyInsightLib 0.1.1 CONFIG REQUIRED)
target_link_libraries(app PRIVATE CySkalyr::CySkalyr CyInsightLib::CyInsightLib)
```

An instrumented installed CySkalyr package discovers the common runtime automatically if
the parent has not supplied it. Deploy that runtime's DLL or shared object alongside the
application and its other shared libraries. A runtime fetched by CySkalyr is also installed
when `CYSKALYR_INSTALL` is enabled. A runtime provided by the parent remains the parent's
responsibility. Keep its MIT notice with the distribution.

## Start a capture in your application {#session}

CySkalyr emits events; your application owns the session, file and collection schedule.
Include `<CyInsightLib/CyInsight.hpp>` in the application and start a session before work:

```cpp
cyi::Session session;
cyi::Config config;
config.file = "application.cytrace";
config.background_thread = false;
std::string error;
const bool tracing = session.Start(config, error);
```

Use `CYI_THREAD_NAME`, `CYI_FRAME_BEGIN` / `CYI_FRAME_END` and `CYI_SCOPE` in the application
to place library calls inside meaningful frames and tasks. With manual collection, call
`session.Pump()` and `session.Read()` outside measured scopes. `Read()` returns live scopes,
values, frames and dropped-event counts and may allocate. An empty `config.file` selects
live collection without a file. `config.background_thread = true` enables background pumping.

Join every producer thread and close every scope before `session.Stop()`, or before unloading
an instrumented module. Size `max_threads` for all producer threads over the session lifetime,
and `events_per_thread` for the event volume between pumps. Inspect the error string and
dropped counters. Math remains usable without an active session or after capture startup fails.

The small runnable example is `examples/CyInsightCapture.cpp`; build it with `--trace`, then run
`cyskalyr_example_CyInsightCapture` from the build directory (add `.exe` on Windows). Its optional
first argument is the output path. The default is `cyskalyr-example.cytrace`.

## Read the measurements {#events}

The 26 compiled batch entry points emit scopes such as
`CySkalyr/transformPoints/Mat3x4.AoS`, `CySkalyr/transformPoints/Mat3x4.SoA` and
`CySkalyr/cullSpheres/Records`. Labels distinguish operation, representation and overload.
`CySkalyr/BatchElements` records the size of each call in elements; for `boundsOfPointRanges`
it is the number of ranges. It is a sampled value, not a cumulative count.

Public inline/constexpr math remains uninstrumented. Scope duration includes dispatch and the
selected kernel. Instrument your own frame/task boundaries to relate those calls to the app.
Disabled instrumentation neither evaluates its arguments nor requires SDK headers in CySkalyr.
Tracing does not alter kernel selection or floating-point results; it adds timing/event overhead.

Open the completed `.cytrace` with a CyInsights version that supports this format through its
CLI/MCP, or read it with `CyInsightLib::Trace`. CLI/MCP import also depends on the viewer's
version; a successful SDK read does not prove that an older viewer accepts the file.

## Exercise an integration {#example}

`examples/insight/` is a complete application with three persistent producers, twelve frames,
live counters, logs, metadata and strict file read-back. Run:

```sh
python scripts/test_insight.py --cysokl-prefix <static-prefix> --cysokl-shared-prefix <shared-prefix>
```

It compares calculation digests across static OFF, static ON and shared ON builds. Its scenarios
also cover manual/background pumping, live-only collection, no session and a failed file start.
Use `--cyinsight-source` for an offline pinned checkout and `--quick` for the capture scenarios
alone. See the [upstream integration contract](https://github.com/MrMybal/CyInsightLib/blob/main/docs/Integration.md)
for SDK ownership and process-lifetime rules.
