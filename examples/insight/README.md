# CyInsightLib integration experiment

This standalone application exercises CySkalyr and CyInsightLib 0.1.0 at revision
`fc67532b4e4d4a848820e537b594ccb003ef3895`, following the upstream
[integration guide](https://github.com/MrMybal/CyInsightLib/blob/main/docs/Integration.md).
CyInsightLib is MIT licensed and remains an external dependency.

The application owns the only session, chooses the file and joins its producers before stopping.
CySkalyr only emits scopes at its 26 compiled batch entry points. Public inline/constexpr math
and public headers are unchanged. `CYSKALYR_INSIGHT` defaults to OFF in the library; normal builds
neither fetch nor require CyInsightLib. The experiment's `CYSKALYR_INSIGHT_TRACE` switch controls
both the application and library. A shared runtime is required for instrumented DLLs.

## Run the matrix

From the CySkalyr repository root:

```sh
python scripts/test_insight.py
```

This builds Release with static trace-OFF, static trace-ON and shared trace-ON variants. It
locates/builds matching CySokl dependencies using the existing helper, fetches the pinned
CyInsightLib with the user's normal Git authentication, runs the existing regression suite,
checks captures and compares result digests. No credentials belong in the repository or URLs.
On Windows it loads the Visual Studio environment automatically and checks DLL imports and
Ninja's header dependency records. Logs, captures and results stay under `build/insight/`.

For an existing offline checkout of the exact revision:

```sh
python scripts/test_insight.py --cyinsight-source build/deps/cyinsightlib
```

The checkout above is the location used in this experiment, not a required global location.
`--compiler clang-cl` selects another compiler. `--quick` runs only the integration scenarios.

## Build the standalone example directly

```sh
cmake -S examples/insight -B build/insight/example -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=../CySokl/build/install -DCYSKALYR_INSIGHT_TRACE=ON
cmake --build build/insight/example
ctest --test-dir build/insight/example --output-on-failure
```

Use a developer prompt under Windows and add `-DCMAKE_CXX_COMPILER=cl` or `clang-cl`.
`CMAKE_PREFIX_PATH` must name a real CySokl installation. Use a shared CySokl prefix when
setting `CYSKALYR_BUILD_SHARED=ON`. FetchContent can use
`FETCHCONTENT_SOURCE_DIR_CYINSIGHTLIB` for offline source access.

The example copies required DLLs next to its executable on Windows. The library does not
privately build a second collector. OFF uses the original CyInsightLib disabled macros in the
application and removes the library's instrumentation; its executable has no CyInsightLib import.

## Capture scenarios

```sh
cyskalyr_insight --file capture.cytrace
cyskalyr_insight --background --file background.cytrace
cyskalyr_insight --live-only
cyskalyr_insight --inactive
cyskalyr_insight --expect-start-failure
```

Run inside its build directory, or use its complete executable path. The workload performs
transforms, f64 camera-relative conversion and bounds on 257 points, from three persistent
threads over twelve frames. It validates expected results and prints a deterministic digest.
ON additionally checks live counters, complete frames, zero dropped events, scoped parentage,
thread names, logs, custom payloads, and a strict read-back of the completed file. The no-session
and failed-start cases still execute all work. The intentionally missing capture directory in
the last scenario must remain absent. Read/Pump operations stay outside measured scopes.

## Consume an installed instrumented library

Build/install one shared CyInsightLib package, then configure CySkalyr with
`CYSKALYR_INSIGHT=ON` and both installed prefixes in `CMAKE_PREFIX_PATH`. The exported CySkalyr
package conditionally discovers CyInsightLib for static-link consumers. Deploy its DLL/.so with
the application, use the same compatible runtime everywhere, and let the application manage
the session. OFF installed packages do not discover or require CyInsightLib.

## Current findings

See [the experiment report](../../docs/CyInsightExperiment.md). In particular, the current
CyInsights CLI/MCP `open_trace` validator rejects `.cytrace` even though its importer supports
it. A successful CyInsightLib read-back must not be presented as a successful CLI/MCP import.
The MSVC/Ninja workaround in this CMake root applies the upstream include-prefix helper to the
application as well as the dependency; it is not a new public CyInsightLib API.

## Verify CyInsights through its CLI

On Windows, after generating the capture:

```sh
python scripts/test_insight_viewer.py
```

The script discovers the normal per-user installation (override with `--app-dir`), copies its
two executables to an ignored portable test folder, starts its backend hidden with
`--ai-enable`, and calls `get_state`, `get_capabilities` and `open_trace` through the native CLI.
It performs no UI input and shuts down its own child through `--test-exit-file`. Existing user
settings and bridge profiles are not modified. Evidence stays in `build/insight/viewer-cli-test/`.
The script currently exits with status 1 for the upstream `.cytrace` validator rejection; this
is the known regression reproduced by the test, not a passing viewer integration.
