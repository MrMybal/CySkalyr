"""Builds benchmarks/versus/RESULTS.md from build/versus/results/*.jsonl (see run.py)."""
from __future__ import annotations

import json
import math
import platform
import subprocess
from datetime import date
from pathlib import Path

TOOLCHAINS = ["clang-cl", "clang", "msvc", "gcc"]
ISAS = ["sse2", "avx2", "avx512"]
BUILDS = [f"{t}-{i}" for t in TOOLCHAINS for i in ISAS]
HEADLINE = ["clang-cl-avx2", "clang-cl-avx512", "clang-avx2", "clang-avx512"]

GROUPS = [
    ("Large workloads: SIMD batches and threads", ["mat4.transformPoints", "cull.spheres", "mt.transformPoints",
                                                    "mat4.mul"]),
    ("Elementary functions over arrays", ["array.sin", "array.cos", "array.exp", "array.log"]),
    ("One operation at a time", ["vec3.dot", "vec3.cross", "vec3.normalize", "quat.mul", "quat.rotate",
                                 "quat.slerp", "quat.toMatrix", "mat4.mulVec4", "mat4.inverse"]),
    ("Scalar elementary functions", ["sin", "cos", "atan2", "exp", "log", "sqrt", "pow"]),
]
ALL_OPS = [op for _, ops in GROUPS for op in ops]
LABEL = {
    "mat4.transformPoints": "transform 1024 points (one matrix)",
    "cull.spheres": "frustum culling, 1024 spheres",
    "mt.transformPoints": "transform 1M points, all threads",
    "mat4.mul": "1024 matrix products",
}
# Linux builds run in WSL, whose virtual machine schedules 24 threads unevenly: the threaded
# figures there vary by 5-10x from one run to the next (Windows: within 15 %).
WSL_TOOLCHAINS = ("clang", "gcc")
UNSTABLE_IN_WSL = {"mt.transformPoints"}
OURS_EXACT = "CySkalyr"
OURS_ALL = ["CySkalyr", "CySkalyr loop", "CySkalyr fast"]
COMPETITORS = ["GLM", "GLM simd", "DirectXMath", "Jolt", "Jolt det", "rtm", "Eigen", "lyah", "fpm", "libdecimal"]
DETAIL_LIBS = OURS_ALL + COMPETITORS


def load(results: Path) -> dict[tuple[str, str, str], dict]:
    data: dict[tuple[str, str, str], dict] = {}
    for file in sorted(results.glob("*.jsonl")):
        for line in file.read_text(encoding="utf-8").splitlines():
            if line.strip():
                r = json.loads(line)
                data[(r["build"], r["library"], r["bench"])] = r
    return data


def fmt_ns(v: float | None) -> str:
    if v is None:
        return "–"
    if v >= 100:
        return f"{v:.0f}"
    if v >= 10:
        return f"{v:.1f}"
    if v >= 1:
        return f"{v:.2f}"
    return f"{v:.3f}"


def verdict(ours: float | None, best: float | None) -> str:
    if ours is None or best is None:
        return "–"
    ratio = ours / best
    if ratio <= 0.9:
        return f"🟢 {best / ours:.1f}× faster"
    if ratio < 1.25:
        return "🟡 level"
    return f"🔴 {ratio:.1f}× slower"


def cpu_name() -> str:
    try:
        out = subprocess.run(["powershell", "-NoProfile", "-Command", "(Get-CimInstance Win32_Processor).Name"],
                             capture_output=True, text=True, timeout=20)
        if out.stdout.strip():
            return out.stdout.strip()
    except (OSError, subprocess.SubprocessError):
        pass
    return platform.processor() or "unknown CPU"


class Results:
    def __init__(self, data):
        self.data = data
        self.builds = [b for b in BUILDS if any(k[0] == b for k in data)]

    def ns(self, build: str, lib: str, op: str) -> float | None:
        r = self.data.get((build, lib, op))
        return r["ns"] if r else None

    def reproducible(self, lib: str, op: str) -> bool:
        """Same result bits on every build that ran this library."""
        hashes = [self.data[(b, lib, op)]["hash"] for b in self.builds if (b, lib, op) in self.data]
        return len(hashes) == len(self.builds) and len(set(hashes)) == 1

    def best(self, build: str, op: str, libs: list[str]) -> tuple[float | None, str]:
        found = [(self.ns(build, lib, op), lib) for lib in libs if self.ns(build, lib, op) is not None]
        return min(found) if found else (None, "")


def headline_table(res: Results, build: str) -> list[str]:
    deterministic_others = [lib for lib in COMPETITORS]
    lines = ["| operation | CySkalyr exact | best reproducible other | → exact mode | CySkalyr fast | "
             "fastest other | → fast mode |",
             "|---|---:|---|---|---:|---|---|"]
    for title, ops in GROUPS:
        lines.append(f"| **{title}** | | | | | | |")
        for op in ops:
            exact = res.ns(build, OURS_EXACT, op)
            fast, fast_lib = res.best(build, op, OURS_ALL)
            repro = [lib for lib in deterministic_others if res.reproducible(lib, op)]
            best_repro, best_repro_lib = res.best(build, op, repro)
            best_any, best_any_lib = res.best(build, op, COMPETITORS)
            if exact is None and fast is None:
                continue
            exact_ok = res.reproducible(OURS_EXACT, op)
            exact_text = fmt_ns(exact) + ("" if exact is None or exact_ok else " ⚠️")
            repro_text = f"{fmt_ns(best_repro)} {best_repro_lib}" if best_repro is not None else "none"
            any_text = f"{fmt_ns(best_any)} {best_any_lib}" if best_any is not None else "none"
            exact_verdict = verdict(exact, best_repro) if best_repro is not None else (
                "🟢 the only one" if exact is not None else "–")
            name = LABEL.get(op, f"`{op}`")
            fast_verdict = verdict(fast, best_any)
            if op in UNSTABLE_IN_WSL and build.rsplit("-", 1)[0] in WSL_TOOLCHAINS:
                exact_verdict = fast_verdict = "⚪ unstable in WSL"
            lines.append(f"| {name} | {exact_text} | {repro_text} | {exact_verdict} | {fmt_ns(fast)} | "
                         f"{any_text} | {fast_verdict} |")
    return lines


def detail_table(res: Results, build: str) -> list[str]:
    libs = [lib for lib in DETAIL_LIBS if any((build, lib, op) in res.data for op in ALL_OPS)]
    lines = ["| operation | " + " | ".join(libs) + " |", "|---|" + "---:|" * len(libs)]
    for op in ALL_OPS:
        values = {lib: res.ns(build, lib, op) for lib in libs}
        present = [v for v in values.values() if v is not None]
        if not present:
            continue
        best = min(present)
        cells = []
        for lib in libs:
            text = fmt_ns(values[lib])
            cells.append(f"**{text}**" if values[lib] is not None and values[lib] == best else text)
        lines.append(f"| `{op}` | " + " | ".join(cells) + " |")
    return lines


def accuracy_table(res: Results, build: str) -> list[str]:
    ops = [op for op in ALL_OPS if op.startswith("array.") or op in ("sin", "cos", "atan2", "exp", "log", "sqrt", "pow")]
    libs = [lib for lib in DETAIL_LIBS if any((build, lib, op) in res.data for op in ops)]
    lines = ["| function | " + " | ".join(libs) + " |", "|---|" + "---:|" * len(libs)]
    for op in ops:
        cells = []
        for lib in libs:
            r = res.data.get((build, lib, op))
            cells.append("–" if r is None else (f"{r['ulp']:.3g}" if r["ulp"] < 1e5 else f"{r['ulp']:.0e}"))
        lines.append(f"| `{op}` | " + " | ".join(cells) + " |")
    return lines


def determinism_table(res: Results) -> list[str]:
    libs = [lib for lib in DETAIL_LIBS if any((b, lib, op) in res.data for b in res.builds for op in ALL_OPS)]
    lines = ["| operation | " + " | ".join(libs) + " |", "|---|" + ":---:|" * len(libs)]
    for op in ALL_OPS:
        cells = []
        for lib in libs:
            hashes = [res.data[(b, lib, op)]["hash"] for b in res.builds if (b, lib, op) in res.data]
            if not hashes:
                cells.append("–")
            elif res.reproducible(lib, op):
                cells.append("✅")
            else:
                cells.append(str(len(set(hashes))))
        lines.append(f"| `{op}` | " + " | ".join(cells) + " |")
    return lines


def write(results: Path, target: Path) -> None:
    data = load(results)
    if not data:
        print("[versus] no results to report")
        return
    res = Results(data)
    compilers = {}
    for (b, _lib, _op), r in data.items():
        compilers.setdefault(b, r["compiler"].strip())
    failures = [f"{b} {lib} {op}" for (b, lib, op), r in data.items() if not r["ok"]]

    out = ["# CySkalyr versus other C++ math libraries", ""]
    out.append(f"Generated by `benchmarks/versus/run.py` on {date.today().isoformat()}, {cpu_name()}. "
               "**Nanoseconds per element, lower is better.** Best of five runs; arrays of 1024 elements "
               "(in cache) unless stated. What the figures mean: [FINDINGS.md](FINDINGS.md); method: "
               "[README.md](README.md).")
    out.append("")
    out.append("Two ways to use CySkalyr are compared separately:")
    out.append("")
    out.append("- **exact mode** (the default): the same result bits on every compiler and instruction set. "
               "It is compared with the libraries whose results were *also* identical on all "
               f"{len(res.builds)} builds of this run (often only Jolt in deterministic mode).")
    out.append("- **fast mode** (`cyskalyr::fast`, `KernelArithmetic::Fused`, or the exact code when there is "
               "no fast variant): compared with the fastest library, whatever its results.")
    out.append("")
    out.append("🟢 CySkalyr faster · 🟡 within 25 % · 🔴 CySkalyr slower · ⚠️ CySkalyr not reproducible "
               "on this operation · ⚪ not measurable reliably (threads in WSL vary 5-10× between runs). "
               "Single-thread figures vary by about 15 % between runs: treat 🟡 as a tie.")
    out.append("")
    if failures:
        out.append("**Results that do not match the reference:** " + ", ".join(sorted(failures)))
    else:
        out.append("Every result of every library matches the double-precision reference.")
    out.append("")

    for build in HEADLINE:
        if build not in res.builds:
            continue
        out.append(f"## {build} ({compilers[build]})")
        out.append("")
        out += headline_table(res, build)
        out.append("")

    out.append("## Accuracy of the elementary functions")
    out.append("")
    ref = next((b for b in HEADLINE if b in res.builds), res.builds[0])
    out.append(f"Maximum error in ulp of float (0.5 = correctly rounded), build `{ref}`.")
    out.append("")
    out += accuracy_table(res, ref)
    out.append("")

    out.append("## Same bits on every build?")
    out.append("")
    out.append(f"✅ = identical result bits on all {len(res.builds)} builds ({', '.join(res.builds)}); "
               "a number = how many different results.")
    out.append("")
    out += determinism_table(res)
    out.append("")

    out.append("## Every library, every build")
    out.append("")
    for build in res.builds:
        out.append(f"<details><summary>{build} ({compilers[build]})</summary>")
        out.append("")
        out += detail_table(res, build)
        out.append("")
        out.append("</details>")
        out.append("")
    target.write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
    print(f"[versus] report -> {target}")


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    write(here.parents[1] / "build" / "versus" / "results", here / "RESULTS.md")
