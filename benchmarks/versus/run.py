#!/usr/bin/env python3
"""CySkalyr versus: fetch the other libraries, build the comparison benchmark, run it, report.

    python benchmarks/versus/run.py                       # clang-cl + MSVC (+ Clang + GCC in WSL); SSE2, AVX2, AVX-512
    python benchmarks/versus/run.py --toolchains clang-cl --isa avx2 --quick
    python benchmarks/versus/run.py --report-only         # rebuild RESULTS.md from the saved results

Everything is written under build/versus/ (ignored by git) except RESULTS.md. The installed
CySkalyr package is used, as an application would: build/install (Windows) or
build/install-linux (Linux), with CySokl's matching prefix next to it.
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CYSOKL = ROOT.parent / "CySokl"
OUT = ROOT / "build" / "versus"
DEFAULT_DEPS = ROOT / "build" / "versus-deps"

sys.path.insert(0, str(ROOT / "scripts"))
import build as cybuild  # noqa: E402  (toolchain environment helpers of CySkalyr)

# Pinned revisions (2026-12-03). Only the headers are used, except libdecimal (Intel LIBBID).
DEPS = {
    "glm": ("https://github.com/g-truc/glm.git", "6f14f4792a0cde5d0cf2c910506724d61cb95834"),
    "JoltPhysics": ("https://github.com/jrouwe/JoltPhysics.git", "a307256c9485d7f4af5a0cd18392a67881e73fbc"),
    "DirectXMath": ("https://github.com/microsoft/DirectXMath.git", "df93130cf34b844ade7edd47998ed57884369176"),
    "rtm": ("https://github.com/nfrechette/rtm.git", "443e89455108935982128128ec01bab43edfef5b"),
    "eigen": ("https://gitlab.com/libeigen/eigen.git", "3147391d946bb4b6c68edd901f2add6ac1f31f8c"),
    "lyah": ("https://github.com/atalantestudio/lyah.git", "f7afa824bd62cbb28e160e43024142be66a30163"),
    "fpm": ("https://github.com/MikeLankamp/fpm.git", "b46537fe9697e1a598ac8a26f8ae43d8b286ac3f"),
    "libdecimal": ("https://github.com/vargalabs/libdecimal.git", "44c0d8b7d957fb8b1446df65a14c6684adc898c1"),
}


def log(message: str) -> None:
    print(f"[versus] {message}", flush=True)


def run(cmd: list[str], env: dict[str, str], cwd: Path | None = None, capture: bool = False) -> str:
    log("$ " + " ".join(cmd))
    if capture:
        out = subprocess.run(cmd, cwd=str(cwd) if cwd else None, env=env, check=False,
                             capture_output=True, text=True)
        if out.stderr:
            sys.stderr.write(out.stderr)
        return out.stdout
    subprocess.run(cmd, cwd=str(cwd) if cwd else None, env=env, check=True)
    return ""


def fetch(deps: Path) -> None:
    deps.mkdir(parents=True, exist_ok=True)
    for name, (url, rev) in DEPS.items():
        target = deps / name
        if target.exists():
            head = subprocess.run(["git", "-C", str(target), "rev-parse", "HEAD"], capture_output=True,
                                  text=True).stdout.strip()
            if head != rev:
                log(f"warning: {name} is at {head[:12]}, pinned revision is {rev[:12]}")
            continue
        log(f"fetching {name} {rev[:12]}")
        target.mkdir()
        for cmd in (["git", "init", "-q"], ["git", "remote", "add", "origin", url],
                    ["git", "fetch", "-q", "--depth", "1", "origin", rev], ["git", "checkout", "-q", "FETCH_HEAD"]):
            subprocess.run(cmd, cwd=str(target), check=True)


def cmake_compiler_args(toolchain: str) -> list[str]:
    if toolchain == "msvc":
        return ["-DCMAKE_C_COMPILER=cl", "-DCMAKE_CXX_COMPILER=cl"]
    if toolchain == "clang-cl":
        return ["-DCMAKE_C_COMPILER=clang-cl", "-DCMAKE_CXX_COMPILER=clang-cl"]
    if toolchain == "gcc":
        return ["-DCMAKE_C_COMPILER=gcc", "-DCMAKE_CXX_COMPILER=g++"]
    if toolchain == "clang":
        return ["-DCMAKE_C_COMPILER=clang", "-DCMAKE_CXX_COMPILER=clang++"]
    raise SystemExit(f"unknown toolchain {toolchain}")


def prefixes() -> list[Path]:
    if os.name == "nt":
        return [ROOT / "build" / "install", CYSOKL / "build" / "install"]
    return [ROOT / "build" / "install-linux", CYSOKL / "build" / "install-linux"]


def build_libdecimal(toolchain: str, deps: Path, env: dict[str, str]) -> Path | None:
    """Intel LIBBID is a C library: built once per toolchain, installed in build/versus/."""
    source = deps / "libdecimal"
    if not source.exists():
        return None
    build_dir = OUT / f"libdecimal-{toolchain}"
    prefix = OUT / f"libdecimal-{toolchain}-prefix"
    if (prefix / "include" / "decimal" / "bid.hpp").exists():
        return prefix
    try:
        run([cybuild.tool("cmake", env), "-S", str(source), "-B", str(build_dir), *cybuild.generator_args(env),
             *cmake_compiler_args(toolchain), "-DCMAKE_BUILD_TYPE=Release", "-DBUILD_TESTING=OFF",
             "-Dlibdecimal_BUILD_TESTS=OFF", "-Dlibdecimal_BUILD_DOCS=OFF", f"-DCMAKE_INSTALL_PREFIX={prefix}"],
            env)
        run([cybuild.tool("cmake", env), "--build", str(build_dir), "--config", "Release", "--parallel"], env)
        run([cybuild.tool("cmake", env), "--install", str(build_dir), "--config", "Release"], env)
    except subprocess.CalledProcessError:
        log(f"warning: libdecimal does not build with {toolchain}; it is left out of this build")
        return None
    return prefix


def build_and_run(toolchain: str, isa: str, deps: Path, env: dict[str, str], quick: bool, only: str | None,
                  with_decimal: bool) -> Path:
    tag = f"{toolchain}-{isa}"
    build_dir = OUT / tag
    decimal = build_libdecimal(toolchain, deps, env) if with_decimal else None
    args = [cybuild.tool("cmake", env), "-S", str(HERE), "-B", str(build_dir), *cybuild.generator_args(env),
            *cmake_compiler_args(toolchain), "-DCMAKE_BUILD_TYPE=Release",
            f"-DCMAKE_PREFIX_PATH={';'.join(p.as_posix() for p in prefixes())}",
            f"-DVS_DEPS_DIR={deps.as_posix()}", f"-DVS_ISA={isa}"]
    if decimal:
        args.append(f"-DVS_LIBDECIMAL_PREFIX={decimal.as_posix()}")
    run(args, env)
    # Keep going when one adaptor fails to compile: the others still give results.
    subprocess.run([cybuild.tool("cmake", env), "--build", str(build_dir), "--config", "Release", "--target", "vs_all", "--",
                    "-k", "0"], env=env, check=False)
    results = OUT / "results" / f"{tag}.jsonl"
    results.parent.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []
    exe = ".exe" if os.name == "nt" else ""
    for program in sorted(build_dir.glob(f"vs_*{exe}")):
        if not program.is_file() or (exe == "" and not os.access(program, os.X_OK)):
            continue
        cmd = [str(program)] + (["--quick"] if quick else []) + (["--only", only] if only else [])
        out = run(cmd, env, capture=True)
        for line in out.splitlines():
            if line.startswith("{"):
                record = json.loads(line)
                record["build"] = tag
                record["program"] = program.stem
                lines.append(json.dumps(record))
    results.write_text("\n".join(lines) + "\n", encoding="utf-8")
    log(f"{len(lines)} results -> {results}")
    return results


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--toolchains", default=None,
                        help="comma list among clang-cl, msvc, clang, gcc (default: all four; on Windows, clang "
                             "and gcc run in WSL)")
    parser.add_argument("--isa", default="sse2,avx2,avx512", help="comma list among sse2, avx2, avx512")
    parser.add_argument("--deps", default=str(DEFAULT_DEPS), help="folder of the library checkouts")
    parser.add_argument("--quick", action="store_true", help="short timings (smoke run)")
    parser.add_argument("--only", default=None, help="only the benchmarks whose name contains this text")
    parser.add_argument("--no-wsl", action="store_true", help="on Windows, do not run the GCC builds in WSL")
    parser.add_argument("--no-decimal", action="store_true", help="leave libdecimal out (it builds Intel LIBBID)")
    parser.add_argument("--report-only", action="store_true", help="only rebuild RESULTS.md")
    parser.add_argument("--no-report", action="store_true", help="do not rebuild RESULTS.md")
    args = parser.parse_args()

    if not args.report_only:
        deps = Path(args.deps).resolve()
        fetch(deps)
        env = cybuild.build_environment()
        if args.toolchains:
            toolchains = args.toolchains.split(",")
        else:
            toolchains = ["clang-cl", "msvc", "clang", "gcc"] if os.name == "nt" else ["clang", "gcc"]
        for toolchain in toolchains:
            if os.name == "nt" and toolchain in ("gcc", "clang"):
                continue
            for isa in args.isa.split(","):
                build_and_run(toolchain, isa, deps, env, args.quick, args.only, not args.no_decimal)
        wsl_toolchains = [t for t in toolchains if t in ("gcc", "clang")]
        if os.name == "nt" and wsl_toolchains and not args.no_wsl:
            inner = ["python3", "benchmarks/versus/run.py", "--toolchains", ",".join(wsl_toolchains), "--isa", args.isa,
                     "--deps", "build/versus-deps", "--no-report"]
            if args.quick:
                inner.append("--quick")
            if args.only:
                inner += ["--only", args.only]
            if args.no_decimal:
                inner.append("--no-decimal")
            subprocess.run(["wsl", "-d", "Ubuntu-24.04", "--cd", str(ROOT), "--", *inner], check=False)
    if args.no_report:
        return 0
    import report  # noqa: E402

    report.write(OUT / "results", HERE / "RESULTS.md")
    return 0


if __name__ == "__main__":
    sys.path.insert(0, str(HERE))
    sys.exit(main())
