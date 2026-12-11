#!/usr/bin/env python3
"""Phase 6: wall time, peak memory and determinism of Java and abaqs-py.

Each program is run N times (default 10) on the same inputs with the same
arguments, writing the result table (-o), the filtered annotation (-og) and
the intermediate tables (-vo).

  Wall time     run 1 is reported on its own (file cache state not
                controlled); the median of runs 2 to 6 is the warm figure.
  Peak memory   maximum resident set size of the process, from the kernel's
                resource usage record (the figure `/usr/bin/time -v` prints),
                median of runs 2 to 6. Read with os.wait4, so the script
                needs Linux or macOS.
  Determinism   SHA-256 of every output file of every run; the number of
                distinct digests per file is reported (1 = identical bytes).

The outputs of run 1 are kept; later runs are deleted after hashing.

Usage:
    python3 tests/parity/phase6_metrics.py --genome Neucr2 --jar JAR \\
        --gff3 FILE --scaffolds FILE --domains FILE --busco-summary FILE \\
        --out-dir DIR
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shlex
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

JGI_MAPPER = "attributes:proteinId:.*->{0}"
OUTPUT_FILES = ("result.tsv", "filtered.gff3", "vo/bins.tsv", "vo/computations.tsv")


def measure(command, stdout_path: Path, stderr_path: Path, env=None):
    """Run a command; return (exit status, wall seconds, max RSS in MiB)."""
    with open(stdout_path, "wb") as out, open(stderr_path, "wb") as err:
        start = time.perf_counter()
        process = subprocess.Popen(command, stdout=out, stderr=err, env=env)
        _pid, status, usage = os.wait4(process.pid, 0)
        wall = time.perf_counter() - start
        process.returncode = os.waitstatus_to_exitcode(status)
    # ru_maxrss is in kibibytes on Linux and in bytes on macOS.
    divisor = 1024.0 * 1024.0 if sys.platform == "darwin" else 1024.0
    return process.returncode, wall, usage.ru_maxrss / divisor


def sha256(path: Path) -> str:
    if not path.exists():
        return "missing"
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def run_tool(name: str, base_command, common_args, out_dir: Path, runs: int, timed: int, env=None) -> dict:
    walls, memory, digests = [], [], {file: [] for file in OUTPUT_FILES}
    for index in range(1, runs + 1):
        folder = out_dir / f"{name}_run{index}"
        if folder.exists():
            shutil.rmtree(folder)
        (folder / "vo").mkdir(parents=True)
        command = list(base_command) + list(common_args) + [
            "-o", str(folder / "result.tsv"), "-og", str(folder / "filtered.gff3"), "-vo", str(folder / "vo")]
        status, wall, rss = measure(command, folder / "stdout.txt", folder / "stderr.txt", env)
        if status != 0:
            raise RuntimeError(f"{name} run {index} failed with exit status {status}; see {folder}/stderr.txt "
                               f"and {folder}/stdout.txt")
        walls.append(wall)
        memory.append(rss)
        for file in OUTPUT_FILES:
            digests[file].append(sha256(folder / file))
        print(f"    {name} run {index}: {wall:.2f} s, {rss:.0f} MiB", file=sys.stderr)
        if index > 1:
            shutil.rmtree(folder)
    timed_slice = slice(1, 1 + timed)
    return {
        "runs": runs,
        "first_run_seconds": walls[0],
        "timed_runs_seconds": walls[timed_slice],
        "median_seconds": statistics.median(walls[timed_slice]),
        "min_seconds": min(walls[timed_slice]),
        "max_seconds": max(walls[timed_slice]),
        "timed_runs_mib": memory[timed_slice],
        "median_mib": statistics.median(memory[timed_slice]),
        "distinct_digests": {file: len(set(values)) for file, values in digests.items()},
        "digest_run1": {file: values[0] for file, values in digests.items()},
    }


def _first_line(command, env=None) -> str:
    try:
        done = subprocess.run(command, capture_output=True, text=True, timeout=60, env=env)
    except (OSError, subprocess.SubprocessError):
        return "not available"
    lines = [line for line in (done.stdout + done.stderr).strip().splitlines()
             if not line.startswith("Picked up")]
    return lines[0] if lines else "no output"


def machine(java_env=None) -> dict:
    info = {"platform": platform.platform(), "python": platform.python_version(),
            "cpu_count": os.cpu_count(), "java": _first_line(["java", "-version"], java_env),
            "abaqs_py_commit": _first_line(["git", "-C", str(Path(__file__).resolve().parent),
                                            "rev-parse", "--short", "HEAD"])}
    try:
        dirty = subprocess.run(["git", "-C", str(Path(__file__).resolve().parent), "diff", "--quiet", "HEAD",
                                "--", "abaqs"], capture_output=True, timeout=60).returncode == 1
    except (OSError, subprocess.SubprocessError):
        dirty = False
    if dirty:
        info["abaqs_py_commit"] += " with uncommitted changes in abaqs/"
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                info["cpu"] = line.split(":", 1)[1].strip()
                break
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemTotal"):
                info["memory_gib"] = round(int(line.split()[1]) / 1024.0 / 1024.0, 1)
                break
    except OSError:
        pass
    return info


def markdown(genome: str, data: dict) -> str:
    lines = [f"### {genome}: time, memory and determinism", "",
             "| Program | First run (s) | Median of timed runs (s) | Range (s) | Median peak memory (MiB) | "
             "Runs | Distinct outputs (table, annotation, bins, computations) |",
             "|---|---|---|---|---|---|---|"]
    for name in ("java", "python"):
        tool = data["tools"][name]
        distinct = ", ".join(str(tool["distinct_digests"][file]) for file in OUTPUT_FILES)
        lines.append(f"| {name} | {tool['first_run_seconds']:.2f} | {tool['median_seconds']:.2f} | "
                     f"{tool['min_seconds']:.2f} to {tool['max_seconds']:.2f} | {tool['median_mib']:.0f} | "
                     f"{tool['runs']} | {distinct} |")
    java, python = data["tools"]["java"], data["tools"]["python"]
    lines += ["", f"Python to Java: wall time {python['median_seconds'] / java['median_seconds']:.2f} times, "
              f"peak memory {python['median_mib'] / java['median_mib']:.2f} times.",
              f"Machine: {data['machine'].get('cpu', 'unknown CPU')}, {data['machine'].get('cpu_count')} logical CPUs, "
              f"{data['machine'].get('memory_gib', '?')} GiB, {data['machine']['platform']}; "
              f"{data['machine']['java']}; Python {data['machine']['python']}; "
              f"abaqs-py commit {data['machine'].get('abaqs_py_commit', 'unknown')}."]
    return "\n".join(lines)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--genome", required=True)
    parser.add_argument("--jar", required=True)
    parser.add_argument("--py-abaqs", default="abaqs", help="command that starts abaqs-py (default: abaqs)")
    parser.add_argument("--gff3", required=True)
    parser.add_argument("--scaffolds", required=True)
    parser.add_argument("--domains", required=True)
    parser.add_argument("--busco-summary")
    parser.add_argument("--busco-string", default="C:99.3%[S:98.9%,D:0.4%],F:0.3%,M:0.4%,n:758")
    parser.add_argument("--mg", default=JGI_MAPPER)
    parser.add_argument("--extra", default="", help="further options for both programs")
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--runs", type=int, default=10, help="runs per program (default 10)")
    parser.add_argument("--timed", type=int, default=5, help="runs after the first that are timed (default 5)")
    args = parser.parse_args(argv)
    if args.runs < args.timed + 1:
        parser.error("--runs must be at least --timed + 1")

    common = ["-ig", args.gff3, "-is", args.scaffolds, "-id", args.domains]
    common += ["-ibf", args.busco_summary] if args.busco_summary else ["-ib", args.busco_string]
    if args.mg:
        common += ["-mg", args.mg]
    common += shlex.split(args.extra)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    # The JVM reads these variables and prints a notice; keep the runs clean.
    java_env = {key: value for key, value in os.environ.items()
                if key not in ("JAVA_TOOL_OPTIONS", "_JAVA_OPTIONS")}
    data = {"genome": args.genome, "machine": machine(java_env), "arguments": common, "tools": {}}
    for name, base, env in (("java", ["java", "-jar", args.jar], java_env),
                            ("python", shlex.split(args.py_abaqs), None)):
        print(f"==> {args.genome}: {name}, {args.runs} runs", file=sys.stderr)
        data["tools"][name] = run_tool(name, base, common, args.out_dir, args.runs, args.timed, env)

    (args.out_dir / f"{args.genome}_metrics.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print(markdown(args.genome, data))
    print(f"Details written to {args.out_dir / (args.genome + '_metrics.json')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
