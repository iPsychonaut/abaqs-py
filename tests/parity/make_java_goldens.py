#!/usr/bin/env python3
"""Run upstream Java ABAQS over the synthetic fixtures and store golden outputs.

For every case in ``tests/fixtures/cases.json`` the jar is run from
``tests/fixtures/data`` with ``-v -vo <dir> -og <dir>/filtered.<ext> -o
<dir>/result.tsv``. The following files are kept per case under
``tests/fixtures/expected/java-<commit>/<case>/``:

    result.tsv         the two-block result table, unchanged
    bins.tsv           written by -vo (second pass, see note below)
    computations.tsv.gz  written by -vo (second pass); gzip keeps the repository small
    events.tsv         TE, incomplete and isoform records parsed from the -v log
    log.txt.gz         the -v log as "LEVEL|message" lines, without date, time and
                       the other parts that change from run to run (see
                       parity_events.log_messages)
    retained_mrna.txt  sorted ids of mRNA (transcript) records in the -og output
    filtered.sha256    SHA-256 of the -og output file
    extra.sha256       SHA-256 of the files listed for the case under
                       "extra_files" in cases.json (only such cases)

In an argument, ``{tools}`` is replaced by ``tests/fixtures/tools`` and
``{tmp}`` by the output folder of the run.

Upstream writes bins.tsv and computations.tsv once per pass into the same
folder, so the files on disk describe the second pass (after filtering).

Usage:
    python3 tests/parity/make_java_goldens.py --jar /path/to/abaqs-jar-with-dependencies.jar \
        --commit d10ff7d7a6f924d23cae83939dfe91a98883980c [--case NAME ...]
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FIXTURES = ROOT / "tests" / "fixtures"

sys.path.insert(0, str(Path(__file__).resolve().parent))
from parity_events import log_messages, parse_java_log, retained_mrna_ids, write_events, write_log  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jar", required=True)
    ap.add_argument("--commit", required=True, help="upstream commit the jar was built from")
    ap.add_argument("--case", action="append", help="only these cases (default: all)")
    ap.add_argument("--java", default="java")
    a = ap.parse_args()

    jar = Path(a.jar).resolve()
    manifest = json.loads((FIXTURES / "cases.json").read_text())
    cases = manifest["cases"]
    og_ext = manifest.get("og_ext", {})
    extra_files = manifest.get("extra_files", {})
    out_root = FIXTURES / "expected" / f"java-{a.commit[:7]}"
    out_root.mkdir(parents=True, exist_ok=True)
    env = {k: v for k, v in os.environ.items() if k not in ("JAVA_TOOL_OPTIONS", "_JAVA_OPTIONS")}

    failed = 0
    for name, args in cases.items():
        if a.case and name not in a.case:
            continue
        ext = og_ext.get(name) or ("gtf" if any(x.endswith(".gtf") for x in args) else "gff3")
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp).resolve()  # The external test tools use physical paths.
            args = [x.replace("{tools}", str(FIXTURES / "tools")).replace("{tmp}", str(tmp)) for x in args]
            cmd = [a.java, "-jar", str(jar), *args, "-v", "-vo", str(tmp),
                   "-og", str(tmp / f"filtered.{ext}"), "-o", str(tmp / "result.tsv")]
            proc = subprocess.run(cmd, cwd=FIXTURES / "data", env=env,
                                  capture_output=True, text=True)
            dest = out_root / name
            if dest.exists():
                shutil.rmtree(dest)
            dest.mkdir(parents=True)
            if proc.returncode != 0 or not (tmp / "result.tsv").exists():
                failed += 1
                (dest / "FAILED.log").write_text(proc.stdout[-20000:] + "\n---stderr---\n" + proc.stderr[-20000:])
                print(f"{name}: java failed rc={proc.returncode}")
                continue
            for f in ("result.tsv", "bins.tsv"):
                shutil.copy(tmp / f, dest / f)
            with open(dest / "computations.tsv.gz", "wb") as raw:
                with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
                    gz.write((tmp / "computations.tsv").read_bytes())
            write_events(parse_java_log(proc.stdout + proc.stderr), dest / "events.tsv")
            write_log(log_messages(proc.stdout, {str(tmp): "{tmp}", str(FIXTURES / "tools"): "{tools}"}),
                      dest / "log.txt.gz")
            ids = retained_mrna_ids(tmp / f"filtered.{ext}")
            (dest / "retained_mrna.txt").write_text("\n".join(ids) + "\n")
            digest = hashlib.sha256((tmp / f"filtered.{ext}").read_bytes()).hexdigest()
            (dest / "filtered.sha256").write_text(f"{digest}  filtered.{ext}\n")
            if name in extra_files:
                (dest / "extra.sha256").write_text("".join(
                    f"{hashlib.sha256((tmp / rel).read_bytes()).hexdigest()}  {rel}\n"
                    for rel in extra_files[name]))
            print(f"{name}: ok")

    sha = hashlib.sha256(jar.read_bytes()).hexdigest()
    version = subprocess.run([a.java, "-version"], capture_output=True, text=True, env=env).stderr.strip()
    (out_root / "PROVENANCE.txt").write_text(
        f"upstream: https://github.com/mycocosm-lbl/abaqs\n"
        f"commit: {a.commit}\n"
        f"jar sha256: {sha}\n"
        f"java -version:\n{version}\n"
    )
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
