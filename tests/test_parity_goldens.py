"""Differential tests against upstream Java ABAQS at commit cbfe3c3.

The expected files under ``tests/fixtures/expected/java-cbfe3c3`` were
produced by the upstream jar (see PROVENANCE.txt there and
``tests/parity/make_java_goldens.py``). Every case runs the abaqs-py CLI
with the same arguments and compares:

  result.tsv         every row of both blocks, as printed
  bins.tsv           numbers within 1e-9, protein lists as sets
  computations.tsv   numbers within 1e-9
  events             TE mRNA ids, incomplete mRNA ids and isoform groups
                     parsed from the verbose log, per pass
  retained mRNA ids  from the -og output
  log lines          every line of the -v log: level and message, in order.
                     Left out is what changes from run to run (date, time,
                     run time, the lines on the JVM or the interpreter, the
                     count of processed features); two orders that upstream
                     leaves to identity hashes are compared as
                     ``parity_events.comparable_log`` describes

  extra files        SHA-256 of further output files of some cases (proteins
                     written with -op; the FASTA files handed to the
                     --busco-command-line and --interpro-command-line tools
                     and the arguments those tools received)

The intermediate tables and the -og file are also compared byte for byte.
That is stricter than the 1e-9 criterion and holds because abaqs-py
reproduces the iteration order of the upstream hash tables.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

import parity_events as pe

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "tests" / "fixtures"
EXPECTED = FIXTURES / "expected" / "java-cbfe3c3"
MANIFEST = json.loads((FIXTURES / "cases.json").read_text())
CASES = MANIFEST["cases"]
OG_EXT = MANIFEST.get("og_ext", {})
EXTRA_FILES = MANIFEST.get("extra_files", {})
JAVA_FAILS = MANIFEST["java_fails"]


def run_abaqs_py(args, tmp_path: Path, ext: str) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["PYTHONPATH"] = str(ROOT) + os.pathsep + env.get("PYTHONPATH", "")
    args = [x.replace("{tools}", str(FIXTURES / "tools")).replace("{tmp}", str(tmp_path)) for x in args]
    cmd = [sys.executable, "-m", "abaqs", *args,
           "-v", "-vo", str(tmp_path), "-og", str(tmp_path / f"filtered.{ext}"),
           "-o", str(tmp_path / "result.tsv")]
    return subprocess.run(cmd, cwd=FIXTURES / "data", env=env, capture_output=True, text=True)


@pytest.fixture(scope="module", params=sorted(CASES))
def case_run(request, tmp_path_factory):
    name = request.param
    args = CASES[name]
    ext = OG_EXT.get(name) or ("gtf" if any(x.endswith(".gtf") for x in args) else "gff3")
    tmp_path = tmp_path_factory.mktemp(name)
    proc = run_abaqs_py(args, tmp_path, ext)
    assert proc.returncode == 0, proc.stderr[-4000:]
    return name, tmp_path, proc, ext


def test_result_table_is_identical(case_run):
    name, tmp_path, _proc, _ext = case_run
    expected = (EXPECTED / name / "result.tsv").read_text()
    actual = (tmp_path / "result.tsv").read_text()
    assert pe.compare_result_text(expected, actual) == []
    assert actual == expected


def test_bins_within_tolerance(case_run):
    name, tmp_path, _proc, _ext = case_run
    diffs = pe.compare_bins_text((EXPECTED / name / "bins.tsv").read_text(),
                                 (tmp_path / "bins.tsv").read_text(), tol=1e-9)
    assert diffs == []


def test_computations_within_tolerance(case_run):
    name, tmp_path, _proc, _ext = case_run
    diffs = pe.compare_computations_text(pe.read_bytes_maybe_gz(EXPECTED / name / "computations.tsv").decode(),
                                         (tmp_path / "computations.tsv").read_text(), tol=1e-9)
    assert diffs == []


def test_events_are_identical(case_run):
    name, _tmp_path, proc, _ext = case_run
    expected = pe.read_events(EXPECTED / name / "events.tsv")
    actual = pe.parse_java_log(proc.stdout + proc.stderr)
    assert actual == expected


def test_log_lines_are_identical(case_run):
    name, tmp_path, proc, _ext = case_run
    expected = pe.read_log(EXPECTED / name / "log.txt.gz")
    actual = pe.log_messages(proc.stderr, {str(tmp_path): "{tmp}", str(FIXTURES / "tools"): "{tools}"})
    # run_abaqs_py joins the -og path with the separator of this system; the
    # expected log was written where it is "/".
    actual = [line.replace("{tmp}" + os.sep, "{tmp}/") for line in actual]
    assert [line for line in actual if line.startswith("RAW|")] == []
    assert len(actual) == len(expected)
    assert pe.comparable_log(actual) == pe.comparable_log(expected)


def test_retained_mrna_ids_are_identical(case_run):
    name, tmp_path, _proc, ext = case_run
    expected = (EXPECTED / name / "retained_mrna.txt").read_text().split()
    assert pe.retained_mrna_ids(tmp_path / f"filtered.{ext}") == expected


@pytest.mark.parametrize("table", ["bins.tsv", "computations.tsv"])
def test_intermediate_tables_are_byte_identical(case_run, table):
    name, tmp_path, _proc, _ext = case_run
    assert (tmp_path / table).read_bytes() == pe.read_bytes_maybe_gz(EXPECTED / name / table)


def test_filtered_annotation_is_byte_identical(case_run):
    name, tmp_path, _proc, ext = case_run
    expected = (EXPECTED / name / "filtered.sha256").read_text().split()[0]
    assert hashlib.sha256((tmp_path / f"filtered.{ext}").read_bytes()).hexdigest() == expected


@pytest.mark.parametrize("name", sorted(EXTRA_FILES))
def test_extra_files_are_byte_identical(name, tmp_path):
    proc = run_abaqs_py(CASES[name], tmp_path, OG_EXT.get(name, "gff3"))
    assert proc.returncode == 0, proc.stderr[-4000:]
    expected = dict(reversed(line.split("  ", 1)) for line in
                    (EXPECTED / name / "extra.sha256").read_text().splitlines())
    assert sorted(expected) == sorted(EXTRA_FILES[name])
    actual = {rel: hashlib.sha256((tmp_path / rel).read_bytes()).hexdigest() for rel in EXTRA_FILES[name]}
    assert actual == expected


def test_every_case_has_a_golden():
    assert sorted(p.name for p in EXPECTED.iterdir() if p.is_dir()) == sorted(CASES)


@pytest.mark.parametrize("name", sorted(JAVA_FAILS))
def test_inputs_on_which_upstream_fails_still_score(name, tmp_path):
    """Upstream stops with an exception on these inputs, so there is nothing
    to compare with. abaqs-py continues and says so in the log."""
    proc = run_abaqs_py(JAVA_FAILS[name]["args"], tmp_path, "gff3")
    assert proc.returncode == 0, proc.stderr[-4000:]
    assert "Upstream ABAQS stops here" in proc.stderr
    blocks = pe.parse_result_blocks((tmp_path / "result.tsv").read_text())
    assert blocks["before"]["Total proteins with domains"] == "0"
