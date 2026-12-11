"""Phase 6 tools: tests/parity/phase6_metrics.py and tests/parity/fix_flag_effects.py."""
from __future__ import annotations

import importlib.util
import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "fixtures" / "data"
SUMMARY = DATA / "short_summary.specific.synth_odb10.synth1.txt"


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "parity" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


metrics = _load("phase6_metrics")
effects = _load("fix_flag_effects")

STUB = """
import random, sys
args = sys.argv[1:]
value = "fixed" if "{mode}" == "same" else str(random.random())
open(args[args.index("-o") + 1], "w").write("table\\n")
open(args[args.index("-og") + 1], "w").write(value + "\\n")
folder = args[args.index("-vo") + 1]
open(folder + "/bins.tsv", "w").write("bins\\n")
open(folder + "/computations.tsv", "w").write("computations\\n")
"""


# phase6_metrics.measure reads the peak memory of a child with os.wait4.
needs_wait4 = pytest.mark.skipif(not hasattr(os, "wait4"), reason="os.wait4 is not available on this system")


def _stub(tmp_path, mode):
    path = tmp_path / f"stub_{mode}.py"
    path.write_text(STUB.format(mode=mode))
    return [sys.executable, str(path)]


@needs_wait4
def test_measure_reports_status_time_and_memory(tmp_path):
    status, wall, rss = metrics.measure([sys.executable, "-c", "x = bytearray(30 * 1024 * 1024)"],
                                        tmp_path / "out", tmp_path / "err")
    assert status == 0 and wall > 0 and rss > 30
    status, _wall, _rss = metrics.measure([sys.executable, "-c", "raise SystemExit(3)"],
                                          tmp_path / "out", tmp_path / "err")
    assert status == 3


@needs_wait4
def test_run_tool_counts_distinct_outputs(tmp_path):
    same = metrics.run_tool("same", _stub(tmp_path, "same"), [], tmp_path / "a", runs=4, timed=2)
    assert same["distinct_digests"] == {file: 1 for file in metrics.OUTPUT_FILES}
    assert len(same["timed_runs_seconds"]) == 2 and same["runs"] == 4
    assert same["min_seconds"] <= same["median_seconds"] <= same["max_seconds"]
    # run 1 is kept, later runs are removed
    assert (tmp_path / "a" / "same_run1" / "result.tsv").exists()
    assert not (tmp_path / "a" / "same_run2").exists()

    varying = metrics.run_tool("vary", _stub(tmp_path, "vary"), [], tmp_path / "b", runs=4, timed=2)
    assert varying["distinct_digests"]["filtered.gff3"] == 4
    assert varying["distinct_digests"]["result.tsv"] == 1


@needs_wait4
def test_run_tool_stops_on_failure(tmp_path):
    with pytest.raises(RuntimeError, match="exit status 2"):
        metrics.run_tool("bad", [sys.executable, "-c", "raise SystemExit(2)"], [], tmp_path, runs=2, timed=1)


@needs_wait4
def test_metrics_table(tmp_path):
    tool = metrics.run_tool("same", _stub(tmp_path, "same"), [], tmp_path / "a", runs=3, timed=2)
    data = {"machine": {"platform": "test", "python": "3", "java": "none"}, "tools": {"java": tool, "python": tool}}
    text = metrics.markdown("Demo1", data)
    assert "### Demo1: time, memory and determinism" in text
    assert "| 3 | 1, 1, 1, 1 |" in text
    assert "wall time 1.00 times, peak memory 1.00 times" in text


def test_busco_count_string():
    assert effects.busco_count_string(str(SUMMARY)) == "C:720[S:630,D:90],F:18,M:20,n:758"


def test_fix_flag_effects_on_the_fixture(tmp_path, capsys):
    published = tmp_path / "published"
    published.mkdir()
    (published / "S1A.csv").write_text(
        "portalID,Completeness,Fraction of TE genes,Fraction of Isoforms,PLD,"
        "Fraction of Incomplete Genes,Fraction of allelic genes,ABAQS\n"
        "synth1,0.95,0.09,0.25,0.37,0.38,0.119,0.36\n")
    out = tmp_path / "effects.tsv"
    assert effects.main(["--genome", "synth1", "--gff3", str(DATA / "synth1.gff3"),
                         "--scaffolds", str(DATA / "synth1.fasta"), "--domains", str(DATA / "synth1.jgi_ipr.tab"),
                         "--busco-summary", str(SUMMARY), "--published", str(published), "--out", str(out)]) == 0
    printed = capsys.readouterr().out
    assert "| strict | 30 | 0 | 8 | 0 | 20 | 27 | 0 |" in printed
    assert "| --fix-internal-stops | 31 | 1 | 8 | 0 | 20 | 27 | 0 |" in printed
    assert "| --fix-zero-cds | 30 | 0 | 8 | 0 | 21 | 28 | 1 |" in printed
    assert "| --fix-isoform-ties | 30 | 0 | 8 | 0 | 20 | 27 | 8 |" in printed
    assert "| all three | 31 | 1 | 8 | 0 | 21 | 28 | 9 |" in printed
    # upstream reads counts as percentages; the correction gives the summary-file score
    assert "| string, upstream (values divided by 100) | -0.2499 |" in printed
    assert "| string, `--fix-busco-counts` | 0.3345 |" in printed
    rows = out.read_text().splitlines()
    assert len(rows) == 1 + 5 * 2
    assert rows[0].split("\t")[:3] == ["genome", "configuration", "block"]
    assert "mad_S1A" in rows[0].split("\t")
