"""Exit status and error output of the command line.

Upstream ends in one of three ways when it does not
finish. The expected values are those the upstream jar gave for the same
command lines at cbfe3c3. The v1.1.0 checks also cover the help switches.

  255  commons-cli cannot parse the command line (System.exit(-1)).
  255  an ErrorExitException: its message alone on stderr.
  1    any other exception, with a stack trace. Option values are converted
       after parsing, so a value that is not a number is of this kind.
"""
from __future__ import annotations

import gc
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from abaqs import cli, scoring

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "fixtures" / "data"
OK = ["-ig", "synth1.gff3", "-is", "synth1.fasta", "-id", "synth1.interpro.tsv", "-o", "result.tsv"]


def _run(tmp_path, args):
    run_dir = tmp_path / "run"
    shutil.copytree(DATA, run_dir)
    env = {k: v for k, v in os.environ.items() if k != "TMPDIR"}
    env["PYTHONPATH"] = str(ROOT)
    return subprocess.run([sys.executable, "-m", "abaqs", *args], cwd=run_dir, env=env,
                          capture_output=True, text=True)


def _not_log(text):
    return [line for line in text.splitlines() if "|ABAQS|" not in line]


COMMAND_LINE = {
    "no arguments": ([], "Missing required option: ig"),
    "unknown option": (OK + ["--nope"], "Unrecognized option: --nope"),
    "option without its value": (["-ig"], "Missing argument for option: ig"),
    "bad value of a Python extension": (OK + ["--shuffle-seed", "x"], "invalid int value"),
}


@pytest.mark.parametrize("name", COMMAND_LINE)
def test_command_line_error_ends_with_255(tmp_path, name):
    args, message = COMMAND_LINE[name]
    proc = _run(tmp_path, args)
    assert proc.returncode == 255
    assert proc.stdout.startswith("usage: abaqs")
    lines = _not_log(proc.stderr)
    assert lines[-1].startswith("Error parsing command line: ") and message in lines[-1]
    assert "Traceback" not in proc.stderr


ERROR_EXIT = {
    "BUSCO tool fails": (OK + ["-bcl", "false"], "BUSCO analisys failed, rc=1"),
    "InterProScan tool fails": (["-ig", "synth1.gff3", "-is", "synth1.fasta", "-icl", "false",
                                 "-o", "result.tsv"], "Interpro analisys failed, rc=1"),
    "BUSCO tool gives no output": (OK + ["-bcl", "true"], "No BUSCO output file produced"),
    "no scaffolds": (["-ig", "synth1.gff3", "-id", "synth1.interpro.tsv"],
                     "You need to provide ether path to scaffolds fasta or GFF file with #FASTA record"),
}


# The stand-in tools of these cases are the POSIX commands true and false.
_POSIX_TOOLS = {"BUSCO tool fails", "InterProScan tool fails", "BUSCO tool gives no output"}


@pytest.mark.parametrize("name", [pytest.param(name, marks=pytest.mark.posix_tools) if name in _POSIX_TOOLS
                                  else name for name in ERROR_EXIT])
def test_error_exit_prints_one_line_and_ends_with_255(tmp_path, name):
    args, message = ERROR_EXIT[name]
    proc = _run(tmp_path, args)
    assert proc.returncode == 255
    assert _not_log(proc.stderr) == [message]
    assert _not_log(proc.stdout) == []
    assert not (tmp_path / "run" / "result.tsv").exists()


OTHER = {
    "input GFF3 does not exist": (["-ig", "missing.gff3", "-is", "synth1.fasta",
                                   "-id", "synth1.interpro.tsv"], "FileNotFoundError", "missing.gff3"),
    "scaffolds FASTA does not exist": (["-ig", "synth1.gff3", "-is", "missing.fasta",
                                        "-id", "synth1.interpro.tsv"], "FileNotFoundError", "missing.fasta"),
    "domains file does not exist": (["-ig", "synth1.gff3", "-is", "synth1.fasta", "-id", "missing.tsv"],
                                    "FileNotFoundError", "missing.tsv"),
    "BUSCO file does not exist": (OK + ["-ibf", "missing.txt"], "FileNotFoundError", "missing.txt"),
    "output folder does not exist": (["-ig", "synth1.gff3", "-is", "synth1.fasta",
                                      "-id", "synth1.interpro.tsv", "-o", "nodir/result.tsv"],
                                     "FileNotFoundError", "nodir/result.tsv"),
    "tool not found": (OK + ["-bcl", "no-such-tool-xyz"], "FileNotFoundError", "no-such-tool-xyz"),
    "gene code id not in the table": (OK + ["-g", "99"], "KeyError", "99"),
    "gene code is not a number": (OK + ["-g", "abc"], "ValueError", "'abc'"),
    "fasta width is not a number": (OK + ["-fw", "x"], "ValueError", "'x'"),
    "overlap is not a number": (OK + ["-io", "x"], "ValueError", "'x'"),
    "no-domain cutoff is not a number": (OK + ["-ndc", "x"], "ValueError", "'x'"),
    "suspected cutoff is not a number": (OK + ["-sdc", "x"], "ValueError", "'x'"),
    "binning is not a number": (OK + ["-plb", "x"], "ValueError", "'x'"),
    # Upstream converts -g before -plb, whatever their order on the line.
    "two bad values": (OK + ["-plb", "x", "-g", "y"], "ValueError", "'y'"),
    "unknown masker function": (OK + ["-mf", "TO_X"], "ValueError",
                                "Illegal masker function name:'TO_X', accepted valuse are "
                                "'to_lower_case','to_n'"),
}


@pytest.mark.parametrize("name", OTHER)
def test_other_error_ends_with_1_and_a_traceback(tmp_path, name):
    args, kind, text = OTHER[name]
    proc = _run(tmp_path, args)
    assert proc.returncode == 1
    lines = _not_log(proc.stderr)
    assert lines[0] == "Traceback (most recent call last):"
    assert lines[-1].startswith(kind)
    # Windows does not name the program it could not start.
    assert text in lines[-1] or (os.name == "nt" and name == "tool not found")
    assert _not_log(proc.stdout) == []


def test_bad_values_stop_before_the_first_log_line(tmp_path):
    """Upstream converts the values in runBatch, before processInput logs."""
    for args in (OK + ["-g", "abc"], OK + ["-mf", "TO_X"]):
        proc = _run(tmp_path, args)
        assert "|ABAQS|" not in proc.stdout + proc.stderr
        shutil.rmtree(tmp_path / "run")


def test_success_and_documented_differences(tmp_path):
    proc = _run(tmp_path, OK)
    assert proc.returncode == 0 and (tmp_path / "run" / "result.tsv").exists()
    shutil.rmtree(tmp_path / "run")
    proc = _run(tmp_path, ["-h"])
    assert proc.returncode == 255 and "Unrecognized option: -h" in proc.stderr
    shutil.rmtree(tmp_path / "run")
    proc = _run(tmp_path, ["--help"])
    assert proc.returncode == 0 and proc.stdout.startswith("usage: abaqs")
    shutil.rmtree(tmp_path / "run")
    # Java v1.1.0 continues with an empty domain map.
    proc = _run(tmp_path, ["-ig", "synth1.gff3", "-is", "synth1.fasta", "-o", "result.tsv"])
    assert proc.returncode == 0


def test_main_lets_the_exception_pass(tmp_path, monkeypatch):
    """Only ``run`` ends the process; a caller of ``main`` or of
    ``compute_abaqs`` gets the exception."""
    monkeypatch.chdir(tmp_path)
    args = ["-ig", str(DATA / "synth1.gff3"), "-id", str(DATA / "synth1.interpro.tsv")]
    with pytest.raises(scoring.ErrorExitException, match="You need to provide ether path"):
        cli.main(args)
    try:
        with pytest.raises(SystemExit) as ended:
            cli.run(args)
    finally:
        # ``run`` turns the collector off for the rest of its process.
        gc.unfreeze()
        gc.enable()
    assert ended.value.code == 255
    assert issubclass(scoring.ErrorExitException, RuntimeError)
    assert scoring.ErrorExitException.error_code == 255


def test_version_names_the_package_and_the_upstream_commit():
    import abaqs
    proc = subprocess.run([sys.executable, "-m", "abaqs", "--version"], cwd=ROOT,
                          capture_output=True, text=True)
    assert proc.returncode == 0
    assert proc.stdout.strip() == (f"abaqs-py {abaqs.__version__} (ABAQS {scoring.VERSION}, "
                                   f"upstream commit {scoring.UPSTREAM_PARITY_COMMIT[:7]})")


def test_verbose_log_repeats_the_first_pass_count_as_upstream(tmp_path):
    """Upstream logs geneRecords.size() in both "Total collected" lines, so
    the line after filtering shows the count before filtering (78 on the
    fixture, where 51 models are left)."""
    proc = _run(tmp_path, OK + ["-v", "-vo", "."])
    assert proc.returncode == 0
    lines = [line.split("|ABAQS|1|", 1)[1] for line in proc.stdout.splitlines()
             if "Total collected" in line]
    assert lines == ["Total collected 78 mRNA records for analisys",
                     "Total collected 78 mRNA records for analisys after filtering"]
