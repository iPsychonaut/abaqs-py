"""How the two external tools are started (--busco-command-line and
--interpro-command-line), as in upstream since commit cbfe3c3.

The expected folders, arguments and log lines below are those of the
upstream jar built at cbfe3c3, run with the same recording tool in the
same setups. The golden case ``gff3_external_commands`` covers an absolute
``-wd``; these tests cover the default and a relative ``-wd``.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from abaqs import scoring

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "fixtures" / "data"

pytestmark = pytest.mark.skipif(os.sep != "/" or shutil.which("bash") is None,
                                reason="the recording tool is a bash script")

RECORDER = r"""#!/usr/bin/env bash
set -euo pipefail
kind="$1"; shift
stdin_bytes=$(wc -c < /dev/stdin | tr -d '[:space:]')
{ echo "pwd: $PWD"; echo "args: $*"; echo "stdin bytes: $stdin_bytes"; } > "$REC_DIR/$kind.txt"
input=""; output=""; name=""; out_path="$PWD"
args=("$@")
for ((i = 0; i < ${#args[@]}; i++)); do
  case "${args[$i]}" in
    --input|--in) input="${args[$((i + 1))]}" ;;
    --outfile) output="${args[$((i + 1))]}" ;;
    --out) name="${args[$((i + 1))]}" ;;
    --out_path) out_path="${args[$((i + 1))]}" ;;
  esac
done
echo "tool $kind says hello on stdout"
if [ "$kind" = busco ]; then
  # BUSCO 5 writes to os.path.join(os.path.abspath(out_path), out).
  case "$out_path" in /*) ;; *) out_path="$PWD/$out_path" ;; esac
  mkdir -p "$out_path/$name"
  cp "$DATA/short_summary.specific.synth_odb10.synth1.txt" \
     "$out_path/$name/short_summary.specific.synth_odb10.$name.txt"
else
  awk 'NR == FNR { if (substr($0, 1, 1) == ">") { split(substr($0, 2), f, " "); ids[f[1]] = 1 } next } ($1 in ids)' \
      "$input" "$DATA/synth1.interpro.tsv" > "$output"
fi
"""


@pytest.mark.parametrize("text, expected", [
    (".", "."), ("./", "."), ("", ""), ("/", "/"), ("//", "/"), ("a/", "a"), ("./a//b/", "./a/b"),
    ("/x//y/", "/x/y"), ("../a", "../a"), ("a/./b", "a/./b"),
])
def test_java_path_text(text, expected):
    assert scoring._java_path(text) == expected


@pytest.mark.parametrize("base, name, expected", [
    (".", "busco", "./busco"), ("", "busco", "busco"), ("/", "busco", "/busco"),
    ("/tmp/x", "busco", "/tmp/x/busco"), ("rel/sub", "interpro", "rel/sub/interpro"),
])
def test_java_resolve_text(base, name, expected):
    assert scoring._java_resolve(base, name) == expected


def test_java_absolute_text(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    here = os.getcwd()
    assert scoring._java_absolute("/a/./b") == "/a/./b"
    assert scoring._java_absolute("./busco/x.fasta") == here + "/./busco/x.fasta"
    assert scoring._java_absolute("rel/x") == here + "/rel/x"
    assert scoring._java_absolute("") == here


def test_default_working_dir(monkeypatch):
    monkeypatch.delenv("TMPDIR", raising=False)
    assert scoring._default_working_dir() == "."
    monkeypatch.setenv("TMPDIR", "/some/tmp")
    assert scoring._default_working_dir() == "/some/tmp"
    monkeypatch.setenv("TMPDIR", "")          # System.getenv gives "", not null
    assert scoring._default_working_dir() == ""


def _run(tmp_path, extra, tmpdir=None, interpro=True):
    run_dir = tmp_path / "run"
    shutil.copytree(DATA, run_dir)
    rec = tmp_path / "rec"
    rec.mkdir()
    tool = tmp_path / "rec.sh"
    tool.write_text(RECORDER)
    env = {k: v for k, v in os.environ.items() if k != "TMPDIR"}
    env.update(REC_DIR=str(rec), DATA=str(DATA),
               PYTHONPATH=str(ROOT) + os.pathsep + env.get("PYTHONPATH", ""))
    if tmpdir is not None:
        Path(tmpdir).mkdir(parents=True)
        env["TMPDIR"] = str(tmpdir)
    args = ["-ig", "synth1.gff3", "-is", "synth1.fasta", "-bcl", f"bash {tool} busco", "-o", "result.tsv"]
    args += ["-icl", f"bash {tool} interpro"] if interpro else ["-id", "synth1.interpro.tsv"]
    proc = subprocess.run([sys.executable, "-m", "abaqs", *args, *extra], cwd=run_dir, env=env,
                          capture_output=True, text=True)
    seen = {k: (rec / f"{k}.txt").read_text().splitlines() for k in ("busco", "interpro")
            if (rec / f"{k}.txt").exists()}
    return proc, seen, run_dir


def test_default_without_tmpdir_is_the_current_directory(tmp_path):
    # The working directory is ".", a relative path. InterProScan works with
    # it. BUSCO is started in ./busco and gets "--out_path ./busco", which
    # it reads from the folder it runs in, so its result lands in
    # ./busco/busco/busco-output while the program reads ./busco/busco-output.
    # Upstream stops in the same way (PARITY_REPORT.md, section 8).
    proc, seen, run = _run(tmp_path, [])
    assert proc.returncode == 255
    assert proc.stderr.splitlines()[-1] == "No BUSCO output file produced"
    assert (run / "busco/busco/busco-output/short_summary.specific.synth_odb10.busco-output.txt").exists()
    assert not (run / "busco/busco-output").exists()
    assert seen["busco"] == [
        f"pwd: {run}/busco",
        f"args: --mode prot --in {run}/./busco/busco-proteins.fasta --out_path ./busco --out busco-output --force",
        "stdin bytes: 0"]
    assert seen["interpro"] == [
        f"pwd: {run}",
        "args: --applications Pfam --formats TSV --tempdir ./interpro "
        "--input ./interpro/interpro-proteins.fasta --outfile ./interpro/interpro-domains.tsv",
        "stdin bytes: 0"]
    assert (f"Computing BUSCO using command line 'bash {tmp_path}/rec.sh busco --mode prot --in "
            f"{run}/./busco/busco-proteins.fasta --out_path ./busco --out busco-output --force' "
            "in directory: './busco'") in proc.stdout
    # the tools write to the output stream of abaqs
    assert proc.stdout.count("says hello on stdout") == 2
    assert not (run / "result.tsv").exists()


def test_default_with_tmpdir_is_tmpdir(tmp_path):
    tmpdir = tmp_path / "scratch"
    proc, seen, run = _run(tmp_path, [], tmpdir=tmpdir)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert seen["busco"] == [
        f"pwd: {tmpdir}/busco",
        f"args: --mode prot --in {tmpdir}/busco/busco-proteins.fasta --out_path {tmpdir}/busco "
        "--out busco-output --force",
        "stdin bytes: 0"]
    assert seen["interpro"] == [
        f"pwd: {tmpdir}",
        f"args: --applications Pfam --formats TSV --tempdir {tmpdir}/interpro "
        f"--input {tmpdir}/interpro/interpro-proteins.fasta --outfile {tmpdir}/interpro/interpro-domains.tsv",
        "stdin bytes: 0"]
    assert not (run / "busco").exists() and not (run / "interpro").exists()
    assert (f"Found BUSCO output file: '{tmpdir}/busco/busco-output/"
            "short_summary.specific.synth_odb10.busco-output.txt'") in proc.stdout
    assert (run / "result.tsv").read_text().count("ABAQS score") == 2


def test_working_dir_option_wins_over_tmpdir(tmp_path):
    proc, seen, run = _run(tmp_path, ["-wd", str(tmp_path / "given")], tmpdir=tmp_path / "scratch")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert seen["busco"][0] == f"pwd: {tmp_path}/given/busco"
    assert seen["interpro"][0] == f"pwd: {tmp_path}/given"


def test_relative_working_dir_busco_fails_as_upstream(tmp_path):
    proc, seen, run = _run(tmp_path, ["-wd", "rel//sub/"], interpro=False)
    assert proc.returncode == 255
    assert proc.stderr.splitlines()[-1] == "No BUSCO output file produced"
    assert (run / "rel/sub/busco/rel/sub/busco/busco-output").is_dir()
    assert seen["busco"] == [
        f"pwd: {run}/rel/sub/busco",
        f"args: --mode prot --in {run}/rel/sub/busco/busco-proteins.fasta --out_path rel/sub/busco "
        "--out busco-output --force",
        "stdin bytes: 0"]
    assert "in directory: 'rel/sub/busco'" in proc.stdout


def test_relative_working_dir_interpro_fails_as_upstream(tmp_path):
    # The tool runs in the working directory and gets paths that are relative
    # to the folder abaqs runs in, so it does not find its input. Upstream
    # stops with the same message.
    proc, seen, run = _run(tmp_path, ["-wd", "rel/sub"])
    assert proc.returncode == 255
    assert seen["interpro"][:2] == [
        f"pwd: {run}/rel/sub",
        "args: --applications Pfam --formats TSV --tempdir rel/sub/interpro "
        "--input rel/sub/interpro/interpro-proteins.fasta --outfile rel/sub/interpro/interpro-domains.tsv"]
    assert proc.stderr.splitlines()[-1] == "Interpro analisys failed, rc=1"


def test_strict_busco_resolves_relative_directory_and_retains_output(tmp_path):
    proc, seen, run = _run(tmp_path, ["--strict-busco-output", "-wd", "relative path"], interpro=False)
    assert proc.returncode == 0, proc.stderr
    (work,) = (run / "relative path/busco").glob("run-*")
    assert seen["busco"] == [
        f"pwd: {work}",
        f"args: --mode prot --in {work}/busco-proteins.fasta --out_path {work} --out busco-output --force",
        "stdin bytes: 0"]
    assert (work / "busco-output/short_summary.specific.synth_odb10.busco-output.txt").is_file()
    assert "ABAQS score:\t0.3345" in (run / "result.tsv").read_text()


def test_strict_busco_never_reuses_previous_output(tmp_path, monkeypatch):
    calls = []

    def fake(command, cwd, what):
        assert command[:2] == ["stub", f"--scratch={cwd}"]
        calls.append(cwd)
        if len(calls) == 1:
            out = Path(cwd) / "busco-output"
            out.mkdir()
            shutil.copy(DATA / "short_summary.specific.synth_odb10.synth1.txt", out)

    monkeypatch.setattr(scoring, "_run_external", fake)
    args = ("stub --scratch=$[working-dir]", str(tmp_path / "work dir"), {}, 70)
    summary = scoring._run_busco_command(*args, strict=True)
    assert summary.complete == 720 / 758
    with pytest.raises(scoring.ErrorExitException, match="No BUSCO output file"):
        scoring._run_busco_command(*args, strict=True)
    assert calls[0] != calls[1]


@pytest.mark.parametrize("kind, message", [
    ("duplicate", "Multiple BUSCO summaries"),
    ("external", "outside the current run"),
])
def test_strict_busco_rejects_ambiguous_or_external_files(tmp_path, monkeypatch, kind, message):
    def fake(command, cwd, what):
        out = Path(cwd) / "busco-output"
        out.mkdir()
        source = DATA / "short_summary.specific.synth_odb10.synth1.txt"
        if kind == "external":
            (out / source.name).symlink_to(source)
        else:
            shutil.copy(source, out)
            shutil.copy(source, out / "short_summary.specific.other.txt")

    monkeypatch.setattr(scoring, "_run_external", fake)
    with pytest.raises(scoring.ErrorExitException, match=message):
        scoring._run_busco_command("stub", str(tmp_path), {}, 70, strict=True)


@pytest.mark.parametrize("extras", [["-ib", "C:50%"], ["-ibf", "unused"], ["--busco-auto-run"]])
def test_strict_busco_rejects_other_sources_before_launch(tmp_path, extras):
    proc, seen, _ = _run(tmp_path, ["--strict-busco-output", *extras])
    assert proc.returncode == 255
    assert "--strict-busco-output requires -bcl" in proc.stderr
    assert not seen


def test_strict_busco_requires_command():
    with pytest.raises(ValueError, match="strict_busco_output requires busco_command"):
        scoring.compute_abaqs(input_gff3="unused", strict_busco_output=True)


@pytest.mark.parametrize("total", ["", "0 Total BUSCO groups searched"])
def test_strict_busco_requires_a_positive_total(tmp_path, monkeypatch, total):
    def fake(command, cwd, what):
        out = Path(cwd) / "busco-output"
        out.mkdir()
        (out / "short_summary.specific.test.txt").write_text("1 Complete BUSCOs (C)\n" + total)

    monkeypatch.setattr(scoring, "_run_external", fake)
    with pytest.raises(scoring.ErrorExitException, match="positive group total"):
        scoring._run_busco_command("stub", str(tmp_path), {}, 70, strict=True)
