"""Which files are read and written through gzip.

Upstream decides by the file name alone: ``FilesHelper.isGzip`` matches
``(.+)\\.gz`` without regard to letter case, for every optionally gzipped
input and for the three output files (-o, -og, -op). The golden case
``gff3_gzip_upper_case_names`` compares one such run with the upstream jar;
the tests here cover every option on its own.
"""
from __future__ import annotations

import gzip
import shutil
from pathlib import Path

import pytest

from abaqs.cli import main
from abaqs.sequence import is_gzip_name, open_gzipped_or_plain, open_text_output

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "fixtures" / "data"
RESOURCES = ROOT / "abaqs" / "data"
BASE = ["-ig", "synth1.gff3", "-is", "synth1.fasta", "-id", "synth1.interpro.tsv"]
SUMMARY = "short_summary.specific.synth_odb10.synth1.txt"


@pytest.mark.parametrize("name, expected", [
    ("a.gz", True), ("a.GZ", True), ("a.Gz", True), ("a.gZ", True),
    ("dir.gz/a.gff3.gz", True), ("a.gff3", False), ("a.gz.txt", False),
    ("a.gzip", False), ("agz", False), (".gz", False), ("gz", False), ("", False),
])
def test_is_gzip_name(name, expected):
    assert is_gzip_name(name) is expected
    assert is_gzip_name(Path(name)) is expected


@pytest.mark.parametrize("suffix", [".gz", ".GZ", ".Gz"])
def test_text_round_trip_through_gzip(tmp_path, suffix):
    path = tmp_path / f"text.txt{suffix}"
    with open_text_output(path) as out:
        out.write("one\ntwo\n")
    assert path.read_bytes()[:2] == b"\x1f\x8b"
    assert gzip.decompress(path.read_bytes()) == b"one\ntwo\n"
    with open_gzipped_or_plain(str(path)) as fh:
        assert fh.read() == "one\ntwo\n"


def test_plain_output_is_written_with_unix_line_ends(tmp_path):
    path = tmp_path / "text.txt"
    with open_text_output(path) as out:
        out.write("one\ntwo\n")
    assert path.read_bytes() == b"one\ntwo\n"


def _gzip_copy(source: Path, target: Path) -> None:
    target.write_bytes(gzip.compress(source.read_bytes()))


@pytest.fixture
def run_dir(tmp_path, monkeypatch):
    folder = tmp_path / "run"
    shutil.copytree(DATA, folder)
    shutil.copy(RESOURCES / "gc.prt", folder / "gc.prt")
    shutil.copy(RESOURCES / "transposable-elements-pfams.txt", folder / "te.txt")
    monkeypatch.chdir(folder)
    return folder


def _result(args, out: Path):
    """Result table without its first line (it names the input file) and the
    filtered annotation of one run."""
    out.mkdir()
    main([*args, "-o", str(out / "result.tsv"), "-og", str(out / "filtered.gff3")])
    table = (out / "result.tsv").read_bytes().split(b"\n", 1)[1]
    return table, (out / "filtered.gff3").read_bytes()


# option, plain file, further arguments of the run
GZIPPED_INPUTS = {
    "-ig": ("synth1.gff3", []),
    "-is": ("synth1.fasta", []),
    "-id": ("synth1.interpro.tsv", []),
    "-ip": ("synth1.proteins.fasta", ["-mp", r"(\S+)\s.*->{1}"]),
    "-ibf": (SUMMARY, []),
    "-ilr": (None, []),      # the fixture is gzipped already
    "-igc": ("gc.prt", ["-g", "4"]),
    "-ite": ("te.txt", []),
    "-ise": ("te.txt", []),
}


@pytest.mark.parametrize("suffix", [".gz", ".GZ"])
@pytest.mark.parametrize("option", sorted(GZIPPED_INPUTS))
def test_gzipped_input_gives_the_result_of_the_plain_file(run_dir, tmp_path, option, suffix):
    plain, extra = GZIPPED_INPUTS[option]
    if plain is None:
        plain = "reference.tsv"
        (run_dir / plain).write_bytes(gzip.decompress(
            (run_dir / "reference-proteins-length-distribution.f1123e3.tsv.gz").read_bytes()))
    packed = f"packed.{plain}{suffix}"
    _gzip_copy(run_dir / plain, run_dir / packed)

    def arguments(value):
        args = list(BASE)
        if option in args:
            args[args.index(option) + 1] = value
        else:
            args += [option, value]
        return args + extra

    expected = _result(arguments(plain), tmp_path / "plain")
    assert _result(arguments(packed), tmp_path / "packed") == expected


def test_gzipped_input_changes_the_result_only_when_it_is_used(run_dir, tmp_path):
    """Guard for the test above: the options it varies do reach the result."""
    default = _result(BASE, tmp_path / "default")
    assert _result(BASE + ["-igc", "gc.prt", "-g", "4"], tmp_path / "code") != default
    assert _result(BASE + ["-ibf", SUMMARY], tmp_path / "busco") != default


@pytest.mark.parametrize("suffix", [".gz", ".GZ", ".Gz"])
def test_outputs_are_gzipped_when_the_name_says_so(run_dir, tmp_path, suffix):
    plain, packed = tmp_path / "plain", tmp_path / "packed"
    plain.mkdir()
    packed.mkdir()
    main([*BASE, "-o", str(plain / "result.tsv"), "-og", str(plain / "filtered.gff3"),
          "-op", str(plain / "proteins.fasta")])
    main([*BASE, "-o", str(packed / f"result.tsv{suffix}"), "-og", str(packed / f"filtered.gff3{suffix}"),
          "-op", str(packed / f"proteins.fasta{suffix}")])
    for name in ("result.tsv", "filtered.gff3", "proteins.fasta"):
        data = (packed / f"{name}{suffix}").read_bytes()
        assert data[:2] == b"\x1f\x8b", name
        assert gzip.decompress(data) == (plain / name).read_bytes(), name


def test_gzipped_proteins_output_can_be_read_back(run_dir, tmp_path):
    """-op to a .GZ name, then the same file as -ip."""
    proteins = tmp_path / "proteins.FASTA.GZ"
    first = tmp_path / "first"
    first.mkdir()
    main([*BASE, "-op", str(proteins), "-o", str(first / "result.tsv")])
    expected = (first / "result.tsv").read_bytes()
    second = tmp_path / "second"
    second.mkdir()
    main([*BASE, "-ip", str(proteins), "-mp", r"(\S+)\s.*->{1}", "-o", str(second / "result.tsv")])
    assert (second / "result.tsv").read_bytes() == expected
