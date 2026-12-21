"""CLI regressions for the release comparison and explicit Python extensions."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import pytest

from abaqs import scoring

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "fixtures" / "data"
BASIC = ["-ig", "synth1.embedded.gff3"]
WITH_DOMAINS = BASIC + ["-id", "synth1.interpro.tsv"]


def run(directory, *args, status=0):
    proc = subprocess.run(
        [sys.executable, "-m", "abaqs", *map(str, args)], cwd=directory,
        env=dict(os.environ, PYTHONPATH=str(ROOT)), text=True, capture_output=True,
    )
    assert proc.returncode == status, proc.stderr[-1600:]
    return proc


@pytest.fixture
def data(tmp_path):
    return shutil.copytree(DATA, tmp_path / "data")


def scores(text):
    return re.findall(r"^ABAQS score:\s*(\S+)", text, re.MULTILINE)


def test_first_value_across_aliases(data):
    proc = run(data, *WITH_DOMAINS, "--input-gff", "absent", "-ib", "C:50%",
               "--busco-data", "C:100%", "--output", "first", "-o", "last")
    assert scores((data / "first").read_text()) == ["0.2943", "0.3574"]
    assert not (data / "last").exists()
    assert not scores(proc.stdout)


@pytest.mark.parametrize("options", [
    ["-g", "1", "--gene-code", "oops"], ["-g", "1", "-g", "4294967297"],
    ["-g", "1_2"], ["-io", "nan"], ["-io", "0.25", "-io", "bad"],
    ["-md", "["], ["-md", "x", "--domains-protein-id-mapper", "["],
])
def test_invalid_values_fail_before_loading_even_if_unused(data, options):
    proc = run(data, *BASIC, *options, status=1)
    assert "Starting ABAQS" not in proc.stdout
    assert "Traceback" in proc.stderr


@pytest.mark.parametrize("pattern", ["", "^NO_MATCH$"])
def test_domains_need_named_groups_only_on_a_match(data, pattern):
    proc = run(data, *WITH_DOMAINS, "-md", pattern)
    assert scores(proc.stdout) == ["0.3612", "0.4501"]
    run(data, *WITH_DOMAINS, "-md", ".*", status=1)


@pytest.mark.parametrize("flag", ["-ip", "-id", "-is", "-ibf"])
def test_explicit_empty_path_is_not_omitted(data, flag):
    assert not scores(run(data, *BASIC, flag, "", status=1).stdout)


def test_upstream_prefix_and_extra_positional(data):
    proc = run(data, *BASIC, "--input-do", "synth1.interpro.tsv", "unused")
    assert scores(proc.stdout) == ["0.3567", "0.4450"]
    run(data, *BASIC, "--fix-internal", status=255)


@pytest.mark.parametrize("filename", ["summary.txt", "compleasm_copy.txt"])
def test_native_busco_regardless_of_filename(data, filename):
    shutil.copyfile(data / "short_summary.specific.synth_odb10.synth1.txt", data / filename)
    proc = run(data, *WITH_DOMAINS, "-ibf", filename)
    assert scores(proc.stdout) == ["0.3345", "0.4134"]


def test_compleasm_requires_explicit_selection(data):
    summary = data / "summary.txt"
    summary.write_text("S:80%, 80\nD:10%, 10\nN:100\n")
    proc = run(data, *BASIC, "--compleasm-summary", summary)
    assert "BUSCO complete factor:\t0.9000" in proc.stdout
    assert "BUSCO duplicated factor:\t0.0909" in proc.stdout
    # The native parser finds no BUSCO total, just as in Java v1.1.0.
    assert scores(run(data, *BASIC, "-ibf", summary).stdout) == ["NaN", "NaN"]
    for source in ("-ibf", "-ib", "-bcl"):
        run(data, *BASIC, "--compleasm-summary", summary, source, "unused", status=255)
    with pytest.raises(ValueError, match="either"):
        scoring.compute_abaqs(input_gff3="unused", busco_string="C:90%", compleasm_summary=str(summary))


def test_bare_attribute_extension_is_opt_in(data):
    native = run(data, *WITH_DOMAINS, "-mg", "attributes:proteinId")
    explicit = run(data, *WITH_DOMAINS, "--gff3-protein-id-attribute", "proteinId")
    assert scores(native.stdout) == scores(explicit.stdout) == ["0.3612", "0.4501"]
    run(data, *WITH_DOMAINS, "-mg", "proteinId", status=1)
    run(data, *WITH_DOMAINS, "-mg", "id", "--gff3-protein-id-attribute", "proteinId", status=255)


@pytest.mark.parametrize("verbose", [False, True])
def test_logging_and_creation_of_missing_verbose_folder(data, verbose):
    folder = data / "new" / "nested"
    proc = run(data, *BASIC, "-vo", folder, *(["-v"] if verbose else []))
    assert "Starting ABAQS version '1.1'" in proc.stdout
    assert "No domains file or Interpro command line specified, assuming no domains" in proc.stdout
    assert proc.stderr == ""
    for name in ("bins.tsv", "computations.tsv"):
        assert (folder / name).stat().st_size > 0
    separated = run(data, *BASIC, "--log-to-stderr")
    assert "|ABAQS|" in separated.stderr and "|ABAQS|" not in separated.stdout
    assert scores(separated.stdout) == scores(proc.stdout) == ["0.3612", "0.4501"]


def test_supplied_proteins_skip_unused_code_lookup(data):
    proc = run(data, *WITH_DOMAINS, "-ip", "synth1.proteins.fasta",
               "-mp", r"(\S+)\s.*->{1}", "-g", "999")
    assert scores(proc.stdout) == ["0.3567", "0.4450"]


def test_busco_uses_first_eligible_directory_entry(tmp_path, monkeypatch):
    folder = tmp_path / "busco" / "busco-output"
    folder.mkdir(parents=True)
    paths = []
    for label, count in [("other", 1), ("short_summary.specific.z", 50),
                         ("short_summary.specific.a", 100)]:
        path = folder / (label + ".txt")
        path.write_text(f"{count} Complete BUSCOs (C)\n0 Complete and duplicated BUSCOs (D)\n"
                        "100 Total BUSCO groups searched\n")
        paths.append(path)
    iterdir = Path.iterdir
    monkeypatch.setattr(Path, "iterdir", lambda self: iter(paths) if self == folder else iterdir(self))
    monkeypatch.setattr(scoring, "_run_external", lambda *args: None)
    assert scoring._run_busco_command("stub", str(tmp_path), {}, 70).complete == 0.5


def test_tied_overlap_is_stable_when_verbosity_changes(data):
    # Java v1.1.0 can return two different scores here. Insertion-ordered
    # FeatureTrack collections in a diagnostic Java build give these values.
    for mode in ([], ["-v"]):
        proc = run(data, "-ig", "tied1432.gff3", "-is", "synth1.fasta",
                   "-vo", "tables", "-og", "kept.gff3", *mode)
        assert scores(proc.stdout) == ["0.1755", "0.2748"]
        annotation = (data / "kept.gff3").read_text()
        assert re.findall(r"\tID=(mRNA_\d+);", annotation) == ["mRNA_1", "mRNA_4"]


def test_lenient_gff3_is_explicit(data):
    path = data / "synth1.embedded.gff3"
    path.write_text(path.read_text().replace("ID=gene_1;", "ID=gene_1;;", 1))
    assert "Cannot parse GFF3 attribute" in run(data, *BASIC, status=1).stderr
    assert scores(run(data, *BASIC, "--lenient-gff3-attributes").stdout) == ["0.3612", "0.4501"]


def test_empty_binning_requires_explicit_bounds():
    from abaqs.sequence import bin_collection_fixed_bin_size as bins

    with pytest.raises(IndexError):
        bins([], float, 5, 0, float("nan"))
    assert bins([], float, 5, 0, 5) == [((0, 5), []), ((5, 10), [])]


def test_stable_overlaps_cli_is_opt_in(data):
    # Move gene 1 after 2 and 3 to expose a different default grouping.
    path = data / "tied1432.gff3"
    head, *blocks = path.read_text().split("scaffold_1\tsynthetic\tgene\t")
    path.write_text(head + "".join("scaffold_1\tsynthetic\tgene\t" + blocks[i] for i in (3, 2, 0, 1)))
    args = ["-ig", path, "-is", "synth1.fasta"]
    assert scores(run(data, *args).stdout) == ["0.1755", "0.2268"]
    assert scores(run(data, *args, "--stable-overlaps").stdout) == ["0.1755", "0.2748"]
    run(data, *args, "--stable-overlaps", "--shuffle-seed", "0", status=255)
    run(data, *args, "--stable-over", status=255)


def test_strict_protein_ids_rejects_shared_null_before_outputs(data):
    args = WITH_DOMAINS + ["-ip", "synth1.proteins.fasta", "-mg", "attributes:missing"]
    assert scores(run(data, *args).stdout) == ["0.0472", "0.0677"]
    p = run(data, *args, "--strict-protein-ids", "-op", "out.fa", "-o", "out.tsv", status=255)
    assert "FASTA header 'mRNA_1'" in p.stderr and "-mp" in p.stderr
    assert not (data / "out.fa").exists() and not (data / "out.tsv").exists()


@pytest.mark.parametrize("args", [
    [], ["-ip", "synth1.proteins.fasta", "-mp", r"(\S+)\s.*->{1}"],
])
def test_strict_protein_ids_accepts_distinct_mappings(data, args):
    assert scores(run(data, *WITH_DOMAINS, *args, "--strict-protein-ids").stdout) == [
        "0.3567", "0.4450"]


@pytest.mark.parametrize("mapper,message", [
    ("attributes:missing", "no mapped protein ID"),
    ("seqid", "both map to protein ID"),
])
def test_strict_protein_ids_checks_translations(data, mapper, message):
    p = run(data, *BASIC, "-mg", mapper, "--strict-protein-ids", status=255)
    assert message in p.stderr and "-mg" in p.stderr


@pytest.mark.parametrize("fasta,message", [
    (">one\nMA\n>two\nMP\n", "both map to protein ID"),
    (">one\nMA\n", "no sequence for protein ID 'mRNA_2'"),
    (">one\n", "no sequence for protein ID 'mRNA_1'"),
])
def test_strict_protein_ids_rejects_collisions_missing_or_empty(data, fasta, message):
    (data / "custom.fa").write_text(fasta)
    p = run(data, *BASIC, "-ip", "custom.fa", "-mp", ".*->mRNA_1",
            "--strict-protein-ids", status=255)
    assert message in p.stderr
