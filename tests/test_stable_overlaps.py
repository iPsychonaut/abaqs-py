"""The opt-in ordering policy must survive permutations of complete model blocks."""
from itertools import permutations
from pathlib import Path
import re
from types import SimpleNamespace

import pytest

from abaqs import scoring
from abaqs.sequence import GffParserSupport, parse_gff3_file

DATA = Path(__file__).resolve().parent / "fixtures" / "data"


def _reorder(tmp_path, order, fmt):
    source = DATA / "tied1432.gff3"
    lines = source.read_text().splitlines(keepends=True)
    blocks = {}
    header = []
    for line in lines:
        if line.startswith("#"):
            header.append(line)
            continue
        if "\tgene\t" in line:
            key = line.rstrip().split("ID=gene_")[1]
            blocks[key] = []
        blocks[key].append(line)
    path = tmp_path / "input.gff3"
    path.write_text("".join(header + [line for key in order for line in blocks[key]]))
    if fmt == "gtf":
        gff = parse_gff3_file(str(path), GffParserSupport.gff())
        path = path.with_suffix(".gtf")
        with path.open("w") as out:
            gff.write_all(out, parser_support=GffParserSupport.gtf())
    return path


@pytest.mark.parametrize("fmt", ["gff3", "gtf"])
@pytest.mark.parametrize("verbose", [False, True], ids=["quiet", "verbose"])
def test_block_order_does_not_change_stable_decisions(tmp_path, fmt, verbose):
    for order in permutations("1234"):
        path = _reorder(tmp_path, order, fmt)
        out = tmp_path / "kept.gff3"
        result = scoring.compute_abaqs(
            str(path), str(DATA / "synth1.fasta"), stable_overlaps=True,
            verbose=verbose, verbose_output_folder=str(tmp_path) if verbose else None,
            output_gff=str(out))
        assert result.before.isoform_groups == {"mRNA_1": ["mRNA_2", "mRNA_3"]}, order
        assert result.after.isoform_groups == {}, order
        assert sorted(result.removed_mrna_ids) == ["mRNA_2", "mRNA_3"], order
        assert f"{result.before.abaqs_score:.4f}" == "0.1755", order
        assert f"{result.after.abaqs_score:.4f}" == "0.2748", order
        # Preserve the input order when writing the surviving records.
        assert re.findall(r"\tID=mRNA_(\d+);", out.read_text()) == [
            key for key in order if key in "14"], order


def test_nested_fallback_uses_the_same_order(tmp_path, monkeypatch):
    monkeypatch.setattr(scoring, "_read_layout", lambda gff: None)
    monkeypatch.setattr(scoring, "_mrnas_for_tracks", lambda gff: None)
    result = scoring.compute_abaqs(str(_reorder(tmp_path, "2314", "gff3")),
                                   str(DATA / "synth1.fasta"), stable_overlaps=True)
    assert result.before.isoform_groups == {"mRNA_1": ["mRNA_2", "mRNA_3"]}


def test_stable_ids_have_a_total_order():
    ids = ["tx2", "tx02", "TX2", "tx10"]
    for order in permutations(ids):
        models = [SimpleNamespace(id=x) for x in order]
        assert [r.id for r in scoring._stable_track_order(models)] == ["TX2", "tx02", "tx2", "tx10"]
        assert tuple(r.id for r in models) == order


@pytest.mark.parametrize("option", ["stable_overlaps", "strict_protein_ids"])
def test_duplicate_transcript_rejected_before_losing_children(tmp_path, option):
    path = _reorder(tmp_path, "1234", "gff3")
    path.write_text(path.read_text().replace("mRNA_2", "mRNA_1"))
    with pytest.raises(scoring.ErrorExitException, match="unique, nonempty"):
        scoring.compute_abaqs(str(path), str(DATA / "synth1.fasta"), **{option: True})


def test_stable_mode_conflicts_even_with_seed_zero():
    with pytest.raises(ValueError, match="shuffle_seed"):
        scoring.compute_abaqs("unused", stable_overlaps=True, shuffle_seed=0)


def test_stable_mode_includes_equal_length_tiebreaker():
    args = (str(DATA / "synth1.gff3"), str(DATA / "synth1.fasta"))
    result = scoring.compute_abaqs(*args, stable_overlaps=True)
    for i in (62, 64, 66, 68):
        assert result.before.isoform_groups[f"mRNA_{i}"] == [f"mRNA_{i + 1}"]
