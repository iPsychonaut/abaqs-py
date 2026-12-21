"""Protein ID and FASTA regressions against Java ABAQS v1.1.0."""
import logging
from pathlib import Path

import pytest

from abaqs import scoring


DATA = Path(__file__).parent / "fixtures" / "data"


def test_numeric_tokens_follow_java_and_use_no_decimal_conversion():
    # Java compares String tokens as UTF-16 code units and recognizes ASCII
    # digits only. A supplementary character sorts below U+E000 in UTF-16.
    huge = "t" + "9" * 4301
    expected = [".a", "1", "T2", "p15", "p١٢", "t2", "t9223372036854775808",
                huge, "\U00010000", "\ue000"]
    assert sorted(reversed(expected), key=scoring._natural_compare_key) == expected
    # Verbose isoform output folds case before splitting the numeric tokens.
    assert sorted([huge, "T10", "t2"], key=scoring._natural_key) == ["t2", "T10", huge]
    assert scoring._natural_key("T01") == scoring._natural_key("t1")


@pytest.mark.parametrize("remove", ["none", "all"])
def test_fasta_sort_and_equal_numeric_tokens(tmp_path, remove):
    # Use the same map size as the real fixture. In this Java hash table p1
    # precedes p01 despite the insertion order and their equal numeric keys.
    source = tmp_path / "input.faa"
    huge = "q" + "9" * 4301
    one = "q" + "0" * 4302 + "1"
    ids = ["p01", "p1", "1", ".a", "p١٢", "p15", "p22", huge, one, "q4", "p000"]
    original = (DATA / "synth1.proteins.fasta").read_text()
    source.write_text(original.rstrip() + "\n" + "".join(f">{i}\nMA*\n" for i in ids),
                      encoding="utf-8")
    mapper = scoring._make_fasta_protein_id_mapper(r"(\S+)\s.*->{1}")
    proteins = scoring._load_proteins_fasta(str(source), mapper)
    out = tmp_path / "output.faa"
    scoring._dump_fasta(proteins, str(out), 70, remove)
    observed = [(name, seq) for name, _, seq in scoring._read_fasta_records(str(out))
                if name in ids]
    expected = [".a", "1", "p000", "p1", "p01", "p15", "p22", "p١٢", one, "q4", huge]
    assert observed == [(name, "MA" if remove == "all" else "MA*") for name in expected]


def test_fasta_keeps_last_unmatched_record(tmp_path):
    source = tmp_path / "input.faa"
    source.write_text(">orphan1\nMK\n>mapped proteinId=42\nMG\n>orphan2\nMA\n")
    proteins = scoring._load_proteins_fasta(str(source), scoring._make_fasta_protein_id_mapper())
    assert set(proteins) == {"42", None}
    assert proteins[None].protein_id == "orphan2"
    output = tmp_path / "out.faa"
    scoring._dump_fasta(proteins, str(output), 70)
    assert output.read_text() == ">mapped proteinId=42\nMG\n>orphan2\nMA\n"


@pytest.mark.parametrize("ext, expected", [
    ("gff3", ("0.0472", "0.0677")),   # cached layout
    ("gtf", ("0.0467", "0.0691")),    # tree traversal
])
def test_missing_mappers_share_java_null_key(ext, expected, tmp_path):
    output = tmp_path / "out.faa"
    result = scoring.compute_abaqs(
        str(DATA / f"synth1.{ext}"),
        input_scaffolds_fasta=str(DATA / "synth1.fasta"),
        input_domains=str(DATA / "synth1.interpro.tsv"),
        input_proteins_fasta=str(DATA / "synth1.proteins.fasta"),
        gff3_protein_id_mapper="attributes:missing",
        output_proteins_fasta=str(output),
    )
    assert tuple(f"{p.abaqs_score:.4f}" for p in (result.before, result.after)) == expected
    assert [name for name, _, _ in scoring._read_fasta_records(str(output))] == ["mRNA_76c"]


def test_optional_domain_mapper_groups(tmp_path, caplog):
    source = tmp_path / "domains.tsv"
    source.write_text("PF00001\n")
    pattern = scoring.compile_java_regex(r"(?<id>mRNA_1)?(?<domain>PF\d+)")
    with caplog.at_level(logging.INFO):
        assert scoring._load_domains(str(source), pattern, True) == ({None: ["pf00001"]}, 1, 0)
    assert "Added domain 'pf00001' to protein 'null'" in caplog.messages
    pattern = scoring.compile_java_regex(r"(?<id>\w+)(?<domain>PF\d+)?")
    with pytest.raises(ValueError, match="without a domain"):
        scoring._load_domains(str(source), pattern)
