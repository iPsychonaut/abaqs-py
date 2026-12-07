"""tests/parity/jgi_gff2_to_gff3.py: JGI GFF2 gene catalog to GFF3.

The GFF2 input is derived from the synthetic GFF3 fixture, so the converted
file can be checked against it: per protein the same exon, CDS and codon
features must come back, and abaqs-py must read the converted file.
"""
from __future__ import annotations

import importlib.util
import io
from pathlib import Path

import pytest

from abaqs.scoring import compute_abaqs

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "fixtures" / "data"
BUSCO = "C:99.3%[S:98.9%,D:0.4%],F:0.3%,M:0.4%,n:758"
JGI_MAPPER = "attributes:proteinId:.*->{0}"

_spec = importlib.util.spec_from_file_location("jgi_gff2_to_gff3", ROOT / "parity" / "jgi_gff2_to_gff3.py")
converter = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(converter)

SAMPLE = (
    'Scaf_1\tJGI\texon\t1151\t1449\t.\t-\t.\tname "MODEL_A"; transcriptId 411\n'
    'Scaf_1\tJGI\tCDS\t1436\t1449\t.\t-\t2\tname "MODEL_A"; proteinId 1; exonNumber 2\n'
    'Scaf_1\tJGI\tstop_codon\t1436\t1438\t.\t-\t0\tname "MODEL_A"\n'
    'Scaf_1\tJGI\texon\t1528\t2878\t.\t-\t.\tname "MODEL_A"; transcriptId 411\n'
    'Scaf_1\tJGI\tCDS\t1528\t1990\t.\t-\t0\tname "MODEL_A"; proteinId 1; exonNumber 1\n'
    'Scaf_1\tJGI\tstart_codon\t1988\t1990\t.\t-\t0\tname "MODEL_A"\n'
    'Scaf_1\tJGI\texon\t3178\t3821\t.\t+\t.\tname "fgenesh1_pg.1_#_2;x"; transcriptId 412\n'
    'Scaf_1\tJGI\tCDS\t3386\t3821\t.\t+\t0\tname "fgenesh1_pg.1_#_2;x"; proteinId 2; exonNumber 1\n'
)


def _convert_text(text: str) -> list:
    out = io.StringIO()
    converter.write_gff3(converter.read_models(text.splitlines(True)), out)
    return [line.split("\t") for line in out.getvalue().splitlines() if not line.startswith("#")]


def test_sample_model_layout():
    rows = _convert_text(SAMPLE)
    first = [row for row in rows
             if row[8].startswith(("ID=gene_1;", "ID=mRNA_1;")) or row[8].endswith(";Parent=mRNA_1")]
    assert [row[2] for row in first] == ["gene", "mRNA", "exon", "exon", "CDS", "CDS",
                                         "start_codon", "stop_codon"]
    gene, mrna = first[0], first[1]
    assert gene[3:5] == mrna[3:5] == ["1151", "2878"]
    assert mrna[6] == "-"
    assert mrna[8] == "ID=mRNA_1;Name=MODEL_A;Parent=gene_1;proteinId=1;transcriptId=411"
    # minus strand: transcript order is descending, phases are copied
    cds = [row for row in first if row[2] == "CDS"]
    assert [(row[3], row[4], row[7]) for row in cds] == [("1528", "1990", "0"), ("1436", "1449", "2")]
    assert {row[8] for row in cds} == {"ID=CDS_1;Parent=mRNA_1"}


def test_names_are_escaped():
    rows = _convert_text(SAMPLE)
    second = [row for row in rows if row[2] == "mRNA"][1]
    assert "Name=fgenesh1_pg.1_#_2%3Bx;" in second[8]
    assert second[8].endswith("proteinId=2;transcriptId=412")


@pytest.mark.parametrize("text, message", [
    ('Scaf_1\tJGI\tgene\t1\t9\t.\t+\t.\tname "A"\n', "unexpected feature type"),
    ('Scaf_1\tJGI\texon\t1\t9\t.\t+\t.\ttranscriptId 4\n', "no name attribute"),
    ('Scaf_1\tJGI\texon\t1\t9\t.\t+\t.\tname "A"\nScaf_2\tJGI\texon\t1\t9\t.\t+\t.\tname "A"\n',
     "more than one scaffold"),
    ('Scaf_1\tJGI\tCDS\t1\t9\t.\t+\t0\tname "A"; proteinId 1\n'
     'Scaf_1\tJGI\tCDS\t20\t29\t.\t+\t0\tname "A"; proteinId 2\n', "more than one proteinId"),
    ("Scaf_1 JGI exon 1 9 . + . name\n", "expected 9 tab-separated columns"),
])
def test_malformed_input_is_rejected(text, message):
    with pytest.raises(converter.ConversionError, match=message):
        converter.read_models(text.splitlines(True))


def _fixture_as_gff2() -> str:
    """The coding models of the GFF3 fixture written the way JGI writes GFF2."""
    mrna = {}       # mRNA id -> (proteinId, transcriptId)
    lines = []
    for line in (DATA / "synth1.gff3").read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        col = line.split("\t")
        attrs = dict(item.split("=", 1) for item in col[8].split(";"))
        if col[2] == "mRNA":
            if "proteinId" in attrs:     # JGI catalogs carry a proteinId on every model
                mrna[attrs["ID"]] = (attrs["proteinId"], attrs["transcriptId"])
        elif col[2] in converter.FEATURE_TYPES and attrs.get("Parent") in mrna:
            protein, transcript = mrna[attrs["Parent"]]
            extra = {"exon": f"; transcriptId {transcript}", "CDS": f"; proteinId {protein}"}.get(col[2], "")
            lines.append("\t".join(col[:8] + [f'name "model_{protein}"{extra}']))
    return "\n".join(lines) + "\n"


def _features_by_protein(rows) -> dict:
    protein_of, result = {}, {}
    for row in rows:
        attrs = dict(item.split("=", 1) for item in row[8].split(";"))
        if row[2] == "mRNA" and "proteinId" in attrs:
            protein_of[attrs["ID"]] = attrs["proteinId"]
    for row in rows:
        attrs = dict(item.split("=", 1) for item in row[8].split(";"))
        parent = attrs.get("Parent")
        if row[2] in converter.FEATURE_TYPES and parent in protein_of:
            result.setdefault(protein_of[parent], set()).add((row[0], row[2], row[3], row[4], row[6], row[7]))
    return result


def test_round_trip_of_the_fixture_keeps_every_feature():
    original = [line.split("\t") for line in (DATA / "synth1.gff3").read_text().splitlines()
                if line.strip() and not line.startswith("#")]
    expected = _features_by_protein(original)
    converted = _features_by_protein(_convert_text(_fixture_as_gff2()))
    # mRNAs of the fixture without exon, CDS or codon lines do not exist in GFF2
    expected = {protein: features for protein, features in expected.items() if features}
    assert converted == expected


def test_abaqs_reads_the_converted_fixture(tmp_path):
    gff2 = tmp_path / "synth1_GeneCatalog_genes.gff"
    gff2.write_text(_fixture_as_gff2())
    gff3 = tmp_path / "synth1.converted.gff3.gz"
    counts = converter.convert(gff2, gff3)
    assert counts["models"] > 70
    assert counts["models without proteinId"] == counts["models"] - counts["models with CDS"]

    result = compute_abaqs(str(gff3), input_scaffolds_fasta=str(DATA / "synth1.fasta"),
                           input_domains=str(DATA / "synth1.jgi_ipr.tab"),
                           gff3_protein_id_mapper=JGI_MAPPER, busco_string=BUSCO)
    # one gene with one mRNA per model; the fixture has TE models and isoforms
    assert result.before.total_proteins == counts["models with CDS"]
    assert result.before.proteins_with_domains > 0
    assert result.before.isoforms_count > 0
    assert result.after.total_proteins < result.before.total_proteins
