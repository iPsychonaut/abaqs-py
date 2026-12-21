"""Malformed GFF/GTF rows fail or are ignored as they are upstream."""
from __future__ import annotations

import io
import logging
import math

import pytest

from abaqs.sequence import GFF3Data, Gff3Record, Gff3Type, GffParserSupport, Strand


def _support(dialect):
    return GffParserSupport.gtf() if dialect == "gtf" else GffParserSupport.gff()


@pytest.mark.parametrize("dialect", ["gff", "gtf"])
@pytest.mark.parametrize("column_count", range(1, 8))
def test_recognized_short_records_fail(dialect, column_count):
    columns = ["s1", "src", "gene", "1", "90", ".", "+"][:column_count]
    line = "\t".join(columns)

    with pytest.raises(ValueError) as raised:
        GFF3Data.parse(io.StringIO(line + "\n"), _support(dialect))

    message = str(raised.value)
    assert "Malformed GFF/GTF record" in message
    assert f"found {column_count}" in message
    assert repr(line) in message


@pytest.mark.parametrize("dialect", ["gff", "gtf"])
@pytest.mark.parametrize("line,error", [
    ("s1\tsrc\tgene\tx", "Invalid position: 'x'"),
    ("s1\tsrc\tgene\t1\t2\t.\tx", "Illegal strand character: 'x'"),
])
def test_invalid_fields_take_precedence_over_missing_later_columns(dialect, line, error):
    with pytest.raises(ValueError) as raised:
        GFF3Data.parse(io.StringIO(line + "\n"), _support(dialect))
    assert error in str(raised.value)
    assert repr(line) in str(raised.value)


@pytest.mark.parametrize("dialect", ["gff", "gtf"])
@pytest.mark.parametrize("line,column_count", [
    ("\t\t", 0),
    ("s1\tsrc\t", 2),
    ("s1\tsrc\t\t", 2),
    ("s1\tsrc\tgene\t1\t90\t.\t+\t", 7),
])
def test_trailing_empty_fields_are_discarded(dialect, line, column_count):
    with pytest.raises(ValueError) as raised:
        GFF3Data.parse(io.StringIO(line + "\n"), _support(dialect))

    message = str(raised.value)
    assert "Malformed GFF/GTF record" in message
    assert f"found {column_count}" in message
    assert repr(line) in message


def test_interior_empty_fields_are_not_discarded():
    line = "s1\t\tgene\t1\t90\t\t+\t\tID=g1"
    data = GFF3Data.parse(io.StringIO(line + "\n"))

    assert len(data.records) == 1
    record = data.records[0]
    assert record.source == ""
    assert math.isnan(record.score)
    assert record.phase == -1
    assert record.attributes == {"ID": "g1"}


@pytest.mark.parametrize("dialect,line,expected_id,expected_type,expected_attributes", [
    ("gff", "s1\tsrc\tgene\t1\t90\t.\t+\t.\t", None, Gff3Type.gene, {}),
    ("gtf", "s1\tsrc\texon\t1\t90\t.\t+\t.\t", "exon_0", Gff3Type.exon, {}),
    ("gff", "s1\tsrc\tgene\t1\t90\t.\t+\t.\tID=g1\t\t", "g1", Gff3Type.gene, {"ID": "g1"}),
])
def test_valid_trailing_empty_fields_are_discarded(
        dialect, line, expected_id, expected_type, expected_attributes):
    record = Gff3Record.from_line(
        line, accept_missing_id=True, parser_support=_support(dialect))

    assert record is not None
    assert (record.id, record.type, record.attributes) == (
        expected_id, expected_type, expected_attributes)


@pytest.mark.parametrize("column_count", [3, 7, 9])
def test_unknown_gff_types_warn_and_skip(column_count, caplog):
    columns = ["s1", "src", "widget", "1", "90", ".", "+", ".", "ID=w1"]
    line = "\t".join(columns[:column_count])

    with caplog.at_level(logging.WARNING):
        data = GFF3Data.parse(io.StringIO(line + "\n"), GffParserSupport.gff())

    assert data.records == []
    assert [record.getMessage() for record in caplog.records] == [
        "Unrecognized GFF record type:'widget'",
        f"Ignored unrecognized GFF/GTF record: '{line}'",
    ]


@pytest.mark.parametrize("column_count", [3, 7, 9])
def test_unknown_gtf_types_fail_before_parsing_other_columns(column_count, caplog):
    # In Java v1.1.0 the GTF dialect switches on a null type before the
    # shared parser can issue the warnings used for GFF3.
    columns = ["s1", "src", "widget", "1", "90", ".", "+", ".", 'gene_id "g1";']
    line = "\t".join(columns[:column_count])
    with caplog.at_level(logging.WARNING), pytest.raises(ValueError) as raised:
        GFF3Data.parse(io.StringIO(line + "\n"), GffParserSupport.gtf())
    assert "Unknown GTF record type: 'widget'" in str(raised.value)
    assert repr(line) in str(raised.value)
    assert not caplog.records


def test_comments_and_empty_lines_still_warn_and_skip(caplog):
    with caplog.at_level(logging.WARNING):
        data = GFF3Data.parse(io.StringIO("# comment\n#\n\n"))

    assert data.records == []
    assert [record.getMessage() for record in caplog.records] == [
        "Ignored unrecognized GFF/GTF record: '# comment'",
        "Ignored unrecognized GFF/GTF record: '#'",
        "Ignored unrecognized GFF/GTF record: ''",
    ]


@pytest.mark.parametrize("dialect,line,accept_missing_id,expected_id,expected_type", [
    ("gff", "s1\tsrc\tgene\t1\t90\t.\t+\t.\tID=g1", False, "g1", Gff3Type.gene),
    ("gff", "s1\tsrc\tgene\t1\t90\t.\t+\t.", True, None, Gff3Type.gene),
    ("gtf", 's1\tsrc\ttranscript\t1\t90\t.\t+\t.\tgene_id "g1"; transcript_id "t1";',
     False, "t1", Gff3Type.mRNA),
])
def test_valid_records_are_unchanged(dialect, line, accept_missing_id, expected_id, expected_type):
    data = GFF3Data.parse(
        io.StringIO(line + "\n"), _support(dialect), accept_missing_id=accept_missing_id)

    assert len(data.records) == 1
    record = data.records[0]
    assert (record.id, record.seqid, record.source, record.type) == (
        expected_id, "s1", "src", expected_type)
    assert (record.start, record.end, record.strand, record.phase) == (1, 90, Strand.plus, -1)
    assert math.isnan(record.score)
