"""GFF3/GTF parsing and output at Java ABAQS v1.1.0 (d10ff7d)."""
import io

import pytest

from abaqs.sequence import GFF3Data, Gff3Record, GffParserSupport


@pytest.mark.parametrize("line", [
    "s1",
    "s1\tsrc",
    "s1\tsrc\tgene\t1",
    "s1\tsrc\tgene\t1\t2\t.\t+",
    "s1\tsrc\tgene\t1\t2\t.\t+\t\t",
])
def test_truncated_record_fails_even_if_missing_ids_are_allowed(line):
    with pytest.raises(ValueError, match="Exception while parsing"):
        GFF3Data.parse(io.StringIO(line + "\n"), accept_missing_id=True)


def test_unknown_gff_type_is_ignored_before_testing_remaining_columns(caplog):
    assert Gff3Record.from_line("s1\tsrc\twidget") is None
    assert "Unrecognized GFF record type:'widget'" in caplog.text


def test_unknown_gtf_type_stops_the_parse():
    with pytest.raises(ValueError, match="Unknown GTF record type"):
        Gff3Record.from_line('s1\tsrc\twidget\t1\t2\t.\t+\t.\tgene_id "g1"',
                             parser_support=GffParserSupport.gtf())


def test_empty_strand_fails_at_output_but_invalid_strand_fails_on_input():
    line = "s1\tsrc\tgene\t1\t2\t.\t{}\t.\tID=g1\n"
    with pytest.raises(ValueError, match="Illegal strand character"):
        GFF3Data.parse(io.StringIO(line.format("x")))
    record = GFF3Data.parse(io.StringIO(line.format(""))).records[0]
    assert record.strand is None
    for support in (GffParserSupport.gff(), GffParserSupport.gtf()):
        with pytest.raises(ValueError, match="empty strand"):
            record.write(io.StringIO(), support)


@pytest.mark.parametrize("score, expected", [
    (".", "."),
    ("-0.0", "0"),
    ("0.001", "0.001"),
    ("0.0001", "1.0E-4"),
    ("-0.00012345678901234567", "-1.2345678901234567E-4"),
    ("1e-9", "1.0E-9"),
    ("5e-324", "4.9E-324"),
    ("1e-323", "9.9E-324"),
    ("9999999", "9999999.0"),
    ("10000000", "1.0E7"),
    ("12000000", "1.2E7"),
    ("12345678.25", "1.234567825E7"),
    ("-1e23", "-1.0E23"),
    ("Infinity", "Infinity"),
    ("-Infinity", "-Infinity"),
])
def test_score_column_uses_java_21_decimal_notation(score, expected):
    line = f"s1\tsrc\tgene\t1\t2\t{score}\t+\t.\tID=g1\n"
    record = GFF3Data.parse(io.StringIO(line)).records[0]
    for support in (GffParserSupport.gff(), GffParserSupport.gtf()):
        output = io.StringIO()
        record.write(output, support)
        assert output.getvalue().split("\t")[5] == expected


@pytest.mark.parametrize("text", [".", "ID=g;;Name=x", "ID=g; Name=x", ";ID=g"])
def test_nonstandard_attributes_require_explicit_opt_in(text):
    with pytest.raises(ValueError, match="Cannot parse GFF3 attribute"):
        GffParserSupport.gff().parse_attributes(text)
    legacy = GffParserSupport(lenient_attributes=True)
    assert legacy.parse_attributes(text).get("ID") == (None if text == "." else "g")


def test_trailing_attribute_delimiters_are_ignored():
    assert GffParserSupport.gff().parse_attributes("ID=g;Name=x;;") == {"ID": "g", "Name": "x"}
