"""Regression cases for Java ABAQS v1.1.0 ID and domain mappers."""
from types import SimpleNamespace

import pytest

from abaqs import scoring


@pytest.mark.parametrize("definition,expected", [
    ("id", "m1"), ("seqid", "s1"), ("source", "src"), ("attributes", "42"),
    ("attributes:id", "other"), ("attributes:proteinId", "42"),
    ('attributes:Name:"ref:(.*)->{1}"', "m1"),
])
def test_bare_mapper_columns_take_precedence_over_attributes(definition, expected):
    record = SimpleNamespace(id="m1", seqid="s1", source="src", attributes={
        "id": "other", "seqid": "other", "source": "other", "attributes": "other",
        "proteinId": "42", "Name": "ref:m1",
    })
    assert scoring._make_gff3_protein_id_mapper(definition)(record) == expected


def test_attribute_without_column_is_invalid():
    with pytest.raises(ValueError, match="proteinId"):
        scoring._make_gff3_protein_id_mapper("proteinId")


def test_domain_mapper_with_quoted_analysis_name(tmp_path):
    data = tmp_path / "domains.tsv"
    data.write_text("m1\tPfam\tPF00123\nm2\tSMART\tPF00123\n")
    pattern = scoring.compile_java_regex(r"(?<id>\S+)\t\QPfam\E\t(?<domain>PF\d+)")
    assert scoring._load_domains(str(data), pattern) == ({"m1": ["pf00123"]}, 1, 1)


def test_quoted_literals_do_not_become_groups_or_backreferences():
    p = scoring.compile_java_regex(r"(?<id>\w+)\Q(?<name>.)\k<id>\E\k<id>\z")
    assert p.groupindex == {"id": 1}
    assert p.fullmatch(r"abc(?<name>.)\k<id>abc")
    assert not p.fullmatch(r"abc(?<name>.)\k<id>xyz")
    assert scoring.compile_java_regex(r"\\Q[0-9]").fullmatch(r"\Q3")
    assert scoring.compile_java_regex(r"\Q.[x]*").fullmatch(".[x]*")


@pytest.mark.parametrize("definition,text,expected", [
    ("É<<CI->{0}", "é", None),
    ("É<<CI,UC->{0}", "é", "é"),
    (r"É\w<<CASE_INSENSITIVE UNICODE_CASE->{0}", "éα", None),
    (r"É\w<<CI;UN->{0}", "éα", "éα"),
    (r"(\w+)\d<<UNICODE_CHARACTER_CLASS->{1}", "β١", "β"),
    ("a.b->{0}", "a\u2028b", None),
    ("a.b<<UL->{0}", "a\u2028b", "a\u2028b"),
    ("a.b<<UNIX_LINES->{0}", "a\nb", None),
    ("a.b<<DA->{0}", "a\nb", "a\nb"),
    ("(é)<<CE->{1}", "e\u0301", "e\u0301"),
    ("(e\u0301)<<CANON_EQ->{1}", "é", "é"),
    (r"\Qx.y\E<<LI->{0}", r"\Qx.y\E", r"\Qx.y\E"),
    (r"(?U)(?<name>\w+)->{name}", "β", "β"),
    # Java CE expands the pattern. Normalizing the input would change the
    # width of wildcards and the substrings returned by adjacent groups.
    ("(.)<<CE->{1}", "é", "é"),
    ("(.)<<CE->{1}", "e\u0301", None),
    ("(..)<<CE->{1}", "é", None),
    ("(.)(.)<<CE->{1}|{2}", "e\u0301", "e|\u0301"),
    ("é<<LI,CE->{0}", "e\u0301", None),
    ("é<<LI,CE->{0}", "é", "é"),
    (r"\Qé\E<<CE->{0}", "é", None),
    (r"\Qé\E<<CE->{0}", "(?:é|e\u0301)", "(?:é|e\u0301)"),
    # Negated predicates must be checked again on every repetition.
    (r"[^\wé]+<<CI,UC->{0}", "ΔA", None),
    (r"[^\wé]+<<CI,UC->{0}", "ΔΔ", "ΔΔ"),
    (r"[\W_]+<<UN->{0}", "_\u0301", None),
    (r"a\Z\r\n->{0}", "a\r\n", "a\r\n"),
    (r"a\z\r\n->{0}", "a\r\n", None),
    (r"^<<ML->{0}", "", None),
    (r"\B->{0}", "", ""),
    (r"\Q^.$\E<<ML,DA->{0}", "^.$", "^.$"),
])
def test_pattern_transformer_flags(definition, text, expected):
    assert scoring._compile_pattern_transformer(definition)(text) == expected


@pytest.mark.parametrize("definition,text,expected", [
    ("(?<id>[^é])<<CE->{id}", "é", None),
    ("(?<id>[^é])<<CE->{id}", "e", "e"),
    ("(?<id>[^é])<<CE->{id}", "a\u0308", "a\u0308"),
    ("[^é]+<<CANON_EQ->{0}", "ae\u0301b", None),
    ("[^é].<<CE->{0}", "e\u0301", None),
    ("[e].<<CE->{0}", "e\u0301", None),
    ("[^x]+<<CE->{0}", "q\u0301", None),
    ("[^x]+<<CE->{0}", "\r\n", None),
    ("[^x]+<<CE->{0}", "🇦🇧", None),
    ("[^x]+<<CE->{0}", "\u0600a", None),   # Prepend
    ("[^x]+<<CE->{0}", "a\u102b", "a\u102b"),  # spacing mark exception
    ("[^x]+<<CE->{0}", "\u200b\u0301", "\u200b\u0301"),  # format control
    ("[^x]+<<CE->{0}", "a\u200d", None),   # zero-width joiner
    ("[é-ü]<<CE->{0}", "é", "é"),
    ("[é-ü]<<CE->{0}", "u\u0308", "u\u0308"),
    ("[é-ü]<<CE->{0}", "E\u0301", None),
    ("[é-ü]<<CI,CE->{0}", "E\u0301", None),
    ("[é-ü]<<CI,UC,CE->{0}", "E\u0301", "E\u0301"),
    ("[a-ž]<<CE->{0}", "o\u0302", "o\u0302"),
    ("[^é-ü]<<CE->{0}", "o\u0302", None),
    ("[^é-ü]<<CE->{0}", "a\u0308", "a\u0308"),
    (r"[^\u00e9]<<CE->{0}", "e\u0301", None),
    (r"[\xE9-\x{FC}]<<CE->{0}", "o\u0302", "o\u0302"),
    (r"[e\u0301]<<CE->{0}", "é", None),
    (r"[e\u0301]<<CE->{0}", "\u0301", "\u0301"),
    (r"[\w]<<CE->{0}", "e\u0301", None),
    (r"[\w]<<UN,CE->{0}", "e\u0301", "e\u0301"),
    ("(?<a>[é-ü]+)(.)<<CE->{a}|{2}", "e\u0301üx", "e\u0301ü|x"),
    ("([é-ü])+<<CE->{1}", "üe\u0301", "e\u0301"),
    ("([üǜ])(.*)<<CE->{1}|{2}", "u\u0308\u0300", "u\u0308\u0300|"),
    ("([üǜ])(.)<<CE->{1}|{2}", "u\u0308\u0300", "u\u0308|\u0300"),
    ("[ǜ]<<CE->{0}", "ü\u0300", "ü\u0300"),
    ("[ǜ]<<CE->{0}", "u\u0300\u0308", None),
    ("[ḉ]<<CE->{0}", "c\u0301\u0327", "c\u0301\u0327"),
    ("[가-힣]<<CE->{0}", "각", "각"),
    ("[가-힣]<<CE->{0}", "각", "각"),
])
def test_canonical_class_matches_original_spans(definition, text, expected):
    """JDK 21 applies the predicate to NFC, then captures the original text."""
    assert scoring._compile_pattern_transformer(definition)(text) == expected
