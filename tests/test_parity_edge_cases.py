"""Focused upstream-v1.1.0 parity regressions for sorting and mapper flags."""
from __future__ import annotations

import pytest

from abaqs import scoring


# ---------------------------------------------------------------------------
# TextHelper.compareStringAndNumbers
# ---------------------------------------------------------------------------


def test_natural_sort_uses_arbitrary_precision_integer_tokens():
    long_max = "id9223372036854775807"
    long_max_plus_one = "id9223372036854775808"
    thirty_digits = "id123456789012345678901234567890"
    thirty_digits_plus_one = "id123456789012345678901234567891"
    ids = [thirty_digits_plus_one, long_max_plus_one,
           thirty_digits, long_max]
    assert sorted(ids, key=scoring._natural_compare_key) == [
        long_max, long_max_plus_one, thirty_digits, thirty_digits_plus_one,
    ]
    # Also exceed CPython's default 4,300-digit int/string conversion limit.
    assert scoring._natural_compare("9" * 5000, "1" + "0" * 5000) < 0


def test_natural_sort_compares_unlike_token_types_lexically():
    # At the first token Java compares "10" with "-", "!" and "2" as
    # strings unless both tokens are numbers. It does not rank numbers first.
    assert sorted(["10", "-2", "!3", "2"],
                  key=scoring._natural_compare_key) == ["!3", "-2", "2", "10"]


def test_natural_sort_handles_mixed_tokens_and_canonical_number_text():
    ids = ["p2x10", "p02x2", "p2", "p2x"]
    assert sorted(ids, key=scoring._natural_compare_key) == [
        "p2", "p2x", "p02x2", "p2x10",
    ]
    # BigInteger.toString() is used for mixed-type lexical comparisons, and
    # equal BigInteger values compare equally even with different leading 0s.
    assert scoring._natural_compare("gene0002", "gene2") == 0


def test_natural_sort_uses_java_utf16_string_order():
    # Java compares the non-BMP character's high surrogate (0xD83D) before
    # U+E000; comparing Python code points would give the opposite result.
    assert scoring._natural_compare("\U0001f600", "\ue000") < 0


def test_natural_sort_ignore_case_matches_isoform_log_comparator():
    assert sorted(["RNA10", "rna2", "RNA1"], key=scoring._natural_key) == [
        "RNA1", "rna2", "RNA10",
    ]


# ---------------------------------------------------------------------------
# PatternTransformer flags UN / UC / UL / CE
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("flag", ["UN", "UNICODE_CHARACTER_CLASS"])
def test_unicode_character_class_flag_accepts_upstream_unicode_id(flag):
    definition = r"(?<id>\w+) null<<%s->{id}" % flag
    mapper = scoring._make_fasta_protein_id_mapper(definition)
    # Java's default \w is ASCII; UN enables its Unicode character class.
    assert scoring._make_fasta_protein_id_mapper(
        r"(?<id>\w+) null->{id}")("gène_１２", None) is None
    assert mapper("gène_１２", None) == "gène_１２"


def test_unicode_character_class_implies_unicode_case():
    transform = scoring._compile_pattern_transformer(
        r"(?<id>δ\d+)<<CI,UN->{id}")
    assert transform("Δ１２") == "Δ１２"


@pytest.mark.parametrize("character", ["\u0301", "\u203f", "\u200c"])
def test_java_unicode_word_includes_marks_connectors_and_join_controls(character):
    # Directly confirmed with Pattern.UNICODE_CHARACTER_CLASS on OpenJDK 21.
    for pattern in (r"\w", r"[\w]"):
        transform = scoring._compile_pattern_transformer(pattern + "<<UN->{0}")
        assert transform(character) == character
    assert scoring._compile_pattern_transformer(r"[^\w]<<UN->{0}")(character) is None
    assert scoring._compile_pattern_transformer(r"[\W]<<UN->{0}")(character) is None
    assert scoring._compile_pattern_transformer(r"[^\W]<<UN->{0}")(character) == character


def test_java_unicode_word_excludes_other_numbers():
    # Python re accepts superscript two as \w; Java's Alphabetic+Nd formula does not.
    assert scoring._compile_pattern_transformer(r"\w<<UN->{0}")("\u00b2") is None
    assert scoring._compile_pattern_transformer(r"[^\w]<<UN->{0}")("\u00b2") == "\u00b2"


def test_java_unicode_word_boundaries_use_the_same_word_class():
    assert scoring._compile_pattern_transformer(
        "A\\b\u0301<<UN->{0}")("A\u0301") is None
    assert scoring._compile_pattern_transformer(
        "A\\B\u0301<<UN->{0}")("A\u0301") == "A\u0301"


@pytest.mark.parametrize("character, accepted", [
    ("\u001c", False),             # Python whitespace, not Java IsWhite_Space
    ("\u0085", True),
    ("\u2028", True),
    ("\u2029", True),
])
def test_java_unicode_space_is_exact_is_white_space(character, accepted):
    for pattern in (r"\s", r"[\s]"):
        transform = scoring._compile_pattern_transformer(pattern + "<<UN->{0}")
        assert (transform(character) is not None) is accepted
    for pattern in (r"[^\s]", r"[\S]"):
        complement = scoring._compile_pattern_transformer(pattern + "<<UN->{0}")
        assert (complement(character) is not None) is not accepted


@pytest.mark.parametrize("flag", ["UC", "UNICODE_CASE"])
def test_unicode_case_fold_requires_case_insensitive(flag):
    definition = r"(?<id>δ)<<CI,%s->{id}" % flag
    transform = scoring._compile_pattern_transformer(definition)
    assert transform("Δ") == "Δ"
    assert scoring._compile_pattern_transformer(
        r"(?<id>δ)<<CI->{id}")("Δ") is None
    # UC only changes case folding when Java CASE_INSENSITIVE is also set.
    assert scoring._compile_pattern_transformer(
        r"(?<id>δ)<<%s->{id}" % flag)("Δ") is None


def test_unicode_case_does_not_enable_unicode_character_classes():
    transform = scoring._compile_pattern_transformer(
        r"(?<id>é\w)<<CI,UC->{id}")
    assert transform("ÉA") == "ÉA"
    assert transform("Éé") is None

    bracketed = scoring._compile_pattern_transformer(
        r"(?<id>[\w])<<CI,UC->{id}")
    assert bracketed("A") == "A"
    assert bracketed("K") is None       # Kelvin sign is not in ASCII \w
    mixed = scoring._compile_pattern_transformer(
        r"(?<id>[\wé])<<CI,UC->{id}")
    assert mixed("É") == "É"
    assert mixed("K") is None
    negated = scoring._compile_pattern_transformer(
        r"(?<id>[^\wé])<<CI,UC->{id}")
    assert negated("Δ") == "Δ"
    assert negated("A") is None
    assert negated("É") is None
    assert negated("\n") == "\n"


_JAVA_LINE_TERMINATORS = ["\n", "\r", "\u0085", "\u2028", "\u2029"]


@pytest.mark.parametrize("line_terminator", _JAVA_LINE_TERMINATORS)
def test_default_dot_excludes_every_java_line_terminator(line_terminator):
    assert scoring._compile_pattern_transformer(r"(?<id>.)->{id}")(line_terminator) is None


@pytest.mark.parametrize("flag", ["UL", "UNIX_LINES"])
@pytest.mark.parametrize("line_terminator", ["\r", "\u0085", "\u2028", "\u2029"])
def test_unix_lines_treats_only_lf_as_a_line_terminator(flag, line_terminator):
    transform = scoring._compile_pattern_transformer(
        r"(?<id>.)<<%s->{id}" % flag)
    assert transform(line_terminator) == line_terminator
    assert transform("\n") is None


@pytest.mark.parametrize("escape, line_terminator", [
    (r"\n", "\n"), (r"\r", "\r"), (r"\u0085", "\u0085"),
    (r"\u2028", "\u2028"), (r"\u2029", "\u2029"),
])
def test_default_and_ul_dollar_recognize_different_final_terminators(escape, line_terminator):
    default = scoring._compile_pattern_transformer("a$" + escape + "->{0}")
    unix = scoring._compile_pattern_transformer("a$" + escape + "<<UL->{0}")
    original = "a" + line_terminator
    assert default(original) == original
    assert unix(original) == (original if line_terminator == "\n" else None)


@pytest.mark.parametrize("line_terminator", _JAVA_LINE_TERMINATORS)
def test_default_and_ul_multiline_caret_recognize_different_terminators(line_terminator):
    default = scoring._compile_pattern_transformer(r".*^a<<DA,ML->{0}")
    unix = scoring._compile_pattern_transformer(r".*^a<<DA,ML,UL->{0}")
    original = line_terminator + "a"
    assert default(original) == original
    assert unix(original) == (original if line_terminator == "\n" else None)


def test_default_multiline_caret_treats_crlf_as_one_terminator():
    transform = scoring._compile_pattern_transformer(r".*^a<<DA,ML->{0}")
    assert transform("\r\na") == "\r\na"
    between_cr_and_lf = scoring._compile_pattern_transformer(r".*^\n<<DA,ML->{0}")
    assert between_cr_and_lf("\r\n") is None


def test_default_dollar_treats_crlf_as_one_final_terminator():
    assert scoring._compile_pattern_transformer(r"a$\r\n->{0}")("a\r\n") == "a\r\n"
    assert scoring._compile_pattern_transformer(r"a$\r\n<<UL->{0}")("a\r\n") is None


def test_multiline_caret_does_not_match_after_a_final_terminator():
    assert scoring._compile_pattern_transformer(r".*^<<DA,ML->{0}")("\n") is None
    assert scoring._compile_pattern_transformer(r".*^<<DA,ML,UL->{0}")("\n") is None


@pytest.mark.parametrize("flag", ["CE", "CANON_EQ"])
@pytest.mark.parametrize("pattern, value", [
    ("\u00e9", "e\u0301"),       # composed pattern, decomposed input
    ("e\u0301", "\u00e9"),       # decomposed pattern, composed input
])
def test_canonical_equivalence_preserves_original_captures(flag, pattern, value):
    transform = scoring._compile_pattern_transformer(
        "pre(?<id>" + pattern + ")post<<" + flag + "->{0}|{id}")
    original = "pre" + value + "post"
    # Group zero and the named group both slice the original input, not its
    # normalized form. Matcher.matches() semantics still reject a suffix.
    assert transform(original) == original + "|" + value
    assert transform(original + "x") is None


def test_canonical_equivalence_preserves_group_numbers_and_quantifiers():
    transform = scoring._compile_pattern_transformer(
        "(a)(?<letter>é)+<<CE->{1}|{2}|{0}")
    value = "a" + "e\u0301" * 2
    # NFD expansion adds noncapturing groups only: a is still group 1 and the
    # last repeated é is still group 2. '+' applies to the whole canonical unit.
    assert transform(value) == "a|e\u0301|" + value


@pytest.mark.parametrize("escaped", [r"\u00E9", r"\xE9", r"\x{E9}"])
def test_canonical_equivalence_distinguishes_escaped_literals_and_class_members(escaped):
    # v1.1.0 PatternTransformer on JDK 21 normalizes the regex source
    # before parsing a hex escape. Character classes apply CE separately.
    transform = scoring._compile_pattern_transformer(
        "(?<id>" + escaped + ")<<CE->{0}|{id}")
    assert transform("e\u0301") is None
    assert transform("é") == "é|é"
    bracketed = scoring._compile_pattern_transformer(
        "(?<id>[" + escaped + "])<<CE->{0}|{id}")
    assert bracketed("e\u0301") == "e\u0301|e\u0301"
    assert bracketed("é") == "é|é"


def test_canonical_equivalence_ascii_behavior_is_unchanged():
    transform = scoring._compile_pattern_transformer(
        r"(a+)(?<number>\d*)<<CE->{1}|{2}|{0}")
    assert transform("aaa123") == "aaa|123|aaa123"
    assert transform("aaaé") is None


def test_canonical_equivalence_expands_simple_positive_classes():
    transform = scoring._compile_pattern_transformer(
        "(?<id>[éx])<<CE->{id}")
    assert transform("e\u0301") == "e\u0301"
    assert transform("é") == "é"
    assert transform("x") == "x"


@pytest.mark.parametrize("pattern", ["[é-]", "[-é]"])
def test_canonical_equivalence_allows_literal_hyphens(pattern):
    transform = scoring._compile_pattern_transformer(
        "(?<id>" + pattern + ")<<CE->{id}")
    assert transform("e\u0301") == "e\u0301"
    assert transform("-") == "-"


def test_canonical_equivalence_allows_unrelated_ranges():
    transform = scoring._compile_pattern_transformer(
        "(?<id>[a-zé])<<CE->{id}")
    assert transform("e\u0301") == "e\u0301"
    assert transform("q") == "q"


@pytest.mark.parametrize("pattern,accepted,rejected", [
    ("[^é]", "u\u0308", "e\u0301"),
    ("[é-ü]", "o\u0308", "a\u0308"),
])
def test_canonical_equivalence_complements_and_ranges(pattern, accepted, rejected):
    transform = scoring._compile_pattern_transformer(pattern + "<<CE->{0}")
    assert transform(accepted) == accepted
    assert transform(rejected) is None
