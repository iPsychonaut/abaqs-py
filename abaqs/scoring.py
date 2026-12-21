"""Core ABAQS scoring pipeline and BUSCO summary parsing.

Parity target: upstream mycocosm-lbl/abaqs v1.1.0 (d10ff7d, 2026-12-18).

Mirrors:
  org.mycocosm.abaqs.main.ABAQS#processInput  (orchestration and factors)
  org.mycocosm.abaqs.main.ABAQSData           (composite score)
  org.mycocosm.abaqs.main.BuscoData           (BUSCO summary parsing)
  org.mycocosm.abaqs.main.GeneRecord          (per-mRNA record)
  org.mycocosm.abaqs.main.MapperDefinitionsFactory (mapper helpers)
  org.mycocosm.framework.text.PatternTransformer   (mapper pattern syntax)
  org.mycocosm.abaqs.main.PfamDomain          (plain lower-case strings here)

Public entry points:
    compute_abaqs(...)   returns ABAQSResult (before and after filtering)
    composite_score(...) pure function for the ABAQS formula
    print_result(...)    two-block result table in the upstream format

Upstream behaviour that is reproduced on purpose (see PARITY_REPORT.md):
  - The incomplete-gene test does not flag internal stop codons: its loop
    tests the first residue, so it only fires for a protein that begins
    with a stop codon. The correction is ``fix_internal_stops=True``
    (``--fix-internal-stops``).
  - All factors divide by the number of gene records.
  - BUSCO strings without ``%`` are still divided by 100. The correction is
    available with ``fix_busco_counts=True`` (``--fix-busco-counts``).
  - An isoform group that never merges with another one (for example two
    non-overlapping mRNAs of one gene) counts as one group per mRNA.
  - The longest member of an isoform group is chosen with a stable sort over
    the iteration order of a Java ``HashSet``. That order is emulated from
    the mRNA ids (see ``_JavaHashSet``). ``fix_isoform_ties=True``
    (``--fix-isoform-ties``) breaks ties by mRNA id instead.
  - An mRNA without CDS takes part in the isoform overlap mapping with an
    empty span and can hide an overlapping pair. ``fix_zero_cds=True``
    (``--fix-zero-cds``) leaves such mRNAs out of isoform detection.
  - Sums over Java ``HashMap`` contents run in the emulated iteration order,
    so intermediate values agree to the last bit in the normal case.
  - Numbers are printed like Java ``%.4f`` (round half up on the shortest
    decimal representation).

Where upstream stops with an exception:
  - A gene record without a protein, or an isoform candidate that is not a
    gene record: this port raises ``ValueError`` and names the record.

Python-only extensions (outside the parity set):
  - compleasm support: ``BuscoData.of_compleasm_file`` parses compleasm's
    ``summary.txt``; ABAQS uses ``complete = S + D``.
  - Auto-discovery and auto-run, only with ``busco_auto_run=True``
    (``--busco-auto-run``): when neither --busco-data, --busco-data-file nor
    --busco-command-line is given, ABAQS looks for
    ``<basename>_<lineage>_compleasm/summary.txt`` and
    ``<basename>_<lineage>_busco/short_summary*.txt`` beside the
    --input-scaffolds-fasta (EGAP layout). If nothing is found it tries to
    run ``compleasm run``, then ``busco``. On failure it warns and uses
    ``complete=1.0, duplicated=0.0``. It is off by default, so missing BUSCO
    data gives the upstream result.
  - Use --gff3-protein-id-attribute to request a named attribute directly.
"""

from __future__ import annotations

import functools
import gc
import itertools
import logging
import math
import operator
import os
import platform
import re
import subprocess
import sys
import tempfile
import unicodedata
from collections import Counter
from dataclasses import dataclass, field
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Set, Tuple

from abaqs.features import FeaturePair, FeatureTrack
from abaqs.sequence import (
    GFF3Data, Gff3Record, Gff3RecordCategory, Gff3RecordFilteringResult,
    Gff3Type, GffParserSupport, GeneCode,
    JAVA_INT_MAX, JAVA_INT_MIN,
    java_hash_order as _java_hash_order, java_string_hash,
    load_default_gene_codes, load_gene_codes_file,
    open_gzipped_or_plain, open_text_output, parse_gff3_file,
    _gff3_line, _write_scaffolds,
)

_MASK32 = 0xFFFFFFFF

log = logging.getLogger(__name__)

VERSION = '1.1'
UPSTREAM_PARITY_COMMIT = 'd10ff7d7a6f924d23cae83939dfe91a98883980c'


class ErrorExitException(RuntimeError):
    """Port of org.mycocosm.framework.cli.ErrorExitException.

    Upstream raises it where the program ends with a message for the user:
    no scaffolds, a failed BUSCO or InterProScan run, no BUSCO output file.
    The command line prints the message alone on stderr and ends with
    ``error_code``. Upstream calls ``System.exit(-1)``, which the shell
    sees as 255. Every other exception ends the program with a traceback
    and the status 1, as an uncaught Java exception does.
    """

    error_code = 255

# ---------------------------------------------------------------------------
# Defaults (mirror the upstream ABAQS constants)
# ---------------------------------------------------------------------------

DEFAULT_GFF3_TO_PROTEIN_ID_MAPPER       = 'id:'
DEFAULT_PROTEIN_FASTA_TO_PROTEIN_ID_MAPPER = r'.+proteinId\s*=\s*(\d+).*->{1}'
DEFAULT_DOMAINS_MAPPER                  = (r'(?<id>\S+)\s+.*\s+\w*Pfam\s+'
                                           r'(?<domain>[a-z]+\d+).*\s+.*')
DEFAULT_ISOFORMS_MIN_OVERLAP            = 0.25
DEFAULT_MASKER_FUNCTION                 = 'TO_LOWER_CASE'
DEFAULT_NO_DOMAINS_CDS_MASKED_CUTOFF    = 0.20
DEFAULT_SUSPECTED_DOMAINS_MASKED_CUTOFF = 0.90
DEFAULT_PROTEIN_LENGTH_BINNING          = 5
DEFAULT_GENE_CODE_ID                    = 1
DEFAULT_FASTA_WIDTH                     = 70
# BUSCO/compleasm auto-discovery and auto-run (Python extension)
DEFAULT_BUSCO_LINEAGE                   = 'eukaryota_odb10'
DEFAULT_BUSCO_THREADS                   = 4

# Old name, kept for callers of the earlier API.
DEFAULT_GFF3_PROTEIN_ID_ATTR = DEFAULT_GFF3_TO_PROTEIN_ID_MAPPER

BINS_VERBOSE_FILE         = 'bins.tsv'
COMPUTATIONS_VERBOSE_FILE = 'computations.tsv'

# Java regular expressions use ASCII character classes and ASCII-only case
# folding unless told otherwise; re.ASCII gives the same in Python.
_PFAM_IN_LINE_RE          = re.compile(r'pf\d+', re.IGNORECASE | re.ASCII)
_COMMENT_LINE_RE          = re.compile(r'^\s*#(.*)', re.ASCII)
_PROTEIN_LENGTH_RECORD_RE = re.compile(r'(\d+)\W+([\d.\-+e]+)',
                                       re.IGNORECASE | re.ASCII)
_BUSCO_OUTPUT_FILTER_RE   = re.compile(r'short_summary\.specific\..+\.txt',
                                       re.IGNORECASE)
_WORKING_DIR_SUBST_RE     = re.compile(r'\$[\[{]working-dir[\]}]', re.IGNORECASE)


# ---------------------------------------------------------------------------
# Java emulation helpers
# ---------------------------------------------------------------------------

def _java_table_size_for(n: int) -> int:
    cap = 1
    while cap < n:
        cap *= 2
    return cap


def _java_copy_capacity(size: int) -> int:
    """Table capacity of ``new HashMap<>(otherMap)`` holding ``size`` entries."""
    return _java_table_size_for(int(size / 0.75 + 1.0))


def _java_int_hash(value: int) -> int:
    return value & _MASK32


def _pfam_hash(domain: str) -> int:
    """``PfamDomain.hashCode()``."""
    return (31 + java_string_hash(domain)) & _MASK32


def java_format_fixed(value: float, digits: int = 4) -> str:
    """Format like Java ``String.format("%.<digits>f", value)``.

    Java rounds the shortest decimal representation of the double half up.
    Python's ``'%.4f'`` rounds the exact binary value half to even, which
    differs when the shortest representation ends in a 5 at the cut.
    """
    if math.isnan(value):
        return 'NaN'
    if math.isinf(value):
        return 'Infinity' if value > 0 else '-Infinity'
    quantum = Decimal(1).scaleb(-digits)
    return format(Decimal(repr(float(value))).quantize(quantum, rounding=ROUND_HALF_UP), 'f')


def _f(value: float, digits: int) -> str:
    return java_format_fixed(value, digits)


def _java_div(numerator: float, denominator: float) -> float:
    """Floating-point division with Java semantics for a zero denominator."""
    try:
        return numerator / denominator
    except ZeroDivisionError:
        if numerator == 0 or math.isnan(numerator):
            return float('nan')
        return math.copysign(float('inf'), numerator)


# Java Pattern UNICODE_CHARACTER_CLASS uses IsWhite_Space, which is narrower
# than Python re's Unicode whitespace (notably, U+001C..U+001F are excluded).
_JAVA_UNICODE_SPACE_BODY = (
    r'\u0009-\u000D\u0020\u0085\u00A0\u1680\u2000-\u200A'
    r'\u2028\u2029\u202F\u205F\u3000'
)


def _unicode_range_body(ranges: List[Tuple[int, int]]) -> str:
    def escaped(cp: int) -> str:
        return f'\\u{cp:04X}' if cp <= 0xFFFF else f'\\U{cp:08X}'
    return ''.join(escaped(start) if start == end else escaped(start) + '-' + escaped(end)
                   for start, end in ranges)


@functools.lru_cache(maxsize=1)
def _java_unicode_word_and_digit_bodies() -> Tuple[str, str]:
    """Java 21 word and digit categories using this runtime's Unicode data."""
    word_ranges: List[Tuple[int, int]] = []
    digit_ranges: List[Tuple[int, int]] = []
    word_start = digit_start = -1
    category = unicodedata.category
    for cp in range(sys.maxunicode + 1):
        cat = category(chr(cp))
        # Alphabetic = L + Nl + Other_Alphabetic. All Other_Alphabetic
        # marks are already covered by Mn/Mc/Me; these four circled-letter
        # ranges are the remaining additions (JDK 21 / Unicode 15).
        other_alphabetic = (0x24B6 <= cp <= 0x24E9 or 0x1F130 <= cp <= 0x1F149
                            or 0x1F150 <= cp <= 0x1F169 or 0x1F170 <= cp <= 0x1F189)
        is_word = (cat[0] == 'L' or cat in ('Nl', 'Mn', 'Mc', 'Me', 'Nd', 'Pc')
                   or cp in (0x200C, 0x200D) or other_alphabetic)
        is_digit = cat == 'Nd'
        if is_word and word_start < 0:
            word_start = cp
        elif not is_word and word_start >= 0:
            word_ranges.append((word_start, cp - 1))
            word_start = -1
        if is_digit and digit_start < 0:
            digit_start = cp
        elif not is_digit and digit_start >= 0:
            digit_ranges.append((digit_start, cp - 1))
            digit_start = -1
    if word_start >= 0:
        word_ranges.append((word_start, sys.maxunicode))
    if digit_start >= 0:
        digit_ranges.append((digit_start, sys.maxunicode))
    return _unicode_range_body(word_ranges), _unicode_range_body(digit_ranges)


def _java_unicode_class(kind: str) -> str:
    if kind in 'wW':
        body = _java_unicode_word_and_digit_bodies()[0]
    elif kind in 'dD':
        body = _java_unicode_word_and_digit_bodies()[1]
    else:
        body = _JAVA_UNICODE_SPACE_BODY
    negate = kind.isupper()
    return ('[^' if negate else '[') + body + ']'


def _java_unicode_word_boundary(boundary: bool) -> str:
    word = _java_unicode_class('w')
    if boundary:
        return f'(?:(?<={word})(?!{word})|(?<!{word})(?={word}))'
    return f'(?:(?<={word})(?={word})|(?<!{word})(?!{word}))'


# Unicode case folding and Unicode classes are separate flags in Java.
# With CI + UC only, literals fold as Unicode but \w, \d and \s stay ASCII.
def _java_predefined(escaped: str, unicode_classes: bool) -> str:
    if not unicode_classes:
        return f'(?a:\\{escaped})'
    if escaped in 'bB':
        return _java_unicode_word_boundary(escaped == 'b')
    return _java_unicode_class(escaped)


def _java_bracket_class(char_class: str, unicode_classes: bool) -> str:
    r"""Keep shorthand predicates separate from literal class members.

    In particular [\w...] with CI and UC must not admit a Kelvin sign via
    case folding of an expanded ASCII range. A negated class complements the
    entire union. The consuming dot in that case includes line terminators.
    """
    negated = char_class.startswith('[^')
    body = char_class[2:-1] if negated else char_class[1:-1]
    predicates: List[str] = []

    def replace(m: re.Match) -> str:
        if m[0][1] in 'wWdDsS':
            predicates.append(_java_predefined(m[0][1], unicode_classes))
            return ''
        return m[0]

    rest = re.sub(r'\\.', replace, body, flags=re.DOTALL)
    if not predicates:
        return char_class
    if rest:
        if rest.startswith('^'):
            rest = '\\' + rest
        predicates.append(f'[{rest}]')
    union = '(?:' + '|'.join(predicates) + ')'
    return f'(?:(?!{union})(?s:.))' if negated else union


@functools.lru_cache(maxsize=1)
def _canonical_class_data() -> Tuple[str, Tuple[Tuple[str, str], ...]]:
    """Return a single-code-point guard and the multi-code-point NFC spellings.

    Java 21's Pattern.NFCCharProperty tests a singleton directly. For a longer
    grapheme it tries only prefixes of length >= 2 that compose to one code
    point. Keep the original text untouched so captures retain their spelling.
    This table is built only for a mapper with CE and a bracket expression.
    """
    # The boundary after the first code point suffices. All multi-code-point
    # spellings of one NFC character are contained in a grapheme. These are
    # UAX #29 (Unicode 15) Prepend, Extend and SpacingMark exceptions used by
    # JDK 21 in addition to Unicode general categories.
    prepend = (r'\u0600-\u0605\u06DD\u070F\u0890\u0891\u08E2\u0D4E\U000110BD'
               r'\U000110CD\U000111C2\U000111C3\U0001193F\U00011941\U00011A3A'
               r'\U00011A84-\U00011A89\U00011D46\U00011F02')
    extra = (r'\u200C\u200D\u0E33\u0EB3\uFF9E\uFF9F'
             r'\U0001F3FB-\U0001F3FF\U000E0020-\U000E007F')
    excluded = re.compile(r'[\u102B\u102C\u1038\u1062-\u1064\u1067-\u106D\u1083'
                          r'\u1087-\u108C\u108F\u109A-\u109C\u1A61\u1A63\u1A64'
                          r'\uAA7B\uAA7D]')
    exceptions = re.compile(f'[{prepend}{extra}]')
    marks: List[str] = []
    controls: List[Tuple[int, int]] = []
    aliases: Dict[str, List[str]] = {}
    for cp in range(sys.maxunicode + 1):
        ch = chr(cp)
        cat = unicodedata.category(ch)
        if cat[0] == 'M' and not excluded.fullmatch(ch):
            marks.append(ch)
        elif (cat in ('Cc', 'Cf', 'Cs', 'Cn', 'Zl', 'Zp') and cp != 0x0378
              and not exceptions.fullmatch(ch)):
            if controls and controls[-1][1] == cp - 1:
                controls[-1] = (controls[-1][0], cp)
            else:
                controls.append((cp, cp))
        # Hangul decomposes algorithmically, without a decomposition field.
        if unicodedata.decomposition(ch) or 0xAC00 <= cp <= 0xD7A3:
            nfd = unicodedata.normalize('NFD', ch)
            if nfd != ch:
                aliases.setdefault(nfd, []).append(ch)

    extend = ''.join(marks) + extra
    ordinary = '[^' + _unicode_range_body(controls) + ']'
    regional = '[\U0001F1E6-\U0001F1FF]'
    lead = '[\u1100-\u115F\uA960-\uA97C]'
    vowel = '[\u1160-\u11A7\uD7B0-\uD7C6]'
    tail = '[\u11A8-\u11FF\uD7CB-\uD7FB]'
    syllable = '[\uAC00-\uD7A3]'
    open_syllable = '[' + ''.join(map(chr, range(0xAC00, 0xD7A4, 28))) + ']'
    # Apart from CRLF, two ASCII characters always have a boundary. Keep
    # ordinary ASCII identifiers off the Unicode predicate path.
    joined = (rf'{ordinary}[{extend}]|[{prepend}]{ordinary}|{regional}{regional}'
              rf'|{lead}(?:{lead}|{vowel}|{syllable})|(?:{vowel}|{open_syllable}){vowel}'
              rf'|(?:{tail}|{vowel}|{syllable}){tail}')
    guard = rf'(?!\r\n|(?![\x00-\x7F]{{2}}|(?s:.)\Z)(?:{joined}))'

    def spellings(text: str) -> Iterable[str]:
        # NFD of a single character has at most four code points. Partition
        # these into possible partially composed units, including aliases.
        if not text:
            yield ''
            return
        yield from (text[0] + rest for rest in spellings(text[1:]))
        for i in range(1, len(text) + 1):
            for unit in aliases.get(text[:i], ()):
                for rest in spellings(text[i:]):
                    yield unit + rest

    pairs: Set[Tuple[str, str]] = set()
    for nfd in aliases:
        composed = unicodedata.normalize('NFC', nfd)
        if len(nfd) < 2 or len(composed) != 1:
            continue
        # Only marks of different combining classes can change order.
        for suffix in itertools.permutations(nfd[1:]):
            for form in spellings(nfd[0] + ''.join(suffix)):
                if len(form) > 1 and unicodedata.normalize('NFC', form) == composed:
                    pairs.add((composed, form))
    return guard, tuple(sorted(pairs))


def _canonical_choices(forms: List[str]) -> str:
    """Factor same-length spellings sharing a prefix or suffix into classes.

    In particular, the 11,172 Hangul syllables admitted by a typical negated
    class can share small groups of jamo.
    """
    if len(forms[0]) == 1:
        return '[' + re.escape(''.join(sorted(forms))) + ']'
    by_head: Dict[str, List[str]] = {}
    for form in forms:
        by_head.setdefault(form[0], []).append(form[1:])
    by_suffix: Dict[str, List[str]] = {}
    for head, tails in by_head.items():
        by_suffix.setdefault(_canonical_choices(tails), []).append(head)
    return '(?:' + '|'.join(_canonical_choices(heads) + suffix
                            for suffix, heads in by_suffix.items()) + ')'


@functools.lru_cache(maxsize=32)
def _canonical_character_class(char_class: str, flags: int) -> str:
    """Apply a bracket predicate to the composed character, including ranges."""
    predicate = re.compile(char_class, flags).fullmatch
    guard, pairs = _canonical_class_data()
    by_length: Dict[int, List[str]] = {}
    for composed, form in pairs:
        if predicate(composed):
            by_length.setdefault(len(form), []).append(form)
    # Try longer compositions before shorter ones, as in Java. CI applies to
    # the composed predicate only. 'e' in a decomposed spelling must not turn
    # into 'E' when the predicate excludes 'É'.
    choices = [guard + char_class]
    for length in sorted(by_length, reverse=True):
        choices.append('(?-i:' + _canonical_choices(by_length[length]) + ')')
    return '(?:' + '|'.join(choices) + ')'


# The first pass groups bracket classes and escapes to avoid translating
# their contents as operators. The second protects Java's quoted literals
# before translating group names, backreferences and code-point escapes.
_JAVA_PATTERN_PIECE = re.compile(
    r'(?P<bracket>\[\^?\]?(?:\\.|[^\\\]])*\])|\\.|.', re.DOTALL)
_JAVA_REGEX_TOKEN = re.compile(
    r'\\Q(?P<quoted>.*?)(?:\\E|\Z)|\\k<(?P<ref>[A-Za-z]\w*)>'
    r'|\(\?<(?P<name>[A-Za-z]\w*)>|\\x\{(?P<hex>[0-9A-Fa-f]+)\}|\\.|.',
    re.ASCII | re.DOTALL)


def _canonical_equivalent_pattern(pattern: str) -> str:
    """Expand CE literals, leaving capture spans and wildcard widths intact.

    Java normalizes the source before interpreting escapes, so a literal é
    accepts both spellings but a bare hex escape only matches its code point.
    """
    parts: List[str] = []
    for m in _JAVA_PATTERN_PIECE.finditer(unicodedata.normalize('NFC', pattern)):
        token = m[0]
        if len(token) == 1 and not token.isascii():
            nfd = unicodedata.normalize('NFD', token)
            if nfd != token:
                token = f'(?:{token}|{nfd})'
        parts.append(token)
    return ''.join(parts)


def _java_group_syntax(pattern: str) -> str:
    parts: List[str] = []
    in_class = False
    for m in _JAVA_REGEX_TOKEN.finditer(pattern):
        token = m[0]
        if m.lastgroup == 'quoted':
            token = re.escape(m['quoted'])
        elif m.lastgroup == 'hex':
            token = '\\U%08x' % int(m['hex'], 16)
        elif token == '[':
            in_class = True
        elif token == ']':
            in_class = False
        elif not in_class:
            if m.lastgroup == 'name':
                token = f"(?P<{m['name']}>"
            elif m.lastgroup == 'ref':
                token = f"(?P={m['ref']})"
        parts.append(token)
    return ''.join(parts)


def _translate_java_regex(pattern: str, options: str = '', flags: int = 0) -> str:
    """Translate Java mapper classes, line modes, quoting and captures."""
    if 'c' in options:
        pattern = _canonical_equivalent_pattern(pattern)
    pattern = _java_group_syntax(pattern)
    unix = 'd' in options
    multiline = 'm' in options
    unicode_classes = 'U' in options
    translate_classes = unicode_classes or ('u' in options and 'i' in options)

    # A CRLF is one terminator. Java multiline ^ also requires a character
    # ahead, unlike Python's match after the last line terminator.
    terminator = (r'\n' if unix else
                  r'(?:\r\n|[\r\u0085\u2028\u2029]|(?<!\r)\n)')
    after_line = (r'(?<=\n)' if unix else
                  r'(?:(?<=\r)(?!\n)|(?<=[\n\u0085\u2028\u2029]))')
    end = rf'(?:\Z|(?={terminator}\Z))'
    operators = {
        '.': '.' if unix or 's' in options else r'[^\n\r\u0085\u2028\u2029]',
        '^': rf'(?:\A|{after_line})(?=[\s\S])' if multiline else r'\A',
        '$': rf'(?:\Z|(?={terminator}))' if multiline else end,
        r'\z': r'\Z', r'\Z': end,
        # Python before 3.14 treats an empty string differently.
        r'\B': r'(?:\B|\A\Z)',
    }
    parts: List[str] = []
    for m in _JAVA_PATTERN_PIECE.finditer(pattern):
        token = m[0]
        if m.lastgroup == 'bracket':
            if translate_classes:
                token = _java_bracket_class(token, unicode_classes)
            if 'c' in options:
                token = _canonical_character_class(token, flags)
        elif (translate_classes and len(token) == 2 and token[0] == '\\'
              and token[1] in 'wWdDsSbB'):
            token = _java_predefined(token[1], unicode_classes)
        else:
            token = operators.get(token, token)
        parts.append(token)
    return ''.join(parts)


def compile_java_regex(pattern: str, flags: int = 0, *, options: str = '') -> 're.Pattern':
    """Compile a Java-style mapper with Python's standard regex engine."""
    if 'L' not in options:
        # Leading inline flags also occur in -md, where PatternTransformer
        # <<FLAGS syntax is unavailable.
        while (prefix := re.match(r'^\(\?([idmsuxU]+)\)', pattern)):
            options += prefix.group(1)
            pattern = pattern[prefix.end():]
    for name, flag in [('i', re.I), ('m', re.M), ('s', re.S), ('x', re.X)]:
        if name in options:
            flags |= flag
        elif flags & flag:
            options += name
    if 'U' not in options and not ('u' in options and 'i' in options):
        flags |= re.ASCII
    if 'L' in options:  # LITERAL also supersedes CANON_EQ.
        return re.compile(re.escape(pattern), flags)
    return re.compile(_translate_java_regex(pattern, options, flags), flags)


# ---------------------------------------------------------------------------
# BUSCO / compleasm summary
#   Java port surface:  org.mycocosm.abaqs.main.BuscoData
#   Extension:          compleasm support (upstream has none)
# ---------------------------------------------------------------------------

# short_summary.txt line:  "  752     Complete BUSCOs (C)"
_BUSCO_FILE_LINE_RE = re.compile(r'\s*(\d+)\s+(.+)', re.ASCII)
# inline string: "C:99.3%[S:98.9%,D:0.4%],F:0.3%,M:0.4%,n:758"
_BUSCO_STRING_CAT_RE = re.compile(r'([CSDFMn]):([\d.]+)(%?)', re.IGNORECASE | re.ASCII)
# compleasm summary.txt lines, e.g.  "S:97.36%, 738"
_COMPLEASM_PCT_RE = re.compile(r'\s*([SDFIM]):\s*([0-9.]+)%,\s*(\d+)')
_COMPLEASM_N_RE   = re.compile(r'\s*N:\s*(\d+)')


class BuscoData:
    """BUSCO assessment proportions (0.0 to 1.0 for well-formed input)."""

    def __init__(self, complete: float, single_copy: float, duplicated: float,
                 fragmented: float, missing: float, total_groups: int):
        self.complete     = complete      # C / total
        self.single_copy  = single_copy   # S / total
        self.duplicated   = duplicated    # D / total
        self.fragmented   = fragmented    # F / total
        self.missing      = missing       # M / total
        self.total_groups = total_groups

    @staticmethod
    def of(string: str, fix_counts: bool = False) -> 'BuscoData':
        """Parse a BUSCO summary string like
        ``C:99.3%[S:98.9%,D:0.4%],F:0.3%,M:0.4%,n:758``.

        Mirrors BuscoData.of(String). Upstream divides every value by 100,
        with or without a trailing ``%``, because the ``%`` group of its
        pattern is never null. ``fix_counts=True`` divides values without
        ``%`` by ``n`` instead; that is not upstream behaviour.
        """
        total_count = 0
        for m in _BUSCO_STRING_CAT_RE.finditer(string):
            if m.group(1) in ('N', 'n'):
                total_count = int(m.group(2))

        def _load(val_str: str, pct: str) -> float:
            if pct or not fix_counts:
                return float(val_str) / 100.0
            if total_count > 0:
                return float(val_str) / total_count
            raise ValueError(f"Illegal BUSCO input: '{string}' - missing total count")

        complete = single_copy = duplicated = fragmented = missing = 0.0
        for m in _BUSCO_STRING_CAT_RE.finditer(string):
            key = m.group(1).upper()
            val = m.group(2)
            pct = m.group(3)
            if key == 'C':
                complete    = _load(val, pct)
            elif key == 'S':
                single_copy = _load(val, pct)
            elif key == 'D':
                duplicated  = _load(val, pct)
            elif key == 'F':
                fragmented  = _load(val, pct)
            elif key == 'M':
                missing     = _load(val, pct)

        return BuscoData(complete, single_copy, duplicated,
                         fragmented, missing, total_count)

    @staticmethod
    def of_file(path: str) -> 'BuscoData':
        """Parse a BUSCO ``short_summary`` file. Mirrors BuscoData.ofFile.

        Like upstream, a file without a "Total BUSCO groups searched" line
        is not rejected: the proportions become NaN (or infinite) and so
        does the ABAQS score.
        """
        complete = single_copy = duplicated = fragmented = missing = 0
        total = 0
        with open_gzipped_or_plain(str(path)) as fh:
            for line in fh:
                line = line.rstrip('\n')
                if _COMMENT_LINE_RE.fullmatch(line):
                    continue
                m = _BUSCO_FILE_LINE_RE.fullmatch(line)
                if not m:
                    continue
                value    = int(m.group(1))
                category = m.group(2).lower()
                if ' (c)' in category:
                    complete    = value
                elif ' (s)' in category:
                    single_copy = value
                elif ' (d)' in category:
                    duplicated  = value
                elif ' (f)' in category:
                    fragmented  = value
                elif ' (m)' in category:
                    missing     = value
                elif 'total busco ' in category:
                    total       = value

        return BuscoData(
            _java_div(float(complete), float(total)),
            _java_div(float(single_copy), float(total)),
            _java_div(float(duplicated), float(total)),
            _java_div(float(fragmented), float(total)),
            _java_div(float(missing), float(total)),
            total,
        )

    @staticmethod
    def of_compleasm_file(path: str) -> 'BuscoData':
        """Parse a compleasm ``summary.txt`` file.

        compleasm reports S (single-copy), D (duplicated), F (fragmented),
        I (internal-stop / incomplete), M (missing), and N (total). BUSCO's
        C = S + D; ABAQS needs C and D. compleasm's I has no BUSCO equivalent
        and is folded into ``missing`` here.

        Upstream has no compleasm support. This is a Python extension.
        """
        with open_gzipped_or_plain(str(path)) as fh:
            return _parse_compleasm_summary_text(fh.read())


_COMPLEASM_DIR_SUFFIX = '_compleasm'
_BUSCO_DIR_SUFFIX     = '_busco'


def _pick_lineage_dir(base_dir: Path, base_name: str, suffix: str,
                      lineage_hint: Optional[str]) -> Optional[Path]:
    """Pick a `<base_name>_<lineage><suffix>` dir from *base_dir*.

    If *lineage_hint* is given and a matching dir exists, prefer it; otherwise
    return the most recently modified dir matching the glob, or None.
    """
    candidates = sorted(base_dir.glob(f"{base_name}_*{suffix}"))
    if not candidates:
        return None
    if lineage_hint:
        preferred = base_dir / f"{base_name}_{lineage_hint}{suffix}"
        if preferred in candidates:
            return preferred
    return max(candidates, key=lambda d: d.stat().st_mtime)


def _discover_busco_data(scaffolds_fasta: str,
                         lineage_hint: Optional[str]) -> Optional['BuscoData']:
    """Look for pre-existing compleasm or BUSCO output beside the FASTA.

    Convention (EGAP style): ``<base_dir>/<base_name>_<lineage>_compleasm/`` and
    ``<base_dir>/<base_name>_<lineage>_busco/``. compleasm output is preferred.
    """
    p = Path(scaffolds_fasta)
    base_dir = p.parent
    base_name = p.stem  # strips final .gz only if .gz is the last suffix; ok.

    # 1) compleasm
    chosen = _pick_lineage_dir(base_dir, base_name,
                               _COMPLEASM_DIR_SUFFIX, lineage_hint)
    if chosen is not None:
        summary = chosen / 'summary.txt'
        if summary.exists():
            log.info("Discovered compleasm summary at '%s'", summary)
            try:
                return BuscoData.of_compleasm_file(str(summary))
            except Exception as e:
                log.warning("Failed to parse compleasm summary '%s': %s", summary, e)

    # 2) BUSCO (short_summary*.txt within EGAP-style dir)
    chosen = _pick_lineage_dir(base_dir, base_name,
                               _BUSCO_DIR_SUFFIX, lineage_hint)
    if chosen is not None:
        summaries = sorted(chosen.glob('short_summary*.txt'))
        if summaries:
            target = summaries[0]
            log.info("Discovered BUSCO summary at '%s'", target)
            try:
                return BuscoData.of_file(str(target))
            except Exception as e:
                log.warning("Failed to parse BUSCO summary '%s': %s", target, e)

    return None


def _run_compleasm(scaffolds_fasta: str, output_dir: Path,
                   lineage: str, threads: int) -> bool:
    """Invoke `compleasm run` against *scaffolds_fasta*. Returns True on success."""
    output_dir.mkdir(parents=True, exist_ok=True)
    cmd = ['compleasm', 'run',
           '-a', scaffolds_fasta,
           '-o', str(output_dir),
           '-l', lineage,
           '-t', str(threads)]
    log.info("Running: %s", ' '.join(cmd))
    try:
        result = subprocess.run(cmd, capture_output=True, text=True)
    except FileNotFoundError:
        log.warning("compleasm executable not found on PATH")
        return False
    except Exception as e:
        log.warning("Failed to invoke compleasm: %s", e)
        return False
    if result.returncode != 0:
        log.warning("compleasm failed (rc=%d). stderr (truncated): %s",
                    result.returncode,
                    (result.stderr or '').strip()[:500])
        return False
    return (output_dir / 'summary.txt').exists()


def _run_busco(scaffolds_fasta: str, parent_dir: Path, run_name: str,
               lineage: str, threads: int) -> bool:
    """Invoke `busco -i ...` against *scaffolds_fasta*. Returns True on success."""
    parent_dir.mkdir(parents=True, exist_ok=True)
    cmd = ['busco',
           '-i', scaffolds_fasta,
           '-o', run_name,
           '--out_path', str(parent_dir),
           '-l', lineage,
           '-m', 'genome',
           '-c', str(threads)]
    log.info("Running: %s", ' '.join(cmd))
    try:
        result = subprocess.run(cmd, capture_output=True, text=True)
    except FileNotFoundError:
        log.warning("busco executable not found on PATH")
        return False
    except Exception as e:
        log.warning("Failed to invoke busco: %s", e)
        return False
    if result.returncode != 0:
        log.warning("busco failed (rc=%d). stderr (truncated): %s",
                    result.returncode,
                    (result.stderr or '').strip()[:500])
        return False
    # Confirm a short_summary*.txt landed in <parent>/<run_name>/
    out_dir = parent_dir / run_name
    return bool(list(out_dir.glob('short_summary*.txt')))


def _load_or_run_busco_data(scaffolds_fasta: str, lineage: str,
                            threads: int) -> Optional['BuscoData']:
    """Discover existing compleasm/BUSCO output; else run compleasm, then BUSCO.

    Returns ``None`` if no usable result could be obtained (caller falls back
    to ``complete=1.0, duplicated=0.0``, same as 'no BUSCO data').
    """
    found = _discover_busco_data(scaffolds_fasta, lineage)
    if found is not None:
        return found

    p = Path(scaffolds_fasta)
    base_dir, base_name = p.parent, p.stem

    # Try compleasm first
    compleasm_out = base_dir / f"{base_name}_{lineage}{_COMPLEASM_DIR_SUFFIX}"
    log.info("No existing compleasm/BUSCO output found; attempting compleasm "
             "into '%s' (lineage %s)", compleasm_out, lineage)
    if _run_compleasm(scaffolds_fasta, compleasm_out, lineage, threads):
        summary = compleasm_out / 'summary.txt'
        try:
            return BuscoData.of_compleasm_file(str(summary))
        except Exception as e:
            log.warning("compleasm ran but summary parsing failed: %s", e)

    # Fall back to BUSCO
    busco_name = f"{base_name}_{lineage}{_BUSCO_DIR_SUFFIX}"
    log.info("Falling back to BUSCO into '%s/%s'", base_dir, busco_name)
    if _run_busco(scaffolds_fasta, base_dir, busco_name, lineage, threads):
        out_dir = base_dir / busco_name
        summaries = sorted(out_dir.glob('short_summary*.txt'))
        if summaries:
            try:
                return BuscoData.of_file(str(summaries[0]))
            except Exception as e:
                log.warning("BUSCO ran but summary parsing failed: %s", e)

    log.warning("No BUSCO/compleasm data could be obtained; "
                "scoring will assume complete=1.0, duplicated=0.0")
    return None


def _parse_compleasm_summary_text(text: str) -> BuscoData:
    s = d = f = i = m = 0
    n = 0
    for line in text.splitlines():
        cm = _COMPLEASM_PCT_RE.match(line)
        if cm:
            key   = cm.group(1)
            count = int(cm.group(3))
            if   key == 'S': s = count
            elif key == 'D': d = count
            elif key == 'F': f = count
            elif key == 'I': i = count
            elif key == 'M': m = count
            continue
        nm = _COMPLEASM_N_RE.match(line)
        if nm:
            n = int(nm.group(1))
    if n == 0:
        raise ValueError("compleasm summary missing 'N:' total line")
    return BuscoData(
        complete     = (s + d) / n,
        single_copy  = s       / n,
        duplicated   = d       / n,
        fragmented   = f       / n,
        missing      = (m + i) / n,
        total_groups = n,
    )


# ---------------------------------------------------------------------------
# Data containers
# ---------------------------------------------------------------------------

@dataclass
class ProteinRecord:
    """A translated or loaded protein sequence with its ids."""
    protein_id: str
    extra:      Optional[str]    # FASTA description, or "geneId:mRNAId" when translated
    sequence:   str              # amino-acid string


# Java's HashMap accepts a null key when a mapper returns no ID.
_Proteins = Dict[Optional[str], ProteinRecord]
_Domains = Dict[Optional[str], List[str]]


@dataclass(eq=False)
class GeneRecord:
    """Per-mRNA record with the data needed for the quality metrics.

    Mirrors org.mycocosm.abaqs.main.GeneRecord.
    """
    mrna:            Gff3Record
    mrna_count:      int                  # coding mRNAs of the parent gene
    cds_start:       int                  # over all CDS of the parent gene
    cds_end:         int
    protein:         Optional[ProteinRecord]
    domains:         Optional[List[str]]  # lower-case Pfam ids, first-seen order
    portion_cds_masked: float
    detected_transposable_element: bool

    def java_hash(self) -> int:
        """``GeneRecord.hashCode()``: derived from the mRNA id only."""
        return (31 + ((31 + java_string_hash(self.mrna.id)) & _MASK32)) & _MASK32

    def protein_length(self) -> int:
        if self.protein is None:
            raise ValueError(
                f"mRNA '{self.mrna.id}' has no protein sequence; upstream ABAQS "
                f"fails on this input (NullPointerException)")
        return len(self.protein.sequence)


class _JavaHashSet:
    """Set of gene records that iterates like a Java ``HashSet<GeneRecord>``.

    Membership is by mRNA id, as in ``GeneRecord.equals``. ``in_java_order``
    returns the members by hash bucket, and in insertion order inside one
    bucket. Upstream picks the longest isoform with a stable sort over that
    order, so it decides ties between proteins of equal length.
    """

    def __init__(self, records: Iterable[GeneRecord] = ()) -> None:
        self._items: Dict[str, GeneRecord] = {}
        # Keys of the isoform map that point at this set (see _detect_isoforms).
        self.map_keys: Set[str] = set()
        for rec in records:
            self.add(rec)

    def add(self, rec: GeneRecord) -> None:
        self._items.setdefault(rec.mrna.id, rec)

    def add_all(self, other: '_JavaHashSet') -> None:
        for rec in other.in_java_order():
            self.add(rec)

    def __len__(self) -> int:
        return len(self._items)

    def ids(self) -> Set[str]:
        return set(self._items)

    def content_equals(self, other: '_JavaHashSet') -> bool:
        return self._items.keys() == other._items.keys()

    def in_java_order(self) -> List[GeneRecord]:
        return _java_hash_order(list(self._items.values()), GeneRecord.java_hash)

    def sorted_by_protein_length_desc(self) -> List[GeneRecord]:
        return sorted(self.in_java_order(), key=lambda r: -r.protein_length())


@dataclass(frozen=True)
class Fixes:
    """Corrections of upstream behaviour. All off by default: with every
    field False the result is the upstream one."""
    internal_stops: bool = False   # an internal stop codon makes a model incomplete
    zero_cds:       bool = False   # mRNAs without CDS are left out of isoform detection
    isoform_ties:   bool = False   # equal-length isoforms: keep the lowest mRNA id
    stable_overlaps: bool = False  # order candidates before greedy matching


NO_FIXES = Fixes()


@dataclass
class IsoformGroup:
    """One isoform group: the retained record and the records to remove."""
    longest: GeneRecord
    others:  _JavaHashSet


@dataclass
class ABAQSPassResult:
    """Factors, counts and per-model decisions of one pass.

    Mirrors org.mycocosm.abaqs.main.ABAQSData plus the counts that upstream
    prints next to it.
    """
    total_records:              int
    total_genes:                int
    total_scaffolds:            int
    total_proteins:             int
    proteins_with_domains:      int
    unique_domains:             int
    protein_length_dist_factor: float
    incomplete_genes_factor:    float
    te_factor:                  float
    isoforms_count:             int
    isoforms_factor:            float
    busco_duplicated_factor:    float
    busco_complete_factor:      float
    abaqs_score:                float
    te_mrna_ids:                List[str] = field(default_factory=list)
    incomplete_mrna_ids:        List[str] = field(default_factory=list)
    isoform_groups:             Dict[str, List[str]] = field(default_factory=dict)
    raw_pld_factor:             float = float('nan')
    pld_total_diff:             float = float('nan')
    pld_total_base:             float = float('nan')


@dataclass
class ABAQSResult:
    """Result of a run: the pass before and the pass after filtering."""
    input_gff:        str
    before:           ABAQSPassResult
    after:            ABAQSPassResult
    removed_mrna_ids: List[str]
    filtered_gff:     GFF3Data
    parser_support:   GffParserSupport


# ---------------------------------------------------------------------------
# Composite score
# ---------------------------------------------------------------------------

def composite_score(pld: float, complete_genes_factor: float, te: float,
                    isoforms: float, busco_duplicated_raw: float,
                    busco_complete: float) -> float:
    """ABAQS composite score.

    ``sqrt(PLD * G) / (1 + 0.5 * (TE + I + D/(1+D) + 1 - C))``

    ``complete_genes_factor`` (G) is what the result table calls "Incomplete
    genes factor": one minus the fraction of incomplete gene models.
    ``busco_duplicated_raw`` (D) is the duplicated BUSCO fraction as
    reported by BUSCO; the term ``D/(1+D)`` is applied here.

    Mirrors ABAQSData.upper() / ABAQSData.lower() and the duplication term
    in ABAQS.doComputation().
    """
    busco_duplicated_factor = _java_div(busco_duplicated_raw, 1.0 + busco_duplicated_raw)
    return _composite_from_factors(pld, complete_genes_factor, te, isoforms,
                                   busco_duplicated_factor, busco_complete)


def _composite_from_factors(pld: float, complete_genes_factor: float, te: float,
                            isoforms: float, busco_duplicated_factor: float,
                            busco_complete: float) -> float:
    product = pld * complete_genes_factor
    upper = math.sqrt(product) if product >= 0.0 else float('nan')
    lower = 1.0 + 0.5 * (te + isoforms + busco_duplicated_factor + 1.0 - busco_complete)
    return _java_div(upper, lower)


# ---------------------------------------------------------------------------
# ID mapper helpers
# ---------------------------------------------------------------------------

_TEMPLATE_TOKEN_RE   = re.compile(r'\{(\w+)\}', re.ASCII)
_TARGET_COMMENT_RE   = re.compile(r'(//--|<-).*$')
_ARROW_SPLIT_RE      = re.compile(r'\s*->\s*', re.ASCII)
_FLAG_SPLIT_RE       = re.compile(r'\s*<<\s*', re.ASCII)
_FLAG_TOKEN_SPLIT_RE = re.compile(r'[\s;,]+', re.ASCII)

_PATTERN_FLAG_MAP = {
    'CASE_INSENSITIVE': 'i', 'CI': 'i', 'DOTALL': 's', 'DA': 's',
    'MULTILINE': 'm', 'ML': 'm', 'COMMENTS': 'x', 'CO': 'x',
    'UNICODE_CASE': 'u', 'UC': 'u', 'UNICODE_CHARACTER_CLASS': 'U', 'UN': 'U',
    'UNIX_LINES': 'd', 'UL': 'd', 'CANON_EQ': 'c', 'CE': 'c',
    'LITERAL': 'L', 'LI': 'L',
}


def _java_split_drop_trailing(pattern: 're.Pattern', text: str) -> List[str]:
    """``Pattern.split(text)``: trailing empty strings are removed."""
    parts = pattern.split(text)
    while parts and parts[-1] == '':
        parts.pop()
    return parts


def _compile_pattern_transformer(definition: str) -> Callable[[Optional[str]], Optional[str]]:
    """Compile a PatternTransformer definition: ``regex (<< FLAGS)? -> template``.

    Examples: ``.+proteinId\\s*=\\s*(\\d+).*->{1}``
              ``abc(?<n>\\d+)<<CI->prefix-{n}``

    The returned callable gives ``None`` when the input does not match the
    whole pattern or when the definition has no template. ``{0}`` is the
    whole match. A group that did not take part in the match is rendered as
    ``null``, as in upstream.

    Mirrors org.mycocosm.framework.text.PatternTransformer.
    """
    definition = _TARGET_COMMENT_RE.sub('', definition, count=1)
    if definition == '':
        return lambda _s: None

    split1 = _java_split_drop_trailing(_ARROW_SPLIT_RE, definition)
    template: Optional[str] = None
    if len(split1) == 2:
        pat_part = split1[0].strip(' \t')
        template = split1[1].strip(' \t')
    elif len(split1) == 1:
        pat_part = split1[0].strip(' \t')
    else:
        raise ValueError(f"Illegal pattern transformer definition string: '{definition}'")

    options = ''
    split2 = _java_split_drop_trailing(_FLAG_SPLIT_RE, pat_part)
    if len(split2) == 2:
        pat_part = split2[0].strip(' \t')
        for tok in _FLAG_TOKEN_SPLIT_RE.split(split2[1].strip(' \t').upper()):
            options += _PATTERN_FLAG_MAP.get(tok, '')
    elif len(split2) != 1:
        raise ValueError(f"Illegal pattern transformer definition string: '{definition}'")

    compiled = compile_java_regex(pat_part, options=options)

    elements: Optional[List[Tuple[str, object]]] = None
    if template:
        elements = []
        position = 0
        for tok in _TEMPLATE_TOKEN_RE.finditer(template):
            if position < tok.start():
                elements.append(('literal', template[position:tok.start()]))
            name = tok.group(1)
            if name.isascii() and name.isdigit():
                elements.append(('group', int(name)))
            else:
                elements.append(('group', name))
            position = tok.end()
        if position < len(template):
            elements.append(('literal', template[position:]))

    def _apply(s: Optional[str]) -> Optional[str]:
        if s is None:
            return None
        m = compiled.fullmatch(s)
        if m is None or elements is None:
            return None
        out: List[str] = []
        for kind, value in elements:
            if kind == 'literal':
                out.append(value)       # type: ignore[arg-type]
            else:
                try:
                    group = m.group(value)   # type: ignore[arg-type]
                except (IndexError, re.error) as e:
                    raise ValueError(
                        f"Pattern transformer '{definition}' refers to a group "
                        f"that the pattern does not define: {value!r}") from e
                out.append('null' if group is None else group)
        return ''.join(out)

    return _apply


_PATTERN_TRANSFORMER_SAME = '.*->{0}'
_GFF3_MAPPER_COLUMNS = ('id', 'seqid', 'source', 'attributes')


def _parse_delimited_line(line: str, delimiter: str) -> List[str]:
    """``TextHelper.parseDelimitedLine``: split outside quotes, trim quotes."""
    escapes = ('\'', '"')

    def _trim(part: str) -> str:
        before = None
        after = part
        while before is None or len(before) != len(after):
            before = after
            for ch in escapes:
                trimmed = after.strip(' \t\n\r\x0b\x0c')
                if len(trimmed) > 1 and trimmed[0] == ch and trimmed[-1] == ch:
                    trimmed = trimmed[1:-1]
                after = trimmed
        return after

    positions: List[int] = []
    escaped_by = ''
    for index, ch in enumerate(line):
        if escaped_by:
            if ch == escaped_by:
                escaped_by = ''
        elif ch in escapes:
            escaped_by = ch
        elif ch == delimiter:
            positions.append(index)
    if not positions:
        return [_trim(line)]
    parts: List[str] = []
    start = 0
    for pos in positions:
        parts.append(_trim(line[start:pos]))
        start = pos + 1
    parts.append(_trim(line[start:]))
    return parts


def _make_gff3_protein_id_mapper(definition: str = DEFAULT_GFF3_TO_PROTEIN_ID_MAPPER
                                 ) -> Callable[[Optional[Gff3Record]], Optional[str]]:
    """Build a GFF record to protein id mapper.

    Upstream format: ``column:attribute:pattern->template`` with column one
    of ``id`` (the record id), ``seqid``, ``source``, ``attributes``. The
    default ``id:`` returns the mRNA id. Like upstream, the definition is
    split on every ``:`` outside quotes and only the third field is used as
    the pattern, so a pattern that contains ``:`` must be quoted.

    A bare column is valid. In particular, ``attributes`` reads
    ``proteinId`` and ``id`` reads the record ID. Other attributes need
    an explicit ``attributes:`` prefix.

    Mirrors MapperDefinitionsFactory.Gff3RecordIdMapper.
    """
    if definition is None:
        definition = DEFAULT_GFF3_TO_PROTEIN_ID_MAPPER
    parts = _parse_delimited_line(definition, ':')
    column    = parts[0]
    attr_name = parts[1] if len(parts) >= 2 else 'proteinId'
    pat_def   = parts[2] if len(parts) >= 3 else _PATTERN_TRANSFORMER_SAME

    if column not in _GFF3_MAPPER_COLUMNS:
        raise ValueError(f"GFF3 column is invalid:'{column}' in mapper '{definition}'")

    transformer = _compile_pattern_transformer(pat_def)

    def _mapper(rec: Optional[Gff3Record]) -> Optional[str]:
        if rec is None:
            return None
        if column == 'seqid':
            value = rec.seqid
        elif column == 'source':
            value = rec.source
        elif column == 'attributes':
            value = rec.attributes.get(attr_name)
        else:
            value = rec.id
        if value is None or value == '':
            return value
        return transformer(value)

    return _mapper


def _make_fasta_protein_id_mapper(definition: str = DEFAULT_PROTEIN_FASTA_TO_PROTEIN_ID_MAPPER
                                  ) -> Callable[[str, Optional[str]], Optional[str]]:
    """Build a FASTA header to protein id mapper.

    The pattern is matched against ``id + ' ' + description``. Like
    upstream, a record without a description is matched as ``id null``.

    Mirrors MapperDefinitionsFactory.FastaRecordIdMapper.
    """
    transformer = _compile_pattern_transformer(definition)

    def _mapper(fasta_id: str, extra: Optional[str]) -> Optional[str]:
        return transformer(f"{fasta_id} {'null' if extra is None else extra}")

    return _mapper


# ---------------------------------------------------------------------------
# File loaders
# ---------------------------------------------------------------------------

_FASTA_DEF_RE = re.compile(r'(\S+)\s*(.+)?', re.ASCII)


# Characters of whole lines that ``_read_fasta_records`` takes at a time.
_FASTA_BATCH_CHARS = 1 << 14


def _read_fasta_records(path: str) -> List[Tuple[str, Optional[str], str]]:
    """Read ``(name, description, sequence)`` records.

    Mirrors org.mycocosm.framework.fasta.FastaFile: a header starts with
    ``>`` or ``;``, text before the first header is ignored, and sequence
    lines are joined as they are.
    """
    records: List[Tuple[str, Optional[str], str]] = []
    name: Optional[str] = None
    extra: Optional[str] = None
    chunks: List[str] = []
    with open_gzipped_or_plain(str(path)) as fh:
        while True:
            lines = fh.readlines(_FASTA_BATCH_CHARS)
            if not lines:
                break
            text = ''.join(lines)
            if name is not None and '>' not in text and ';' not in text:
                # No header in this batch: every line is sequence, and
                # joining the lines without their line ends is one replace.
                chunks.append(text.replace('\n', ''))
                continue
            del text
            for line in lines:
                line = line.rstrip('\n')
                if line[:1] in ('>', ';'):
                    if name is not None:
                        records.append((name, extra, ''.join(chunks)))
                    m = _FASTA_DEF_RE.fullmatch(line[1:])
                    if m is None:
                        raise ValueError(f"Illegal scaffold def: '{line[1:]}'")
                    name, extra, chunks = m.group(1), m.group(2), []
                elif name is not None:
                    chunks.append(line)
    if name is not None:
        records.append((name, extra, ''.join(chunks)))
    return records


def _load_scaffolds_fasta(path: str) -> Dict[str, str]:
    log.info("Loading scaffolds fasta from file:'%s'", path)
    scaffolds = {name: seq for name, _extra, seq in _read_fasta_records(path)}
    log.info("Loading scaffolds fasta completed, total %s scaffolds loaded",
             f"{len(scaffolds):,}")
    return scaffolds


def _load_proteins_fasta(path: str, id_mapper, *, strict: bool = False) -> _Proteins:
    """Load a protein FASTA keyed by mapped protein id.

    ABAQS.loadProteinsFastaWithIdMapper() keeps the last record for each
    key, including null. A missing GFF mapping can retrieve that record.
    """
    log.info("Loading proteins fasta from file:'%s'", path)
    proteins: _Proteins = {}
    for name, extra, seq in _read_fasta_records(path):
        pid = id_mapper(name, extra)
        if strict:
            if not pid or not pid.strip():
                raise ErrorExitException(f"FASTA header '{name}' has no mapped protein ID. Check -mp.")
            if pid in proteins:
                raise ErrorExitException(
                    f"FASTA headers '{proteins[pid].protein_id}' and '{name}' both map "
                    f"to protein ID '{pid}'. Check -mp.")
        proteins[pid] = ProteinRecord(name, extra, seq)
    log.info("Loading proteins fasta completed, total %s proteins loaded",
             f"{len(proteins):,}")
    return proteins


def _validate_protein_ids(gff: GFF3Data, coding_predicate, id_mapper, proteins: _Proteins) -> None:
    """Check one-to-one coverage before writing proteins or starting external tools."""
    owners: Dict[str, str] = {}
    for mrna in gff.get_records_by_predicate(coding_predicate):
        pid = id_mapper(mrna)
        if not pid or not pid.strip():
            raise ErrorExitException(f"mRNA '{mrna.id}' has no mapped protein ID. Check -mg.")
        if pid in owners:
            raise ErrorExitException(
                f"mRNAs '{owners[pid]}' and '{mrna.id}' both map to protein ID '{pid}'. Check -mg.")
        protein = proteins.get(pid)
        if protein is None or not protein.sequence.strip():
            raise ErrorExitException(
                f"mRNA '{mrna.id}' has no sequence for protein ID '{pid}'. Check -mg, -ip and -mp.")
        owners[pid] = mrna.id


def _translate_proteins(gff: GFF3Data, id_mapper,
                        coding_predicate: Callable[[Gff3Record], bool],
                        gene_code: GeneCode,
                        verbose: bool = False,
                        layout: Optional['_Layout'] = None) -> _Proteins:
    """Translate the CDS of every coding mRNA.

    ``layout``, when given, is ``_read_layout(gff)``: it names the coding
    mRNAs and their CDS records, which are otherwise searched in the tree.

    Mirrors ABAQS.translateProteinsFastaWithIdMapper().
    """
    log.info("Translating proteins from gff3 data using gcode '%s(%d)'",
             gene_code.names[0], gene_code.id)
    proteins: _Proteins = {}
    if layout is None:
        coding = [(rec, None) for rec in gff.get_records_by_predicate(coding_predicate)]
    else:
        coding = [(model.mrna, model.cds) for gene in layout.genes
                  for model in gene.models if model.coding]
    for rec, cds_recs in coding:
        scaffold_seq = gff.scaffolds.get(rec.seqid)
        if scaffold_seq is None:
            raise ValueError(f"Scaffold sequence data not found for mRNA[{rec.id}], "
                             f"scaffold:'{rec.seqid}'")
        seq, overhang = rec.get_translated_aminoacid_sequence(scaffold_seq, gene_code, cds_recs)
        pid = id_mapper(rec)
        if verbose and overhang:
            log.warning("GFF record '%s' have overhang after translation:'%s'",
                        rec.id, overhang)
        if pid is None:
            log.warning("Skipped mRNA '%s' protein id mapper return 'null'", rec)
        elif not seq:
            log.warning("Skipped mRNA '%s': empty aminoacid sequence", rec)
        else:
            proteins[pid] = ProteinRecord(pid, f"{rec.parent.id}:{rec.id}", seq)
    return proteins


def _load_domains(path: str, domains_re: 're.Pattern',
                  verbose: bool = False) -> Tuple[_Domains, int, int]:
    """Load Pfam domain assignments: protein id to lower-case Pfam ids.

    Returns ``(domains, added_count, skipped_count)``. Mirrors ABAQS.loadDomains().
    """
    domains: _Domains = {}
    added = skipped = 0
    with open_gzipped_or_plain(str(path)) as fh:
        for line in fh:
            line = line.rstrip('\n')
            m = domains_re.fullmatch(line)
            if m:
                # Java asks for the named groups only after the first match.
                if not added:
                    for group in ('id', 'domain'):
                        if group not in domains_re.groupindex:
                            raise ValueError(f"Domains mapper pattern has no group named '{group}'")
                if m.group('domain') is None:
                    raise ValueError("Domains mapper matched without a domain")
                pid  = m.group('id')
                pfam = m.group('domain').lower()
                current = domains.setdefault(pid, [])
                if pfam not in current:
                    current.append(pfam)
                added += 1
                if verbose:
                    log.info("Added domain '%s' to protein '%s'", pfam,
                             'null' if pid is None else pid)
            else:
                skipped += 1
                if verbose:
                    log.warning("Skipped line in domains file:'%s'", line)
    return domains, added, skipped


def _read_resource_or_file(prefix: str, path: Optional[str], resource_name: str) -> List[str]:
    """Lines of a user file or of the bundled resource. Mirrors openFileOrStream."""
    if path is not None:
        log.info("Using %s file: '%s'", prefix, path)
        with open_gzipped_or_plain(str(path)) as fh:
            return fh.read().splitlines()
    log.info("Using internal %s", prefix)
    resource = Path(__file__).parent / 'data' / resource_name
    with open_gzipped_or_plain(str(resource)) as fh:
        return fh.read().splitlines()


def _load_te_domains(prefix: str, path: Optional[str], resource_name: str) -> Set[str]:
    """Load a Pfam id list (lower case). Mirrors ABAQS.loadTEDomains()."""
    domains: Set[str] = set()
    for line in _read_resource_or_file(prefix, path, resource_name):
        if _COMMENT_LINE_RE.fullmatch(line):
            continue
        for m in _PFAM_IN_LINE_RE.finditer(line):
            domains.add(m.group(0).lower())
    log.info("Loaded total %s of %s", f"{len(domains):,}", prefix)
    return domains


def _load_reference_protein_length_distribution(path: Optional[str]) -> Dict[int, float]:
    """Load the reference protein-length distribution, normalised to sum 1.

    Keys are the integers in the first column. A line counts only if the
    whole line matches ``(\\d+)\\W+([\\d.\\-+e]+)``, so header and comment
    lines are ignored. The returned dict iterates in the order of the
    upstream ``HashMap``.

    Mirrors ABAQS.loadReferenceProteinLengthDistribution().
    """
    raw: Dict[int, float] = {}
    for line in _read_resource_or_file('reference protein lengths', path,
                                       'reference-proteins-length-distribution.tsv.gz'):
        m = _PROTEIN_LENGTH_RECORD_RE.fullmatch(line)
        if m:
            raw[int(m.group(1))] = float(m.group(2))

    keys = _java_hash_order(list(raw), _java_int_hash)
    total = 0.0
    for key in keys:
        total += raw[key]
    copy_order = _java_hash_order(keys, _java_int_hash, _java_copy_capacity(len(keys)))
    ret = {key: _java_div(raw[key], total) for key in copy_order}
    log.info("Loaded total %s record of the reference distribution", f"{len(ret):,}")
    return ret


# ---------------------------------------------------------------------------
# Gene records and factors
# ---------------------------------------------------------------------------

_MASKER_IDS = {
    'to_lower_case': 'TO_LOWER_CASE', 'TO_LOWER_CASE': 'TO_LOWER_CASE',
    'to_n': 'TO_N', 'TO_N': 'TO_N',
    # Upstream MaskerFunction.of maps TO_DOT to TO_N as well.
    'to_dot': 'TO_N', 'TO_DOT': 'TO_N',
}


def _resolve_masker(name: str) -> str:
    """MaskerFunction.of. The message is the upstream one, typo included."""
    try:
        return _MASKER_IDS[name]
    except KeyError:
        raise ValueError(f"Illegal masker function name:'{name}', accepted valuse "
                         f"are 'to_lower_case','to_n'") from None


_ASCII_LOWER = b'abcdefghijklmnopqrstuvwxyz'


def _compute_cds_masked_factor(scaffold_seq: str, mrna: Gff3Record, masker: str,
                               cds_recs: Optional[List[Gff3Record]] = None) -> float:
    """Fraction of CDS bases of ``mrna`` that are masked.

    ``cds_recs``, when given, is ``mrna.get_all_by_type(Gff3Type.CDS)`` read
    earlier.

    Mirrors ABAQS.computeScaffoldMaskedFactor().
    """
    total = masked = 0
    if cds_recs is None:
        cds_recs = mrna.get_all_by_type(Gff3Type.CDS)
    for cds in cds_recs:
        if cds.end < cds.start:
            continue
        if cds.start < 1 or cds.end > len(scaffold_seq):
            raise ValueError(
                f"CDS {cds.start}-{cds.end} of mRNA '{mrna.id}' is outside scaffold "
                f"'{mrna.seqid}' (length {len(scaffold_seq)}); upstream ABAQS fails "
                f"on this input")
        segment = scaffold_seq[cds.start - 1:cds.end]
        total += len(segment)
        if masker == 'TO_LOWER_CASE':
            if segment.isascii():
                # In ASCII exactly a to z are lower case.
                masked += len(segment) - len(segment.encode('ascii').translate(None, _ASCII_LOWER))
            else:
                masked += sum(1 for ch in segment if ch.islower())
        else:
            masked += segment.count('N') + segment.count('n')
    return _java_div(float(masked), float(total))


def _is_transposable_element(
    mrna: Gff3Record,
    domains: Optional[List[str]],
    portion_cds_masked: float,
    te_domains: Set[str],
    suspected_te_domains: Set[str],
    no_domain_cutoff: float,
    suspected_cutoff: float,
    verbose: bool = False,
) -> bool:
    """TE rule. Mirrors ABAQS.isTransposableElement().

    a. Any domain from the TE list.
    b. No domains, and the no-domain cutoff is NaN or CDS masking exceeds it.
    c. Only suspected domains, and the suspected cutoff is NaN or CDS masking
       exceeds it.
    """
    has_te = has_no_domain_te = has_suspected_te = has_other_domains = False
    if not domains:
        if math.isnan(no_domain_cutoff) or portion_cds_masked > no_domain_cutoff:
            has_no_domain_te = True
            if verbose:
                log.info("Detected no domains transposable element in record [%s], "
                         "portion of CDS masked:%s%%",
                         mrna.id, _f(portion_cds_masked * 100.0, 3))
    else:
        for dom in _java_hash_order(domains, _pfam_hash):
            if dom in te_domains:
                has_te = True
                if verbose:
                    log.info("Detected transposable element '%s' in record [%s]",
                             dom, mrna.id)
            if dom in suspected_te_domains and (
                    math.isnan(suspected_cutoff) or portion_cds_masked > suspected_cutoff):
                has_suspected_te = True
                if verbose:
                    log.info("Detected suspected transposable element '%s' in record [%s], "
                             "portion of CDS masked:%s%%",
                             dom, mrna.id, _f(portion_cds_masked * 100, 3))
            if dom not in suspected_te_domains:
                has_other_domains = True
    return has_te or has_no_domain_te or (not has_other_domains and has_suspected_te)


def _create_gene_records(
    gff: GFF3Data,
    masker: str,
    proteins: _Proteins,
    domains: _Domains,
    id_mapper,
    coding_predicate: Callable[[Gff3Record], bool],
    te_domains: Set[str],
    suspected_te_domains: Set[str],
    no_domain_cutoff: float,
    suspected_cutoff: float,
    verbose: bool = False,
) -> Dict[str, GeneRecord]:
    """One GeneRecord per coding mRNA of every top-level gene.

    The returned dict iterates in the order of the upstream
    ``HashMap<String, GeneRecord>``.

    Mirrors ABAQS.createGeneRecords().
    """
    records: Dict[str, GeneRecord] = {}
    for gene in gff.records:
        if gene.type != Gff3Type.gene:
            continue
        mrnas = gene.get_all_by_predicate(coding_predicate)
        if not mrnas:
            continue
        cds_start, cds_end = JAVA_INT_MAX, JAVA_INT_MIN
        for cds in gene.get_all_by_type(Gff3Type.CDS):
            cds_start = min(cds_start, cds.start)
            cds_end = max(cds_end, cds.end)
        for mrna in mrnas:
            protein_id = id_mapper(mrna)
            scaffold_seq = gff.scaffolds.get(mrna.seqid)
            if scaffold_seq is None:
                raise ValueError(f"Scaffold '{mrna.seqid}' of mRNA '{mrna.id}' has no "
                                 f"sequence; upstream ABAQS fails on this input")
            masked = _compute_cds_masked_factor(scaffold_seq, mrna, masker)
            record_domains = domains.get(protein_id)
            is_te = _is_transposable_element(
                mrna, record_domains, masked, te_domains, suspected_te_domains,
                no_domain_cutoff, suspected_cutoff, verbose)
            records[mrna.id] = GeneRecord(
                mrna, len(mrnas), cds_start, cds_end,
                proteins.get(protein_id),
                record_domains, masked, is_te)
    ordered = _java_hash_order(list(records), java_string_hash)
    return {mrna_id: records[mrna_id] for mrna_id in ordered}


# ---------------------------------------------------------------------------
# Annotation layout: the record tree read once
# ---------------------------------------------------------------------------
#
# The computation asks the record tree the same questions many times: which
# mRNAs of a gene are coding, where their CDS and exons are, which mRNAs
# enter the overlap mapping. It asks them again for the second pass, on a
# deep copy of the tree without the removed mRNAs. For an annotation of the
# usual shape the answers are read in one walk and kept in a ``_Layout``;
# the second pass takes its answers from the first layout and no copy of
# the tree is made. Any other shape, and the GTF dialect, use the functions
# that walk and copy the tree, which stay as they were.

class _MrnaModel:
    """What the computation reads of one mRNA record."""

    __slots__ = ('mrna', 'coding', 'cds', 'segments', 'protein_id', 'masked')

    def __init__(self, mrna: Gff3Record, coding: bool, cds: List[Gff3Record],
                 segments: tuple) -> None:
        self.mrna = mrna
        self.coding = coding          # what the GFF3 coding predicate returns
        self.cds = cds                # mrna.get_all_by_type(Gff3Type.CDS)
        self.segments = segments      # Feature.model_segments(mrna)
        self.protein_id: Optional[str] = None
        self.masked: Optional[float] = None   # set with protein_id, by the first pass


class _GeneLayout:
    """A top-level gene: its mRNA children and the CDS span of its other children."""

    __slots__ = ('gene', 'models', 'others', 'other_start', 'other_end')

    def __init__(self, gene: Gff3Record, models: List[_MrnaModel], others: int,
                 other_start: int, other_end: int) -> None:
        self.gene = gene
        self.models = models          # one per mRNA child, in order
        self.others = others          # number of children that are not mRNAs
        self.other_start = other_start
        self.other_end = other_end


class _Layout:
    """The record tree of ``records`` in the shape the two passes read."""

    __slots__ = ('tops', 'genes', 'models', 'segment_cache', 'partial')

    def __init__(self, tops: list, genes: List[_GeneLayout], models: List[_MrnaModel],
                 segment_cache: Dict[int, tuple], partial: Dict[int, List[Gff3Record]]) -> None:
        # (top-level record, None or _GeneLayout or _MrnaModel), in order.
        self.tops = tops
        self.genes = genes                    # the top-level genes, in order
        self.models = models                  # every mRNA, in document order
        self.segment_cache = segment_cache    # id(mrna) -> Feature.model_segments(mrna)
        # id(gene) -> the children that are left, for genes that lost an mRNA.
        self.partial = partial

    def gene_rnas(self) -> List[Tuple[Gff3Record, List[Gff3Record]]]:
        """Genes with more than one mRNA, each with its mRNAs."""
        return [(gene.gene, [model.mrna for model in gene.models])
                for gene in self.genes if len(gene.models) > 1]

    def track_mrnas(self) -> List[Gff3Record]:
        """What ``_mrnas_for_tracks`` returns for the tree."""
        return [model.mrna for model in self.models if model.mrna.children]


def _cds_span_below(rec: Gff3Record, start: int, end: int) -> Optional[Tuple[int, int]]:
    """``(start, end)`` widened by the CDS records in the subtree of ``rec``.

    Returns ``None`` when the subtree holds a gene, an mRNA or a record that
    is not a regular one.
    """
    regular = Gff3RecordCategory.regular
    t_gene, t_mrna, t_cds = Gff3Type.gene, Gff3Type.mRNA, Gff3Type.CDS
    stack = [rec]
    while stack:
        node = stack.pop()
        if node.category is not regular:
            return None
        ntype = node.type
        if ntype is t_cds:
            if node.start < start:
                start = node.start
            if node.end > end:
                end = node.end
        elif (ntype is t_gene or ntype is t_mrna) and node is not rec:
            return None
        if node.children:
            stack.extend(node.children)
    return start, end


def _model_of(mrna: Gff3Record, under_gene: bool) -> Optional[_MrnaModel]:
    """The model of an mRNA record, or ``None`` when a gene, an mRNA or a
    record that is not a regular one lies below it."""
    regular = Gff3RecordCategory.regular
    t_gene, t_mrna, t_exon, t_cds = Gff3Type.gene, Gff3Type.mRNA, Gff3Type.exon, Gff3Type.CDS
    exons: List[Tuple[int, int]] = []
    cds: List[Gff3Record] = []
    flat = True
    for child in mrna.children:
        if child.children or child.category is not regular:
            flat = False
            break
        ctype = child.type
        if ctype is t_cds:
            cds.append(child)
        elif ctype is t_exon:
            exons.append((child.start, child.end))
        elif ctype is t_gene or ctype is t_mrna:
            return None
    if flat:
        has_cds_child = bool(cds)
    else:
        # Records below the children: the order of get_all_by_type.
        exons, cds = [], []
        stack = list(reversed(mrna.children))
        while stack:
            node = stack.pop()
            if node.category is not regular:
                return None
            ntype = node.type
            if ntype is t_cds:
                cds.append(node)
            elif ntype is t_exon:
                exons.append((node.start, node.end))
            elif ntype is t_gene or ntype is t_mrna:
                return None
            if node.children:
                stack.extend(reversed(node.children))
        has_cds_child = any(child.type is t_cds for child in mrna.children)
    exons.sort()
    starts = [s for s, _ in exons]
    ends = [e for _, e in exons]
    if cds:
        segments = (starts, ends, min([r.start for r in cds]), max([r.end for r in cds]), True)
    else:
        segments = (starts, ends, JAVA_INT_MAX, JAVA_INT_MIN, False)
    return _MrnaModel(mrna, under_gene and has_cds_child, cds, segments)


def _read_layout(gff: GFF3Data) -> Optional[_Layout]:
    """The layout of a GFF3 annotation, or ``None`` for an unusual shape.

    The usual shape: genes are top-level records, mRNAs are top-level
    records or children of a top-level gene, no gene or mRNA lies anywhere
    else, and every record below a top-level record is a regular one. With
    it, ``_filter_by_mrna_ids_to_exclude`` keeps or drops whole mRNA
    subtrees and whole top-level records, and nothing else changes.
    """
    regular = Gff3RecordCategory.regular
    t_gene, t_mrna = Gff3Type.gene, Gff3Type.mRNA
    tops: list = []
    genes: List[_GeneLayout] = []
    models: List[_MrnaModel] = []
    for rec in gff.records:
        if rec.parent is not None:
            return None
        if rec.category is not regular:
            if rec.children or rec.type is not None:
                return None
            tops.append((rec, None))
            continue
        rtype = rec.type
        if rtype is t_gene:
            gene_models: List[_MrnaModel] = []
            others = 0
            start, end = JAVA_INT_MAX, JAVA_INT_MIN
            for child in rec.children:
                if child.type is t_mrna:
                    if child.parent is not rec or child.category is not regular:
                        return None
                    model = _model_of(child, True)
                    if model is None:
                        return None
                    gene_models.append(model)
                elif child.type is t_gene:
                    return None
                else:
                    span = _cds_span_below(child, start, end)
                    if span is None:
                        return None
                    start, end = span
                    others += 1
            item = _GeneLayout(rec, gene_models, others, start, end)
            genes.append(item)
            models.extend(gene_models)
            tops.append((rec, item))
        elif rtype is t_mrna:
            model = _model_of(rec, False)
            if model is None:
                return None
            models.append(model)
            tops.append((rec, model))
        else:
            if _cds_span_below(rec, 0, 0) is None:
                return None
            tops.append((rec, None))
    return _Layout(tops, genes, models, {id(m.mrna): m.segments for m in models}, {})


def _filtered_layout(layout: _Layout, gff: GFF3Data, mrna_ids: Set[str]
                     ) -> Tuple[_Layout, GFF3Data]:
    """The layout without the given mRNAs, and the records it stands for.

    The second value has the top-level records and scaffolds that
    ``gff.clone_with_record_predicate(_filter_by_mrna_ids_to_exclude(mrna_ids))``
    keeps, as the records of ``gff`` and not as copies. A gene named in
    ``partial`` of the returned layout still has all its children there.
    """
    tops: list = []
    genes: List[_GeneLayout] = []
    models: List[_MrnaModel] = []
    partial: Dict[int, List[Gff3Record]] = {}
    records: List[Gff3Record] = []
    for rec, item in layout.tops:
        if item is None:
            pass
        elif type(item) is _GeneLayout:
            # An mRNA stays when it is not excluded and has a child.
            kept = [m for m in item.models if m.mrna.id not in mrna_ids and m.mrna.children]
            if not kept and not item.others:
                continue
            if len(kept) != len(item.models):
                dropped = {id(m.mrna) for m in item.models} - {id(m.mrna) for m in kept}
                partial[id(rec)] = [c for c in rec.children if id(c) not in dropped]
                item = _GeneLayout(rec, kept, item.others, item.other_start, item.other_end)
            genes.append(item)
            models.extend(kept)
        else:
            if item.mrna.id in mrna_ids or not item.mrna.children:
                continue
            models.append(item)
        tops.append((rec, item))
        records.append(rec)
    new_scaffolds: Optional[Dict[str, str]] = None
    if gff.scaffolds:
        accepted = {rec.seqid for rec in records if rec.seqid is not None}
        new_scaffolds = {name: gff.scaffolds[name]
                         for name in _java_hash_order(list(gff.scaffolds), java_string_hash)
                         if name in accepted}
    return (_Layout(tops, genes, models, layout.segment_cache, partial),
            GFF3Data(records, new_scaffolds))


class _FilteredAnnotation(GFF3Data):
    """The annotation after filtering, copied from its source on demand.

    ``records`` is the deep copy that ``clone_with_record_predicate`` makes;
    it is made when ``records`` is first read. Writing in the GFF3 dialect
    does not need the copy: every record of the copy prints the same line
    as the record it was copied from.
    """

    def __init__(self, source: GFF3Data, record_filter, layout: _Layout,
                 view: GFF3Data) -> None:
        self._source = source
        self._record_filter = record_filter
        self._layout = layout
        self._view = view
        self._clone: Optional[GFF3Data] = None

    def _cloned(self) -> GFF3Data:
        if self._clone is None:
            clone = self._source.clone_with_record_predicate(self._record_filter)
            clone.scaffolds = self._view.scaffolds      # same names and sequences
            self._clone = clone
        return self._clone

    @property
    def records(self) -> List[Gff3Record]:
        return self._cloned().records

    @records.setter
    def records(self, value: List[Gff3Record]) -> None:
        self._cloned().records = value

    @property
    def scaffolds(self) -> Dict[str, str]:
        return self._view.scaffolds

    @scaffolds.setter
    def scaffolds(self, value: Dict[str, str]) -> None:
        self._view.scaffolds = value
        if self._clone is not None:
            self._clone.scaffolds = value

    def write_all(self, out, fasta_width: int = 70,
                  parser_support: Optional[GffParserSupport] = None) -> None:
        support = parser_support or GffParserSupport.gff()
        if self._clone is not None or type(support) is not GffParserSupport:
            self._cloned().write_all(out, fasta_width, support)
            return
        partial = self._layout.partial
        for rec in self._view.records:
            kept = partial.get(id(rec)) if partial else None
            if kept is None:
                rec.write(out, support)
            else:
                out.write(_gff3_line(rec, support))
                for child in kept:
                    child.write(out, support)
            if rec.category == Gff3RecordCategory.fasta:
                _write_scaffolds(out, self._view.scaffolds, fasta_width)


def _gene_records_from_layout(
    layout: _Layout,
    scaffolds: Dict[str, str],
    masker: str,
    proteins: _Proteins,
    domains: _Domains,
    id_mapper,
    te_domains: Set[str],
    suspected_te_domains: Set[str],
    no_domain_cutoff: float,
    suspected_cutoff: float,
    verbose: bool = False,
) -> Dict[str, GeneRecord]:
    """``_create_gene_records`` for the records a layout stands for.

    The protein id and the masked fraction of an mRNA are computed in the
    first pass and reused in the second: they depend on the mRNA and its
    scaffold only.
    """
    records: Dict[str, GeneRecord] = {}
    for gene in layout.genes:
        coding = [model for model in gene.models if model.coding]
        if not coding:
            continue
        cds_start, cds_end = gene.other_start, gene.other_end
        for model in gene.models:
            segments = model.segments
            if segments[2] < cds_start:
                cds_start = segments[2]
            if segments[3] > cds_end:
                cds_end = segments[3]
        for model in coding:
            mrna = model.mrna
            masked = model.masked
            if masked is None:
                protein_id = id_mapper(mrna)
                scaffold_seq = scaffolds.get(mrna.seqid)
                if scaffold_seq is None:
                    raise ValueError(f"Scaffold '{mrna.seqid}' of mRNA '{mrna.id}' has no "
                                     f"sequence; upstream ABAQS fails on this input")
                masked = _compute_cds_masked_factor(scaffold_seq, mrna, masker, model.cds)
                model.protein_id = protein_id
                model.masked = masked
            else:
                protein_id = model.protein_id
                if scaffolds.get(mrna.seqid) is None:
                    raise ValueError(f"Scaffold '{mrna.seqid}' of mRNA '{mrna.id}' has no "
                                     f"sequence; upstream ABAQS fails on this input")
            record_domains = domains.get(protein_id)
            is_te = _is_transposable_element(
                mrna, record_domains, masked, te_domains, suspected_te_domains,
                no_domain_cutoff, suspected_cutoff, verbose)
            records[mrna.id] = GeneRecord(
                mrna, len(coding), cds_start, cds_end,
                proteins.get(protein_id),
                record_domains, masked, is_te)
    ordered = _java_hash_order(list(records), java_string_hash)
    return {mrna_id: records[mrna_id] for mrna_id in ordered}


def _is_incomplete(record: GeneRecord, fix_internal_stops: bool = False) -> bool:
    """Mirrors ABAQS.isIncomplete().

    Complete means: starts with M or the mRNA has a ``start_codon`` child,
    and ends with ``*`` or the mRNA has a ``stop_codon`` child. Upstream
    then has a loop meant to flag internal stop codons, but at every
    position it tests the first residue. So an internal stop is not
    flagged, and a model that passed both tests is incomplete when its
    protein begins with ``*`` and has at least three residues (the loop
    runs from the second residue to the one before the last). That needs
    a ``start_codon`` child, since the first residue is not M.

    ``fix_internal_stops`` adds the test the loop was written for: a ``*``
    between the first and the last residue makes the model incomplete.
    """
    if record.protein is None or record.protein.sequence is None:
        return True
    protein = record.protein.sequence.upper()
    children = record.mrna.children
    if protein[0] == 'M' or any(c.type == Gff3Type.start_codon for c in children):
        if protein[-1] == '*' or any(c.type == Gff3Type.stop_codon for c in children):
            if protein[0] == '*' and len(protein) >= 3:
                return True
            return fix_internal_stops and '*' in protein[1:-1]
        return True
    return True


def _compute_incomplete_genes_factor(gene_records: Dict[str, GeneRecord],
                                     verbose: bool = False,
                                     fix_internal_stops: bool = False
                                     ) -> Tuple[float, List[str]]:
    """Mirrors ABAQS.computeIncompleteGenesFactor().

    Only records with a non-empty protein are tested. The denominator is
    the number of gene records.
    """
    incomplete_ids: List[str] = []
    for record in gene_records.values():
        if record.protein is not None and len(record.protein.sequence) > 0:
            if _is_incomplete(record, fix_internal_stops):
                incomplete_ids.append(record.mrna.id)
                if verbose:
                    log.info("Incomplete gene: [%s]:'%s'",
                             record.mrna.id, record.protein.sequence)
    log.info("Found %s incomplete genes", f"{len(incomplete_ids):,}")
    factor = 1.0 - _java_div(float(len(incomplete_ids)), float(len(gene_records)))
    return factor, incomplete_ids


def _compute_te_factor(gene_records: Dict[str, GeneRecord],
                       verbose: bool = False) -> Tuple[float, List[str]]:
    """Mirrors ABAQS.computeTransposableElementsFactor()."""
    te_ids: List[str] = []
    for record in gene_records.values():
        if record.detected_transposable_element:
            te_ids.append(record.mrna.id)
            if verbose:
                if record.domains is not None:
                    shown = ','.join(_java_hash_order(record.domains, _pfam_hash))
                else:
                    shown = 'no domains'
                log.info("Found TE: [%s]:%s", record.mrna.id, shown)
    log.info("Found %s TE or suspected TE", f"{len(te_ids):,}")
    return _java_div(float(len(te_ids)), float(len(gene_records))), te_ids


# ---------------------------------------------------------------------------
# Isoform detection
# ---------------------------------------------------------------------------

def _filter_by_mrna_ids_to_exclude(mrna_ids: Set[str]
                                   ) -> Callable[[Gff3Record], Gff3RecordFilteringResult]:
    """Record filter that drops the given mRNAs and whatever becomes empty.

    Mirrors ABAQS.getFilterBymRnaIdsToExclude().
    """
    def _filter(rec: Gff3Record) -> Gff3RecordFilteringResult:
        if rec.category == Gff3RecordCategory.regular:
            if rec.type == Gff3Type.gene:
                return Gff3RecordFilteringResult.accepted_if_not_empty
            if rec.type == Gff3Type.mRNA:
                if rec.id in mrna_ids:
                    return Gff3RecordFilteringResult.rejected
                return Gff3RecordFilteringResult.accepted_if_not_empty
        return Gff3RecordFilteringResult.accepted
    return _filter


def _select_isoforms_to_remove(isoforms: _JavaHashSet,
                               fix_isoform_ties: bool = False) -> IsoformGroup:
    """Split a group into its longest protein and the rest.

    Mirrors ABAQS.selectIsoformsToRemove(): stable sort by protein length,
    descending, over the Java iteration order of the set. With
    ``fix_isoform_ties`` proteins of equal length are ordered by mRNA id
    (numbers compared as numbers), so the choice does not depend on hash
    order.
    """
    if fix_isoform_ties:
        ranked = sorted(isoforms.in_java_order(),
                        key=lambda r: (-r.protein_length(), _natural_key(r.mrna.id), r.mrna.id))
    else:
        ranked = isoforms.sorted_by_protein_length_desc()
    return IsoformGroup(ranked[0], _JavaHashSet(ranked[1:]))


def _distinct_sets(collected: Dict[str, _JavaHashSet]) -> List[_JavaHashSet]:
    seen: Set[int] = set()
    ret: List[_JavaHashSet] = []
    for group in collected.values():
        if id(group) not in seen:
            seen.add(id(group))
            ret.append(group)
    return ret


def _gene_record_for_isoform(gene_records: Dict[str, GeneRecord], mrna_id: str,
                             context: str) -> GeneRecord:
    record = gene_records.get(mrna_id)
    if record is None:
        raise ValueError(
            f"mRNA '{mrna_id}' is an isoform candidate ({context}) but is not a "
            f"protein-coding gene record (it has no CDS, is marked pseudo, or its "
            f"parent is not a gene); upstream ABAQS fails on this input "
            f"(NullPointerException)")
    return record


def _mrnas_for_tracks(gff: GFF3Data) -> Optional[List[Gff3Record]]:
    """mRNA records that survive ``_filter_by_mrna_ids_to_exclude(set())``.

    Returns ``None`` when an mRNA has a gene or mRNA below it. Without such
    nesting, cloning the annotation with ``_filter_by_mrna_ids_to_exclude``
    keeps an mRNA exactly when its id is not excluded and it has a child,
    keeps all records below it, and keeps the record order. Repeated cloning
    with sets E1, E2, ... keeps the same mRNAs as one filter with their
    union. The overlap tracks of ``_detect_isoforms`` can then be built from
    this list without cloning the annotation in every round.
    """
    nested = (Gff3Type.gene, Gff3Type.mRNA)
    mrnas = gff.get_records_by_predicate(lambda r: r.type == Gff3Type.mRNA)
    for mrna in mrnas:
        stack = list(mrna.children)
        while stack:
            rec = stack.pop()
            if rec.type in nested:
                return None
            stack.extend(rec.children)
    return [mrna for mrna in mrnas if mrna.children]


def _validate_mrna_ids(gff: GFF3Data) -> None:
    """Check the original tree, before filtering can hide a duplicate with no children."""
    seen: Set[str] = set()
    for mrna in gff.get_records_by_predicate(lambda r: r.type == Gff3Type.mRNA):
        if not mrna.id or not mrna.id.strip() or mrna.id in seen:
            raise ErrorExitException(
                f"Expected unique, nonempty mRNA IDs. Invalid ID: {mrna.id!r}")
        seen.add(mrna.id)


def _stable_track_order(mrnas: List[Gff3Record]) -> List[Gff3Record]:
    """Make both greedy traversal and equal-start index entries independent of file order."""
    # Natural keys alone equate forms such as tx2, TX2 and tx02.
    return sorted(mrnas, key=lambda m: (_natural_key(m.id), m.id))


def _detect_isoforms(gff: GFF3Data, gene_records: Dict[str, GeneRecord],
                     isoforms_min_overlap: float, verbose: bool = False,
                     shuffle_seed: Optional[int] = None,
                     fixes: Fixes = NO_FIXES,
                     layout: Optional[_Layout] = None) -> Dict[str, IsoformGroup]:
    """Group mRNAs into isoform sets. Returns longest mRNA id to group.

    Mirrors ABAQS.detectIsoforms(), including these upstream properties:
      - every mRNA of a multi-mRNA gene starts in a set of its own; two sets
        merge only when the overlap mapping reports the pair;
      - a set that never merges still counts as an isoform group;
      - the mapping is repeated on data without the non-longest members
        found so far, until no pair above the cutoff is reported.

    ``fixes.zero_cds`` leaves mRNAs without CDS out of both steps;
    ``fixes.isoform_ties`` changes which member of a group is kept.
    ``fixes.stable_overlaps`` also orders candidates before matching.

    With ``verbose`` the groups are returned in the order in which upstream
    iterates its result map (the order of the lines "is isoform, will be
    removed"); without it the order is not specified.

    ``layout``, when given, stands for the records of ``gff``: the genes
    with several mRNAs, the mRNAs of the overlap mapping and their segments
    are taken from it and the tree of ``gff`` is not read.
    """
    collected: Dict[str, _JavaHashSet] = {}

    def in_upstream_order(records: List[GeneRecord]) -> List[GeneRecord]:
        """The order in which a Java HashSet of the records is iterated.
        It decides only the order of the returned groups, which is read
        for the verbose log alone, so it is left out otherwise."""
        return _java_hash_order(records, GeneRecord.java_hash) if verbose else records

    def point(key: str, group: _JavaHashSet) -> None:
        """``collected[key] = group``, keeping ``map_keys`` of the sets current."""
        previous = collected.get(key)
        if previous is not None and previous is not group:
            previous.map_keys.discard(key)
        collected[key] = group
        group.map_keys.add(key)

    def own_set(key: str) -> _JavaHashSet:
        """``collected.setdefault(key, _JavaHashSet())``."""
        group = collected.get(key)
        if group is None:
            group = _JavaHashSet()
            point(key, group)
        return group

    gff_isoforms_count = 0
    if layout is None:
        gene_rnas = ((gene, gene.get_all_by_type(Gff3Type.mRNA))
                     for gene in gff.get_records_by_predicate(lambda r: r.type == Gff3Type.gene))
    else:
        gene_rnas = layout.gene_rnas()
    for gene, all_rnas in gene_rnas:
        if fixes.zero_cds:
            all_rnas = [r for r in all_rnas if r.get_segments_by_type(Gff3Type.CDS)]
        if len(all_rnas) > 1:
            gff_isoforms_count += 1
            records = [_gene_record_for_isoform(
                           gene_records, mrna.id, f"gene '{gene.id}' has several mRNAs")
                       for mrna in all_rnas]
            # Upstream collects the records of the gene in a HashSet and
            # adds them to the map in the order of that set.
            for record in in_upstream_order(records):
                own_set(record.mrna.id).add(record)
    if verbose:
        log.info("Found %s GFF3 isoforms", f"{gff_isoforms_count:,}")

    current = gff
    # Without nested genes or mRNAs the tracks are built from the mRNA list
    # and the ids excluded so far; otherwise the annotation is cloned in
    # every round, as upstream does. Both give the same tracks.
    if layout is None:
        track_mrnas = _mrnas_for_tracks(gff)
        segment_cache: Dict[int, tuple] = {}
    else:
        track_mrnas = layout.track_mrnas()
        segment_cache = layout.segment_cache
    if fixes.stable_overlaps and track_mrnas is not None:
        track_mrnas = _stable_track_order(track_mrnas)
    excluded_so_far: Set[str] = set()
    overlapped_count = 0
    max_rounds = len(gene_records) + 2
    for _round in range(max_rounds + 1):
        exclude: Set[str] = set()
        for group in _distinct_sets(collected):
            exclude |= _select_isoforms_to_remove(group, fixes.isoform_ties).others.ids()
        detected = False
        if track_mrnas is not None:
            excluded_so_far |= exclude
            track = FeatureTrack.create_from_mrnas(
                [m for m in track_mrnas if m.id not in excluded_so_far], 'gff3Data',
                model=True, shuffle_seed=shuffle_seed, skip_without_cds=fixes.zero_cds,
                segment_cache=segment_cache)
        else:
            current = current.clone_with_record_predicate(
                _filter_by_mrna_ids_to_exclude(exclude))
            if not gc.isenabled():
                gc.collect()        # the previous clone is cyclic garbage
            mrnas = current.get_records_by_predicate(lambda r: r.type == Gff3Type.mRNA)
            if fixes.stable_overlaps:
                mrnas = _stable_track_order(mrnas)
            track = FeatureTrack.create_from_mrnas(
                mrnas, 'gff3Data', model=True, shuffle_seed=shuffle_seed,
                skip_without_cds=fixes.zero_cds)
        mapping = FeatureTrack.map_two_tracks_by_position_overlap(
            track, track, FeaturePair.compare_by_overlap_desc,
            _log_mapping_progress if verbose else None)
        for pair in mapping.mapped_pairs:
            if not pair.overlap > isoforms_min_overlap:
                continue
            detected = True
            overlapped_count += 1
            id_a, id_b = pair.a.name, pair.b.name
            set_a = collected.get(id_a)
            set_b = collected.get(id_b)
            if set_a is None and set_b is None:
                rec_a = _gene_record_for_isoform(gene_records, id_a, f"overlaps '{id_b}'")
                rec_b = _gene_record_for_isoform(gene_records, id_b, f"overlaps '{id_a}'")
                # A HashSet of the two in upstream, added in its order.
                for rec in in_upstream_order([rec_a, rec_b]):
                    own_set(rec.mrna.id).add(rec)
            elif set_a is not None and set_b is None:
                set_a.add(_gene_record_for_isoform(gene_records, id_b, f"overlaps '{id_a}'"))
                point(id_b, set_a)
            elif set_b is not None and set_a is None:
                set_b.add(_gene_record_for_isoform(gene_records, id_a, f"overlaps '{id_b}'"))
                point(id_a, set_b)
            elif not set_a.content_equals(set_b):
                # Remove every key that points at set_b. Upstream scans the
                # whole map for them; the sets keep track of their keys.
                for key in set_b.map_keys:
                    del collected[key]
                set_b.map_keys = set()
                members_b = set_b.in_java_order()
                set_a.add_all(set_b)
                for rec in members_b:
                    point(rec.mrna.id, set_a)
        if not detected:
            break
    else:
        raise RuntimeError("Isoform detection did not converge")

    if verbose:
        log.info("Found %s gene pairs overlapped by > %s%%",
                 f"{overlapped_count:,}", _f(isoforms_min_overlap * 100.0, 2))
    if not verbose:
        selected = [_select_isoforms_to_remove(group, fixes.isoform_ties)
                    for group in _distinct_sets(collected)]
        return {group.longest.mrna.id: group for group in selected}
    # The result is listed as upstream's result map is iterated: a HashMap
    # keyed by the longest record, filled in the order of the values of the
    # HashMap ``collectedIsoforms``. Entries that share a bucket follow the
    # order of insertion, which goes back to the order of the mapped pairs;
    # upstream leaves that one to identity hashes, so two groups in one
    # bucket can come in either order there.
    groups = _distinct_sets({key: collected[key]
                             for key in _java_hash_order(list(collected), java_string_hash)})
    selected = [_select_isoforms_to_remove(group, fixes.isoform_ties) for group in groups]
    return {group.longest.mrna.id: group
            for group in _java_hash_order(selected, lambda g: g.longest.java_hash())}


def _log_mapping_progress(processed: int, total: int, mapped: int) -> None:
    """The progress line of the overlap mapping (``%,d(%.2f%%)`` upstream;
    "NaN" for a track without features)."""
    share = _f(100.0 * processed / total, 2) if total else 'NaN'
    log.info("Processed %s(%s%%) features, mapped: %s",
             f"{processed:,}", share, f"{mapped:,}")


def _natural_compare_key(text: str) -> List[Tuple[int, int, bytes]]:
    """Mirror TextHelper.compareStringAndNumbers in ABAQS 1.1.

    Java compares two ASCII digit runs numerically and all other pairs as
    UTF-16 strings. A nonnumeric run starts either below '0' or above '9',
    so digit runs form one contiguous group between those two text ranges.
    Compare significant digits by length then lexically, avoiding Python's
    limit on conversion of long decimal strings to integers.
    """
    key = []
    for token in re.findall(r'[0-9]+|[^0-9]+', text):
        if '0' <= token[0] <= '9':
            digits = token.lstrip('0')
            key.append((1, len(digits), digits.encode('ascii')))
        else:
            key.append((0 if token[0] < '0' else 2, 0, token.encode('utf-16-be', 'surrogatepass')))
    return key


def _natural_compare(left: str, right: str) -> int:
    """Compare two IDs using the same keys that are cached by list.sort."""
    a, b = _natural_compare_key(left), _natural_compare_key(right)
    return (a > b) - (a < b)


def _natural_key(text: str) -> List[Tuple[int, int, bytes]]:
    """Case-insensitive variant used for the verbose isoform list."""
    return _natural_compare_key(text.lower())


def _log_isoforms(isoforms: Dict[str, IsoformGroup]) -> None:
    for longest_id in sorted(isoforms, key=_natural_key):
        group = isoforms[longest_id]
        longest = group.longest
        tail = group.others.sorted_by_protein_length_desc()
        tail_ids = ':'.join(f"[{r.mrna.id}]" for r in tail)
        tail_details = ':'.join(
            f"({r.mrna.start}-{r.mrna.end}/{r.protein_length()} aa)" for r in tail)
        log.info("Isoform: [%s]:%s %s/(%d-%d/%d aa):%s (%s)",
                 longest.mrna.id, tail_ids, longest.mrna.seqid, longest.mrna.start,
                 longest.mrna.end, longest.protein_length(), tail_details,
                 longest.mrna.strand.name if longest.mrna.strand else None)


# ---------------------------------------------------------------------------
# Protein length distribution
# ---------------------------------------------------------------------------

class _VerboseTable:
    """Context manager for a verbose table: a file in the folder, or stdout."""

    def __init__(self, folder: Optional[str], file_name: str):
        self._path = Path(folder) / file_name if folder is not None else None
        self._fh = None

    def __enter__(self):
        if self._path is None:
            return sys.stdout
        self._fh = open(self._path, 'w', encoding='utf-8', newline='\n')
        return self._fh

    def __exit__(self, *exc) -> None:
        if self._fh is not None:
            self._fh.close()
        else:
            sys.stdout.flush()


def _compute_organism_protein_length_distribution(
    proteins: List[ProteinRecord],
    bin_size: int,
    verbose: bool = False,
    verbose_output_folder: Optional[str] = None,
) -> Dict[int, float]:
    """Bin protein lengths; return bin index to fraction of proteins.

    Bin ``i`` covers lengths ``[i * bin_size, (i + 1) * bin_size)``; the
    last bin is the one that holds the longest protein.

    Mirrors ABAQS.loadOrganismProteinLengthDistribution() and
    CollectionsHelper.binCollectionWithFixedBinSize(..., 0.0, NaN).
    """
    if not proteins:
        raise ValueError("No protein left for the length distribution (every gene "
                         "record is a transposable element, or there are no gene "
                         "records); upstream ABAQS fails on this input")
    step = float(bin_size)
    entries = sorted(proteins, key=lambda p: len(p.sequence))
    max_value = float(len(entries[-1].sequence))
    number_of_bins = int(math.floor(max_value / step))
    bins: List[List[ProteinRecord]] = [[] for _ in range(number_of_bins + 1)]
    for protein in entries:
        index = int(math.floor(float(len(protein.sequence)) / step))
        if 0 <= index < len(bins):
            bins[index].append(protein)

    total = float(len(proteins))
    ret = {index: len(members) / total for index, members in enumerate(bins)}
    if verbose or verbose_output_folder is not None:
        with _VerboseTable(verbose_output_folder, BINS_VERBOSE_FILE) as out:
            out.write("bin\tstart\tend\tcount\tnosmalized count\tlist\n")
            for index, members in enumerate(bins):
                start = index * step
                listed = ','.join(f"{p.protein_id}:{len(p.sequence)}" for p in members)
                out.write(f"{index}\t{_f(start, 6)}\t{_f(start + step, 6)}\t{len(members)}\t"
                          f"{_f(ret[index], 12)}\t{listed}\n")
    log.info("Binned %s proteins to %s bins", f"{len(proteins):,}", f"{len(ret):,}")
    return ret


def _compute_protein_length_distribution_factor(
    organism_dist: Dict[int, float],
    reference_dist: Dict[int, float],
    verbose: bool = False,
    verbose_output_folder: Optional[str] = None,
) -> Tuple[float, float, float, float]:
    """Compare the organism distribution with the reference.

    For every key ``k > 0`` of either distribution:
        diff = (k + 0.5) * (reference[k] - organism[k])
        base = (k + 0.5) * reference[k]
    factor = clamp(1 - sum(diff) / sum(base), 0, 1)

    Organism keys are bin indexes; reference keys are the integers of the
    first column of the reference file. The reference must therefore be
    binned with the same ``--protein-length-binning`` (default 5).

    The sums run in the iteration order of the upstream ``HashMap``.
    Returns ``(factor, raw_factor, total_diff, total_base)``.

    Mirrors ABAQS.computeProteinLengthDistributionFactor().
    """
    pairs: Dict[int, List[float]] = {}      # key -> [organism, reference]
    for key, value in organism_dist.items():
        pairs.setdefault(key, [0.0, 0.0])[0] = value
    for key, value in reference_dist.items():
        pairs.setdefault(key, [0.0, 0.0])[1] = value

    sum_diff = 0.0
    sum_base = 0.0
    rows: List[str] = []
    want_table = verbose or verbose_output_folder is not None
    for key in _java_hash_order(list(pairs), _java_int_hash):
        if key > 0:
            organism_value, reference_value = pairs[key]
            diff = (float(key) + 0.5) * (reference_value - organism_value)
            base = (float(key) + 0.5) * reference_value
            sum_diff += diff
            sum_base += base
            if want_table:
                rows.append(f"{key}\t{_f(reference_value, 12)}\t{_f(organism_value, 12)}\t"
                            f"{_f(diff, 12)}\t{_f(base, 12)}\n")
    raw = 1.0 - _java_div(sum_diff, sum_base)
    if want_table:
        with _VerboseTable(verbose_output_folder, COMPUTATIONS_VERBOSE_FILE) as out:
            out.write("length\treferenceValue\torganismValue\tdiff\tbase\n")
            out.writelines(rows)
            out.write(f"\n\nTotal diff:\t{_f(sum_diff, 12)}\n")
            out.write(f"Total base:\t{_f(sum_base, 12)}\n")
            out.write(f"Raw PLD factor:\t{_f(raw, 12)}\n")

    if raw < 0.0:
        factor = 0.0
    elif raw > 1.0:
        factor = 1.0
    else:
        factor = raw            # includes NaN, as in upstream
    return factor, raw, sum_diff, sum_base


# ---------------------------------------------------------------------------
# External tools (upstream --busco-command-line / --interpro-command-line)
# ---------------------------------------------------------------------------

# SequenceHelper.AMINOACID_SEQUENCE_VALID. Upstream takes the first match
# and reports an error unless it covers the whole sequence; an empty
# sequence is an error too. Both amount to "no full match".
_AMINOACID_SEQUENCE_VALID = re.compile(r'[arndcqeghilkmfpstwyuvbzx]+\*?',
                                       re.IGNORECASE | re.ASCII)


def _dump_fasta(proteins: _Proteins, path: str, fasta_width: int,
                remove_stop_codons: str = 'none') -> None:
    """Write proteins as FASTA, sorted by id. Mirrors ABAQS.dumpFasta(),
    with its three warning lines for a sequence that is not made of amino
    acid letters and at most one stop at the end."""
    with open_text_output(path) as out:
        # Tied IDs such as p1 and p01 retain the iteration order of the
        # upstream HashMap, keyed by the mapped ID rather than the header.
        ids = _java_hash_order(list(proteins), lambda k: 0 if k is None else java_string_hash(k))
        ids.sort(key=lambda k: _natural_compare_key(proteins[k].protein_id))
        for key in ids:
            protein = proteins[key]
            seq = protein.sequence
            if _AMINOACID_SEQUENCE_VALID.fullmatch(seq) is None:
                log.warning("Potentially invalid protein sequence")
                log.warning(">%s %s", protein.protein_id,
                            'null' if protein.extra is None else protein.extra)
                log.warning("%s", seq)
            if remove_stop_codons == 'all':
                seq = seq.replace('*', '')
            if not seq:
                continue
            header = f">{protein.protein_id}"
            if protein.extra:
                header += f" {protein.extra}"
            out.write(header + '\n')
            for start in range(0, len(seq), fasta_width):
                out.write(seq[start:start + fasta_width] + '\n')


def _substitute_working_dir(command: str, working_dir: str) -> str:
    return _WORKING_DIR_SUBST_RE.sub(lambda _m: working_dir, command)


def _default_working_dir() -> str:
    """The working directory when -wd is not given: $TMPDIR if it is set,
    else the current directory. As in upstream since commit cbfe3c3."""
    tmp_dir = os.environ.get('TMPDIR')
    return tmp_dir if tmp_dir is not None else '.'


# The external tools get paths as text. Upstream builds that text with
# java.nio.file.Path, which keeps "." components ("./busco"), where pathlib
# drops them ("busco"). The three helpers below give the Java text.

def _java_path(text: str) -> str:
    """Path.of(text).toString(): no repeated or trailing slashes."""
    if os.sep != '/':
        return str(Path(text)) if text else ''
    parts = [part for part in text.split('/') if part]
    joined = '/'.join(parts)
    return '/' + joined if text.startswith('/') else joined


def _java_resolve(base: str, name: str) -> str:
    """Path.resolve(name).toString() for a plain file name."""
    if os.sep != '/':
        return str(Path(base) / name) if base else name
    if not base:
        return name
    return base + name if base.endswith('/') else base + '/' + name


def _java_absolute(path: str) -> str:
    """Path.toAbsolutePath().toString(): the current directory in front of
    a relative path, nothing normalised."""
    if os.path.isabs(path):
        return path
    return _java_resolve(os.getcwd(), path) if path else os.getcwd()


def _run_external(command: List[str], cwd: str, what: str) -> None:
    """Run a tool with the output streams of this process and no input, as
    upstream does since commit cbfe3c3."""
    sys.stdout.flush()
    sys.stderr.flush()
    result = subprocess.run(command, cwd=cwd, stdin=subprocess.DEVNULL)
    if result.returncode != 0:
        raise ErrorExitException(f"{what} analisys failed, rc={result.returncode}")


def _run_busco_command(busco_command: str, working_dir: str,
                       proteins: _Proteins, fasta_width: int, *, strict: bool = False) -> BuscoData:
    """Run BUSCO on the proteins. Mirrors the --busco-command-line branch of
    ABAQS.computeOrLoadBuscoData() unless strict output selection is requested."""
    busco_dir_text = _java_resolve(_java_path(working_dir), 'busco')
    busco_dir = Path(busco_dir_text)
    busco_dir.mkdir(parents=True, exist_ok=True)
    if strict:
        # Isolate concurrent runs and retain their files for inspection. Split
        # first so spaces inside the substituted path stay in one argument.
        busco_dir_text = tempfile.mkdtemp(prefix='run-', dir=str(busco_dir.resolve()))
        command = [_substitute_working_dir(tok, busco_dir_text) for tok in busco_command.split()]
    else:
        command = _substitute_working_dir(busco_command, busco_dir_text).split()
    protein_fasta = _java_resolve(busco_dir_text, 'busco-proteins.fasta')
    _dump_fasta(proteins, protein_fasta, fasta_width, 'none')
    busco_output_text = _java_absolute(_java_resolve(busco_dir_text, 'busco-output'))
    busco_output = Path(busco_output_text)
    # The tool runs inside the busco folder and gets the proteins as an
    # absolute path. By default --out_path follows -wd, so a relative
    # -wd names a folder below the one the tool runs in (as in upstream).
    command += ['--mode', 'prot', '--in', _java_absolute(protein_fasta), '--out_path', busco_dir_text,
                '--out', busco_output.name, '--force']
    log.info("Computing BUSCO using command line '%s' in directory: '%s'", ' '.join(command), busco_dir_text)
    _run_external(command, busco_dir_text, 'BUSCO')
    # FilesHelper.loadDirectory visits immediate children in filesystem order.
    first = None
    if busco_output.is_dir():
        summaries = (p for p in busco_output.iterdir()
                     if p.is_file() and _BUSCO_OUTPUT_FILTER_RE.fullmatch(p.name))
        first = next(summaries, None)
        if strict and first is not None:
            if next(summaries, None) is not None:
                raise ErrorExitException(f"Multiple BUSCO summaries in '{busco_output}'")
            if not first.resolve().is_relative_to(busco_dir_text):
                raise ErrorExitException(f"BUSCO summary points outside the current run: '{first}'")
    log.info("Computing BUSCO completed")
    if first is None:
        raise ErrorExitException("No BUSCO output file produced")
    found = _java_resolve(busco_output_text, first.name)
    log.info("Found BUSCO output file: '%s'", found)
    summary = BuscoData.of_file(found)
    if strict and summary.total_groups <= 0:
        raise ErrorExitException(f"BUSCO summary has no positive group total: '{found}'")
    return summary


def _run_interpro_command(interpro_command: str, working_dir: str,
                          proteins: _Proteins, fasta_width: int,
                          verbose: bool) -> Tuple[_Domains, int, int]:
    """Run InterProScan on the proteins. Mirrors the --interpro-command-line
    branch of ABAQS.loadOrComputePfamDomains()."""
    working_dir_text = _java_path(working_dir)
    interpro_dir_text = _java_resolve(working_dir_text, 'interpro')
    command = [tok for tok in re.split(r'\s+', _substitute_working_dir(interpro_command, interpro_dir_text))
               if tok]
    command += ['--applications', 'Pfam', '--formats', 'TSV', '--tempdir', interpro_dir_text]
    Path(interpro_dir_text).mkdir(parents=True, exist_ok=True)
    protein_fasta = _java_resolve(interpro_dir_text, 'interpro-proteins.fasta')
    _dump_fasta(proteins, protein_fasta, fasta_width, 'all')
    domains_output = _java_resolve(interpro_dir_text, 'interpro-domains.tsv')
    command += ['--input', protein_fasta, '--outfile', domains_output]
    log.info("Computing Interpro using command line '%s'", ' '.join(command))
    _run_external(command, working_dir_text, 'Interpro')
    loaded = _load_domains(domains_output,
                           compile_java_regex(DEFAULT_DOMAINS_MAPPER, re.IGNORECASE), verbose)
    log.warning("Done Interpro analisys")
    return loaded


# ---------------------------------------------------------------------------
# Passes
# ---------------------------------------------------------------------------

def _count_top_level_regular(gff: GFF3Data) -> int:
    return sum(1 for r in gff.records if Gff3Record.filter_top_level_regular(r))


def _show_runtime() -> None:
    """Four lines on the interpreter, where upstream writes four lines on
    the JVM (ABAQS.showJava): runtime, virtual machine, vendor and memory
    limit. "N/S" is upstream's text for a property that is not set; the
    interpreter has no vendor property."""
    implementation = platform.python_implementation()
    version = platform.python_version()
    log.info("Python Runtime: %s %s", implementation,
             f"{version} ({', '.join(platform.python_build())})")
    log.info("Python VM: %s %s %s", implementation, version,
             platform.python_compiler().strip())
    log.info("Python Vendor: %s", 'N/S')
    limit = -1
    try:
        import resource
        limit = resource.getrlimit(resource.RLIMIT_AS)[0]
        if limit == resource.RLIM_INFINITY:
            limit = -1
    except (ImportError, OSError, ValueError):     # no such limit on this system
        pass
    if limit >= 0:
        log.info("Python Memory: %sM", f"{limit // (1024 * 1024):,}")
    else:
        log.info("Python Memory: UNLIMITED")


_TYPE_ORDER = {type_: index for index, type_ in enumerate(Gff3Type)}
_TYPE_OF = operator.attrgetter('type')
_CHILDREN_OF = operator.attrgetter('children')


def _log_type_counts(gff: GFF3Data, parser_support: GffParserSupport) -> None:
    """Record counts by type, top-level records first, then all records.

    Mirrors the two lists that ABAQS.runBatch() logs after loading. Each
    list is sorted by count, highest first. Upstream leaves the order of
    types with equal counts to the identity hash of the enum values, so
    it changes from one JVM run to the next; here such types follow the
    order of ``Gff3Type``.
    """
    # The tree is walked level by level, with the counting left to Counter
    # and map: this runs once per record of the annotation.
    level = [rec for rec in gff.records if rec.category == Gff3RecordCategory.regular]
    top = Counter(rec.type for rec in level if rec.parent is None)
    every: Counter = Counter()
    while level:
        every.update(map(_TYPE_OF, level))
        level = list(itertools.chain.from_iterable(map(_CHILDREN_OF, level)))
    for title, counts in (("Top records counts by type", top),
                          ("All records counts by type", every)):
        log.info(title)
        for type_, count in sorted(counts.items(),
                                   key=lambda item: (-item[1], _TYPE_ORDER[item[0]])):
            log.info("%s:\t%s", parser_support.from_type(type_), f"{count:,}")


def _validate_scaffolds(gff: GFF3Data) -> None:
    """Mirrors ABAQS.validateScaffoldsFastaWithGffData()."""
    has_errors = False
    for rec in gff.records:
        if rec.category == Gff3RecordCategory.regular:
            if rec.seqid is not None and rec.seqid not in gff.scaffolds:
                log.error("Scaffold '%s' referenced from gff record [%s] is missing "
                          "in scaffold fasta file", rec.seqid, rec.id)
                has_errors = True
    if has_errors:
        raise ValueError("Failed validation scaffolds fasta against gff records")


def _do_pass(
    gff: GFF3Data,
    gene_records: Dict[str, GeneRecord],
    reference_dist: Dict[int, float],
    busco: Optional[BuscoData],
    isoforms_min_overlap: float,
    protein_length_binning: int,
    verbose: bool,
    verbose_output_folder: Optional[str],
    shuffle_seed: Optional[int] = None,
    fixes: Fixes = NO_FIXES,
    layout: Optional[_Layout] = None,
) -> Tuple[ABAQSPassResult, Dict[str, IsoformGroup]]:
    """Compute all factors for one pass. Mirrors ABAQS.doComputation()."""
    proteins_with_domains = 0
    unique_domains: Set[str] = set()
    for record in gene_records.values():
        if record.domains:
            proteins_with_domains += 1
            unique_domains.update(record.domains)

    isoforms = _detect_isoforms(gff, gene_records, isoforms_min_overlap, verbose, shuffle_seed,
                                fixes, layout)
    if verbose:
        _log_isoforms(isoforms)
    genes_in_isoforms = sum(len(g.others) for g in isoforms.values())
    log.info("Found total %s isoform groups having total %s + %s = %s genes",
             f"{len(isoforms):,}", f"{len(isoforms):,}", f"{genes_in_isoforms:,}",
             f"{len(isoforms) + genes_in_isoforms:,}")

    isoforms_factor = _java_div(float(len(isoforms)), float(len(gene_records)))
    if busco is not None:
        busco_complete_factor = busco.complete
        busco_duplicated_factor = _java_div(busco.duplicated, 1.0 + busco.duplicated)
    else:
        busco_complete_factor = 1.0
        busco_duplicated_factor = 0.0
    incomplete_factor, incomplete_ids = _compute_incomplete_genes_factor(
        gene_records, verbose, fixes.internal_stops)
    te_factor, te_ids = _compute_te_factor(gene_records, verbose)

    non_te_proteins: List[ProteinRecord] = []
    for record in gene_records.values():
        if not record.detected_transposable_element:
            record.protein_length()          # raises when the protein is missing
            non_te_proteins.append(record.protein)
    organism_dist = _compute_organism_protein_length_distribution(
        non_te_proteins, protein_length_binning, verbose, verbose_output_folder)
    pld_factor, raw_pld, total_diff, total_base = _compute_protein_length_distribution_factor(
        organism_dist, reference_dist, verbose, verbose_output_folder)

    score = _composite_from_factors(pld_factor, incomplete_factor, te_factor,
                                    isoforms_factor, busco_duplicated_factor,
                                    busco_complete_factor)
    result = ABAQSPassResult(
        total_records              = len(gff.records),
        total_genes                = _count_top_level_regular(gff),
        total_scaffolds            = len(gff.scaffolds),
        total_proteins             = len(gene_records),
        proteins_with_domains      = proteins_with_domains,
        unique_domains             = len(unique_domains),
        protein_length_dist_factor = pld_factor,
        incomplete_genes_factor    = incomplete_factor,
        te_factor                  = te_factor,
        isoforms_count             = len(isoforms),
        isoforms_factor            = isoforms_factor,
        busco_duplicated_factor    = busco_duplicated_factor,
        busco_complete_factor      = busco_complete_factor,
        abaqs_score                = score,
        te_mrna_ids                = sorted(te_ids),
        incomplete_mrna_ids        = sorted(incomplete_ids),
        isoform_groups             = {
            longest: sorted(group.others.ids()) for longest, group in sorted(isoforms.items())},
        raw_pld_factor             = raw_pld,
        pld_total_diff             = total_diff,
        pld_total_base             = total_base,
    )
    return result, isoforms


# ---------------------------------------------------------------------------
# Main public API
# ---------------------------------------------------------------------------

def _without_cyclic_gc(func):
    """Run ``func`` with the cyclic garbage collector paused.

    The computation builds several million small objects that stay alive
    until it returns. The collector re-scans them again and again, which
    took about half of the run time on real annotations. Reference counting
    still frees everything that is not part of a cycle. The collector is
    switched back on afterwards if it was on before.
    """
    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        was_enabled = gc.isenabled()
        gc.disable()
        try:
            return func(*args, **kwargs)
        finally:
            if was_enabled:
                gc.enable()
    return wrapper


@_without_cyclic_gc
def compute_abaqs(
    input_gff3:                str,
    input_scaffolds_fasta:     Optional[str]  = None,
    input_proteins_fasta:      Optional[str]  = None,
    input_domains:             Optional[str]  = None,
    busco_string:              Optional[str]  = None,
    busco_file:                Optional[str]  = None,
    te_domains_file:           Optional[str]  = None,
    suspected_te_domains_file: Optional[str]  = None,
    reference_pld_file:        Optional[str]  = None,
    gene_code_file:            Optional[str]  = None,
    gene_code_id:              int            = DEFAULT_GENE_CODE_ID,
    gff3_protein_id_mapper:    str            = DEFAULT_GFF3_TO_PROTEIN_ID_MAPPER,
    protein_fasta_id_pattern:  Optional[str]  = None,
    domains_pattern:           Optional[str]  = None,
    isoforms_min_overlap:      float          = DEFAULT_ISOFORMS_MIN_OVERLAP,
    masker_function:           str            = DEFAULT_MASKER_FUNCTION,
    no_domain_cds_masked_cutoff: float        = DEFAULT_NO_DOMAINS_CDS_MASKED_CUTOFF,
    suspected_domain_masked_cutoff: float     = DEFAULT_SUSPECTED_DOMAINS_MASKED_CUTOFF,
    protein_length_binning:    int            = DEFAULT_PROTEIN_LENGTH_BINNING,
    busco_auto_run:            bool           = False,
    busco_lineage:             str            = DEFAULT_BUSCO_LINEAGE,
    busco_threads:             int            = DEFAULT_BUSCO_THREADS,
    verbose:                   bool           = False,
    verbose_output_folder:     Optional[str]  = None,
    output_gff:                Optional[str]  = None,
    output_proteins_fasta:     Optional[str]  = None,
    fasta_width:               int            = DEFAULT_FASTA_WIDTH,
    working_dir:               Optional[str]  = None,
    busco_command:             Optional[str]  = None,
    interpro_command:          Optional[str]  = None,
    fix_busco_counts:          bool           = False,
    fix_internal_stops:        bool           = False,
    fix_zero_cds:              bool           = False,
    fix_isoform_ties:          bool           = False,
    shuffle_seed:              Optional[int]  = None,
    gff3_protein_id_attr:      Optional[str]  = None,
    compleasm_summary:         Optional[str]  = None,
    lenient_gff3_attributes:   bool           = False,
    strict_busco_output:       bool           = False,
    stable_overlaps:           bool           = False,
    strict_protein_ids:        bool           = False,
) -> ABAQSResult:
    """Run the ABAQS pipeline: one pass on the input, one pass after
    removing transposable-element mRNAs and all but the longest isoform.

    Mirrors ABAQS.processInput() in v1.1.0.

    ``busco_auto_run``, the ``fix_*`` arguments and ``shuffle_seed`` are not
    upstream options and are off by default. ``busco_auto_run`` looks for,
    or runs, compleasm or BUSCO when no BUSCO data is given.
    ``fix_busco_counts`` reads BUSCO strings without ``%`` as counts,
    ``fix_internal_stops`` calls a model with an internal stop codon
    incomplete, ``fix_zero_cds`` leaves mRNAs without CDS out of isoform
    detection, and ``fix_isoform_ties`` keeps the lowest mRNA id among
    isoforms of equal protein length. ``stable_overlaps`` includes that rule and
    orders mRNAs by ID before overlap matching. It excludes ``shuffle_seed``.
    ``strict_protein_ids`` requires unique mapped FASTA IDs and a distinct
    nonempty protein sequence record for each coding transcript.
    ``shuffle_seed`` shuffles the feature order used by the overlap mapping,
    to test whether a result depends on an order that upstream leaves
    undefined. Use gff3_protein_id_attr for a bare attribute
    name and compleasm_summary for an explicit compleasm file. Set
    lenient_gff3_attributes to accept legacy GFF3 attribute syntax. An explicit
    busco_file always uses the native BUSCO parser regardless of
    its name. ``working_dir`` is used by the two external
    commands only; without it the folder is ``$TMPDIR`` if that is set, else
    the current directory. With ``strict_busco_output=True``, run the explicit
    BUSCO command in a fresh directory and require a single summary from it.
    """
    log.info("Starting ABAQS version '%s'", VERSION)
    if verbose:
        _show_runtime()
    if stable_overlaps and shuffle_seed is not None:
        raise ValueError("stable_overlaps cannot be combined with shuffle_seed")
    fixes = Fixes(internal_stops=fix_internal_stops, zero_cds=fix_zero_cds,
                  isoform_ties=fix_isoform_ties or stable_overlaps,
                  stable_overlaps=stable_overlaps)
    if gff3_protein_id_attr is not None:
        # Preserve existing full mapper specifications passed through the legacy alias.
        gff3_protein_id_mapper = (gff3_protein_id_attr if ':' in gff3_protein_id_attr
                                  else 'attributes:' + gff3_protein_id_attr)
    if compleasm_summary is not None and any(
            item is not None for item in (busco_string, busco_file, busco_command)):
        raise ValueError("Pass either a compleasm summary or a BUSCO source")
    if strict_busco_output and (not busco_command or not busco_command.strip() or
                                busco_string is not None or busco_file is not None or busco_auto_run):
        raise ValueError("strict_busco_output requires busco_command as the only BUSCO source")
    if working_dir is None:
        working_dir = _default_working_dir()
    masker = _resolve_masker(masker_function)

    # ---- Gene code ----
    codes = load_gene_codes_file(gene_code_file) if gene_code_file is not None else load_default_gene_codes()
    # Java loads the table even with -ip, but only translation needs a valid ID.

    # ---- Annotation ----
    parser_support = GffParserSupport.infer_from_file_name(
        input_gff3, lenient_attributes=lenient_gff3_attributes)
    log.info("Loading input %s from:'%s'",
             'GTF' if parser_support.name == 'gtf' else 'GFF3', input_gff3)
    gff = parse_gff3_file(input_gff3, parser_support)
    if stable_overlaps or strict_protein_ids:
        _validate_mrna_ids(gff)
    log.info("Data loaded, total %s records (%s top-level records)",
             f"{len(gff.records):,}", f"{_count_top_level_regular(gff):,}")
    _log_type_counts(gff, parser_support)

    # ---- Scaffolds ----
    if input_scaffolds_fasta is not None:
        gff = gff.replace_scaffolds(_load_scaffolds_fasta(input_scaffolds_fasta))
    elif not gff.has_scaffolds():
        raise ErrorExitException("You need to provide ether path to scaffolds fasta or "
                                 "GFF file with #FASTA record")
    _validate_scaffolds(gff)

    # ---- Mappers ----
    gff_id_mapper = _make_gff3_protein_id_mapper(gff3_protein_id_mapper)
    fasta_id_mapper = _make_fasta_protein_id_mapper(
        DEFAULT_PROTEIN_FASTA_TO_PROTEIN_ID_MAPPER if protein_fasta_id_pattern is None
        else protein_fasta_id_pattern)
    coding_predicate = parser_support.gene_coding_predicate()
    # The record tree read once; None for GTF and for unusual shapes.
    layout = _read_layout(gff) if type(parser_support) is GffParserSupport else None

    # ---- Proteins ----
    if input_proteins_fasta is not None:
        proteins = _load_proteins_fasta(input_proteins_fasta, fasta_id_mapper,
                                        strict=strict_protein_ids)
    else:
        gene_code = codes[gene_code_id]
        proteins = _translate_proteins(gff, gff_id_mapper, coding_predicate, gene_code, verbose,
                                       layout)
    if strict_protein_ids:
        _validate_protein_ids(gff, coding_predicate, gff_id_mapper, proteins)
    log.info("Total %s proteins", f"{len(proteins):,}")
    if output_proteins_fasta is not None:
        log.info("Writing proteins fasta to '%s'", output_proteins_fasta)
        _dump_fasta(proteins, output_proteins_fasta, fasta_width, 'none')
        log.info("Wrote total %s protein sequences", f"{len(proteins):,}")

    # ---- Domains ----
    if input_domains is not None:
        if domains_pattern is not None:
            domains_re = compile_java_regex(domains_pattern)
        else:
            domains_re = compile_java_regex(DEFAULT_DOMAINS_MAPPER, re.IGNORECASE)
        log.info("Loading domains from input file:'%s'", input_domains)
        domains, added, skipped = _load_domains(input_domains, domains_re, verbose)
    elif interpro_command:
        domains, added, skipped = _run_interpro_command(
            interpro_command, working_dir, proteins, fasta_width, verbose)
    else:
        log.warning("No domains file or Interpro command line specified, assuming no domains")
        domains, added, skipped = {}, 0, 0
    log.info("Total added %s domains to %s unique proteins", f"{added:,}", f"{len(domains):,}")
    if skipped > 0:
        log.warning("Total skipped %s lines in domains file", f"{skipped:,}")

    # ---- TE domain lists ----
    te_domains = _load_te_domains('transposable elements', te_domains_file,
                                  'transposable-elements-pfams.txt')
    suspected_te_domains = _load_te_domains('suspected transposable elements',
                                            suspected_te_domains_file,
                                            'suspected-transposable-elements-pfams.txt')

    # ---- BUSCO ----
    # Order: --busco-data, --busco-data-file, --busco-command-line (upstream),
    # then, only with busco_auto_run, the Python extension (discover or run
    # compleasm/BUSCO beside the scaffolds FASTA).
    busco: Optional[BuscoData]
    if busco_string:
        log.info("Using provided BUSCO summary:'%s'", busco_string)
        busco = BuscoData.of(busco_string, fix_counts=fix_busco_counts)
    elif busco_file is not None:
        log.info("Loading BUSCO from file:'%s'", busco_file)
        busco = BuscoData.of_file(busco_file)
    elif compleasm_summary is not None:
        log.info("Loading compleasm from file:'%s'", compleasm_summary)
        busco = BuscoData.of_compleasm_file(compleasm_summary)
    elif busco_command:
        busco = _run_busco_command(busco_command, working_dir, proteins, fasta_width,
                                   strict=strict_busco_output)
    elif busco_auto_run and input_scaffolds_fasta:
        busco = _load_or_run_busco_data(input_scaffolds_fasta, busco_lineage, busco_threads)
    else:
        log.info("No BUSCO data present")
        busco = None

    reference_dist = _load_reference_protein_length_distribution(reference_pld_file)

    if verbose_output_folder is not None:
        os.makedirs(verbose_output_folder, exist_ok=True)

    # ---- First pass ----
    if layout is None:
        gene_records = _create_gene_records(
            gff, masker, proteins, domains, gff_id_mapper, coding_predicate,
            te_domains, suspected_te_domains,
            no_domain_cds_masked_cutoff, suspected_domain_masked_cutoff, verbose)
    else:
        gene_records = _gene_records_from_layout(
            layout, gff.scaffolds, masker, proteins, domains, gff_id_mapper,
            te_domains, suspected_te_domains,
            no_domain_cds_masked_cutoff, suspected_domain_masked_cutoff, verbose)
    if verbose:
        log.info("Total collected %s mRNA records for analisys", f"{len(gene_records):,}")
    log.info("***** First pass (before filtering) *****")
    before, isoforms = _do_pass(
        gff, gene_records, reference_dist, busco, isoforms_min_overlap,
        protein_length_binning, verbose, verbose_output_folder, shuffle_seed, fixes, layout)

    # ---- Filtering ----
    mrna_ids_to_remove: Set[str] = set()
    for mrna_id, record in gene_records.items():
        if record.detected_transposable_element:
            mrna_ids_to_remove.add(mrna_id)
            if verbose:
                log.info("mRNA id:'%s' has detected TE, will be removed", mrna_id)
    for group in isoforms.values():
        for record in group.others.in_java_order():
            if verbose:
                log.info("mRNA id:'%s' is isoform, will be removed", record.mrna.id)
            mrna_ids_to_remove.add(record.mrna.id)
    if verbose:
        log.info("Total get %s mRNA records for removal", f"{len(mrna_ids_to_remove):,}")
    record_filter = _filter_by_mrna_ids_to_exclude(mrna_ids_to_remove)
    if layout is None:
        filtered_layout = None
        filtered_gff = second_pass_gff = gff.clone_with_record_predicate(record_filter)
    else:
        # No copy of the tree: the second pass reads the layout, and the
        # result copies the tree only when its records are asked for.
        filtered_layout, second_pass_gff = _filtered_layout(layout, gff, mrna_ids_to_remove)
        filtered_gff = _FilteredAnnotation(gff, record_filter, filtered_layout, second_pass_gff)

    # ---- Second pass ----
    if filtered_layout is None:
        filtered_gene_records = _create_gene_records(
            filtered_gff, masker, proteins, domains, gff_id_mapper, coding_predicate,
            te_domains, suspected_te_domains,
            no_domain_cds_masked_cutoff, suspected_domain_masked_cutoff, verbose)
    else:
        filtered_gene_records = _gene_records_from_layout(
            filtered_layout, second_pass_gff.scaffolds, masker, proteins, domains,
            gff_id_mapper, te_domains, suspected_te_domains,
            no_domain_cds_masked_cutoff, suspected_domain_masked_cutoff, verbose)
    if verbose:
        # Upstream prints the size of the first-pass map here
        # (geneRecords.size(), ABAQS.java line 388), not that of the
        # filtered one. The line follows upstream.
        log.info("Total collected %s mRNA records for analisys after filtering",
                 f"{len(gene_records):,}")
    log.info("***** Second pass (after filtering) *****")
    after, _isoforms_after = _do_pass(
        second_pass_gff, filtered_gene_records, reference_dist, busco, isoforms_min_overlap,
        protein_length_binning, verbose, verbose_output_folder, shuffle_seed, fixes,
        filtered_layout)

    result = ABAQSResult(
        input_gff        = str(input_gff3),
        before           = before,
        after            = after,
        removed_mrna_ids = sorted(mrna_ids_to_remove),
        filtered_gff     = filtered_gff,
        parser_support   = parser_support,
    )

    if output_gff is not None:
        write_filtered_gff(result, output_gff, fasta_width)
    if verbose:
        log.info("ABAQS score for '%s' before filtering:%s", input_gff3, _f(before.abaqs_score, 4))
    return result


def write_filtered_gff(result: ABAQSResult, path: str,
                       fasta_width: int = DEFAULT_FASTA_WIDTH) -> None:
    """Write the annotation that is left after filtering.

    The format (GFF3 or GTF) follows the output file name, as in upstream.
    """
    support = GffParserSupport.infer_from_file_name(path)
    log.info("Saving after filtering %s records to:'%s'",
             'GTF' if support.name == 'gtf' else 'GFF3', path)
    with open_text_output(path) as fh:
        result.filtered_gff.write_all(fh, fasta_width=fasta_width, parser_support=support)


_RESULT_ROWS = (
    ("Total records",                       'total_records',              'int'),
    ("Total genes",                         'total_genes',                'int'),
    ("Total scaffolds",                     'total_scaffolds',            'int'),
    ("Total proteins",                      'total_proteins',             'int'),
    ("Total proteins with domains",         'proteins_with_domains',      'int'),
    ("Total unique domains",                'unique_domains',             'int'),
    ("Protein lengths distribution factor", 'protein_length_dist_factor', 'float'),
    ("Incomplete genes factor",             'incomplete_genes_factor',    'float'),
    ("Transposable elements factor",        'te_factor',                  'float'),
    ("Isoforms count",                      'isoforms_count',             'grouped'),
    ("Isoforms factor",                     'isoforms_factor',            'float'),
    ("BUSCO duplicated factor",             'busco_duplicated_factor',    'float'),
    ("BUSCO complete factor",               'busco_complete_factor',      'float'),
    ("ABAQS score",                         'abaqs_score',                'float'),
)


def format_pass_rows(pass_result: ABAQSPassResult) -> List[str]:
    """The 14 result rows of one pass, formatted like upstream."""
    lines: List[str] = []
    for label, attr, kind in _RESULT_ROWS:
        value = getattr(pass_result, attr)
        if kind == 'float':
            text = _f(value, 4)
        elif kind == 'grouped':
            text = f"{value:,}"
        else:
            text = str(value)
        lines.append(f"{label}:\t{text}\n")
    return lines


def print_result(result: ABAQSResult, gff3_path: Optional[str] = None, out=None) -> None:
    """Write the two-block result table in the upstream format."""
    fh = out or sys.stdout
    fh.write(f"ABAQS from input:\t'{gff3_path if gff3_path is not None else result.input_gff}'\n"
             f"before filtering\n\n")
    fh.writelines(format_pass_rows(result.before))
    fh.write("\nABAQS after filtering\n\n")
    fh.writelines(format_pass_rows(result.after))
