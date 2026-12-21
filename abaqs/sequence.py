"""Biological sequence parsing and transformation utilities.

Consolidates three former modules:
  - GFF3 record/data parsing      (was ``abaqs.gff3``)
  - NCBI genetic codes/translation (was ``abaqs.ncbi``)
  - Fixed-bin-size binning         (was ``abaqs.binning``)

Mirrors:
  org.mycocosm.gff3.{Gff3Record,GFF3Data,Gff3Type,Gff3RecordCategory}
  org.mycocosm.ncbi.{GeneCode,GeneCodeHelper}
  org.mycocosm.framework.biology.{Strand,DnaHelper}
  org.mycocosm.framework.fasta.* (the bits used by ABAQS)
  org.mycocosm.framework.collections.CollectionsHelper#binCollectionWithFixedBinSize

Parity target: upstream v1.1.0, commit d10ff7d (2026-12-18).

Other differences in structure, not behaviour:
  - ``load_gene_codes_file(path)`` and ``parse_gene_codes_text(text)`` are
    separate entry points (Java takes a single InputStream).
"""

from __future__ import annotations

import functools
import gzip
import importlib.resources as _ir
import logging
import math
import re
from decimal import Decimal
from enum import Enum
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple, TypeVar

log = logging.getLogger(__name__)

# Java int limits. Upstream uses them as "no CDS" sentinels.
JAVA_INT_MAX = 2147483647
JAVA_INT_MIN = -2147483648



# =============================================================================
# Java hash table emulation
# =============================================================================

_MASK32 = 0xFFFFFFFF


@functools.lru_cache(maxsize=1 << 20)
def java_string_hash(s: str) -> int:
    """``String.hashCode()`` as an unsigned 32-bit value."""
    h = 0
    data = s.encode('utf-16-be')
    for i in range(0, len(data), 2):
        h = (31 * h + ((data[i] << 8) | data[i + 1])) & _MASK32
    return h


def _java_spread(h: int) -> int:
    """``HashMap.hash``: fold the upper half of the hash into the lower half."""
    return (h ^ (h >> 16)) & _MASK32


def _java_grown_capacity(size: int) -> int:
    """Table capacity of a default ``HashMap`` or ``HashSet`` after ``size`` inserts."""
    cap = 16
    while size > 0.75 * cap:
        cap *= 2
    return cap


def java_hash_order(items, hash_of: Callable[[object], int],
                    capacity: Optional[int] = None) -> List:
    """Iteration order of a Java hash table that received ``items`` in order.

    Entries are visited by bucket index, and in insertion order inside one
    bucket. Buckets that Java would convert to trees (eight or more entries
    in one bucket of a table with at least 64 buckets) are not modelled.
    """
    cap = capacity if capacity is not None else _java_grown_capacity(len(items))
    order = sorted(range(len(items)),
                   key=lambda i: (_java_spread(hash_of(items[i])) & (cap - 1), i))
    return [items[i] for i in order]


# =============================================================================
# Section 1: Enumerations
# =============================================================================

class Strand(Enum):
    plus    = '+'
    minus   = '-'
    none    = '.'
    unknown = '?'

    @staticmethod
    def of(s: str) -> Optional['Strand']:
        if not s:
            return None
        ch = s[0]
        mapped = _STRAND_BY_CHAR.get(ch)
        if mapped is None:
            raise ValueError(f"Illegal strand character: {ch!r}")
        return mapped


_STRAND_BY_CHAR = {member.value: member for member in Strand}


class Gff3Type(Enum):
    gene                  = 'gene'
    mRNA                  = 'mRNA'
    tRNA                  = 'tRNA'
    rRNA                  = 'rRNA'
    five_prime_UTR        = 'five_prime_UTR'
    three_prime_UTR       = 'three_prime_UTR'
    exon                  = 'exon'
    CDS                   = 'CDS'
    intron                = 'intron'
    TF_binding_site       = 'TF_binding_site'
    mobile_genetic_element = 'mobile_genetic_element'
    repeat_region         = 'repeat_region'
    transcript            = 'transcript'            # GTF
    # from GenBank GFF examples
    long_terminal_repeat  = 'long_terminal_repeat'
    snoRNA                = 'snoRNA'
    origin_of_replication = 'origin_of_replication'
    centromere            = 'centromere'
    pseudogene            = 'pseudogene'
    regulatory_region     = 'regulatory_region'
    ncRNA                 = 'ncRNA'
    telomere              = 'telomere'
    antisense_RNA         = 'antisense_RNA'
    region                = 'region'
    telomerase_RNA        = 'telomerase_RNA'
    sequence_feature      = 'sequence_feature'
    snRNA                 = 'snRNA'
    SRP_RNA               = 'SRP_RNA'
    RNase_P_RNA           = 'RNase_P_RNA'
    RNase_MRP_RNA         = 'RNase_MRP_RNA'
    # from GenBank GTF examples
    start_codon           = 'start_codon'
    stop_codon            = 'stop_codon'

    @staticmethod
    def value_of_or_none(s: str) -> Optional['Gff3Type']:
        return _GFF3_TYPE_BY_VALUE.get(s)


_GFF3_TYPE_BY_VALUE = {member.value: member for member in Gff3Type}


class Gff3RecordCategory(Enum):
    regular = 'regular'
    meta    = 'meta'
    fasta   = 'fasta'
    comment = 'comment'


class Gff3RecordFilteringResult(Enum):
    """Mirrors org.mycocosm.gff3.Gff3RecordFilteringResult."""
    accepted              = 'accepted'
    accepted_if_not_empty = 'acceptedIfNotEmpty'
    rejected              = 'rejected'


# =============================================================================
# Section 2: URL-encoding helpers (GFF3 spec)
# =============================================================================

_ESCAPED_RE = re.compile(r'%([a-fA-F0-9]{2})')
_MUST_ESCAPE = set('\t\n\r%;=&,\x7f') | set(chr(c) for c in range(0x20))


def _unescape(s: str) -> str:
    if not s or '%' not in s:
        return s
    return _ESCAPED_RE.sub(lambda m: chr(int(m.group(1), 16)), s)


# The characters of _MUST_ESCAPE as one character class.
_MUST_ESCAPE_RE = re.compile('[' + ''.join(re.escape(c) for c in sorted(_MUST_ESCAPE)) + ']')


def _escape_char(match: 're.Match') -> str:
    return f'%{ord(match.group()):02X}'


def _escape(s: str) -> str:
    if s is None:
        return ''
    if _MUST_ESCAPE_RE.search(s) is None:
        return s
    return _MUST_ESCAPE_RE.sub(_escape_char, s)


# =============================================================================
# Section 3: Low-level column parsers
# =============================================================================

# Java regex character classes are ASCII-only by default, hence re.ASCII.
_COMMENT_RE      = re.compile(r'#[^#!].*|#', re.ASCII)
_META_RE         = re.compile(r'#[#!](\S+)\s*(.*)', re.ASCII)
_POSITION_RE     = re.compile(r'[<>]?(\d+)', re.ASCII)
_ATTR_PARSE_RE   = re.compile(r'(\S+)=(.*)', re.ASCII)
_GTF_ATTR_SPLIT_RE  = re.compile(r';\s*', re.ASCII)
_GTF_ATTR_PARSE_RE  = re.compile(r'(\S+)[= ](.*)', re.ASCII)
_GTF_SINGLE_VALUE_RE = re.compile(r'\S+', re.ASCII)
_GTF_FILE_NAME_RE   = re.compile(r'.*\.gtf.*', re.IGNORECASE)
_WILD_GUESS_TRANSCRIPT_ID_RE = re.compile(r'(\w+)\.(\w+)', re.ASCII)
_TRUE_STRINGS = ('true', '1', 'yes', 'y', 't')


def _parse_position(s: str) -> int:
    if s.isascii() and s.isdigit():      # plain decimal digits, the usual case
        return int(s)
    m = _POSITION_RE.fullmatch(s.strip())
    if m:
        return int(m.group(1))
    raise ValueError(f"Invalid position: {s!r}")


_NAN = float('nan')


def _parse_score(s: str) -> float:
    return float('nan') if s in ('.', '') else float(s)


def _parse_phase(s: str) -> int:
    return -1 if s in ('.', '') else int(s)


def _parse_attributes(attr_str: str, *, lenient: bool = False) -> Dict[str, str]:
    """Java drops trailing empty parts but rejects other malformed attributes.

    The legacy parser also accepts a dot, empty parts and leading spaces.
    """
    if not attr_str or (lenient and attr_str == '.'):
        return {}
    result: Dict[str, str] = {}
    plain = '\n' not in attr_str
    # Pattern.split drops all trailing empty fields, including a lone delimiter.
    body = attr_str.rstrip(';')
    if not body:
        return {}
    for part in body.split(';'):
        # Usual case: one '=', and a key made of letters, digits and '_'.
        # The pattern below then splits at that '=' and the key needs no
        # unescaping.
        key, sep, value = part.partition('=')
        if sep and plain and '=' not in value and key.isidentifier():
            result[key] = value if '%' not in value else _unescape(value)
            continue
        m = _ATTR_PARSE_RE.fullmatch(part)
        if lenient and not m:
            if not part.strip():
                continue
            m = _ATTR_PARSE_RE.fullmatch(part.strip())
        if m:
            result[_unescape(m.group(1))] = _unescape(m.group(2))
        else:
            raise ValueError(f"Cannot parse GFF3 attribute: {part!r}")
    return result


def _trim_both_ends(value: Optional[str], ch: str) -> Optional[str]:
    """Mirrors TextHelper.trimBothEnds(String, char)."""
    if value is None:
        return None
    trimmed = value.strip(' \t\n\r\x0b\x0c')
    if len(trimmed) > 1 and trimmed[0] == ch and trimmed[-1] == ch:
        return trimmed[1:-1]
    return trimmed


def _java_split(pattern: 're.Pattern', text: str) -> List[str]:
    """Split like java.util.regex.Pattern.split: trailing empty strings are dropped."""
    parts = pattern.split(text)
    while parts and parts[-1] == '':
        parts.pop()
    return parts


def _parse_gtf_attributes(attr_str: str) -> Dict[str, str]:
    """Parse a GTF attributes column. Mirrors GffParserSupport.gtf.parseAttributes."""
    result: Dict[str, str] = {}
    if not attr_str:
        return result
    for part in _java_split(_GTF_ATTR_SPLIT_RE, attr_str):
        m = _GTF_ATTR_PARSE_RE.fullmatch(part)
        if m:
            result[_unescape(m.group(1))] = _trim_both_ends(_unescape(m.group(2)), '"')
        elif _GTF_SINGLE_VALUE_RE.fullmatch(part):
            result[Gff3Record.ATTRIBUTE_ID] = _trim_both_ends(_unescape(part), '"')
        else:
            raise ValueError(
                f"Unable to parse attributes string: {attr_str!r}, problem is: {part!r}")
    return result


def _to_boolean_extended(value: Optional[str], default: bool) -> bool:
    """Mirrors TextHelper.nullSafeToBooleanExtended."""
    if value is None:
        return default
    trimmed = value.strip()
    if not trimmed:
        return default
    return trimmed.lower() in _TRUE_STRINGS


# =============================================================================
# Section 4: DNA helpers
# =============================================================================

_COMP_TABLE = str.maketrans('ATCGatcg', 'TAGCtagc')


def _reverse_complement(seq: str) -> str:
    return seq.translate(_COMP_TABLE)[::-1]


# =============================================================================
# Section 5: NCBI genetic codes
# =============================================================================

DEFAULT_GENE_CODE      = 1  # Standard
DEFAULT_MITO_GENE_CODE = 4  # Vertebrate mitochondrial

_VALID_NUCLEOTIDES = re.compile(r'[ATCG]+')


class GeneCode:
    """A single NCBI genetic code translation table.

    Mirrors org.mycocosm.ncbi.GeneCode.
    """

    def __init__(self, id_: int, names: list,
                 ncbieaa: Dict[str, str],
                 sncbieaa: Dict[str, str],
                 base_1: str, base_2: str, base_3: str):
        self.id       = id_
        self.names    = names
        self.ncbieaa  = ncbieaa   # codon → amino-acid character
        self.sncbieaa = sncbieaa  # codon → start codon character
        self.base_1   = base_1
        self.base_2   = base_2
        self.base_3   = base_3

    def translate_to_amino_acid(self, nucleotide_seq: str) -> Tuple[str, Optional[str]]:
        return translate_sequence(nucleotide_seq, self)


class _CodonCache(dict):
    """Upper-case triplet to output character, filled on first use.

    The key is the triplet as a tuple of its three characters. A triplet of
    A, T, C and G maps to its amino acid; any other triplet maps to 'x'. A
    valid triplet that the table lacks raises KeyError, and the caller
    repeats the translation codon by codon to report its position.
    """

    def __init__(self, table: Dict[str, str]):
        super().__init__()
        self._table = table

    def __missing__(self, key: Tuple[str, str, str]) -> str:
        triplet = ''.join(key)
        if _VALID_NUCLEOTIDES.fullmatch(triplet):
            aa = self._table.get(triplet)
            if aa is None:
                raise KeyError(triplet)
        else:
            aa = 'x'
        self[key] = aa
        return aa


def _codon_byte_tables(table: Dict[str, str]) -> Optional[Tuple[bytes, bytes, bytes, bytes]]:
    """Byte tables that translate whole sequences, or ``None``.

    The first three tables turn the bases at codon positions 1, 2 and 3 into
    the bit fields of a codon number from 0 to 63 (both letter cases); any
    other byte sets bit 6. The fourth turns a codon number into its amino
    acid, a number with bit 6 set into 'x', and a codon that the table lacks
    into a zero byte. ``None`` when an amino acid is not one ASCII character
    other than the zero byte.
    """
    final = bytearray(b'x' * 256)
    for number in range(64):
        codon = 'ACGT'[number >> 4] + 'ACGT'[(number >> 2) & 3] + 'ACGT'[number & 3]
        aa = table.get(codon)
        if aa is None:
            final[number] = 0
        elif isinstance(aa, str) and len(aa) == 1 and 0 < ord(aa) < 128:
            final[number] = ord(aa)
        else:
            return None
    positions = []
    for shift in (4, 2, 0):
        position = bytearray([0x40] * 256)
        for index, base in enumerate('ACGT'):
            position[ord(base)] = position[ord(base.lower())] = index << shift
        positions.append(bytes(position))
    return positions[0], positions[1], positions[2], bytes(final)


def _translate_ascii(sequence: str, code: GeneCode) -> Optional[Tuple[str, Optional[str]]]:
    """``translate_sequence`` for ASCII input; ``None`` when a codon is missing."""
    cached = code.__dict__.get('_codon_bytes')
    if cached is None or cached[0] is not code.ncbieaa:
        cached = code.__dict__['_codon_bytes'] = (code.ncbieaa, _codon_byte_tables(code.ncbieaa))
    tables = cached[1]
    if tables is not None:
        # Whole-sequence path. The bases of each codon position are turned
        # into bit fields; OR of the three byte strings, taken as integers,
        # gives one codon number per byte, which the last table translates.
        raw = sequence.encode('ascii')
        count = len(raw) // 3
        idx = count * 3
        numbers = (int.from_bytes(raw[0:idx:3].translate(tables[0]), 'little')
                   | int.from_bytes(raw[1:idx:3].translate(tables[1]), 'little')
                   | int.from_bytes(raw[2:idx:3].translate(tables[2]), 'little'))
        protein = numbers.to_bytes(count, 'little').translate(tables[3])
        if b'\0' in protein:
            return None
        return protein.decode('ascii'), (sequence[idx:] if idx < len(sequence) else None)
    cache = code.__dict__.get('_codon_cache')
    if cache is None or cache._table is not code.ncbieaa:
        cache = code.__dict__['_codon_cache'] = _CodonCache(code.ncbieaa)
    try:
        upper = sequence.upper()
        # The three slices walk the codon positions; zip stops after the
        # last complete triplet.
        protein = ''.join(map(cache.__getitem__, zip(upper[0::3], upper[1::3], upper[2::3])))
    except KeyError:
        return None
    idx = len(sequence) - len(sequence) % 3
    return protein, (sequence[idx:] if idx < len(sequence) else None)


def translate_sequence(sequence: str, code: GeneCode) -> Tuple[str, Optional[str]]:
    """Translate *sequence* using *code*.

    Returns ``(output_protein, overhang)`` where ``overhang`` is ``None`` or the
    1-2 trailing bases that don't form a complete codon. Non-ATCG triplets
    become ``'x'``. Mirrors ``GeneCode.translate()``.
    """
    if sequence.isascii():
        # Fast path. For ASCII text upper() of the whole sequence equals
        # upper() of every triplet, so the per-codon result is the same.
        fast = _translate_ascii(sequence, code)
        if fast is not None:
            return fast
    result = []
    idx = 0
    table = code.ncbieaa
    while idx <= len(sequence) - 3:
        triplet = sequence[idx:idx + 3].upper()
        if _VALID_NUCLEOTIDES.fullmatch(triplet):
            aa = table.get(triplet)
            if aa is None:
                raise ValueError(
                    f"Missing triplet '{triplet}' in translation table "
                    f"'{code.names[0]}' at position {idx}"
                )
            result.append(aa)
        else:
            result.append('x')
        idx += 3

    overhang = sequence[idx:] if idx < len(sequence) else None
    return ''.join(result), overhang


# ---- gc.prt parser --------------------------------------------------------

_GC_SECTION_RE = re.compile(r'\{([^}]+)\}', re.DOTALL | re.MULTILINE)
_GC_SPLIT_LINE_RE = re.compile(r'[\n\r\t{,]+')
_GC_BASE_START_RE = re.compile(r'^[\s\-]+')
_GC_KEYVAL_RE     = re.compile(r'(\w+)\s+(.+)')


def _trim_quotes(s: str, *chars) -> str:
    for ch in chars:
        s = s.strip(ch)
    return s


def _parse_gc_section(section_text: str) -> Optional[GeneCode]:
    names: list  = []
    id_    = -1
    ncbieaa_str  = None
    sncbieaa_str = None
    base_1 = base_2 = base_3 = None

    for line in _GC_SPLIT_LINE_RE.split(section_text):
        line = line.strip()
        if not line:
            continue
        line = _GC_BASE_START_RE.sub('', line)
        m = _GC_KEYVAL_RE.match(line)
        if not m:
            continue
        key   = m.group(1).lower()
        value = _trim_quotes(m.group(2).strip(), ' ', '"')
        if key == 'name':
            names.append(value)
        elif key == 'id':
            id_ = int(value)
        elif key == 'ncbieaa':
            ncbieaa_str = value
        elif key == 'sncbieaa':
            sncbieaa_str = value
        elif key == 'base1':
            base_1 = value
        elif key == 'base2':
            base_2 = value
        elif key == 'base3':
            base_3 = value

    if id_ < 0 or base_1 is None:
        return None

    ncbieaa_map:  Dict[str, str] = {}
    sncbieaa_map: Dict[str, str] = {}
    for i in range(len(base_1)):
        codon = base_1[i] + base_2[i] + base_3[i]
        ncbieaa_map[codon]  = ncbieaa_str[i]
        sncbieaa_map[codon] = sncbieaa_str[i]

    return GeneCode(id_, names, ncbieaa_map, sncbieaa_map, base_1, base_2, base_3)


def parse_gene_codes_text(text: str) -> Dict[int, GeneCode]:
    """Parse NCBI gc.prt content; return mapping of code-id → GeneCode.

    Mirrors GeneCodeHelper.loadAndParseGeneCodes() but takes already-decoded text.
    """
    codes: Dict[int, GeneCode] = {}
    for m in _GC_SECTION_RE.finditer(text):
        code = _parse_gc_section(m.group(1))
        if code is not None:
            codes[code.id] = code
    return codes


def load_gene_codes_file(path: str) -> Dict[int, GeneCode]:
    """Load and parse an NCBI gc.prt file (plain or gzipped)."""
    with open_gzipped_or_plain(str(path)) as fh:
        return parse_gene_codes_text(fh.read())


def load_gene_codes(path_or_text: str) -> Dict[int, GeneCode]:
    """Compatibility wrapper: dispatch on whether the argument looks like a path.

    Prefer ``load_gene_codes_file`` or ``parse_gene_codes_text`` in new code.
    """
    if len(path_or_text) < 512 and Path(path_or_text).exists():
        return load_gene_codes_file(path_or_text)
    return parse_gene_codes_text(path_or_text)


def load_default_gene_codes() -> Dict[int, GeneCode]:
    """Load the bundled NCBI gc.prt resource."""
    try:
        ref = _ir.files('abaqs.data').joinpath('gc.prt')
        text = ref.read_text(encoding='utf-8')
    except Exception:
        _data_dir = Path(__file__).parent / 'data' / 'gc.prt'
        text = _data_dir.read_text(encoding='utf-8')
    return parse_gene_codes_text(text)


# =============================================================================
# Section 6: Gff3Record
# =============================================================================

class Gff3Record:
    """Single GFF3/GTF feature record with parent-child hierarchy support.

    Mirrors org.mycocosm.gff3.Gff3Record.
    """

    ATTRIBUTE_ID           = 'ID'
    ATTRIBUTE_PARENT       = 'Parent'
    ATTRIBUTE_PROTEIN_ID   = 'proteinId'
    ATTRIBUTE_TRANSCRIPT_ID = 'transcriptId'

    def __init__(
        self,
        category:  Gff3RecordCategory,
        id_:       Optional[str],
        seqid:     Optional[str],
        source:    Optional[str],
        type_:     Optional[Gff3Type],
        start:     int,
        end:       int,
        score:     float,
        strand:    Optional[Strand],
        phase:     int,
        attributes: Optional[Dict[str, str]] = None,
        meta_key:  Optional[str] = None,
        meta_val:  Optional[str] = None,
    ):
        self.category   = category
        self.id         = id_
        self.seqid      = seqid
        self.source     = source
        self.type       = type_
        self.start      = start
        self.end        = end
        self.score      = score
        self.strand     = strand
        self.phase      = phase
        self.attributes: Dict[str, str] = attributes or {}
        self.meta_key   = meta_key
        self.meta_val   = meta_val
        self.parent:   Optional['Gff3Record']  = None
        self.children: List['Gff3Record']      = []

    def __repr__(self) -> str:
        return (f"Gff3Record: {self.category.name}:"
                f"{self.type.name if self.type else None}:{self.id} "
                f"{self.seqid}:{self.start}-{self.end} "
                f"({self.strand.name if self.strand else None})")

    # ---- Factory helpers --------------------------------------------------

    @staticmethod
    def _regular(id_, seqid, source, type_, start, end, score, strand, phase, attributes):
        return Gff3Record(Gff3RecordCategory.regular, id_, seqid, source, type_,
                          start, end, score, strand, phase, attributes)

    @staticmethod
    def _meta(key: str, value: str) -> 'Gff3Record':
        return Gff3Record(Gff3RecordCategory.meta, None, None, None, None,
                          0, 0, float('nan'), None, -1,
                          meta_key=key, meta_val=value)

    @staticmethod
    def _fasta_marker() -> 'Gff3Record':
        return Gff3Record(Gff3RecordCategory.fasta, None, None, None, None,
                          0, 0, float('nan'), None, -1)

    def _copy(self, parent: Optional['Gff3Record']) -> 'Gff3Record':
        """New record with the same fields and a copy of the attributes.

        Like the Java constructor, the copy is appended to ``parent.children``.
        """
        rec = Gff3Record(self.category, self.id, self.seqid, self.source,
                         self.type, self.start, self.end, self.score,
                         self.strand, self.phase, dict(self.attributes),
                         self.meta_key, self.meta_val)
        rec.parent = parent
        if parent is not None:
            parent.children.append(rec)
        return rec

    # ---- Parsing ---------------------------------------------------------

    @staticmethod
    def from_line(line: str, accept_missing_id: bool = False,
                  parser_support: Optional['GffParserSupport'] = None
                  ) -> Optional['Gff3Record']:
        """Parse one line. Returns ``None`` for lines that upstream ignores.

        Mirrors Gff3Record.fromLine: empty lines and comments are ignored,
        ``##`` and ``#!`` lines become meta records, ``##FASTA`` becomes the
        FASTA marker. Unknown GFF3 types are skipped with a warning.
        Unknown GTF types and missing required columns stop the parse.
        """
        support = parser_support or GffParserSupport.gff()
        line = line.rstrip('\n\r')
        if not line:
            return None
        # Comment and meta lines start with '#'; both patterns need it.
        hash_line = line[0] == '#'
        if hash_line and _COMMENT_RE.fullmatch(line):
            return None
        try:
            m = _META_RE.fullmatch(line) if hash_line else None
            if m:
                key = _unescape(m.group(1))
                val = _unescape(m.group(2))
                if key == 'FASTA':
                    return Gff3Record._fasta_marker()
                return Gff3Record._meta(key, val)
            # Pattern.split discards trailing empty columns. Like Java, read
            # the type before accessing the remaining required columns.
            parts = line.rstrip('\t').split('\t')
            seqid   = parts[0]
            if '%' in seqid:
                seqid = _unescape(seqid)
            source  = parts[1]
            if '%' in source:
                source = _unescape(source)
            type_   = support.to_type(parts[2])
            if type_ is None:
                log.warning("Unrecognized GFF record type:'%s'", parts[2])
                return None
            text    = parts[3]
            start   = int(text) if text.isascii() and text.isdigit() else _parse_position(text)
            text    = parts[4]
            end     = int(text) if text.isascii() and text.isdigit() else _parse_position(text)
            text    = parts[5]
            score   = _NAN if text == '.' or text == '' else float(text)
            strand  = _STRAND_BY_CHAR.get(parts[6][:1]) or Strand.of(parts[6])
            text    = parts[7]
            phase   = -1 if text == '.' or text == '' else int(text)
            attrs   = support.parse_attributes(parts[8]) if len(parts) > 8 else {}
            id_     = support.get_id(type_, attrs)
            if id_ is not None or accept_missing_id:
                return Gff3Record(Gff3RecordCategory.regular, id_, seqid, source, type_,
                                  start, end, score, strand, phase, attrs)
            else:
                raise ValueError(f"Missing ID attribute in GFF3 line: {line!r}")
        except (ValueError, IndexError) as e:
            # Report short rows only when the missing column is reached.
            # An earlier invalid value or unknown feature takes precedence.
            detail = str(e)
            if isinstance(e, IndexError):
                row = line.rstrip('\t')
                count = row.count('\t') + 1 if row else 0
                if count < 8:
                    detail = ("Malformed GFF/GTF record: expected at least 8 "
                              f"tab-separated columns, found {count}")
            raise ValueError(
                f"Exception while parsing GFF3 line: {line!r} -- {detail}"
            ) from e

    # ---- Parent-child management -----------------------------------------

    def _set_parent(self, parent: 'Gff3Record') -> None:
        self.parent = parent
        parent.children.append(self)

    def _with_parent(self, parent: 'Gff3Record') -> 'Gff3Record':
        """Mirrors Gff3Record.setParent: a new record under ``parent``.

        The children list is copied, the child objects are not. Their
        ``parent`` attribute keeps pointing at the record this was called on,
        as in upstream.
        """
        rec = self._copy(parent)
        rec.children.extend(self.children)
        return rec

    def clone_with_filter(self, parent: Optional['Gff3Record'],
                          record_filter: Callable[['Gff3Record'], Gff3RecordFilteringResult]
                          ) -> 'Gff3Record':
        """Deep copy that keeps only children accepted by ``record_filter``.

        Mirrors Gff3Record.cloneWithFilter.
        """
        new_record = self._copy(parent)
        for child in self.children:
            result = record_filter(child)
            if result == Gff3RecordFilteringResult.accepted:
                child.clone_with_filter(new_record, record_filter)
            elif result == Gff3RecordFilteringResult.accepted_if_not_empty:
                new_child = child.clone_with_filter(None, record_filter)
                if new_child.children:
                    new_child._with_parent(new_record)
        return new_record

    # ---- Recursive search ------------------------------------------------

    def get_all_by_predicate(self,
                              predicate: Callable[['Gff3Record'], bool]
                              ) -> List['Gff3Record']:
        """This record and all descendants that match. Mirrors getAllByPredicateInclusive."""
        result: List['Gff3Record'] = []
        self._collect(predicate, result)
        return result

    def get_all_by_type(self, type_: Gff3Type) -> List['Gff3Record']:
        """``get_all_by_predicate(lambda r: r.type == type_)``, same order."""
        result: List['Gff3Record'] = []
        stack = [self]
        while stack:
            rec = stack.pop()
            if rec.type == type_:
                result.append(rec)
            if rec.children:
                stack.extend(reversed(rec.children))
        return result

    def _collect(self, predicate, result):
        if predicate(self):
            result.append(self)
        for child in self.children:
            child._collect(predicate, result)

    @staticmethod
    def filter_top_level_regular(rec: 'Gff3Record') -> bool:
        return rec.category == Gff3RecordCategory.regular and rec.parent is None

    @staticmethod
    def filter_regular(rec: 'Gff3Record') -> bool:
        return rec.category == Gff3RecordCategory.regular

    @staticmethod
    def has_cds(rec: 'Gff3Record') -> bool:
        return any(child.type == Gff3Type.CDS for child in rec.children)

    @staticmethod
    def filter_for_aminoacids_coding_genes(rec: 'Gff3Record') -> bool:
        """mRNA with a gene parent and at least one direct CDS child.

        Mirrors Gff3Record.filterForAminoacidsCodingGenes.
        """
        return (rec.category == Gff3RecordCategory.regular
                and rec.type == Gff3Type.mRNA
                and rec.parent is not None
                and rec.parent.type == Gff3Type.gene
                and Gff3Record.has_cds(rec))

    # ---- Genomic-sequence helpers ----------------------------------------

    def get_segments_by_type(self, type_: Gff3Type) -> List[Tuple[int, int]]:
        """Return ``(start, end)`` segments of the given type, sorted by start."""
        return sorted([(r.start, r.end) for r in self.get_all_by_type(type_)])

    def get_translated_aminoacid_sequence(self, scaffold_seq: str, code: GeneCode,
                                          cds_recs: Optional[List['Gff3Record']] = None
                                          ) -> Tuple[str, Optional[str]]:
        """Translate CDS to protein. Returns ``(protein_seq, overhang)``.

        ``cds_recs``, when given, is ``self.get_all_by_type(Gff3Type.CDS)``
        read earlier; the list is not changed.

        Mirrors ``Gff3Record.getTranslatedAminoacidSequence()``. CDS segments
        are sorted by position and concatenated. On the plus strand the phase
        of the first segment is skipped; on the minus strand the sequence is
        reverse-complemented and the phase of the last segment (the 5' one)
        is skipped. A phase of ``.`` on that segment makes upstream throw, and
        this method raises ``ValueError``.
        """
        if cds_recs is None:
            cds_recs = self.get_all_by_type(Gff3Type.CDS)
        cds_recs = sorted(cds_recs, key=lambda r: (r.start, r.end))
        if not cds_recs:
            raise ValueError(f"Record '{self.id}' has no CDS to translate")
        cds = ''.join(scaffold_seq[r.start - 1:r.end] for r in cds_recs)
        if self.strand == Strand.plus:
            first_frame = cds_recs[0].phase
        else:
            first_frame = cds_recs[-1].phase
            cds = _reverse_complement(cds)
        if first_frame < 0 or first_frame > len(cds):
            raise ValueError(
                f"Record '{self.id}': phase of the first CDS segment is "
                f"{'.' if first_frame < 0 else first_frame}; upstream ABAQS "
                f"fails on this record (String index out of range)")
        return translate_sequence(cds[first_frame:], code)

    def get_transcript_sequence(self, scaffold_seq: str) -> str:
        """Return cDNA sequence (exon concatenation, oriented)."""
        exon_segs = self.get_segments_by_type(Gff3Type.exon)
        seq = ''.join(scaffold_seq[s - 1:e] for s, e in exon_segs)
        if self.strand != Strand.plus:
            seq = _reverse_complement(seq)
        return seq

    def length(self) -> int:
        return abs(self.end - self.start)

    # ---- GFF3 output formatting ------------------------------------------

    def _format_score(self) -> str:
        if math.isnan(self.score):
            return '.'
        if self.score == 0.0:
            return '0'
        return _java_double_to_string(self.score)

    def _format_phase(self) -> str:
        return '.' if self.phase < 0 else str(self.phase)

    def write(self, out, parser_support: Optional['GffParserSupport'] = None) -> None:
        """Write this record and its children. Mirrors Gff3Record.print."""
        support = parser_support or GffParserSupport.gff()
        if type(support) is GffParserSupport and self.category == Gff3RecordCategory.regular:
            # GFF3 dialect: the lines of the whole subtree in one write.
            lines: List[str] = []
            stack = [self]
            while stack:
                rec = stack.pop()
                if rec.category == Gff3RecordCategory.regular:
                    lines.append(_gff3_line(rec, support))
                    if rec.children:
                        stack.extend(reversed(rec.children))
                else:
                    if lines:
                        out.write(''.join(lines))
                        lines = []
                    rec._write_generic(out, support)
            if lines:
                out.write(''.join(lines))
            return
        self._write_generic(out, support)

    def _write_generic(self, out, support: 'GffParserSupport') -> None:
        """``write`` for any dialect, record by record."""
        if self.category == Gff3RecordCategory.regular:
            if self.strand is None:
                raise ValueError(f"Cannot write record {self.id!r} with an empty strand")
            out.write(
                f"{_escape(self.seqid)}\t{_escape(self.source)}\t"
                f"{support.from_type(self.type)}\t"
                f"{self.start}\t{self.end}\t"
                f"{self._format_score()}\t"
                f"{self.strand.value}\t"
                f"{self._format_phase()}\t"
                f"{support.format_attributes(self)}\n"
            )
            for child in self.children:
                child._write_generic(out, support)
        elif self.category == Gff3RecordCategory.meta:
            if self.meta_val is not None:
                out.write(f"##{_escape(self.meta_key)} {_escape(self.meta_val)}\n")
            else:
                out.write(f"##{_escape(self.meta_key)}\n")
        elif self.category == Gff3RecordCategory.fasta:
            out.write("##FASTA\n")
        elif self.category == Gff3RecordCategory.comment:
            out.write("#\n")


_escape_cached = functools.lru_cache(maxsize=1 << 16)(_escape)
# Attribute keys in dict order -> the keys to print after ID and Parent.
_ATTRIBUTE_ORDER: Dict[Tuple[str, ...], Tuple[str, ...]] = {}
_ID_AND_PARENT = ('ID', 'Parent')


def _gff3_line(rec: 'Gff3Record', support: 'GffParserSupport') -> str:
    """The output line of a regular record in the GFF3 dialect.

    Same text as ``Gff3Record._write_generic`` with ``GffParserSupport``.
    When no identifier, attribute key or attribute value needs escaping
    (one search over all of them), the attributes column is assembled
    directly; otherwise ``format_attributes`` builds it.
    """
    attributes = rec.attributes
    keys = tuple(attributes)
    order = _ATTRIBUTE_ORDER.get(keys)
    if order is None:
        order = tuple(k for k in sorted(keys, key=lambda k: k.lower())
                      if k not in _ID_AND_PARENT)
        if len(_ATTRIBUTE_ORDER) < 4096:
            _ATTRIBUTE_ORDER[keys] = order
    rec_id = rec.id
    parent = rec.parent
    parts: List[str] = []
    raw: List[str] = []
    try:
        if rec_id is not None:
            raw.append(rec_id)
            parts.append('ID=' + rec_id)
        if parent is not None:
            parent_id = parent.id
            if parent_id is None:
                parent_id = ''
            raw.append(parent_id)
            parts.append('Parent=' + parent_id)
        for key in order:
            value = attributes[key]
            raw.append(key)
            raw.append(value)
            parts.append(key + '=' + value)
        clean = _MUST_ESCAPE_RE.search(''.join(raw)) is None
    except TypeError:                    # a value that is not text, such as None
        clean = False
    column = ';'.join(parts) if clean else support.format_attributes(rec)
    score = rec.score
    if score != score:
        score_text = '.'
    elif score == 0.0:
        score_text = '0'
    else:
        score_text = _java_double_to_string(score)
    type_ = rec.type
    strand = rec.strand
    if strand is None:
        raise ValueError(f"Cannot write record {rec.id!r} with an empty strand")
    phase = rec.phase
    return (f"{_escape_cached(rec.seqid)}\t{_escape_cached(rec.source)}\t"
            f"{type_._name_ if type_ is not None else '.'}\t"
            f"{rec.start}\t{rec.end}\t{score_text}\t"
            f"{strand._value_}\t"
            f"{'.' if phase < 0 else phase}\t{column}\n")


def _java_double_to_string(value: float) -> str:
    """Use JDK 21 Double.toString notation for a nonzero GFF score."""
    if math.isinf(value):
        return '-Infinity' if value < 0 else 'Infinity'
    text = repr(float(value))
    if 1e-3 <= abs(value) < 1e7:
        return text
    # Rescale the shortest decimal without rounding its significant digits.
    mantissa, exponent = format(Decimal(text), 'E').split('E')
    if '.' in mantissa:
        mantissa = mantissa.rstrip('0')
        if mantissa.endswith('.'):
            mantissa += '0'
    else:
        # Java chooses the closest two-digit representation for very small
        # values with a one-digit round trip (e.g. 5e-324 becomes 4.9E-324).
        mantissa, exponent = format(value, '.1e').split('e')
    return f"{mantissa}E{int(exponent)}"


# =============================================================================
# Section 6b: GFF3 / GTF dialect support
# =============================================================================

class GffParserSupport:
    """Dialect-specific parsing and formatting.

    Mirrors org.mycocosm.gff3.GffParserSupport (enum constants ``gff`` and
    ``gtf``). Use ``GffParserSupport.gff()``, ``GffParserSupport.gtf()`` or
    ``GffParserSupport.infer_from_file_name(path)``.
    """

    name = 'gff'

    def __init__(self, *, lenient_attributes: bool = False):
        self.lenient_attributes = lenient_attributes

    @staticmethod
    def gff() -> 'GffParserSupport':
        return GffParserSupport()

    @staticmethod
    def gtf() -> 'GffParserSupport':
        return _GtfParserSupport()

    @staticmethod
    def infer_from_file_name(path: str, *, lenient_attributes: bool = False) -> 'GffParserSupport':
        """GTF when the file name contains ``.gtf`` (any case), else GFF3."""
        if _GTF_FILE_NAME_RE.fullmatch(Path(str(path)).name):
            return GffParserSupport.gtf()
        return GffParserSupport(lenient_attributes=lenient_attributes)

    # ---- GFF3 behaviour ---------------------------------------------------

    def parse_attributes(self, attributes: str) -> Dict[str, str]:
        return _parse_attributes(attributes, lenient=self.lenient_attributes)

    def get_id(self, type_: Gff3Type, attributes: Dict[str, str]) -> Optional[str]:
        return attributes.get(Gff3Record.ATTRIBUTE_ID)

    def to_key(self, record: Gff3Record) -> Optional[str]:
        return record.id

    def to_parent_key(self, record: Gff3Record) -> Optional[str]:
        return record.attributes.get(Gff3Record.ATTRIBUTE_PARENT)

    def is_accepted_for_output(self, record: Gff3Record) -> bool:
        return True

    def to_type(self, type_str: str) -> Optional[Gff3Type]:
        return Gff3Type.value_of_or_none(type_str)

    def from_type(self, type_: Optional[Gff3Type]) -> str:
        return type_.name if type_ is not None else '.'

    def gene_coding_predicate(self) -> Callable[[Gff3Record], bool]:
        return Gff3Record.filter_for_aminoacids_coding_genes

    def format_attributes(self, record: Gff3Record) -> str:
        parts: List[str] = []
        if record.id is not None:
            parts.append(f"{_escape(Gff3Record.ATTRIBUTE_ID)}={_escape(record.id)}")
        if record.parent is not None:
            parts.append(f"{_escape(Gff3Record.ATTRIBUTE_PARENT)}={_escape(record.parent.id)}")
        for k, v in sorted(record.attributes.items(), key=lambda e: e[0].lower()):
            if k not in (Gff3Record.ATTRIBUTE_ID, Gff3Record.ATTRIBUTE_PARENT):
                parts.append(f"{_escape(k)}={_escape(v)}")
        return ';'.join(parts)


class _GtfParserSupport(GffParserSupport):
    """GTF dialect. Mirrors GffParserSupport.gtf."""

    name = 'gtf'

    GENE_ID_ATTRIBUTE = 'gene_id'
    TRANSCRIPT_ID_ATTRIBUTE = 'transcript_id'
    _EXCLUDED_ATTRIBUTES = (GENE_ID_ATTRIBUTE, TRANSCRIPT_ID_ATTRIBUTE,
                            Gff3Record.ATTRIBUTE_ID, Gff3Record.ATTRIBUTE_PARENT)

    def __init__(self) -> None:
        self._id_generator: Dict[Gff3Type, int] = {}

    def parse_attributes(self, attributes: str) -> Dict[str, str]:
        return _parse_gtf_attributes(attributes)

    def to_type(self, type_str: str) -> Optional[Gff3Type]:
        type_ = Gff3Type.value_of_or_none(type_str)
        if type_ is None:
            raise ValueError(f"Unknown GTF record type: {type_str!r}")
        if type_ == Gff3Type.transcript:
            return Gff3Type.mRNA
        return type_

    def from_type(self, type_: Optional[Gff3Type]) -> str:
        if type_ == Gff3Type.mRNA:
            return Gff3Type.transcript.name
        return type_.name if type_ is not None else '.'

    def get_id(self, type_: Gff3Type, attributes: Dict[str, str]) -> Optional[str]:
        if type_ in (Gff3Type.gene, Gff3Type.mRNA):
            ret = attributes.get(Gff3Record.ATTRIBUTE_ID)
            if ret is not None:
                return ret
            return attributes.get(self.from_type(type_) + '_id')
        n = self._id_generator.get(type_, 0)
        self._id_generator[type_] = n + 1
        return f"{type_.name}_{n}"

    def to_parent_key(self, record: Gff3Record) -> Optional[str]:
        if record.type is None:
            return None
        if record.type == Gff3Type.gene:
            return None
        if record.type in (Gff3Type.mRNA, Gff3Type.transcript):
            gene_id = record.attributes.get(self.GENE_ID_ATTRIBUTE)
            if gene_id is not None:
                return gene_id
            m = _WILD_GUESS_TRANSCRIPT_ID_RE.fullmatch(record.id or '')
            if m:
                return m.group(1)
            raise ValueError(f"Unable to get parent id for transcript '{record.id}'")
        transcript_id = record.attributes.get(self.TRANSCRIPT_ID_ATTRIBUTE)
        if transcript_id is not None:
            return transcript_id
        raise ValueError(f"Unable to get parent id for {record.type.name} '{record.id}'")

    def is_accepted_for_output(self, record: Gff3Record) -> bool:
        return record.category == Gff3RecordCategory.regular

    def gene_coding_predicate(self) -> Callable[[Gff3Record], bool]:
        def _predicate(mrna: Gff3Record) -> bool:
            if Gff3Record.filter_for_aminoacids_coding_genes(mrna):
                return not _to_boolean_extended(mrna.attributes.get('pseudo'), False)
            return False
        return _predicate

    @staticmethod
    def _ancestor_id(rec: Optional[Gff3Record], id_type: Gff3Type) -> Optional[str]:
        while rec is not None:
            if rec.type == id_type:
                return rec.id
            rec = rec.parent
        return None

    def format_attributes(self, record: Gff3Record) -> str:
        parts: List[str] = []
        gene_id = self._ancestor_id(record, Gff3Type.gene)
        transcript_id = self._ancestor_id(record, Gff3Type.mRNA)
        if gene_id is not None:
            parts.append(f'{_escape(self.GENE_ID_ATTRIBUTE)} "{_escape(gene_id)}"')
        if transcript_id is not None:
            parts.append(f'{_escape(self.TRANSCRIPT_ID_ATTRIBUTE)} "{_escape(transcript_id)}"')
        for k, v in sorted(record.attributes.items(), key=lambda e: e[0].lower()):
            if k not in self._EXCLUDED_ATTRIBUTES:
                parts.append(f'{_escape(k)} "{_escape(v)}"')
        return '; '.join(parts)


# =============================================================================
# Section 7: GFF3Data
# =============================================================================

class GFF3Data:
    """Container for parsed GFF3/GTF data.

    Mirrors org.mycocosm.gff3.GFF3Data. ``records`` contains only top-level
    records (no parent). ``scaffolds`` maps scaffold name → DNA sequence string.
    """

    def __init__(self,
                 records: List[Gff3Record],
                 scaffolds: Optional[Dict[str, str]]):
        self.records  = records
        self.scaffolds: Dict[str, str] = scaffolds or {}

    @staticmethod
    def parse(reader, parser_support: Optional[GffParserSupport] = None,
              accept_missing_id: bool = False) -> 'GFF3Data':
        """Parse GFF3 or GTF from a text-mode iterable (file or StringIO)."""
        support = parser_support or GffParserSupport.gff()
        all_records: List[Gff3Record] = []
        by_key: Dict[str, Gff3Record]  = {}
        scaffolds: Optional[Dict[str, str]] = None
        # Plain GFF3 dialect: a usual feature line is read here, without a
        # call per line and per column. Any other line, and any line that
        # does not fit, goes through ``Gff3Record.from_line``, which also
        # produces the warnings and error messages.
        direct = type(support) is GffParserSupport
        regular = Gff3RecordCategory.regular
        fasta = Gff3RecordCategory.fasta
        type_by_value = _GFF3_TYPE_BY_VALUE
        strand_by_char = _STRAND_BY_CHAR
        from_line = Gff3Record.from_line
        append = all_records.append

        for line in reader:
            if isinstance(line, bytes):
                line = line.decode()
            if direct and line and line[0] != '#':
                parts = line.rstrip('\n\r').split('\t')
                if len(parts) == 9:
                    seqid, source, type_text, start, end, score, strand_text, phase, attr_str = parts
                    type_ = type_by_value.get(type_text)
                    strand = strand_by_char.get(strand_text[:1])
                    if (type_ is not None and strand is not None
                            and start.isascii() and start.isdigit()
                            and end.isascii() and end.isdigit()
                            and '%' not in seqid and '%' not in source
                            and '%' not in attr_str and '\n' not in attr_str):
                        attrs: Optional[Dict[str, str]] = {}
                        for part in attr_str.split(';'):
                            key, sep, value = part.partition('=')
                            if sep and '=' not in value and key.isidentifier():
                                attrs[key] = value
                            else:
                                attrs = None
                                break
                        id_ = attrs.get('ID') if attrs is not None else None
                        if id_ is not None:
                            try:
                                rec = Gff3Record(regular, id_, seqid, source, type_,
                                                 int(start), int(end),
                                                 _NAN if score == '.' else float(score), strand,
                                                 -1 if phase == '.' else int(phase), attrs)
                            except ValueError:
                                rec = None         # from_line reports the error
                            if rec is not None:
                                append(rec)
                                by_key[id_] = rec
                                continue
            rec = from_line(line, accept_missing_id, support)
            if rec is None:
                log.warning("Ignored unrecognized GFF/GTF record: '%s'",
                            line.rstrip('\n\r'))
                continue
            append(rec)
            key = support.to_key(rec)
            if key is not None:
                by_key[key] = rec
            if rec.category == fasta:
                scaffolds = _load_fasta_from_reader(reader)
                break

        # Second pass: wire parent-child relationships. A record whose parent
        # key is absent or unknown stays at the top level.
        top_level: List[Gff3Record] = []
        if direct:
            for rec in all_records:
                parent_key = rec.attributes.get('Parent')
                if parent_key is None:
                    top_level.append(rec)
                    continue
                parent = by_key.get(parent_key)
                if parent is not None and parent is not rec and parent.id != rec.id:
                    rec.parent = parent
                    parent.children.append(rec)
                else:
                    top_level.append(rec)
            return GFF3Data(top_level, scaffolds)
        for rec in all_records:
            parent_key = support.to_parent_key(rec)
            if parent_key is None:
                top_level.append(rec)
                continue
            parent = by_key.get(parent_key)
            if parent is not None and parent is not rec and parent.id != rec.id:
                rec._set_parent(parent)
            else:
                top_level.append(rec)

        return GFF3Data(top_level, scaffolds)

    def has_scaffolds(self) -> bool:
        return bool(self.scaffolds)

    def get_records_by_predicate(self,
                                  predicate: Callable[[Gff3Record], bool]
                                  ) -> List[Gff3Record]:
        """Recursively collect all records (including children) matching predicate."""
        result: List[Gff3Record] = []
        for rec in self.records:
            result.extend(rec.get_all_by_predicate(predicate))
        return result

    def replace_scaffolds(self, new_scaffolds: Optional[Dict[str, str]]) -> 'GFF3Data':
        """Mirrors GFF3Data.replaceScaffolds.

        The record list is shared with the original, as in upstream. When
        scaffolds are supplied and the data has no ``##FASTA`` marker record,
        one is appended, so it counts toward "Total records".
        """
        ret = GFF3Data(self.records, new_scaffolds)
        fasta_records = [r for r in ret.records
                         if r.category == Gff3RecordCategory.fasta]
        if new_scaffolds is not None:
            if not fasta_records:
                ret.records.append(Gff3Record._fasta_marker())
        else:
            for rec in fasta_records:
                ret.records.remove(rec)
        return ret

    def clone_with_record_predicate(
        self,
        record_filter: Callable[[Gff3Record], Gff3RecordFilteringResult],
    ) -> 'GFF3Data':
        """Filtered deep copy. Mirrors GFF3Data.cloneWithRecordPredicate.

        Scaffolds that no remaining top-level record refers to are dropped.
        """
        new_records: List[Gff3Record] = []
        for rec in self.records:
            result = record_filter(rec)
            if result == Gff3RecordFilteringResult.accepted:
                new_records.append(rec.clone_with_filter(None, record_filter))
            elif result == Gff3RecordFilteringResult.accepted_if_not_empty:
                new_rec = rec.clone_with_filter(None, record_filter)
                if new_rec.children:
                    new_records.append(new_rec)
        new_scaffolds: Optional[Dict[str, str]] = None
        if self.scaffolds:
            accepted = {rec.seqid for rec in new_records if rec.seqid is not None}
            # Inserted in the iteration order of the upstream source HashMap.
            new_scaffolds = {name: self.scaffolds[name]
                             for name in java_hash_order(list(self.scaffolds), java_string_hash)
                             if name in accepted}
        return GFF3Data(new_records, new_scaffolds)

    def write_all(self, out, fasta_width: int = 70,
                  parser_support: Optional[GffParserSupport] = None) -> None:
        """Mirrors GFF3Data.printAll."""
        support = parser_support or GffParserSupport.gff()
        for rec in self.records:
            if not support.is_accepted_for_output(rec):
                continue
            rec.write(out, support)
            if rec.category == Gff3RecordCategory.fasta:
                _write_scaffolds(out, self.scaffolds, fasta_width)


def _write_scaffolds(out, scaffolds: Dict[str, str], fasta_width: int) -> None:
    """The FASTA section of ``GFF3Data.write_all``.

    Scaffolds in the iteration order of the upstream HashMap.
    """
    for name in java_hash_order(list(scaffolds), java_string_hash):
        seq = scaffolds[name]
        out.write(f">{name}\n")
        for i in range(0, len(seq), fasta_width):
            out.write(seq[i:i + fasta_width] + '\n')


# =============================================================================
# Section 8: FASTA loading + IO helpers
# =============================================================================

def _load_fasta_from_reader(reader) -> Dict[str, str]:
    """Read FASTA from the current position in *reader*.

    Mirrors GFF3Data.loadFastaFromReader().
    """
    scaffolds: Dict[str, str] = {}
    current_name: Optional[str] = None
    current_seq: List[str] = []

    for line in reader:
        if isinstance(line, bytes):
            line = line.decode()
        line = line.rstrip('\n\r')
        if line.startswith('>') or line.startswith(';'):
            if current_name is not None:
                scaffolds[current_name] = ''.join(current_seq)
            header_parts = line[1:].split(None, 1)
            current_name = header_parts[0] if header_parts else ''
            current_seq = []
        else:
            current_seq.append(line)

    if current_name is not None:
        scaffolds[current_name] = ''.join(current_seq)

    return scaffolds


def load_fasta(path: str) -> Dict[str, str]:
    """Load a FASTA file (plain or gzipped) into a name→sequence dict."""
    with open_gzipped_or_plain(path) as fh:
        return _load_fasta_from_reader(fh)


# FilesHelper.GZIP upstream: every input and output file whose name ends in
# ".gz", in any letter case, is read or written through gzip.
_GZIP_NAME_RE = re.compile(r'.+\.gz', re.IGNORECASE)


def is_gzip_name(path) -> bool:
    """``FilesHelper.isGzip``: the name ends in ``.gz``, ``.GZ`` or a mix."""
    return _GZIP_NAME_RE.fullmatch(str(path)) is not None


def open_gzipped_or_plain(path: str):
    """Return a text-mode reader for a possibly gzipped file."""
    if is_gzip_name(path):
        return gzip.open(path, 'rt')
    return open(path, 'r')


def open_text_output(path):
    """Return a text-mode writer; gzipped when the name says so."""
    opener = gzip.open if is_gzip_name(path) else open
    return opener(path, 'wt', encoding='utf-8', newline='\n')


def parse_gff3_file(path: str,
                    parser_support: Optional[GffParserSupport] = None) -> 'GFF3Data':
    """Open an optionally gzipped GFF3 or GTF file and parse it.

    The dialect is inferred from the file name unless ``parser_support`` is given.
    """
    support = parser_support or GffParserSupport.infer_from_file_name(path)
    with open_gzipped_or_plain(path) as fh:
        return GFF3Data.parse(fh, support)


# =============================================================================
# Section 9: Fixed-bin-size collection binning
# =============================================================================

T = TypeVar('T')


def bin_collection_fixed_bin_size(
    data: List[T],
    to_bin_value: Callable[[T], float],
    bin_step: float,
    min_value: Optional[float] = None,
    max_value: Optional[float] = None,
) -> List[Tuple[Tuple[float, float], List[T]]]:
    """Bin *data* into fixed-size bins.

    Returns a list of ``((from_bin_value, to_bin_value), [items])`` tuples,
    one per bin (including empty bins).

    ``min_value=None`` → use the minimum item value (Java Double.NaN → data min).
    ``max_value=None`` → use the maximum item value (Java Double.NaN → data max).

    Mirrors CollectionsHelper.binCollectionWithFixedBinSize().
    """
    # Empty data can only be binned if both bounds are supplied.
    entries = sorted(((to_bin_value(item), item) for item in data),
                     key=lambda x: x[0])

    min_bin = entries[0][0] if min_value is None or math.isnan(min_value) else min_value
    max_bin = entries[-1][0] if max_value is None or math.isnan(max_value) else max_value

    num_bins = int(math.floor((max_bin - min_bin) / bin_step))

    bins: List[List[T]] = [[] for _ in range(num_bins + 1)]
    ranges: List[Tuple[float, float]] = [
        (min_bin + i * bin_step, min_bin + (i + 1) * bin_step)
        for i in range(num_bins + 1)
    ]

    for val, item in entries:
        bin_idx = int(math.floor((val - min_bin) / bin_step))
        if 0 <= bin_idx < len(bins):
            bins[bin_idx].append(item)

    return list(zip(ranges, bins))
