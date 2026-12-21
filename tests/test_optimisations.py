"""The Phase 6 optimisations must not change any result.

Every rewritten helper is compared with a copy of the code it replaced, and
the isoform detection without cloning is compared with the cloning path on
every golden argument set.
"""
from __future__ import annotations

import gc
import json
import random
import re
from pathlib import Path

import pytest

import abaqs.scoring as scoring
from abaqs.cli import main
from abaqs.scoring import _compute_cds_masked_factor, _filter_by_mrna_ids_to_exclude, _mrnas_for_tracks
from abaqs.sequence import (
    Gff3Type, _escape, _parse_position, _unescape, java_string_hash,
    load_default_gene_codes, parse_gff3_file, translate_sequence,
)

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "tests" / "fixtures"
DATA = FIXTURES / "data"
MANIFEST = json.loads((FIXTURES / "cases.json").read_text())
CASES = MANIFEST["cases"]
OG_EXT = MANIFEST.get("og_ext", {})
BUSCO = "C:99.3%[S:98.9%,D:0.4%],F:0.3%,M:0.4%,n:758"


# ---- copies of the replaced code -------------------------------------------

_MUST_ESCAPE = set('\t\n\r%;=&,\x7f') | set(chr(c) for c in range(0x20))
_ESCAPED_RE = re.compile(r'%([a-fA-F0-9]{2})')
_POSITION_RE = re.compile(r'[<>]?(\d+)', re.ASCII)
_VALID = re.compile(r'[ATCG]+')


def old_escape(s):
    if s is None:
        return ''
    return ''.join(f'%{ord(ch):02X}' if (ch in _MUST_ESCAPE or ord(ch) < 0x20) else ch for ch in s)


def old_unescape(s):
    return s if not s else _ESCAPED_RE.sub(lambda m: chr(int(m.group(1), 16)), s)


def old_parse_position(s):
    m = _POSITION_RE.fullmatch(s.strip())
    if m:
        return int(m.group(1))
    raise ValueError(f"Invalid position: {s!r}")


def old_translate(sequence, code):
    result, idx, table = [], 0, code.ncbieaa
    while idx <= len(sequence) - 3:
        triplet = sequence[idx:idx + 3].upper()
        if _VALID.fullmatch(triplet):
            aa = table.get(triplet)
            if aa is None:
                raise ValueError(f"Missing triplet '{triplet}' in translation table "
                                 f"'{code.names[0]}' at position {idx}")
            result.append(aa)
        else:
            result.append('x')
        idx += 3
    return ''.join(result), (sequence[idx:] if idx < len(sequence) else None)


def old_java_string_hash(s):
    h = 0
    data = s.encode('utf-16-be')
    for i in range(0, len(data), 2):
        h = (31 * h + ((data[i] << 8) | data[i + 1])) & 0xFFFFFFFF
    return h


def _random_text(rng, alphabet, longest):
    return ''.join(rng.choice(alphabet) for _ in range(rng.randint(0, longest)))


# ---- helpers ----------------------------------------------------------------

def test_escape_unescape_and_position_match_the_replaced_code():
    rng = random.Random(11)
    alphabet = [chr(c) for c in range(0x100)] + [' ', 'ǆ', '%41', '%7', '%zz']
    for _ in range(20000):
        text = _random_text(rng, alphabet, 12)
        assert _escape(text) == old_escape(text), repr(text)
        assert _unescape(text) == old_unescape(text), repr(text)
    assert _escape(None) == '' and _unescape('') == '' and _unescape(None) is None
    for _ in range(20000):
        text = _random_text(rng, "0123456789<> ²٣a", 6)
        try:
            expected = old_parse_position(text)
        except ValueError:
            with pytest.raises(ValueError):
                _parse_position(text)
        else:
            assert _parse_position(text) == expected, repr(text)


def test_translation_matches_the_replaced_code():
    codes = load_default_gene_codes()
    rng = random.Random(12)
    alphabet = "ACGT" * 8 + "acgt" * 8 + "NnRYxu-*\n .ßé"
    for code_id in (1, 4, 11):
        code = codes[code_id]
        for _ in range(20000):
            sequence = _random_text(rng, alphabet, 40)
            assert translate_sequence(sequence, code) == old_translate(sequence, code), repr(sequence)


def test_translation_reports_a_missing_codon_as_before():
    code = load_default_gene_codes()[1]
    table = dict(code.ncbieaa)
    del table["GGA"]
    broken = type(code)(code.id, code.names, table, code.sncbieaa, code.base_1, code.base_2, code.base_3)
    with pytest.raises(ValueError) as old:
        old_translate("ATGgga", broken)
    with pytest.raises(ValueError) as new:
        translate_sequence("ATGgga", broken)
    assert str(new.value) == str(old.value)
    assert translate_sequence("ATGGGT", broken) == old_translate("ATGGGT", broken)


def test_java_string_hash_is_cached_and_unchanged():
    rng = random.Random(13)
    for _ in range(5000):
        text = _random_text(rng, "abcXYZ019_:.-é\U0001f9ec", 20)
        assert java_string_hash(text) == old_java_string_hash(text), repr(text)


@pytest.fixture(scope="module")
def synth():
    return parse_gff3_file(str(DATA / "synth1.gff3"))


def test_traversal_by_type_matches_the_predicate(synth):
    for record in synth.records:
        for type_ in (Gff3Type.gene, Gff3Type.mRNA, Gff3Type.exon, Gff3Type.CDS):
            assert record.get_all_by_type(type_) == record.get_all_by_predicate(lambda r: r.type == type_)


def test_masked_fraction_matches_the_replaced_code(synth):
    rng = random.Random(14)
    mrnas = [m for m in synth.get_records_by_predicate(lambda r: r.type == Gff3Type.mRNA)
             if m.get_all_by_type(Gff3Type.CDS)]
    longest = max(cds.end for m in mrnas for cds in m.get_all_by_type(Gff3Type.CDS))
    for alphabet in ("ACGTacgtNn", "ACGTacgtNnéÉß"):       # ASCII, then not ASCII
        scaffold = ''.join(rng.choice(alphabet) for _ in range(longest))
        for mrna in mrnas[:40]:
            segments = [scaffold[c.start - 1:c.end] for c in mrna.get_all_by_type(Gff3Type.CDS)
                        if c.end >= c.start]
            total = sum(len(s) for s in segments)
            lower = sum(1 for s in segments for ch in s if ch.islower())
            assert _compute_cds_masked_factor(scaffold, mrna, 'TO_LOWER_CASE') == lower / total
            n = sum(s.count('N') + s.count('n') for s in segments)
            assert _compute_cds_masked_factor(scaffold, mrna, 'TO_N') == n / total


# ---- isoform detection without cloning --------------------------------------

def _mrna_ids(gff):
    return [m.id for m in gff.get_records_by_predicate(lambda r: r.type == Gff3Type.mRNA)]


def test_mrna_list_equals_what_cloning_keeps(synth):
    track_mrnas = _mrnas_for_tracks(synth)
    assert track_mrnas is not None
    ids = [m.id for m in track_mrnas]
    assert ids == _mrna_ids(synth.clone_with_record_predicate(_filter_by_mrna_ids_to_exclude(set())))
    rng = random.Random(15)
    first, second = set(rng.sample(ids, 12)), set(rng.sample(ids, 9))
    cloned = synth.clone_with_record_predicate(_filter_by_mrna_ids_to_exclude(first))
    cloned = cloned.clone_with_record_predicate(_filter_by_mrna_ids_to_exclude(second))
    assert [i for i in ids if i not in first | second] == _mrna_ids(cloned)


def test_nested_mrna_uses_the_cloning_path(tmp_path):
    path = tmp_path / "nested.gff3"
    path.write_text("##gff-version 3\n"
                    "s1\tt\tgene\t1\t90\t.\t+\t.\tID=g1\n"
                    "s1\tt\tmRNA\t1\t90\t.\t+\t.\tID=m1;Parent=g1\n"
                    "s1\tt\tmRNA\t1\t60\t.\t+\t.\tID=m2;Parent=m1\n"
                    "s1\tt\tCDS\t1\t60\t.\t+\t0\tID=c1;Parent=m2\n")
    assert _mrnas_for_tracks(parse_gff3_file(str(path))) is None


def _run_case(name, out: Path, monkeypatch):
    ext = OG_EXT.get(name) or ("gtf" if any(x.endswith(".gtf") for x in CASES[name]) else "gff3")
    out.mkdir()
    args = [x.replace("{tools}", str(FIXTURES / "tools")).replace("{tmp}", str(out)) for x in CASES[name]]
    monkeypatch.chdir(DATA)
    main([*args, "-vo", str(out), "-og", str(out / f"filtered.{ext}"), "-o", str(out / "result.tsv")])
    return {f.name: f.read_bytes() for f in sorted(out.iterdir())
            if f.name in ("result.tsv", "bins.tsv", "computations.tsv", f"filtered.{ext}")}


@pytest.mark.parametrize("name", sorted(CASES))
def test_cloning_path_gives_the_same_files(name, tmp_path, monkeypatch):
    fast = _run_case(name, tmp_path / "fast", monkeypatch)
    monkeypatch.setattr(scoring, "_mrnas_for_tracks", lambda gff: None)
    cloned = _run_case(name, tmp_path / "cloned", monkeypatch)
    assert len(fast) == 4
    assert cloned == fast


# ---- garbage collector -------------------------------------------------------

def _compute(**extra):
    return scoring.compute_abaqs(str(DATA / "synth1.gff3"), input_scaffolds_fasta=str(DATA / "synth1.fasta"),
                                 input_domains=str(DATA / "synth1.jgi_ipr.tab"),
                                 gff3_protein_id_mapper="attributes:proteinId:.*->{0}", busco_string=BUSCO, **extra)


def test_collector_state_is_restored(monkeypatch):
    seen = []
    original = scoring._do_pass
    monkeypatch.setattr(scoring, "_do_pass", lambda *a, **k: (seen.append(gc.isenabled()), original(*a, **k))[1])
    assert gc.isenabled()
    _compute()
    assert gc.isenabled() and seen == [False, False]
    gc.disable()
    try:
        _compute()
        assert not gc.isenabled()
    finally:
        gc.enable()
    with pytest.raises(Exception):
        scoring.compute_abaqs(str(DATA / "no-such-file.gff3"))
    assert gc.isenabled()


# ---- second round: line parsing, annotation writer, track building, CLI entry

import io
import math
import subprocess
import sys

import abaqs.sequence as sequence
from abaqs.features import Feature, FeatureTrack, JAVA_INT_MAX, JAVA_INT_MIN, LocusKey
from abaqs.sequence import (
    GffParserSupport, Gff3Record, Gff3RecordCategory, Strand, _parse_phase, _parse_score,
)

_ATTR_PARSE_RE = re.compile(r'(\S+)=(.*)', re.ASCII)
_COMMENT_RE = re.compile(r'#[^#!].*|#', re.ASCII)
_META_RE = re.compile(r'#[#!](\S+)\s*(.*)', re.ASCII)


def old_parse_attributes(attr_str):
    if not attr_str:
        return {}
    result = {}
    parts = attr_str.split(';')
    while parts and not parts[-1]:
        parts.pop()
    for part in parts:
        m = _ATTR_PARSE_RE.fullmatch(part)
        if m:
            result[old_unescape(m.group(1))] = old_unescape(m.group(2))
        else:
            raise ValueError(f"Cannot parse GFF3 attribute: {part!r}")
    return result


def old_strand_of(s):
    """Reference lookup with the error behavior of ABAQS v1.1.0."""
    if not s:
        return None
    try:
        return Strand(s[0])
    except ValueError:
        raise ValueError(f"Illegal strand character: {s[0]!r}")


def old_type_of(s):
    try:
        return Gff3Type(s)
    except ValueError:
        return None


class _OldGff(GffParserSupport):
    """The GFF3 dialect with the replaced helpers."""

    def parse_attributes(self, attributes):
        return old_parse_attributes(attributes)

    def to_type(self, type_str):
        return old_type_of(type_str)


def old_from_line(line, accept_missing_id, support):
    line = line.rstrip('\n\r')
    if not line or _COMMENT_RE.fullmatch(line):
        return None
    try:
        m = _META_RE.fullmatch(line)
        if m:
            key = old_unescape(m.group(1))
            val = old_unescape(m.group(2))
            if key == 'FASTA':
                return Gff3Record._fasta_marker()
            return Gff3Record._meta(key, val)
        # Check the same required columns and trailing tabs as Java v1.1.0.
        parts = line.split('\t')
        while parts and not parts[-1]:
            parts.pop()
        seqid = old_unescape(parts[0])
        source = old_unescape(parts[1])
        type_ = support.to_type(parts[2])
        if type_ is None:
            return None
        start = old_parse_position(parts[3])
        end = old_parse_position(parts[4])
        score = _parse_score(parts[5])
        strand = old_strand_of(parts[6])
        phase = _parse_phase(parts[7])
        attrs = support.parse_attributes(parts[8]) if len(parts) > 8 else {}
        id_ = support.get_id(type_, attrs)
        if id_ is not None:
            return Gff3Record._regular(id_, seqid, source, type_, start, end, score, strand, phase, attrs)
        elif accept_missing_id:
            return Gff3Record._regular(None, seqid, source, type_, start, end, score, strand, phase, attrs)
        else:
            raise ValueError(f"Missing ID attribute in GFF3 line: {line!r}")
    except IndexError as e:
        raise ValueError(
            f"Exception while parsing GFF3 line: {line!r} -- Malformed GFF/GTF record: "
            f"expected at least 8 tab-separated columns, found {len(parts)}") from e
    except ValueError as e:
        raise ValueError(f"Exception while parsing GFF3 line: {line!r} -- {e}") from e


def _fields(rec):
    if rec is None:
        return None
    return (rec.category, rec.id, rec.seqid, rec.source, rec.type, rec.start, rec.end, repr(rec.score),
            rec.strand, rec.phase, list(rec.attributes.items()), rec.meta_key, rec.meta_val)


def _outcome(func, *args):
    try:
        return 'ok', _fields(func(*args))
    except ValueError as error:
        return 'error', str(error)


_ATTRIBUTE_PARTS = ['ID=a1', 'ID=', 'Parent=g1', 'Name=x y', 'a=b=c', ' k=v', 'k =v', 'k= v', '=v', 'k=',
                    'novalue', '', ' ', 'k%3D=v%41', 'é=1', 'a.b=c', 'a-b=c', '9k=v', 'ID=m%3B1', 'k=v\x0b',
                    'proteinId=77', 'x= = ', '\x1cq=1', 'Note=a,b']
_COLUMNS = [
    ['chr1', 'c%41', '', 'é x'],
    ['src', '.', 's%2C'],
    ['gene', 'mRNA', 'CDS', 'exon', 'transcript', 'start_codon', 'chromosome', 'Gene', ''],
    ['1', '12', '<5', ' 7 ', 'x', '１２', '', '+3', '007'],
    ['9', '100', '>20', 'y', '٣'],
    ['.', '', '1.5', '0', 'nan', 'abc', '1e3'],
    ['+', '-', '.', '?', '', 'x', '+-'],
    ['.', '', '0', '2', 'a', '-1'],
]
_OTHER_LINES = ['', '\n', '#', '# comment', '#!x y', '##gff-version 3', '##FASTA', '##FASTA ', '###',
                '##a%41 b%42', 'chr1\tsrc\tgene', ' ', '#\tx']


def _random_line(rng):
    if rng.random() < 0.12:
        return rng.choice(_OTHER_LINES)
    columns = [rng.choice(options) for options in _COLUMNS]
    count = rng.choice((8, 9, 9, 9, 9, 10))
    if count >= 9:
        columns.append(';'.join(rng.choice(_ATTRIBUTE_PARTS) for _ in range(rng.randint(0, 5))))
    if count == 10:
        columns.append('extra')
    return '\t'.join(columns) + rng.choice(('', '\n', '\r\n'))


def test_line_parsing_matches_the_replaced_code():
    rng = random.Random(21)
    regular = 0
    for _ in range(40000):
        line = _random_line(rng)
        for accept in (False, True):
            new = _outcome(Gff3Record.from_line, line, accept, GffParserSupport.gff())
            assert new == _outcome(old_from_line, line, accept, _OldGff()), repr(line)
            # a dialect object of another class takes the same code
            assert new == _outcome(Gff3Record.from_line, line, accept, _OldGff()), repr(line)
            gtf = _outcome(Gff3Record.from_line, line, accept, GffParserSupport.gtf())
            assert gtf == _outcome(old_from_line, line, accept, GffParserSupport.gtf()), repr(line)
        regular += new[0] == 'ok' and new[1] is not None
    assert regular > 2000


def test_attribute_parsing_matches_the_replaced_code():
    rng = random.Random(22)
    for _ in range(40000):
        text = ';'.join(rng.choice(_ATTRIBUTE_PARTS + ['k=a\nb', 'x=1\n']) for _ in range(rng.randint(0, 6)))
        try:
            expected = list(old_parse_attributes(text).items())
        except ValueError as error:
            with pytest.raises(ValueError) as raised:
                sequence._parse_attributes(text)
            assert str(raised.value) == str(error), repr(text)
        else:
            assert list(sequence._parse_attributes(text).items()) == expected, repr(text)


def test_strand_and_type_lookup_match_the_replaced_code():
    for text in ['', '+', '-', '.', '?', 'x', '+-', '-+', ' +', 'plus']:
        try:
            expected = old_strand_of(text)
        except ValueError:
            with pytest.raises(ValueError, match='Illegal strand character'):
                Strand.of(text)
        else:
            assert Strand.of(text) is expected
    for text in [t.value for t in Gff3Type] + ['', 'Gene', 'mrna', 'cds ', 'chromosome']:
        assert Gff3Type.value_of_or_none(text) is old_type_of(text)


def _random_record(rng, depth=0):
    category = Gff3RecordCategory.regular if depth == 0 or rng.random() < 0.93 else rng.choice(
        [Gff3RecordCategory.meta, Gff3RecordCategory.fasta, Gff3RecordCategory.comment])
    texts = ['chr1', 'a b', 'x;y', 'é', 'k=v', 'p%q', 'tab\there', 'm,n', '', 'Z_9']
    keys = ['ID', 'Parent', 'Name', 'name', 'NAME', 'proteinId', 'k;1', 'a=b', 'Note', 'é']
    attributes = {rng.choice(keys): rng.choice(texts + [None] if rng.random() < 0.03 else texts)
                  for _ in range(rng.randint(0, 5))}
    record = Gff3Record(
        category, rng.choice([None, 'id1', 'id;2', 'é3', '']), rng.choice(texts + [None]), rng.choice(texts + [None]),
        rng.choice(list(Gff3Type) + [None]), rng.randint(0, 5000), rng.randint(0, 5000),
        rng.choice([float('nan'), 0.0, -0.0, 1.5, 3.0, 1e10, 0.1]), rng.choice(list(Strand) + [None]),
        rng.randint(-1, 2), attributes,
        meta_key=rng.choice(['gff-version', 'k;v']), meta_val=rng.choice([None, '3', 'a b']))
    if depth < 3:
        for _ in range(rng.randint(0, 3)):
            _random_record(rng, depth + 1)._set_parent(record)
    return record


def test_record_writer_matches_the_replaced_code():
    rng = random.Random(23)
    support = GffParserSupport.gff()
    escaped = 0
    for _ in range(3000):
        record = _random_record(rng)
        old, new = io.StringIO(), io.StringIO()
        try:
            record._write_generic(old, support)
        except ValueError as error:
            assert 'empty strand' in str(error)
            with pytest.raises(ValueError, match='empty strand'):
                record.write(new, support)
            continue
        record.write(new, support)
        assert new.getvalue() == old.getvalue()
        escaped += '%' in old.getvalue()
        # no dialect given: the GFF3 dialect
        default = io.StringIO()
        record.write(default)
        assert default.getvalue() == old.getvalue()
    assert escaped > 500


def test_record_writer_other_dialects_use_the_record_by_record_code(synth):
    for support in (GffParserSupport.gtf(), _OldGff()):
        for record in synth.records[:40]:
            old, new = io.StringIO(), io.StringIO()
            record._write_generic(old, support)
            record.write(new, support)
            assert new.getvalue() == old.getvalue()


def _old_segments(mrna, type_):
    recs = mrna.get_all_by_predicate(lambda r: r.type == type_)
    recs.sort(key=lambda r: (r.start, r.end))
    return [(r.start, r.end) for r in recs]


def _old_model_segments(mrna):
    exon_segs = _old_segments(mrna, Gff3Type.exon)
    cds_segs = _old_segments(mrna, Gff3Type.CDS)
    return ([s for s, _ in exon_segs], [e for _, e in exon_segs],
            min((s for s, _ in cds_segs), default=JAVA_INT_MAX),
            max((e for _, e in cds_segs), default=JAVA_INT_MIN), bool(cds_segs))


def test_segments_match_the_replaced_code(synth):
    rng = random.Random(24)
    records = synth.get_records_by_predicate(lambda r: r.type in (Gff3Type.gene, Gff3Type.mRNA))
    records += [_random_record(rng) for _ in range(500)]
    assert len(records) > 600
    for record in records:
        for type_ in (Gff3Type.exon, Gff3Type.CDS):
            assert record.get_segments_by_type(type_) == _old_segments(record, type_)
        assert Feature.model_segments(record) == _old_model_segments(record)


def test_track_features_are_unchanged_by_shared_locus_keys(synth):
    mrnas = synth.get_records_by_predicate(lambda r: r.type == Gff3Type.mRNA)
    track = FeatureTrack.create_from_mrnas(mrnas, 'gff3Data', model=True)
    assert len(track.features) == len(mrnas) > 50
    for number, (mrna, feature) in enumerate(zip(mrnas, track.features), start=1):
        alone = Feature.from_gff3_mrna_model(mrna, number)
        assert feature.locus_key == alone.locus_key == LocusKey(mrna.seqid, mrna.strand)
        assert hash(feature.locus_key) == hash(alone.locus_key)
        assert vars(feature) | {'locus_key': None} == vars(alone) | {'locus_key': None}
    keys = {id(f.locus_key) for f in track.features}
    assert len(keys) == len({(f.locus_key.scaffold, f.locus_key.strand) for f in track.features})


def test_command_line_entry_runs_without_the_collector(tmp_path):
    """``run`` gives the files of ``main`` and leaves the collector off and frozen."""
    arguments = ["-ig", str(DATA / "synth1.gff3"), "-is", str(DATA / "synth1.fasta"),
                 "-id", str(DATA / "synth1.jgi_ipr.tab"), "-mg", "attributes:proteinId:.*->{0}", "-ib", BUSCO]
    files = {}
    for entry in ("main", "run"):
        out = tmp_path / entry
        (out / "vo").mkdir(parents=True)
        # Some Python builds already have frozen objects at startup.
        code = ("import gc, sys\nfrom abaqs import cli\nbefore_count = gc.get_freeze_count()\n"
                f"cli.{entry}(sys.argv[1:])\nprint(gc.isenabled(), before_count, gc.get_freeze_count())\n")
        done = subprocess.run(
            [sys.executable, "-c", code, *arguments, "-o", str(out / "result.tsv"),
             "-og", str(out / "filtered.gff3"), "-vo", str(out / "vo")],
            cwd=ROOT, capture_output=True, text=True, check=True)
        enabled, before, after = done.stdout.splitlines()[-1].split()
        assert enabled == ("True" if entry == "main" else "False")
        if entry == "main":
            assert int(after) == int(before)
        else:
            assert int(after) > int(before)
        files[entry] = {str(f.relative_to(out)): f.read_bytes() for f in sorted(out.rglob("*")) if f.is_file()}
    assert len(files["main"]) == 4 and files["run"] == files["main"]
    module = subprocess.run([sys.executable, "-m", "abaqs", "--version"], cwd=ROOT, capture_output=True, text=True)
    assert module.returncode == 0 and module.stdout.strip()


# ---------------------------------------------------------------------------
# Third round: whole-sequence translation and the batched FASTA reader
# ---------------------------------------------------------------------------

import gzip


def test_whole_sequence_translation_matches_the_replaced_code():
    """The byte-table path gives what the codon-by-codon code gave, for every table."""
    codes = load_default_gene_codes()
    rng = random.Random(31)
    alphabet = "ACGT" * 12 + "acgt" * 4 + "NnRYxUu-*. \t\n\x00\x7f@`"
    for code in codes.values():
        assert sequence._codon_byte_tables(code.ncbieaa) is not None
        for _ in range(300):
            text = _random_text(rng, alphabet, rng.choice((7, 60, 900)))
            assert translate_sequence(text, code) == old_translate(text, code), repr(text)
    code = codes[1]
    letters = "ACGTacgtNn-"
    for first in letters:
        for second in letters:
            for third in letters:
                for tail in ("", "A", "cg"):
                    text = first + second + third + tail
                    assert translate_sequence(text, code) == old_translate(text, code), text
    assert translate_sequence("", code) == old_translate("", code) == ("", None)


def test_translation_tables_outside_ascii_use_the_codon_cache():
    """A table with an amino acid that is not one ASCII character has no byte tables."""
    code = load_default_gene_codes()[1]
    for replacement in ("é", "Gl", "", "\x00"):
        table = dict(code.ncbieaa)
        table["GGA"] = replacement
        other = type(code)(code.id, code.names, table, code.sncbieaa, code.base_1, code.base_2, code.base_3)
        assert sequence._codon_byte_tables(table) is None
        for text in ("ATGGGAtaa", "atgggaGGATT", "NNNGGA", "ATG"):
            assert translate_sequence(text, other) == old_translate(text, other), (replacement, text)


def old_read_fasta_records(path):
    records, name, extra, chunks = [], None, None, []
    with sequence.open_gzipped_or_plain(str(path)) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line[:1] in ('>', ';'):
                if name is not None:
                    records.append((name, extra, ''.join(chunks)))
                m = scoring._FASTA_DEF_RE.fullmatch(line[1:])
                if m is None:
                    raise ValueError(f"Illegal scaffold def: '{line[1:]}'")
                name, extra, chunks = m.group(1), m.group(2), []
            elif name is not None:
                chunks.append(line)
    if name is not None:
        records.append((name, extra, ''.join(chunks)))
    return records


def _fasta_outcome(reader, path):
    try:
        return 'ok', reader(path)
    except ValueError as error:
        return 'error', str(error)


def _random_fasta(rng, legal_only):
    lines = []
    for _ in range(rng.randrange(0, 40)):
        kind = rng.random()
        if kind < 0.12:
            mark = rng.choice(">>>;")
            name = _random_text(rng, "abcXYZ_019|.", 8) or "s"
            lines.append(mark + name + rng.choice(("", " ", " some text", "\tlen=4 > 3; x")))
        elif kind < 0.16:
            lines.append("")
        elif kind < 0.22:
            lines.append(_random_text(rng, "ACGT", 6) + rng.choice(">;") + _random_text(rng, "acgt ", 6))
        elif kind < 0.25 and not legal_only:
            lines.append(rng.choice((">", "> late name", ";")))
        else:
            lines.append(_random_text(rng, "ACGTNacgtn", rng.choice((5, 60, 200))))
    return lines


def test_fasta_reader_matches_the_replaced_code(tmp_path, monkeypatch):
    """Batches of whole lines give the records of the line-by-line reader."""
    rng = random.Random(8)
    checked = with_records = failed = 0
    for batch in (1, 50, 1 << 14):
        monkeypatch.setattr(scoring, "_FASTA_BATCH_CHARS", batch)
        for case in range(150):
            lines = _random_fasta(rng, legal_only=case % 5 != 0)
            text = rng.choice(("\n", "\r\n")).join(lines) + rng.choice(("", "\n"))
            path = tmp_path / rng.choice(("genome.fa", "genome.fa.gz"))
            if path.suffix == ".gz":
                with gzip.open(path, "wb") as out:
                    out.write(text.encode())
            else:
                path.write_bytes(text.encode())
            new = _fasta_outcome(scoring._read_fasta_records, path)
            old = _fasta_outcome(old_read_fasta_records, path)
            assert new == old, (batch, text)
            checked += 1
            with_records += new[0] == 'ok' and len(new[1]) > 1
            failed += new[0] != 'ok'
    assert checked == 450 and with_records > 200 and failed > 20
    assert scoring._FASTA_BATCH_CHARS > 0
