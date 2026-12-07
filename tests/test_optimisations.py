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
