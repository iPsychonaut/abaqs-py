"""The fourth optimisation round must not change any result.

Two things were added: a layout that holds what both passes read of the
record tree, so the second pass needs no copy of the tree, and a loop that
reads usual GFF3 lines without a call per line. Each is compared here with
the code it stands in for: on every golden argument set, on random
annotations of usual and unusual shape, and on random files.
"""
from __future__ import annotations

import io
import json
import logging
import random
import re
from pathlib import Path

import pytest

import abaqs.scoring as scoring
from abaqs.cli import main
from abaqs.features import Feature
from abaqs.scoring import (
    _FilteredAnnotation, _filter_by_mrna_ids_to_exclude, _filtered_layout, _mrnas_for_tracks, _read_layout,
)
from abaqs.sequence import GFF3Data, GffParserSupport, Gff3Record, Gff3RecordCategory, Gff3Type, parse_gff3_file

from test_optimisations import _OldGff, _fields, _random_line

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "tests" / "fixtures"
DATA = FIXTURES / "data"
MANIFEST = json.loads((FIXTURES / "cases.json").read_text())
CASES = MANIFEST["cases"]
OG_EXT = MANIFEST.get("og_ext", {})
BUSCO = "C:99.3%[S:98.9%,D:0.4%],F:0.3%,M:0.4%,n:758"
OUTPUT_NAMES = ("result.tsv", "bins.tsv", "computations.tsv")


# ---- reading a file ----------------------------------------------------------

def _tree(rec):
    """A record, what it says of its parent, and the records below it."""
    parent = rec.parent
    return (_fields(rec), None if parent is None else (_fields(parent), parent.parent is None),
            [_tree(child) for child in rec.children])


def _parsed(lines, support):
    try:
        gff = GFF3Data.parse(iter(lines), support)
    except ValueError as error:
        return 'error', str(error)
    for rec in gff.records:
        for child in rec.children:
            assert child.parent is rec
    return 'ok', [_tree(rec) for rec in gff.records], gff.scaffolds


def _random_file(rng):
    """Lines of a file: mostly usual feature lines, with ids that repeat,
    parents that come later or do not exist, and now and then any line."""
    ids = [f"r{n}" for n in range(rng.randint(2, 14))]
    lines = ["##gff-version 3\n"] if rng.random() < 0.8 else []
    for _ in range(rng.randint(0, 40)):
        kind = rng.random()
        if kind < 0.03:
            lines.append(_random_line(rng))
            continue
        attributes = [f"ID={rng.choice(ids)}"]
        if rng.random() < 0.7:
            attributes.append(f"Parent={rng.choice(ids + ['absent'])}")
        if rng.random() < 0.3:
            attributes.append(rng.choice(["Name=a b", "proteinId=7", "Note=x%2Cy", "product=p=q", " z=1", "é=1"]))
        if rng.random() < 0.1:
            rng.shuffle(attributes)

        def pick(usual, odd):
            return rng.choice(odd) if rng.random() < 0.012 else rng.choice(usual)

        columns = [pick(["s1", "s2"], ["s%201", ""]), pick(["src", "."], ["a%2Cb"]),
                   pick(["gene", "mRNA", "CDS", "exon", "start_codon", "tRNA"], ["other", ""]),
                   pick(["1", "25", "007"], ["<3", "x", "", " 4"]), pick(["90", "400"], [">8", "y", "٣"]),
                   pick([".", ".", "0", "1.5", "1e2", " 2 "], ["", "x", "nan"]),
                   pick(["+", "-", ".", "?", "+x"], ["", "x"]),
                   pick([".", "0", "1", "2", " 1", "-1"], ["", "a", "1.0"]),
                   pick([';'.join(attributes)], ["", ".", "k", "Parent=r1", "ID=a;;b=1", "ID=a;novalue"])]
        lines.append('\t'.join(columns) + rng.choice(("\n", "\n", "\r\n", "")))
    if rng.random() < 0.15:
        lines += ["##FASTA\n", ">s1 first\n", "ACGTacgt\n", "NNNN\n", ">s2\n", "TTTT\n"]
    return lines


def test_file_parsing_matches_the_record_by_record_loop():
    """The loop for usual GFF3 lines gives what ``from_line`` gives line by line."""
    rng = random.Random(31)
    parsed = failed = wired = with_fasta = 0
    # Strict GFF3 rejects more of the randomly spaced attribute lists.
    # Keep the same minimum coverage of valid, wired and embedded files.
    for _ in range(8000):
        lines = _random_file(rng)
        direct = _parsed(lines, GffParserSupport.gff())
        # A dialect object of another class reads every line with from_line.
        general = _parsed(lines, _OldGff())
        assert repr(direct) == repr(general), lines
        assert repr(_parsed([line.encode() for line in lines], GffParserSupport.gff())) == repr(direct)
        parsed += direct[0] == 'ok'
        failed += direct[0] == 'error'
        if direct[0] == 'ok':
            wired += any(tree[2] for tree in direct[1])
            with_fasta += bool(direct[2])
    assert parsed > 1000 and failed > 300 and wired > 800 and with_fasta > 100


def test_direct_loop_reads_the_fixture_like_the_general_loop():
    for name in ("synth1.gff3", "synth1.embedded.gff3", "synth1.genbank.gff3", "leading_stop.gff3"):
        lines = (DATA / name).read_text().splitlines(keepends=True)
        direct = _parsed(lines, GffParserSupport.gff())
        assert direct[0] == 'ok' and repr(direct) == repr(_parsed(lines, _OldGff()))


# ---- the layout against the tree --------------------------------------------

def _check_layout_against_tree(gff, layout):
    mrnas = gff.get_records_by_predicate(lambda r: r.type == Gff3Type.mRNA)
    assert [m.mrna for m in layout.models] == mrnas
    assert layout.track_mrnas() == _mrnas_for_tracks(gff)
    assert [g.gene for g in layout.genes] == gff.get_records_by_predicate(lambda r: r.type == Gff3Type.gene)
    assert [rec for rec, _item in layout.tops] == gff.records
    for gene in layout.genes:
        assert [m.mrna for m in gene.models] == gene.gene.get_all_by_type(Gff3Type.mRNA)
        assert gene.others == len([c for c in gene.gene.children if c.type != Gff3Type.mRNA])
    assert layout.gene_rnas() == [(g, g.get_all_by_type(Gff3Type.mRNA)) for g in
                                  gff.get_records_by_predicate(lambda r: r.type == Gff3Type.gene)
                                  if len(g.get_all_by_type(Gff3Type.mRNA)) > 1]
    for model in layout.models:
        assert model.cds == model.mrna.get_all_by_type(Gff3Type.CDS)
        assert model.segments == Feature.model_segments(model.mrna)
        assert layout.segment_cache[id(model.mrna)] is model.segments
        assert model.coding == Gff3Record.filter_for_aminoacids_coding_genes(model.mrna)
    return [m.coding for m in layout.models]


def test_layout_holds_what_the_tree_functions_return():
    gff = parse_gff3_file(str(DATA / "synth1.gff3"))
    layout = _read_layout(gff)
    assert layout is not None
    coding = _check_layout_against_tree(gff, layout)
    assert any(coding) and not all(coding)
    rng = random.Random(34)
    top_level_with_cds = nested_below_cds = 0
    for _ in range(60):
        gff = GFF3Data.parse(io.StringIO(_random_annotation(rng, False)[0]))
        layout = _read_layout(gff)
        assert layout is not None
        _check_layout_against_tree(gff, layout)
        top_level_with_cds += any(m.cds and m.mrna.parent is None for m in layout.models)
        nested_below_cds += any(c.children for m in layout.models for c in m.cds)
    assert top_level_with_cds > 15 and nested_below_cds > 10


def _scaffolds_of(fasta_text):
    return {block.split("\n", 1)[0]: block.split("\n", 1)[1].replace("\n", "")
            for block in fasta_text.split(">")[1:]}


def _gene_record_fields(build):
    try:
        records = build()
    except ValueError as error:
        return 'error', str(error)
    return 'ok', [(key, r.mrna.id, r.mrna.start, r.mrna_count, r.cds_start, r.cds_end, r.protein, r.domains,
                   repr(r.portion_cds_masked), r.detected_transposable_element) for key, r in records.items()]


def test_gene_records_of_the_layout_equal_the_walked_ones():
    """Both passes, field by field, also the fields that reach no output."""
    rng = random.Random(35)
    predicate = Gff3Record.filter_for_aminoacids_coding_genes
    spans_from_other_children = several_coding = te = second_pass_records = 0
    for case in range(60):
        gff_text, fasta_text, _domains = _random_annotation(rng, False)
        gff = GFF3Data.parse(io.StringIO(gff_text)).replace_scaffolds(_scaffolds_of(fasta_text))
        layout = _read_layout(gff)
        ids = [m.mrna.id for m in layout.models]
        domains = {i: rng.sample(["pf00078", "pf00023", "pf00069"], rng.choice((1, 2))) for i in ids
                   if rng.random() < 0.6}
        proteins = {i: scoring.ProteinRecord(i, None, "MAAA*") for i in ids if rng.random() < 0.8}
        settings = ("TO_LOWER_CASE" if case % 2 else "TO_N", proteins, domains, lambda mrna: mrna.id)
        cutoffs = ({"pf00078"}, {"pf00023"}, 0.2, 0.9)
        walked = _gene_record_fields(lambda: scoring._create_gene_records(gff, *settings, predicate, *cutoffs))
        from_layout = _gene_record_fields(
            lambda: scoring._gene_records_from_layout(layout, gff.scaffolds, *settings, *cutoffs))
        assert from_layout == walked, gff_text
        if walked[0] != 'ok':
            continue
        spans_from_other_children += any(g.other_start <= g.other_end for g in layout.genes)
        several_coding += any(row[3] > 1 for row in walked[1])
        te += any(row[-1] for row in walked[1])
        excluded = set(rng.sample(ids, len(ids) // 3))
        clone = gff.clone_with_record_predicate(_filter_by_mrna_ids_to_exclude(excluded))
        filtered, view = _filtered_layout(layout, gff, excluded)
        walked = _gene_record_fields(lambda: scoring._create_gene_records(clone, *settings, predicate, *cutoffs))
        from_layout = _gene_record_fields(
            lambda: scoring._gene_records_from_layout(filtered, view.scaffolds, *settings, *cutoffs))
        assert from_layout == walked, gff_text
        second_pass_records += len(walked[1]) if walked[0] == 'ok' else 0
    assert spans_from_other_children > 10 and several_coding > 30 and te > 30 and second_pass_records > 300


def _written(gff, support, **kwargs):
    out = io.StringIO()
    gff.write_all(out, parser_support=support, **kwargs)
    return out.getvalue()


def test_filtered_layout_stands_for_the_clone():
    gff = parse_gff3_file(str(DATA / "synth1.embedded.gff3"))
    layout = _read_layout(gff)
    ids = [m.mrna.id for m in layout.models]
    rng = random.Random(32)
    partial_genes = dropped_tops = 0
    for count in (0, 1, 7, 25, 60, len(ids)):
        excluded = set(rng.sample(ids, count))
        record_filter = _filter_by_mrna_ids_to_exclude(excluded)
        clone = gff.clone_with_record_predicate(record_filter)
        filtered, view = _filtered_layout(layout, gff, excluded)
        assert [_fields(r) for r in view.records] == [_fields(r) for r in clone.records]
        assert list(view.scaffolds.items()) == list(clone.scaffolds.items())
        assert [m.mrna.id for m in filtered.models] == [
            m.id for m in clone.get_records_by_predicate(lambda r: r.type == Gff3Type.mRNA)]
        assert [m.id for m in filtered.track_mrnas()] == [m.id for m in _mrnas_for_tracks(clone)]
        assert [(g.id, [m.id for m in ms]) for g, ms in filtered.gene_rnas()] == [
            (g.id, [m.id for m in g.get_all_by_type(Gff3Type.mRNA)])
            for g in clone.get_records_by_predicate(lambda r: r.type == Gff3Type.gene)
            if len(g.get_all_by_type(Gff3Type.mRNA)) > 1]
        partial_genes += len(filtered.partial)
        dropped_tops += len(gff.records) - len(view.records)
        lazy = _FilteredAnnotation(gff, record_filter, filtered, view)
        for support in (GffParserSupport.gff(), GffParserSupport.gtf(), _OldGff()):
            assert _written(lazy, support) == _written(clone, support)
            assert _written(lazy, support, fasta_width=11) == _written(clone, support, fasta_width=11)
        assert lazy._clone is not None      # the GTF dialect needed the copy
        fresh = _FilteredAnnotation(gff, record_filter, filtered, view)
        assert _written(fresh, GffParserSupport.gff()) == _written(clone, GffParserSupport.gff())
        assert fresh._clone is None         # the GFF3 dialect did not
        assert fresh.has_scaffolds() == clone.has_scaffolds()
        assert [_tree(r) for r in fresh.records] == [_tree(r) for r in clone.records]
        assert fresh._clone is not None
        assert _written(fresh, GffParserSupport.gff()) == _written(clone, GffParserSupport.gff())
        assert list(fresh.scaffolds.items()) == list(clone.scaffolds.items())
        fresh.scaffolds = {}
        clone.scaffolds = {}
        assert _written(fresh, GffParserSupport.gff()) == _written(clone, GffParserSupport.gff())
        fresh.records = fresh.records[:3]
        clone.records = clone.records[:3]
        assert _written(fresh, GffParserSupport.gff()) == _written(clone, GffParserSupport.gff())
    assert partial_genes > 5 and dropped_tops > 20


# ---- whole runs: the layout against the walk-and-copy code ------------------

class _Messages(logging.Handler):
    def __init__(self):
        super().__init__(logging.DEBUG)
        self.lines = []

    def emit(self, record):
        self.lines.append(f"{record.levelname}|{record.getMessage()}")


def _run(args, out: Path, ext: str):
    """Output files, log lines and error of one run; ``out`` is left out of the log."""
    out.mkdir()
    handler = _Messages()
    logger = logging.getLogger()
    level = logger.level
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    error = None
    try:
        main([*args, "-vo", str(out), "-og", str(out / f"filtered.{ext}"), "-o", str(out / "result.tsv")])
    except (ValueError, KeyError) as caught:
        error = f"{type(caught).__name__}: {caught}"
    finally:
        logger.removeHandler(handler)
        logger.setLevel(level)
    files = {f.name: f.read_bytes() for f in sorted(out.iterdir()) if f.name in (*OUTPUT_NAMES, f"filtered.{ext}")}
    lines = [re.sub(r"All done, time:PT\S+$", "All done, time:<time>", line.replace(str(out), "<out>"))
             for line in handler.lines]
    return files, lines, error


def _watch_layout(monkeypatch, use_layout: bool):
    """Count the layouts read; with ``use_layout`` false none is used."""
    seen = []
    original = _read_layout

    def reader(gff):
        layout = original(gff)
        seen.append(layout is not None)
        return layout if use_layout else None

    monkeypatch.setattr(scoring, "_read_layout", reader)
    return seen


@pytest.mark.parametrize("verbose", [False, True])
@pytest.mark.parametrize("name", sorted(CASES))
def test_layout_gives_the_same_files_and_log(name, verbose, tmp_path, monkeypatch):
    ext = OG_EXT.get(name) or ("gtf" if any(x.endswith(".gtf") for x in CASES[name]) else "gff3")
    extra = ["-v"] if verbose else []
    monkeypatch.chdir(DATA)

    def arguments(out):
        return [x.replace("{tools}", str(FIXTURES / "tools")).replace("{tmp}", str(out)) for x in CASES[name]] + extra

    seen = _watch_layout(monkeypatch, True)
    with_layout = _run(arguments(tmp_path / "layout"), tmp_path / "layout", ext)
    gtf_input = any(x.endswith(".gtf") for x in CASES[name][:2])
    assert seen == ([] if gtf_input else [True])
    _watch_layout(monkeypatch, False)
    without = _run(arguments(tmp_path / "copy"), tmp_path / "copy", ext)
    assert len(with_layout[0]) == 4 and with_layout[2] is None
    assert without == with_layout
    assert len(with_layout[1]) > 5


_SCAFFOLD_LENGTH = 2400
_SLOT = 330
_DOMAINS = ["PF00078", "PF00665", "PF00023", "PF00046", "PF00069", "PF00005"]   # TE, suspected, other


def _random_annotation(rng, unusual: bool):
    """A random annotation: GFF3 lines, FASTA text, domain lines.

    Genes with zero to three mRNAs, mRNAs with and without CDS, with CDS
    below their exons, exons and codon records, mRNAs and other records at the top level, records
    directly below a gene, ids that repeat. With ``unusual`` also genes and
    mRNAs below other records, which the layout does not take.

    Upstream stops when an mRNA that is not a coding gene record becomes an
    isoform candidate. Such mRNAs are therefore placed apart, on a scaffold
    of their own, except for a few that make the run stop.
    """
    lines = ["##gff-version 3"]
    domains = []
    counter = [0]
    slots = [0]

    def new_id(prefix):
        counter[0] += 1
        return f"{prefix}{counter[0]}"

    def slot():
        slots[0] += 1
        return "apart", 1 + _SLOT * slots[0]

    def rare():
        return rng.random() < 0.004

    def feature(type_, seqid, start, end, strand, id_, parent=None, phase="."):
        attributes = f"ID={id_}" + (f";Parent={parent}" if parent else "")
        lines.append(f"{seqid}\tsynthetic\t{type_}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attributes}")

    def model(seqid, start, strand, parent, shape="coding", mrna_id=None):
        mrna_id = mrna_id or new_id("m")
        length = rng.choice((90, 150, 300))
        feature("mRNA", seqid, start, start + length - 1, strand, mrna_id, parent)
        if shape == "empty":
            return mrna_id                                  # an mRNA without children
        pieces = rng.choice((1, 1, 2, 3))
        step = length // pieces
        shared_cds = new_id("cds")
        for piece in range(pieces):
            a = start + piece * step
            b = a + step - 1 - (rng.choice((0, 3, 6)) if pieces > 1 else 0)
            exon_id = new_id("e")
            feature("exon", seqid, a, b, strand, exon_id, mrna_id)
            if shape == "deep":                             # CDS below the exons: not a direct child
                feature("CDS", seqid, a, b, strand, new_id("cds"), exon_id, "0")
            if shape == "coding":
                cds_id = shared_cds if rng.random() < 0.7 else new_id("cds")
                feature("CDS", seqid, a, b, strand, cds_id, mrna_id, "." if rare() else rng.choice("012"))
                if rng.random() < 0.03:                     # a record below a CDS
                    feature(rng.choice(("exon", "CDS")), seqid, a, b, strand, new_id("x"), cds_id, "0")
        if rng.random() < 0.5:
            feature("start_codon", seqid, start, start + 2, strand, new_id("sc"), mrna_id)
        if rng.random() < 0.5:
            feature("stop_codon", seqid, start + length - 3, start + length - 1, strand, new_id("st"), mrna_id)
        if rng.random() < 0.6:
            for domain in rng.sample(_DOMAINS, rng.choice((1, 1, 2))):
                domains.append(f"{mrna_id}\t0123456789abcdef0123456789abcdef\t100\tPfam\t{domain}\tsynthetic\t"
                               f"5\t60\t1.2E-20\tT\t05-12-2026\tIPR000001\tsynthetic entry")
        return mrna_id

    last_mrna = None
    for _ in range(rng.randint(8, 30)):
        seqid = rng.choice(("s1", "s1", "s2", "s3"))
        start = rng.randrange(1, _SCAFFOLD_LENGTH - 400, 3)
        strand = rng.choice("+-")
        kind = rng.random()
        if kind < 0.60:                                     # a gene with coding mRNAs
            gene = new_id("g")
            feature("gene", seqid, start, start + 300, strand, gene)
            for number in range(rng.choice((0, 1, 1, 1, 1, 2, 2, 3))):
                shape = rng.choice(("empty", "exons")) if rare() else "coding"
                last_mrna = model(seqid, start + rng.choice((0, 0, 30, 60)), strand, gene, shape,
                                  last_mrna if last_mrna and rare() else None)
            if rng.random() < 0.1:                          # a record directly below the gene
                feature(rng.choice(("CDS", "exon", "tRNA")), seqid, start, start + 59, strand, new_id("o"), gene, "0")
            if unusual and rng.random() < 0.15:
                nested = rng.random()
                if nested < 0.45:                           # a gene below a gene
                    inner = new_id("g")
                    feature("gene", seqid, start, start + 300, strand, inner, gene)
                    model(seqid, start, strand, inner)
                elif nested < 0.55 and last_mrna:           # an mRNA below an mRNA
                    model(*slot(), strand, last_mrna)
                else:                                       # an mRNA below a record below the gene
                    holder = new_id("h")
                    feature("exon", seqid, start, start + 59, strand, holder, gene)
                    model(*slot(), strand, holder)
        elif kind < 0.72:                                   # a gene whose only mRNA is not coding
            gene = new_id("g")
            seqid, start = slot()
            feature("gene", seqid, start, start + 300, strand, gene)
            model(seqid, start, strand, gene, rng.choice(("empty", "exons", "deep")))
            if rng.random() < 0.3:
                feature("exon", seqid, start, start + 59, strand, new_id("o"), gene)
        elif kind < 0.80:                                   # an mRNA at the top level
            last_mrna = model(*slot(), strand, None, rng.choice(("coding", "coding", "exons", "empty", "deep")))
        elif kind < 0.92:
            other = new_id("t")
            feature(rng.choice(("tRNA", "repeat_region", "exon", "CDS")), seqid, start, start + 80, strand, other,
                    None, "0")
            if rng.random() < 0.5:
                feature("exon", seqid, start, start + 80, strand, new_id("e"), other)
            if unusual and rng.random() < 0.3:
                model(*slot(), strand, other)               # an mRNA below another record
        else:
            lines.append(rng.choice(("##sequence-region s1 1 2400", "#!processor x", "###")))
    fasta = []
    for name in ("s1", "s2", "s3", "apart", "unused"):
        length = _SLOT * (slots[0] + 2) if name == "apart" else _SCAFFOLD_LENGTH
        sequence = ''.join(rng.choice("ACGT") for _ in range(length))
        for _ in range(rng.randint(0, 6)):                  # soft-masked stretches
            a = rng.randrange(length)
            b = min(length, a + rng.choice((60, 200, 500)))
            sequence = sequence[:a] + sequence[a:b].lower() + sequence[b:]
        fasta.append(f">{name}\n{sequence}\n")
    if rng.random() < 0.03:
        fasta = fasta[1:]                                   # a scaffold without sequence: the run stops
    return '\n'.join(lines) + '\n', ''.join(fasta), '\n'.join(domains) + '\n'


def test_random_annotations_give_the_same_runs(tmp_path, monkeypatch):
    """Usual shapes take the layout, unusual ones do not, and every run
    gives the files, log lines and errors of the walk-and-copy code."""
    rng = random.Random(33)
    taken = refused = refused_and_done = stopped = filtered_differs = 0
    for case in range(90):
        unusual = case % 3 == 2
        gff_text, fasta_text, domains_text = _random_annotation(rng, unusual)
        folder = tmp_path / f"case{case}"
        folder.mkdir()
        (folder / "a.gff3").write_text(gff_text)
        (folder / "a.fasta").write_text(fasta_text)
        (folder / "a.tsv").write_text(domains_text)
        args = ["-ig", str(folder / "a.gff3"), "-is", str(folder / "a.fasta"), "-id", str(folder / "a.tsv"),
                "-ib", BUSCO] + (["-v"] if case % 2 else []) + (["--fix-zero-cds"] if case % 5 == 0 else [])
        ext = "gtf" if case % 4 == 3 else "gff3"
        seen = _watch_layout(monkeypatch, True)
        with_layout = _run(args, folder / "layout", ext)
        _watch_layout(monkeypatch, False)
        without = _run(args, folder / "copy", ext)
        assert without == with_layout, gff_text
        assert len(seen) <= 1               # none when the run stops before the layout is read
        if not unusual and with_layout[2] is None:
            assert seen == [True], gff_text
        taken += seen == [True]
        refused += seen == [False]
        stopped += with_layout[2] is not None
        if with_layout[2] is None:
            assert len(with_layout[0]) == 4
            refused_and_done += seen == [False]
            kept = with_layout[0][f"filtered.{ext}"].count(b"\tmRNA\t" if ext == "gff3" else b"\ttranscript\t")
            filtered_differs += kept < gff_text.count("\tmRNA\t")
    assert taken > 50 and refused > 15 and refused_and_done > 5 and stopped > 5 and filtered_differs > 50


@pytest.mark.parametrize("text", [
    "s1\tt\tgene\t1\t90\t.\t+\t.\tID=g1\ns1\tt\tgene\t1\t90\t.\t+\t.\tID=g2;Parent=g1\n",
    "s1\tt\tgene\t1\t90\t.\t+\t.\tID=g1\ns1\tt\tmRNA\t1\t90\t.\t+\t.\tID=m1;Parent=g1\n"
    "s1\tt\tmRNA\t1\t60\t.\t+\t.\tID=m2;Parent=m1\n",
    "s1\tt\tgene\t1\t90\t.\t+\t.\tID=g1\ns1\tt\texon\t1\t90\t.\t+\t.\tID=e1;Parent=g1\n"
    "s1\tt\tmRNA\t1\t60\t.\t+\t.\tID=m2;Parent=e1\n",
    "s1\tt\ttRNA\t1\t90\t.\t+\t.\tID=t1\ns1\tt\tgene\t1\t90\t.\t+\t.\tID=g2;Parent=t1\n",
    "s1\tt\tmRNA\t1\t90\t.\t+\t.\tID=m1\ns1\tt\tCDS\t1\t90\t.\t+\t0\tID=c1;Parent=m1\n"
    "s1\tt\tgene\t1\t60\t.\t+\t.\tID=g2;Parent=c1\n",
])
def test_unusual_shapes_have_no_layout(text):
    gff = GFF3Data.parse(io.StringIO("##gff-version 3\n" + text))
    assert _read_layout(gff) is None


def test_records_that_are_not_regular_below_a_record_have_no_layout():
    gff = GFF3Data.parse(io.StringIO(
        "##gff-version 3\ns1\tt\tgene\t1\t90\t.\t+\t.\tID=g1\ns1\tt\tmRNA\t1\t90\t.\t+\t.\tID=m1;Parent=g1\n"
        "s1\tt\tCDS\t1\t90\t.\t+\t0\tID=c1;Parent=m1\n"))
    assert _read_layout(gff) is not None
    mrna = gff.records[1].children[0]
    Gff3Record._meta("note", "x")._set_parent(mrna)
    assert _read_layout(gff) is None
    mrna.children.pop()
    assert _read_layout(gff) is not None
    stray = Gff3Record(Gff3RecordCategory.regular, "m9", "s1", "t", Gff3Type.mRNA, 1, 9, float('nan'), None, -1)
    gff.records[1].children.append(stray)     # a child that does not point back at the gene
    assert _read_layout(gff) is None
    gff.records[1].children.pop()
    assert _read_layout(gff) is not None
    assert _read_layout(GFF3Data([*gff.records, mrna], None)) is None     # a record with a parent at the top level
    # a record that is not a regular one below another child of a gene, and at the top level with a child
    other = Gff3Record(Gff3RecordCategory.regular, "e9", "s1", "t", Gff3Type.exon, 1, 9, float('nan'), None, -1)
    other._set_parent(gff.records[1])
    assert _read_layout(gff) is not None
    Gff3Record._meta("note", "x")._set_parent(other)
    assert _read_layout(gff) is None
    other.children.pop()
    Gff3Record._meta("note", "x")._set_parent(gff.records[0])
    assert _read_layout(gff) is None


def test_second_pass_stops_like_the_walked_code_when_a_scaffold_is_gone():
    """An mRNA on another scaffold than its gene: filtering can drop that scaffold."""
    gff = GFF3Data.parse(io.StringIO(
        "##gff-version 3\n"
        "s1\tt\tgene\t1\t90\t.\t+\t.\tID=g1\ns2\tt\tmRNA\t1\t90\t.\t+\t.\tID=m1;Parent=g1\n"
        "s2\tt\tCDS\t1\t90\t.\t+\t0\tID=c1;Parent=m1\n"
        "s2\tt\tgene\t1\t90\t.\t+\t.\tID=g2\ns2\tt\tmRNA\t1\t90\t.\t+\t.\tID=m2;Parent=g2\n"
        "s2\tt\tCDS\t1\t90\t.\t+\t0\tID=c2;Parent=m2\n")).replace_scaffolds({"s1": "A" * 90, "s2": "c" * 90})
    layout = _read_layout(gff)
    settings = ("TO_LOWER_CASE", {}, {}, lambda mrna: mrna.id)
    cutoffs = (set(), set(), 0.2, 0.9)
    predicate = Gff3Record.filter_for_aminoacids_coding_genes
    first = _gene_record_fields(lambda: scoring._gene_records_from_layout(layout, gff.scaffolds, *settings, *cutoffs))
    assert first == _gene_record_fields(lambda: scoring._create_gene_records(gff, *settings, predicate, *cutoffs))
    assert first[0] == 'ok' and len(first[1]) == 2
    clone = gff.clone_with_record_predicate(_filter_by_mrna_ids_to_exclude({"m2"}))
    filtered, view = _filtered_layout(layout, gff, {"m2"})
    assert list(view.scaffolds) == list(clone.scaffolds) == ["s1"]
    second = _gene_record_fields(
        lambda: scoring._gene_records_from_layout(filtered, view.scaffolds, *settings, *cutoffs))
    assert second == _gene_record_fields(lambda: scoring._create_gene_records(clone, *settings, predicate, *cutoffs))
    assert second[0] == 'error' and "has no sequence" in second[1]
