#!/usr/bin/env python3
"""Deterministic synthetic inputs for Java vs Python differential tests.

Writes a small soft-masked genome and matching annotation files into
``tests/fixtures/data``. The gene models are designed so that each scoring
path of upstream ABAQS v1.1.0 (commit d10ff7d) is exercised at least once. The
intent of every model is recorded in the ``note`` attribute of its gene line
and in ``data/MODELS.tsv``.

The script uses only the standard library and a fixed seed, so repeated runs
produce byte-identical files. Golden Java outputs for these inputs are
created by ``tests/parity/make_java_goldens.py``.

Usage:
    python3 tests/fixtures/generate_fixtures.py
"""

from __future__ import annotations

import random
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

SEED = 20261205
HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

SENSE_CODONS = [
    a + b + c
    for a in "ACGT" for b in "ACGT" for c in "ACGT"
    if a + b + c not in ("TAA", "TAG", "TGA", "ATG")
]
COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")

# Pfam accessions. Membership was checked against the upstream lists.
PF_TE = "PF00078"          # in transposable-elements-pfams.txt
PF_TE2 = "PF00665"         # in transposable-elements-pfams.txt
PF_SUSPECTED = "PF00023"   # in suspected-transposable-elements-pfams.txt
PF_SUSPECTED2 = "PF00046"  # in suspected-transposable-elements-pfams.txt
PF_OTHER = "PF00069"       # in neither list
PF_OTHER2 = "PF00005"      # in neither list


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


@dataclass
class Model:
    """One mRNA (or other transcript) with genomic coordinates, 1-based inclusive."""
    gene: str
    mrna: str
    scaffold: str
    strand: str
    cds: List[Tuple[int, int, int]]          # (start, end, phase) in transcript order
    exons: List[Tuple[int, int]]             # transcript order
    note: str
    domains: List[str] = field(default_factory=list)
    mask: float = 0.0                        # fraction of CDS bases to lowercase
    start_codon: bool = False                # emit a start_codon feature
    stop_codon: bool = False                 # emit a stop_codon feature
    gtf_split_stop: bool = True              # GTF: move a trailing stop out of the CDS
    has_stop: bool = False                   # CDS ends with a stop codon (designed models)
    pseudo: bool = False
    protein_id: int = 0
    transcript_type: str = "mRNA"

    @property
    def span(self) -> Tuple[int, int]:
        xs = [e[0] for e in self.exons] + [e[1] for e in self.exons]
        return min(xs), max(xs)

    @property
    def cds_len(self) -> int:
        return sum(e - s + 1 for s, e, _ in self.cds)


class Genome:
    def __init__(self, rng: random.Random):
        self.rng = rng
        self.seq: Dict[str, List[str]] = {}
        self.cursor: Dict[str, int] = {}
        self.models: List[Model] = []
        self.extra_lines: Dict[str, List[str]] = {}   # raw GFF3 lines by scaffold
        self._pid = 100

    # ---- scaffolds --------------------------------------------------------
    def add_scaffold(self, name: str, length: int) -> None:
        self.seq[name] = [self.rng.choice("ACGT") for _ in range(length)]
        self.cursor[name] = 201
        self.extra_lines[name] = []

    def _write(self, scaffold: str, start: int, bases: str) -> None:
        arr = self.seq[scaffold]
        assert start >= 1 and start - 1 + len(bases) <= len(arr), (scaffold, start, len(bases))
        arr[start - 1:start - 1 + len(bases)] = list(bases)

    def next_pid(self) -> int:
        self._pid += 1
        return self._pid

    # ---- designed models --------------------------------------------------
    def coding_sequence(self, n_codons: int, start: bool, stop: bool,
                        internal_stop: bool = False, lead: int = 0,
                        n_block: bool = False) -> str:
        """Return ``lead`` junk bases followed by ``n_codons`` codons.

        The last codon is a stop codon when ``stop`` is set. The first codon
        is ATG when ``start`` is set.
        """
        rng = self.rng
        codons = [rng.choice(SENSE_CODONS) for _ in range(n_codons)]
        if start:
            codons[0] = "ATG"
        if stop:
            codons[-1] = rng.choice(["TAA", "TAG", "TGA"])
        if internal_stop:
            codons[n_codons // 2] = "TAA"
        if n_block:
            codons[n_codons // 3] = "NNN"
            codons[n_codons // 3 + 1] = "ANT"
        return "".join(rng.choice("ACGT") for _ in range(lead)) + "".join(codons)

    def place(self, gene: str, scaffold: str, strand: str, n_codons: int,
              note: str, *, pieces: int = 1, intron: int = 60,
              utr5: int = 0, utr3: int = 0, start: bool = True,
              stop: bool = True, internal_stop: bool = False, lead: int = 0,
              n_block: bool = False, mrna: Optional[str] = None,
              at: Optional[int] = None, **kw) -> Model:
        """Write a designed transcript into the scaffold and return its model."""
        rng = self.rng
        cds_seq = self.coding_sequence(n_codons, start, stop, internal_stop, lead, n_block)
        total = len(cds_seq)
        # Split the CDS into pieces at positions that are not multiples of 3
        # where possible, so later segments get non-zero phases.
        cuts = sorted(rng.sample(range(10, total - 10), pieces - 1)) if pieces > 1 else []
        bounds = [0] + cuts + [total]
        segs = [cds_seq[bounds[i]:bounds[i + 1]] for i in range(pieces)]

        # Pre-mRNA in transcript orientation with offsets for exons and CDS.
        pre = []
        offset = 0
        exon_off: List[Tuple[int, int]] = []
        cds_off: List[Tuple[int, int]] = []
        utr5_seq = "".join(rng.choice("ACGT") for _ in range(utr5))
        utr3_seq = "".join(rng.choice("ACGT") for _ in range(utr3))
        for i, seg in enumerate(segs):
            ex_start = offset
            if i == 0 and utr5:
                pre.append(utr5_seq)
                offset += utr5
            cds_off.append((offset, offset + len(seg)))
            pre.append(seg)
            offset += len(seg)
            if i == pieces - 1 and utr3:
                pre.append(utr3_seq)
                offset += utr3
            exon_off.append((ex_start, offset))
            if i < pieces - 1:
                pre.append("".join(rng.choice("ACGT") for _ in range(intron)))
                offset += intron
        pre_seq = "".join(pre)
        length = len(pre_seq)

        pos = at if at is not None else self.cursor[scaffold]
        if strand == "+":
            self._write(scaffold, pos, pre_seq)
            to_genome = lambda a, b: (pos + a, pos + b - 1)
        else:
            self._write(scaffold, pos, revcomp(pre_seq))
            to_genome = lambda a, b: (pos + length - b, pos + length - a - 1)
        if at is None:
            self.cursor[scaffold] = pos + length + 150

        # GFF3 phase: bases to skip to reach the next codon boundary.
        cds: List[Tuple[int, int, int]] = []
        consumed = 0
        for a, b in cds_off:
            phase = lead if consumed == 0 else (3 - (consumed - lead) % 3) % 3
            s, e = to_genome(a, b)
            cds.append((s, e, phase))
            consumed += b - a
        exons = [to_genome(a, b) for a, b in exon_off]
        model = Model(gene=gene, mrna=mrna or gene.replace("gene", "mRNA"),
                      scaffold=scaffold, strand=strand, cds=cds, exons=exons,
                      note=note, has_stop=stop, protein_id=self.next_pid(), **kw)
        self.models.append(model)
        return model

    def by_coords(self, gene: str, mrna: str, scaffold: str, strand: str,
                  cds_segments: List[Tuple[int, int]], note: str, **kw) -> Model:
        """Model defined only by coordinates over existing sequence.

        ``cds_segments`` are given in ascending genomic order. Phases are
        computed for a CDS that starts in frame.
        """
        segs = cds_segments if strand == "+" else list(reversed(cds_segments))
        cds = []
        consumed = 0
        for s, e in segs:
            cds.append((s, e, (3 - consumed % 3) % 3))
            consumed += e - s + 1
        model = Model(gene=gene, mrna=mrna, scaffold=scaffold, strand=strand,
                      cds=cds, exons=[(s, e) for s, e, _ in cds], note=note,
                      protein_id=self.next_pid(), **kw)
        self.models.append(model)
        return model

    def skip(self, scaffold: str, n: int) -> None:
        self.cursor[scaffold] += n

    # ---- masking ----------------------------------------------------------
    def apply_masks(self) -> None:
        for m in self.models:
            if m.mask <= 0.0:
                continue
            positions = [p for s, e, _ in sorted(m.cds) for p in range(s, e + 1)]
            n_mask = round(m.mask * len(positions))
            arr = self.seq[m.scaffold]
            for p in positions[:n_mask]:
                arr[p - 1] = arr[p - 1].lower()

    def sequence(self, scaffold: str) -> str:
        return "".join(self.seq[scaffold])


def build() -> Genome:
    rng = random.Random(SEED)
    g = Genome(rng)
    g.add_scaffold("scaffold_1", 36000)
    g.add_scaffold("scaffold_2", 24000)
    g.add_scaffold("scaffold_3", 2500)
    g.add_scaffold("scaffold_4", 1200)   # no features at all

    s1, s2, s3 = "scaffold_1", "scaffold_2", "scaffold_3"

    # ---- plain complete models -------------------------------------------
    g.place("gene_1", s1, "+", 121, "complete, single exon, regular domain", domains=[PF_OTHER])
    g.place("gene_2", s1, "-", 201, "complete, 3 exons, UTRs, minus strand",
            pieces=3, utr5=40, utr3=55, domains=[PF_OTHER2, PF_OTHER])
    g.place("gene_3", s1, "+", 91, "complete, 2 exons, no domains, unmasked", pieces=2)

    # ---- TE classification -----------------------------------------------
    g.place("gene_4", s1, "-", 150, "no domains, CDS 50% masked: TE by no-domain rule", mask=0.5)
    g.place("gene_5", s1, "+", 100, "no domains, CDS exactly 20% masked: not TE (strict >)", mask=0.2)
    g.place("gene_6", s1, "+", 140, "TE domain plus regular domain, unmasked: TE",
            pieces=2, domains=[PF_TE, PF_OTHER])
    g.place("gene_7", s1, "-", 120, "suspected domain only, 95% masked: TE",
            domains=[PF_SUSPECTED], mask=0.95)
    g.place("gene_8", s1, "+", 110, "suspected domain only, 50% masked: not TE",
            domains=[PF_SUSPECTED], mask=0.5)
    g.place("gene_9", s1, "+", 130, "suspected plus regular domain, fully masked: not TE",
            domains=[PF_SUSPECTED, PF_OTHER], mask=1.0)
    g.place("gene_10", s1, "-", 90, "regular domain only, fully masked: not TE",
            domains=[PF_OTHER2], mask=1.0)
    g.place("gene_11", s1, "+", 100, "suspected only, exactly 90% masked: not TE (strict >)",
            domains=[PF_SUSPECTED2], mask=0.9)
    g.place("gene_12", s1, "+", 80, "two suspected domains, fully masked: TE",
            domains=[PF_SUSPECTED, PF_SUSPECTED2], mask=1.0)
    g.place("gene_13", s1, "-", 85, "TE domain plus suspected domain, unmasked: TE",
            domains=[PF_TE2, PF_SUSPECTED])

    # ---- completeness -----------------------------------------------------
    g.place("gene_14", s1, "+", 95, "no start codon: incomplete", start=False)
    g.place("gene_15", s1, "-", 105, "no stop codon: incomplete", stop=False, pieces=2)
    g.place("gene_16", s1, "+", 115, "internal stop codon: complete in Java (loop never fires)",
            internal_stop=True)
    g.place("gene_17", s1, "+", 75, "no ATG but start_codon feature: complete",
            start=False, start_codon=True)
    g.place("gene_18", s1, "-", 88, "no stop in CDS but stop_codon feature: complete",
            stop=False, stop_codon=True)
    g.place("gene_19", s1, "+", 70, "phase 2 on first CDS then ATG: complete only with phase handling",
            lead=2, pieces=2)
    g.place("gene_20", s1, "-", 99, "phase 1 on first CDS, minus strand, 3 exons, no ATG: incomplete",
            lead=1, pieces=3, start=False)
    g.place("gene_21", s1, "+", 60, "no start and no stop: incomplete", start=False, stop=False)
    g.place("gene_22", s1, "+", 66, "N bases inside CDS: x residues", n_block=True)

    # ---- isoforms declared in the GFF --------------------------------------
    a = g.place("gene_23", s1, "+", 240, "multi-mRNA gene, isoform a (longest), 3 exons",
                pieces=3, mrna="mRNA_23a", domains=[PF_OTHER])
    asc = sorted((s, e) for s, e, _ in a.cds)
    g.by_coords("gene_23", "mRNA_23b", s1, "+", [asc[0], asc[2]],
                "multi-mRNA gene, isoform b skips exon 2 (shorter)")
    a = g.place("gene_24", s1, "-", 150, "multi-mRNA gene, tie: isoform a", pieces=2,
                mrna="mRNA_24a")
    asc = sorted((s, e) for s, e, _ in a.cds)
    g.by_coords("gene_24", "mRNA_24b", s1, "-",
                [(asc[0][0], asc[0][1] - 6), (asc[1][0] - 6, asc[1][1])],
                "multi-mRNA gene, tie: isoform b, same CDS length, shifted intron")
    # Two mRNAs in one gene whose CDS spans do not overlap.
    a = g.place("gene_25", s1, "+", 70, "multi-mRNA gene, mRNAs do not overlap: a", mrna="mRNA_25a")
    g.place("gene_25", s1, "+", 64, "multi-mRNA gene, mRNAs do not overlap: b", mrna="mRNA_25b")
    # Three mRNAs, all overlapping.
    a = g.place("gene_26", s1, "+", 180, "three isoforms: a (longest)", pieces=2, mrna="mRNA_26a")
    lo, hi = min(s for s, _, _ in a.cds), max(e for _, e, _ in a.cds)
    g.by_coords("gene_26", "mRNA_26b", s1, "+", [(lo, lo + 299)], "three isoforms: b, 100 aa")
    g.by_coords("gene_26", "mRNA_26c", s1, "+", [(lo + 30, lo + 449)], "three isoforms: c, 140 aa")

    # ---- overlapping single-mRNA genes --------------------------------------
    a = g.place("gene_27", s1, "+", 200, "overlap pair, longer member")
    lo = a.cds[0][0]
    g.by_coords("gene_28", "mRNA_28", s1, "+", [(lo + 60, lo + 60 + 449)],
                "overlap pair, shorter member (150 aa), overlap > 0.25")
    a = g.place("gene_29", s1, "-", 160, "overlap tie pair, member 1")
    lo, hi = a.cds[0][0], a.cds[0][1]
    g.by_coords("gene_30", "mRNA_30", s1, "-", [(lo + 30, hi + 30)],
                "overlap tie pair, member 2, same protein length")
    a = g.place("gene_31", s1, "+", 150, "small overlap pair, member 1")
    hi = a.cds[0][1]
    g.by_coords("gene_32", "mRNA_32", s1, "+", [(hi - 59, hi - 59 + 449)],
                "small overlap pair, member 2, overlap < 0.25: not isoforms")
    g.skip(s1, 500)
    a = g.place("gene_33", s1, "+", 140, "opposite strand overlap, plus member")
    lo, hi = a.cds[0][0], a.cds[0][1]
    g.by_coords("gene_34", "mRNA_34", s1, "-", [(lo + 3, hi - 3)],
                "opposite strand overlap, minus member: not isoforms")
    # Chain: 35 overlaps 36, 36 overlaps 37, 35 and 37 do not overlap.
    a = g.place("gene_35", s1, "-", 334, "chain, member 1 (1002 nt)", stop=False)
    lo = a.cds[0][0]
    g.by_coords("gene_36", "mRNA_36", s1, "-", [(lo + 600, lo + 600 + 800)], "chain, member 2 (801 nt)")
    g.by_coords("gene_37", "mRNA_37", s1, "-", [(lo + 1001, lo + 1001 + 698)], "chain, member 3 (699 nt)")
    g.skip(s1, 900)
    # Third party with a small overlap: A-B overlap is high, A-C overlap is low.
    a = g.place("gene_38", s1, "+", 300, "low-overlap third party cluster: A (900 nt)")
    lo, hi = a.cds[0][0], a.cds[0][1]
    g.by_coords("gene_39", "mRNA_39", s1, "+", [(lo + 30, hi - 30)], "third party cluster: B, inside A")
    g.by_coords("gene_40", "mRNA_40", s1, "+", [(hi - 89, hi - 89 + 899)],
                "third party cluster: C, overlaps A by 90 nt")
    g.skip(s1, 1000)
    # TE model that is also the longest member of an overlap group.
    a = g.place("gene_41", s1, "+", 220, "TE and longest of an overlap group", domains=[PF_TE])
    lo = a.cds[0][0]
    g.by_coords("gene_42", "mRNA_42", s1, "+", [(lo + 90, lo + 90 + 389)],
                "non-TE, shorter member of a group whose longest is a TE")
    # Non-TE longest with a TE shorter member.
    a = g.place("gene_43", s1, "-", 210, "non-TE longest of an overlap group")
    lo = a.cds[0][0]
    g.by_coords("gene_44", "mRNA_44", s1, "-", [(lo + 60, lo + 60 + 359)],
                "TE, shorter member of an overlap group", domains=[PF_TE2])

    # ---- scaffold_2 ----------------------------------------------------------
    g.place("gene_45", s2, "+", 110, "plain model on scaffold_2 plus strand", domains=[PF_OTHER])
    g.place("gene_48", s2, "-", 125, "plain model on scaffold_2 minus strand", pieces=2)
    g.place("gene_51", s2, "+", 400, "long protein, 4 exons", pieces=4, domains=[PF_OTHER, PF_OTHER2])
    g.place("gene_52", s2, "-", 33, "short protein")
    g.place("gene_53", s2, "+", 250, "complete, lower-case domain id in table", domains=[PF_OTHER.lower()])
    # Equal-length overlap pairs. Which member upstream keeps depends on the
    # iteration order of a Java HashSet, so several ids are needed to pin it.
    for n in range(60, 76, 2):
        strand = "+" if n % 4 == 0 else "-"
        a = g.place(f"gene_{n}", s2, strand, 60 + n, f"tie pair {n}/{n + 1}, member 1")
        lo, hi = a.cds[0][0], a.cds[0][1]
        g.by_coords(f"gene_{n + 1}", f"mRNA_{n + 1}", s2, strand, [(lo + 15, hi + 15)],
                    f"tie pair {n}/{n + 1}, member 2, same protein length")
        g.skip(s2, 200)
    # Three-way tie in one multi-mRNA gene.
    a = g.place("gene_76", s2, "+", 120, "three-way tie: a", mrna="mRNA_76a")
    lo, hi = a.cds[0][0], a.cds[0][1]
    g.by_coords("gene_76", "mRNA_76b", s2, "+", [(lo + 9, hi + 9)], "three-way tie: b")
    g.by_coords("gene_76", "mRNA_76c", s2, "+", [(lo + 18, hi + 18)], "three-way tie: c")
    g.skip(s2, 300)
    # Overlap pairs that are the last models on their strand. The plus strand
    # also carries an mRNA without CDS (gene_54 below), whose CDS span upstream
    # stores as Integer.MAX_VALUE..Integer.MIN_VALUE.
    a = g.place("gene_49", s2, "-", 170, "end-of-strand overlap pair, no CDS-less mRNA on this strand: 1")
    lo = a.cds[0][0]
    g.by_coords("gene_50", "mRNA_50", s2, "-", [(lo + 45, lo + 45 + 419)],
                "end-of-strand overlap pair, no CDS-less mRNA on this strand: 2")
    g.skip(s2, 600)
    a = g.place("gene_46", s2, "+", 170, "end-of-strand overlap pair on a strand with a CDS-less mRNA: 1")
    lo = a.cds[0][0]
    g.by_coords("gene_47", "mRNA_47", s2, "+", [(lo + 45, lo + 45 + 419)],
                "end-of-strand overlap pair on a strand with a CDS-less mRNA: 2")
    g.skip(s2, 600)

    # Raw records on scaffold_2 that are not coding models.
    def raw(scaffold, line):
        g.extra_lines[scaffold].append(line)

    c = g.cursor[s2]
    raw(s2, f"{s2}\tsynthetic\tgene\t{c}\t{c + 399}\t.\t+\t.\tID=gene_54;note=mRNA without CDS on the plus strand")
    raw(s2, f"{s2}\tsynthetic\tmRNA\t{c}\t{c + 399}\t.\t+\t.\tID=mRNA_54;Parent=gene_54")
    raw(s2, f"{s2}\tsynthetic\texon\t{c}\t{c + 399}\t.\t+\t.\tID=exon_54_1;Parent=mRNA_54")
    c += 600
    raw(s2, f"{s2}\tsynthetic\tgene\t{c}\t{c + 72}\t.\t-\t.\tID=gene_55;note=tRNA gene")
    raw(s2, f"{s2}\tsynthetic\ttRNA\t{c}\t{c + 72}\t.\t-\t.\tID=tRNA_55;Parent=gene_55")
    raw(s2, f"{s2}\tsynthetic\texon\t{c}\t{c + 72}\t.\t-\t.\tID=exon_55_1;Parent=tRNA_55")
    c += 300
    raw(s2, f"{s2}\tsynthetic\tgene\t{c}\t{c + 199}\t.\t+\t.\tID=gene_56;note=bare gene record without children")
    c += 400
    raw(s2, f"{s2}\tsynthetic\tgene\t{c}\t{c + 199}\t.\t-\t.\tID=gene_57;note=gene whose mRNA has no children")
    raw(s2, f"{s2}\tsynthetic\tmRNA\t{c}\t{c + 199}\t.\t-\t.\tID=mRNA_57;Parent=gene_57")
    c += 400
    raw(s2, f"{s2}\tsynthetic\trepeat_region\t{c}\t{c + 299}\t.\t+\t.\tID=repeat_1;note=top-level record that is not a gene")
    c += 500
    raw(s2, f"{s2}\tsynthetic\texon\t{c}\t{c + 99}\t.\t+\t.\tID=orphan_exon_1;Parent=missing_parent;note=parent id not present")
    g.cursor[s2] = c + 300

    # ---- scaffold_3: only a TE model ----------------------------------------
    g.place("gene_58", s3, "+", 160, "only model on scaffold_3, TE: scaffold drops after filtering",
            domains=[PF_TE])

    g.apply_masks()
    return g


# =============================================================================
# Writers
# =============================================================================

def fasta_lines(name: str, seq: str, width: int = 70) -> List[str]:
    return [f">{name}"] + [seq[i:i + width] for i in range(0, len(seq), width)]


def genes_in_order(g: Genome) -> List[Tuple[str, List[Model]]]:
    order: List[str] = []
    by_gene: Dict[str, List[Model]] = {}
    for m in g.models:
        if m.gene not in by_gene:
            by_gene[m.gene] = []
            order.append(m.gene)
        by_gene[m.gene].append(m)
    return [(name, by_gene[name]) for name in order]


def codon_feature(m: Model, which: str) -> Tuple[int, int]:
    """Genomic coordinates of the first or last 3 CDS bases in transcript order."""
    s, e, _ = m.cds[0] if which == "start" else m.cds[-1]
    if (which == "start") == (m.strand == "+"):
        return s, s + 2
    return e - 2, e


def write_gff3(g: Genome, path: Path, embed_fasta: bool = False) -> None:
    out = ["##gff-version 3", "# synthetic fixture for abaqs-py parity tests", "#"]
    for name in g.seq:
        out.append(f"##sequence-region {name} 1 {len(g.seq[name])}")
    for scaffold in g.seq:
        for gene, models in genes_in_order(g):
            if models[0].scaffold != scaffold:
                continue
            lo = min(m.span[0] for m in models)
            hi = max(m.span[1] for m in models)
            first = models[0]
            out.append(
                f"{scaffold}\tsynthetic\tgene\t{lo}\t{hi}\t0\t{first.strand}\t.\t"
                f"ID={gene};Name=jgi.p|Synth1|{first.protein_id};portal_id=Synth1;"
                f"proteinId={first.protein_id};transcriptId={first.protein_id + 1000};"
                f"note={first.note.replace(',', '%2C').replace(';', '%3B')}"
            )
            for m in models:
                s, e = m.span
                out.append(
                    f"{scaffold}\tsynthetic\tmRNA\t{s}\t{e}\t.\t{m.strand}\t.\t"
                    f"ID={m.mrna};Name=jgi.p|Synth1|{m.protein_id};Parent={gene};"
                    f"proteinId={m.protein_id};track=FilteredModels1;"
                    f"transcriptId={m.protein_id + 1000}"
                )
                tag = m.mrna.split("_", 1)[1]
                cds_by_exon = {i: c for i, c in enumerate(m.cds)}
                for i, (xs, xe) in enumerate(m.exons):
                    out.append(f"{scaffold}\tsynthetic\texon\t{xs}\t{xe}\t.\t{m.strand}\t.\t"
                               f"ID=exon_{tag}_{i + 1};Parent={m.mrna}")
                    if i in cds_by_exon:
                        cs, ce, ph = cds_by_exon[i]
                        out.append(f"{scaffold}\tsynthetic\tCDS\t{cs}\t{ce}\t.\t{m.strand}\t{ph}\t"
                                   f"ID=CDS_{tag};Parent={m.mrna}")
                if m.start_codon:
                    cs, ce = codon_feature(m, "start")
                    out.append(f"{scaffold}\tsynthetic\tstart_codon\t{cs}\t{ce}\t.\t{m.strand}\t0\t"
                               f"ID=start_{tag};Parent={m.mrna}")
                if m.stop_codon:
                    cs, ce = codon_feature(m, "stop")
                    out.append(f"{scaffold}\tsynthetic\tstop_codon\t{cs}\t{ce}\t.\t{m.strand}\t0\t"
                               f"ID=stop_{tag};Parent={m.mrna}")
        out.extend(g.extra_lines[scaffold])
    if embed_fasta:
        out.append("##FASTA")
        for name in g.seq:
            out.extend(fasta_lines(name, g.sequence(name)))
    path.write_text("\n".join(out) + "\n")


def write_gtf(g: Genome, path: Path) -> None:
    """GTF rendering of the designed models.

    The stop codon is moved out of the CDS into a stop_codon feature for
    models that end with one, as GTF producers usually do. Models built only
    from coordinates keep their CDS unchanged.
    """
    out = ["#gtf-version 2.2", "# synthetic fixture for abaqs-py parity tests"]
    for gene, models in genes_in_order(g):
        first = models[0]
        lo = min(m.span[0] for m in models)
        hi = max(m.span[1] for m in models)
        sc = first.scaffold
        out.append(f"{sc}\tsynthetic\tgene\t{lo}\t{hi}\t.\t{first.strand}\t.\t"
                   f"gene_id \"{gene}\"; gene_name \"synth {gene}\";")
        for m in models:
            s, e = m.span
            base = f"gene_id \"{gene}\"; transcript_id \"{m.mrna}\";"
            extra = " pseudo \"true\";" if m.pseudo else ""
            out.append(f"{sc}\tsynthetic\ttranscript\t{s}\t{e}\t.\t{m.strand}\t.\t{base}{extra}")
            for i, (xs, xe) in enumerate(m.exons):
                out.append(f"{sc}\tsynthetic\texon\t{xs}\t{xe}\t.\t{m.strand}\t.\t"
                           f"{base} exon_number \"{i + 1}\";")
            cds = list(m.cds)
            stop = None
            if m.has_stop and m.gtf_split_stop:
                ls, le, lph = cds[-1]
                if le - ls + 1 > 3:
                    if m.strand == "+":
                        cds[-1] = (ls, le - 3, lph)
                        stop = (le - 2, le)
                    else:
                        cds[-1] = (ls + 3, le, lph)
                        stop = (ls, ls + 2)
            for cs, ce, ph in cds:
                out.append(f"{sc}\tsynthetic\tCDS\t{cs}\t{ce}\t.\t{m.strand}\t{ph}\t{base}")
            if m.start_codon:
                cs, ce = codon_feature(m, "start")
                out.append(f"{sc}\tsynthetic\tstart_codon\t{cs}\t{ce}\t.\t{m.strand}\t0\t{base}")
            if stop is not None:
                out.append(f"{sc}\tsynthetic\tstop_codon\t{stop[0]}\t{stop[1]}\t.\t{m.strand}\t0\t{base}")
            elif m.stop_codon:
                cs, ce = codon_feature(m, "stop")
                out.append(f"{sc}\tsynthetic\tstop_codon\t{cs}\t{ce}\t.\t{m.strand}\t0\t{base}")
    # A transcript flagged as pseudo and one without CDS, both isolated.
    c = g.cursor["scaffold_3"] + 100
    out.append(f"scaffold_3\tsynthetic\tgene\t{c}\t{c + 299}\t.\t+\t.\tgene_id \"gene_p1\";")
    out.append(f"scaffold_3\tsynthetic\ttranscript\t{c}\t{c + 299}\t.\t+\t.\t"
               f"gene_id \"gene_p1\"; transcript_id \"mRNA_p1\"; pseudo \"true\";")
    out.append(f"scaffold_3\tsynthetic\texon\t{c}\t{c + 299}\t.\t+\t.\t"
               f"gene_id \"gene_p1\"; transcript_id \"mRNA_p1\";")
    out.append(f"scaffold_3\tsynthetic\tCDS\t{c}\t{c + 299}\t.\t+\t0\t"
               f"gene_id \"gene_p1\"; transcript_id \"mRNA_p1\";")
    path.write_text("\n".join(out) + "\n")


def write_genbank_gff3(g: Genome, path: Path) -> List[Tuple[str, List[str]]]:
    """GenBank (NCBI annotwriter) flavoured GFF3 for a subset of the models.

    Returns ``(mRNA id, domains)`` pairs for the domains table.
    """
    out = ["##gff-version 3", "#!gff-spec-version 1.21", "#!processor NCBI annotwriter",
           "#!genome-build Synth1", "##species https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=1"]
    domains: List[Tuple[str, List[str]]] = []
    wanted = {"gene_1", "gene_2", "gene_4", "gene_6", "gene_7", "gene_14", "gene_15",
              "gene_19", "gene_23", "gene_24", "gene_27", "gene_28", "gene_45",
              "gene_48", "gene_51", "gene_58"}
    for scaffold in g.seq:
        n = len(g.seq[scaffold])
        out.append(f"##sequence-region {scaffold} 1 {n}")
        out.append(f"{scaffold}\tRefSeq\tregion\t1\t{n}\t.\t+\t.\t"
                   f"ID={scaffold}:1..{n};Dbxref=taxon:1;gbkey=Src;mol_type=genomic DNA")
        for gene, models in genes_in_order(g):
            if gene not in wanted or models[0].scaffold != scaffold:
                continue
            num = int(gene.split("_")[1])
            locus = f"SYN_{num:05d}"
            lo = min(m.span[0] for m in models)
            hi = max(m.span[1] for m in models)
            first = models[0]
            out.append(f"{scaffold}\tRefSeq\tgene\t{lo}\t{hi}\t.\t{first.strand}\t.\t"
                       f"ID=gene-{locus};Dbxref=GeneID:{9000 + num};Name={locus};gbkey=Gene;"
                       f"gene_biotype=protein_coding;locus_tag={locus}")
            for k, m in enumerate(models, start=1):
                rna = f"rna-XM_{num:06d}.{k}"
                prot = f"XP_{num:06d}.{k}"
                s, e = m.span
                out.append(f"{scaffold}\tRefSeq\tmRNA\t{s}\t{e}\t.\t{m.strand}\t.\t"
                           f"ID={rna};Parent=gene-{locus};Dbxref=GeneID:{9000 + num}%2CGenBank:XM_{num:06d}.{k};"
                           f"Name=XM_{num:06d}.{k};gbkey=mRNA;locus_tag={locus};"
                           f"product=hypothetical protein%2C variant {k}")
                for i, (xs, xe) in enumerate(m.exons):
                    out.append(f"{scaffold}\tRefSeq\texon\t{xs}\t{xe}\t.\t{m.strand}\t.\t"
                               f"ID=exon-XM_{num:06d}.{k}-{i + 1};Parent={rna};gbkey=mRNA")
                for cs, ce, ph in m.cds:
                    out.append(f"{scaffold}\tRefSeq\tCDS\t{cs}\t{ce}\t.\t{m.strand}\t{ph}\t"
                               f"ID=cds-{prot};Parent={rna};Name={prot};gbkey=CDS;protein_id={prot}")
                domains.append((rna, m.domains))
        if scaffold == "scaffold_2":
            c = g.cursor[scaffold]
            # pseudogene with an exon child
            out.append(f"{scaffold}\tRefSeq\tpseudogene\t{c}\t{c + 299}\t.\t+\t.\t"
                       f"ID=gene-SYN_P0001;Name=SYN_P0001;gbkey=Gene;gene_biotype=pseudogene;pseudo=true")
            out.append(f"{scaffold}\tRefSeq\texon\t{c}\t{c + 299}\t.\t+\t.\t"
                       f"ID=id-SYN_P0001;Parent=gene-SYN_P0001;gbkey=exon;pseudo=true")
            c += 500
            # gene with a CDS child and no mRNA, as in organelle records
            out.append(f"{scaffold}\tRefSeq\tgene\t{c}\t{c + 299}\t.\t-\t.\t"
                       f"ID=gene-SYN_M0001;Name=SYN_M0001;gbkey=Gene;gene_biotype=protein_coding")
            out.append(f"{scaffold}\tRefSeq\tCDS\t{c}\t{c + 299}\t.\t-\t0\t"
                       f"ID=cds-YP_000001.1;Parent=gene-SYN_M0001;gbkey=CDS;transl_table=4")
            c += 500
            # record type that upstream does not know: the line is skipped and
            # its child becomes a top-level record
            out.append(f"{scaffold}\tRefSeq\tgene\t{c}\t{c + 399}\t.\t+\t.\t"
                       f"ID=gene-SYN_L0001;Name=SYN_L0001;gbkey=Gene;gene_biotype=lncRNA")
            out.append(f"{scaffold}\tRefSeq\tlnc_RNA\t{c}\t{c + 399}\t.\t+\t.\t"
                       f"ID=rna-XR_000001.1;Parent=gene-SYN_L0001;gbkey=ncRNA")
            out.append(f"{scaffold}\tRefSeq\texon\t{c}\t{c + 399}\t.\t+\t.\t"
                       f"ID=exon-XR_000001.1-1;Parent=rna-XR_000001.1;gbkey=ncRNA")
            c += 600
            # tRNA and a relaxed coordinate
            out.append(f"{scaffold}\tRefSeq\tgene\t<{c}\t{c + 72}\t.\t+\t.\t"
                       f"ID=gene-SYN_T0001;Name=SYN_T0001;gbkey=Gene;gene_biotype=tRNA;partial=true")
            out.append(f"{scaffold}\tRefSeq\ttRNA\t<{c}\t{c + 72}\t.\t+\t.\t"
                       f"ID=rna-SYN_T0001;Parent=gene-SYN_T0001;gbkey=tRNA;product=tRNA-Ala")
            out.append(f"{scaffold}\tRefSeq\texon\t{c}\t{c + 72}\t.\t+\t.\t"
                       f"ID=exon-SYN_T0001-1;Parent=rna-SYN_T0001;gbkey=tRNA")
    path.write_text("\n".join(out) + "\n")
    return domains


def interpro_row(pid: str, pf: str, db: str = "Pfam") -> str:
    return "\t".join([pid, "0123456789abcdef0123456789abcdef", "250", db, pf,
                      f"synthetic domain {pf}", "5", "60", "1.2E-20", "T",
                      "05-12-2026", "IPR000001", "synthetic entry"])


def write_domains(g: Genome, genbank: List[Tuple[str, List[str]]]) -> None:
    rows = []
    jgi = ["#proteinId\tiprId\tiprDesc\tdomainDb\tdomainId\tdomainDesc\tnumHits\tdomainStarts\tdomainEnds\tscore"]
    for m in g.models:
        for pf in m.domains:
            rows.append(interpro_row(m.mrna, pf))
            jgi.append("\t".join([str(m.protein_id), "IPR000001", "synthetic entry", "HMMPfam",
                                  pf, "synthetic domain", "1", "5", "60", "1.2E-20"]))
        # rows from other member databases are skipped by the default mapper
        rows.append(interpro_row(m.mrna, "SM00220", db="SMART"))
        jgi.append("\t".join([str(m.protein_id), "IPR000002", "other entry", "HMMSmart",
                              "SM00220", "other domain", "1", "5", "60", "3.0E-9"]))
    rows.append("this line does not match the mapper")
    (DATA / "synth1.interpro.tsv").write_text("\n".join(rows) + "\n")
    (DATA / "synth1.jgi_ipr.tab").write_text("\n".join(jgi) + "\n")
    gb = [interpro_row(rna, pf) for rna, doms in genbank for pf in doms]
    (DATA / "synth1.genbank.interpro.tsv").write_text("\n".join(gb) + "\n")


def write_busco() -> None:
    (DATA / "short_summary.specific.synth_odb10.synth1.txt").write_text(
        "# BUSCO version is: 5.0.0 \n"
        "# The lineage dataset is: synth_odb10 (Creation date: 2026-01-01, number of species: 1, number of BUSCOs: 758)\n"
        "# Summarized benchmarking in BUSCO notation for file synth1.proteins.fasta\n"
        "# BUSCO was run in mode: proteins\n"
        "\n"
        "\t***** Results: *****\n"
        "\n"
        "\tC:95.0%[S:83.1%,D:11.9%],F:2.4%,M:2.6%,n:758\t   \n"
        "\t720\tComplete BUSCOs (C)\t\t\t   \n"
        "\t630\tComplete and single-copy BUSCOs (S)\t   \n"
        "\t90\tComplete and duplicated BUSCOs (D)\t   \n"
        "\t18\tFragmented BUSCOs (F)\t\t\t   \n"
        "\t20\tMissing BUSCOs (M)\t\t\t   \n"
        "\t758\tTotal BUSCO groups searched\t\t   \n"
    )


def write_models_table(g: Genome) -> None:
    rows = ["gene\tmRNA\tproteinId\tscaffold\tstrand\tcds_nt\tmask\tdomains\tnote"]
    for m in g.models:
        rows.append("\t".join([m.gene, m.mrna, str(m.protein_id), m.scaffold, m.strand,
                               str(m.cds_len), f"{m.mask:g}", ",".join(m.domains) or "-", m.note]))
    (DATA / "MODELS.tsv").write_text("\n".join(rows) + "\n")


def main() -> None:
    DATA.mkdir(parents=True, exist_ok=True)
    g = build()
    fasta: List[str] = []
    for name in g.seq:
        fasta.extend(fasta_lines(name, g.sequence(name)))
    (DATA / "synth1.fasta").write_text("\n".join(fasta) + "\n")
    write_gff3(g, DATA / "synth1.gff3")
    write_gff3(g, DATA / "synth1.embedded.gff3", embed_fasta=True)
    write_gtf(g, DATA / "synth1.gtf")
    genbank = write_genbank_gff3(g, DATA / "synth1.genbank.gff3")
    write_domains(g, genbank)
    write_busco()
    write_models_table(g)
    print(f"wrote {len(g.models)} models on {len(g.seq)} scaffolds to {DATA}")


if __name__ == "__main__":
    main()
