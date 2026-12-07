"""Correction flags of Phase 6. Every flag is off by default; with all of them
off the result is the upstream one, which the golden tests check."""
from __future__ import annotations

import inspect
import subprocess
import sys
from pathlib import Path

import pytest

from abaqs.scoring import Fixes, compute_abaqs

DATA = Path(__file__).resolve().parent / "fixtures" / "data"
BUSCO = "C:99.3%[S:98.9%,D:0.4%],F:0.3%,M:0.4%,n:758"
FLAGS = ("fix_internal_stops", "fix_zero_cds", "fix_isoform_ties")


def _run(**extra):
    return compute_abaqs(str(DATA / "synth1.gff3"),
                         input_scaffolds_fasta=str(DATA / "synth1.fasta"),
                         input_domains=str(DATA / "synth1.jgi_ipr.tab"),
                         gff3_protein_id_mapper="attributes:proteinId:.*->{0}",
                         busco_string=BUSCO, **extra)


@pytest.fixture(scope="module")
def strict():
    return _run()


def test_flags_are_off_by_default():
    parameters = inspect.signature(compute_abaqs).parameters
    for flag in FLAGS + ("fix_busco_counts", "busco_auto_run"):
        assert parameters[flag].default is False
    assert Fixes() == Fixes(internal_stops=False, zero_cds=False, isoform_ties=False)


def test_internal_stop_becomes_incomplete(strict):
    fixed = _run(fix_internal_stops=True)
    # mRNA_16 has an internal stop codon and is complete in upstream.
    assert "mRNA_16" not in strict.before.incomplete_mrna_ids
    added = set(fixed.before.incomplete_mrna_ids) - set(strict.before.incomplete_mrna_ids)
    assert added == {"mRNA_16"}
    assert set(strict.before.incomplete_mrna_ids) <= set(fixed.before.incomplete_mrna_ids)
    assert fixed.before.incomplete_genes_factor < strict.before.incomplete_genes_factor
    # nothing else moves in the first pass
    assert fixed.before.te_mrna_ids == strict.before.te_mrna_ids
    assert fixed.before.isoform_groups == strict.before.isoform_groups
    assert fixed.before.protein_length_dist_factor == strict.before.protein_length_dist_factor
    assert sorted(fixed.removed_mrna_ids) == sorted(strict.removed_mrna_ids)


def test_zero_cds_mrna_no_longer_hides_a_pair(strict):
    fixed = _run(fix_zero_cds=True)
    # mRNA_46 and mRNA_47 overlap; upstream misses the pair because an mRNA
    # without CDS sorts last on their strand.
    assert "mRNA_46" not in strict.before.isoform_groups
    assert fixed.before.isoform_groups["mRNA_46"] == ["mRNA_47"]
    changed = {key for key in set(strict.before.isoform_groups) | set(fixed.before.isoform_groups)
               if strict.before.isoform_groups.get(key) != fixed.before.isoform_groups.get(key)}
    assert changed == {"mRNA_46"}
    assert set(fixed.removed_mrna_ids) - set(strict.removed_mrna_ids) == {"mRNA_47"}
    assert set(strict.removed_mrna_ids) <= set(fixed.removed_mrna_ids)
    assert fixed.before.incomplete_mrna_ids == strict.before.incomplete_mrna_ids
    assert fixed.before.te_mrna_ids == strict.before.te_mrna_ids


def test_isoform_ties_keep_the_lowest_id(strict):
    fixed = _run(fix_isoform_ties=True)
    # Same groups, a different kept member where the proteins have equal length.
    def members(groups):
        return sorted(sorted([longest] + others) for longest, others in groups.items())
    assert members(fixed.before.isoform_groups) == members(strict.before.isoform_groups)
    moved = {longest: others for longest, others in fixed.before.isoform_groups.items()
             if strict.before.isoform_groups.get(longest) != others}
    assert moved == {"mRNA_62": ["mRNA_63"], "mRNA_64": ["mRNA_65"],
                     "mRNA_66": ["mRNA_67"], "mRNA_68": ["mRNA_69"]}
    # The first pass counts groups, so its factors do not move.
    assert fixed.before.abaqs_score == strict.before.abaqs_score
    assert len(fixed.removed_mrna_ids) == len(strict.removed_mrna_ids)
    assert fixed.before.incomplete_mrna_ids == strict.before.incomplete_mrna_ids


def test_flags_reach_the_command_line(tmp_path):
    def table(*flags):
        out = tmp_path / ("out_" + "_".join(flag.strip("-") for flag in flags) + ".tsv")
        subprocess.run([sys.executable, "-m", "abaqs", "-ig", str(DATA / "synth1.gff3"),
                        "-is", str(DATA / "synth1.fasta"), "-id", str(DATA / "synth1.jgi_ipr.tab"),
                        "-mg", "attributes:proteinId:.*->{0}", "-ib", BUSCO, "-o", str(out), *flags],
                       check=True, capture_output=True)
        return out.read_text()

    plain = table()
    for flag in ("--fix-internal-stops", "--fix-zero-cds", "--fix-isoform-ties"):
        assert table(flag) != plain, flag
