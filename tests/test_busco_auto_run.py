"""BUSCO discovery and auto-run are a Python extension and are opt-in.

Without ``--busco-auto-run`` (``busco_auto_run=True``) a run with no BUSCO
data uses completeness 1 and duplication 0, as upstream does, even when
compleasm or BUSCO output sits beside the scaffolds FASTA.
"""
from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from abaqs.cli import _build_parser
from abaqs.scoring import compute_abaqs

DATA = Path(__file__).resolve().parent / "fixtures" / "data"
SUMMARY = "short_summary.specific.synth_odb10.synth1.txt"


def test_auto_run_is_off_by_default():
    assert _build_parser().parse_args(["-ig", "x.gff3"]).busco_auto_run is False


def test_auto_run_flag_turns_it_on():
    assert _build_parser().parse_args(["-ig", "x.gff3", "--busco-auto-run"]).busco_auto_run is True


def test_old_flag_is_accepted_and_changes_nothing():
    assert _build_parser().parse_args(["-ig", "x.gff3", "--no-busco-auto-run"]).busco_auto_run is False


@pytest.fixture()
def genome_with_busco_output(tmp_path):
    """Fixture genome with a BUSCO result folder beside the scaffolds FASTA,
    named the way the discovery expects: <basename>_<lineage>_busco."""
    for name in ("synth1.gff3", "synth1.fasta", "synth1.interpro.tsv"):
        shutil.copy(DATA / name, tmp_path / name)
    busco_dir = tmp_path / "synth1_eukaryota_odb10_busco"
    busco_dir.mkdir()
    shutil.copy(DATA / SUMMARY, busco_dir / "short_summary.specific.eukaryota_odb10.synth1.txt")
    return tmp_path


def _run(folder: Path, **kwargs):
    return compute_abaqs(str(folder / "synth1.gff3"),
                         input_scaffolds_fasta=str(folder / "synth1.fasta"),
                         input_domains=str(folder / "synth1.interpro.tsv"),
                         **kwargs)


def test_default_ignores_busco_output_beside_the_fasta(genome_with_busco_output):
    result = _run(genome_with_busco_output)
    assert result.before.busco_complete_factor == 1.0
    assert result.before.busco_duplicated_factor == 0.0


def test_auto_run_uses_busco_output_beside_the_fasta(genome_with_busco_output):
    result = _run(genome_with_busco_output, busco_auto_run=True)
    explicit = _run(genome_with_busco_output,
                    busco_file=str(DATA / SUMMARY))
    assert result.before.busco_complete_factor == explicit.before.busco_complete_factor < 1.0
    assert result.before.busco_duplicated_factor == explicit.before.busco_duplicated_factor > 0.0
    assert result.after.abaqs_score == explicit.after.abaqs_score
