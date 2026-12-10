"""Log lines that upstream writes and that the port did not write before.

Upstream (commit cbfe3c3) writes six kinds of lines that are not tied to an
output file: the Java runtime, ignored annotation lines, record counts by
type, the progress of the overlap mapping, protein sequences that do not
look like proteins, and the run time. The texts and numbers expected here
are those of the upstream jar on the fixture ``synth1`` (2026-12-09); the
whole log of every golden case is compared in ``test_parity_goldens.py``.
"""
from __future__ import annotations

import io
import logging
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

import parity_events as pe
from abaqs import cli, features, scoring
from abaqs.features import FeaturePair, FeatureTrack
from abaqs.scoring import ProteinRecord
from abaqs.sequence import GFF3Data, GffParserSupport, parse_gff3_file

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "fixtures" / "data"
OK = ["-ig", "synth1.gff3", "-is", "synth1.fasta", "-id", "synth1.interpro.tsv", "-o", "result.tsv"]
PREFIX_RE = re.compile(r"^(INFO|WARNING|SEVERE|FINE)\|\d{4}-\d\d-\d\d\|\d\d:\d\d:\d\d\.\d{3}\|ABAQS\|1\|")


def _run(tmp_path, args):
    run_dir = tmp_path / "run"
    shutil.copytree(DATA, run_dir)
    env = {k: v for k, v in os.environ.items() if k != "TMPDIR"}
    env["PYTHONPATH"] = str(ROOT)
    return subprocess.run([sys.executable, "-m", "abaqs", *args], cwd=run_dir, env=env,
                          capture_output=True, text=True)


def _messages(proc):
    return [line.split("|ABAQS|1|", 1)[1] for line in proc.stderr.splitlines()]


# ---------------------------------------------------------------------------
# Line layout and run time
# ---------------------------------------------------------------------------

def test_every_log_line_has_the_upstream_layout(tmp_path):
    proc = _run(tmp_path, OK + ["-v", "-vo", "."])
    assert proc.returncode == 0
    lines = proc.stderr.splitlines()
    assert len(lines) > 250
    assert [line for line in lines if not PREFIX_RE.match(line)] == []


@pytest.mark.parametrize("level, name", [
    (logging.DEBUG, "FINE"), (logging.INFO, "INFO"), (logging.WARNING, "WARNING"),
    (logging.ERROR, "SEVERE"), (logging.CRITICAL, "SEVERE")])
def test_level_names_are_those_of_java_util_logging(level, name):
    record = logging.LogRecord("abaqs.scoring", level, __file__, 1, "Scaffold '%s' is missing", ("s1",), None)
    record.created, record.msecs = 0.0, 7.0
    line = cli.JavaLogFormatter().format(record)
    assert PREFIX_RE.match(line)
    assert line.startswith(f"{name}|") and line.endswith(".007|ABAQS|1|Scaffold 's1' is missing")


# Values printed by java.time.Duration.ofNanos(n).toString() (OpenJDK 21).
@pytest.mark.parametrize("nanoseconds, text", [
    (0, "PT0S"), (118859658, "PT0.118859658S"), (1_000_000_000, "PT1S"),
    (60_000_000_000, "PT1M"), (63_500_000_000, "PT1M3.5S"), (3_600_000_000_000, "PT1H"),
    (7_200_250_000_000, "PT2H0.25S"), (3_661_000_000_001, "PT1H1M1.000000001S")])
def test_duration_text_is_that_of_java(nanoseconds, text):
    assert cli.java_duration(nanoseconds) == text


def test_run_time_is_the_last_line(tmp_path):
    proc = _run(tmp_path, OK)
    assert proc.returncode == 0
    last = _messages(proc)[-1]
    assert pe.DONE_RE.match(last), last


def test_no_run_time_line_after_an_error_exit(tmp_path):
    proc = _run(tmp_path, ["-ig", "synth1.gff3", "-id", "synth1.interpro.tsv"])
    assert proc.returncode == 255
    assert "All done" not in proc.stderr


# ---------------------------------------------------------------------------
# Runtime lines
# ---------------------------------------------------------------------------

def test_runtime_lines_follow_the_start_line_in_verbose_runs(tmp_path):
    messages = _messages(_run(tmp_path, OK + ["-v", "-vo", "."]))
    assert messages[0] == "Starting ABAQS version '1.0'"
    kinds = [re.match(r"Python (Runtime|VM|Vendor|Memory): \S", m) for m in messages[1:5]]
    assert [k.group(1) for k in kinds if k] == ["Runtime", "VM", "Vendor", "Memory"]
    assert messages[5] == "Loading input GFF3 from:'synth1.gff3'"


def test_no_runtime_lines_without_verbose(tmp_path):
    messages = _messages(_run(tmp_path, OK))
    assert messages[1] == "Loading input GFF3 from:'synth1.gff3'"
    assert not [m for m in messages if m.startswith(("Python ", "Processed "))]


# ---------------------------------------------------------------------------
# Ignored lines
# ---------------------------------------------------------------------------

GFF_TEXT = (
    "##gff-version 3\n"
    "# a comment\n"
    "#\n"
    "\n"
    "#!processor x\n"
    "s1\tsrc\tgene\t1\t90\t.\t+\t.\tID=g1\r\n"
    "s1\tsrc\twidget\t1\t90\t.\t+\t.\tID=w1\n"
    "s1\tsrc\tgadget\t1\n"
    "s1\tsrc\tgene\t1\n"
)


def test_ignored_lines_are_logged_as_upstream(caplog):
    with caplog.at_level(logging.INFO):
        data = GFF3Data.parse(io.StringIO(GFF_TEXT))
    assert [r.id for r in data.records if r.id] == ["g1"]
    assert [(r.levelname, r.getMessage()) for r in caplog.records] == [
        ("WARNING", "Ignored unrecognized GFF/GTF record: '# a comment'"),
        ("WARNING", "Ignored unrecognized GFF/GTF record: '#'"),
        ("WARNING", "Ignored unrecognized GFF/GTF record: ''"),
        ("WARNING", "Unrecognized GFF record type:'widget'"),
        ("WARNING", "Ignored unrecognized GFF/GTF record: 's1\tsrc\twidget\t1\t90\t.\t+\t.\tID=w1'"),
        # Fewer than eight columns: upstream reads the type first.
        ("WARNING", "Unrecognized GFF record type:'gadget'"),
        ("WARNING", "Ignored unrecognized GFF/GTF record: 's1\tsrc\tgadget\t1'"),
        # Upstream fails on this line (known type, column missing); the port drops it.
        ("WARNING", "Ignored unrecognized GFF/GTF record: 's1\tsrc\tgene\t1'"),
    ]


def test_fixture_comments_are_logged(tmp_path):
    messages = _messages(_run(tmp_path, OK))
    assert messages[2:4] == [
        "Ignored unrecognized GFF/GTF record: '# synthetic fixture for abaqs-py parity tests'",
        "Ignored unrecognized GFF/GTF record: '#'"]


# ---------------------------------------------------------------------------
# Record counts by type
# ---------------------------------------------------------------------------

def _type_count_lines(path, caplog):
    support = GffParserSupport.infer_from_file_name(str(path))
    data = parse_gff3_file(str(path), support)
    caplog.clear()
    with caplog.at_level(logging.INFO):
        scoring._log_type_counts(data, support)
    return [r.getMessage() for r in caplog.records]


def test_type_counts_of_the_gff3_fixture(caplog):
    """Counts as upstream logs them. Types with equal counts follow the
    order of ``Gff3Type`` here; upstream gives them in an order that
    changes with the JVM run."""
    assert _type_count_lines(DATA / "synth1.gff3", caplog) == [
        "Top records counts by type",
        "gene:\t75", "exon:\t1", "repeat_region:\t1",
        "All records counts by type",
        "exon:\t99", "CDS:\t96", "mRNA:\t80", "gene:\t75",
        "tRNA:\t1", "repeat_region:\t1", "start_codon:\t1", "stop_codon:\t1"]


def test_type_counts_of_the_gtf_fixture_name_transcripts(caplog):
    assert _type_count_lines(DATA / "synth1.gtf", caplog) == [
        "Top records counts by type",
        "gene:\t72",
        "All records counts by type",
        "exon:\t97", "CDS:\t97", "transcript:\t79", "gene:\t72", "stop_codon:\t49", "start_codon:\t1"]


def test_type_counts_have_thousands_separators(caplog):
    lines = "".join(f"s1\tsrc\tgene\t1\t9\t.\t+\t.\tID=g{i}\n" for i in range(1234))
    data = GFF3Data.parse(io.StringIO(lines))
    with caplog.at_level(logging.INFO):
        scoring._log_type_counts(data, GffParserSupport.gff())
    assert [r.getMessage() for r in caplog.records][1] == "gene:\t1,234"


# ---------------------------------------------------------------------------
# Progress of the overlap mapping
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("numbers, text", [
    ((82, 79, 40), "Processed 82(103.80%) features, mapped: 40"),       # upstream, fixture
    ((52, 52, 4), "Processed 52(100.00%) features, mapped: 4"),         # upstream, fixture
    ((12345, 98765, 1000), "Processed 12,345(12.50%) features, mapped: 1,000"),
    ((1, 8, 0), "Processed 1(12.50%) features, mapped: 0"),
    ((1, 800, 0), "Processed 1(0.13%) features, mapped: 0"),            # 0.125 rounds half up
    ((0, 0, 0), "Processed 0(NaN%) features, mapped: 0")])
def test_progress_line_text(numbers, text, caplog):
    with caplog.at_level(logging.INFO):
        scoring._log_mapping_progress(*numbers)
    assert [r.getMessage() for r in caplog.records] == [text]


def _fixture_track():
    data = parse_gff3_file(str(DATA / "synth1.gff3"), GffParserSupport.gff())
    return FeatureTrack.create_from_gff3(data, "gff3Data", model=True)


def test_mapping_reports_once_at_the_end():
    track = _fixture_track()
    calls = []
    mapping = FeatureTrack.map_two_tracks_by_position_overlap(
        track, track, FeaturePair.compare_by_overlap_desc, lambda *numbers: calls.append(numbers))
    assert len(calls) == 1
    processed, total, mapped = calls[0]
    assert total == len(track.features) and processed >= total
    assert mapped == len(mapping.mapped_pairs)


def test_mapping_reports_when_the_interval_has_passed(monkeypatch):
    track = _fixture_track()
    monkeypatch.setattr(features, "_PROGRESS_INTERVAL_SECONDS", -1.0)
    calls = []
    FeatureTrack.map_two_tracks_by_position_overlap(
        track, track, FeaturePair.compare_by_overlap_desc, lambda *numbers: calls.append(numbers))
    processed = [numbers[0] for numbers in calls]
    assert processed == [*range(1, processed[-1] + 1), processed[-1]]


def test_mapping_without_report_gives_the_same_pairs():
    track = _fixture_track()
    quiet = FeatureTrack.map_two_tracks_by_position_overlap(
        track, track, FeaturePair.compare_by_overlap_desc)
    loud = FeatureTrack.map_two_tracks_by_position_overlap(
        track, track, FeaturePair.compare_by_overlap_desc, lambda *numbers: None)
    assert ([(p.a.name, p.b.name, p.overlap) for p in quiet.mapped_pairs]
            == [(p.a.name, p.b.name, p.overlap) for p in loud.mapped_pairs])


def test_one_progress_line_per_mapping_round_in_verbose_runs(tmp_path):
    """Three rounds in the first pass of the fixture, one in the second, as upstream."""
    messages = _messages(_run(tmp_path, OK + ["-v", "-vo", "."]))
    mapped = [m.rsplit("mapped: ", 1)[1] for m in messages if m.startswith("Processed ")]
    assert mapped == ["40", "8", "4", "4"]


# ---------------------------------------------------------------------------
# Protein sequences that do not look like proteins
# ---------------------------------------------------------------------------

SEQUENCES = {            # id: (sequence, upstream warns)
    "p1": ("MKV", False),
    "p2": ("MKV*", False),
    "p3": ("mkvx", False),
    "p4": ("MK*V", True),          # stop inside
    "p5": ("*MKV", True),          # stop at the start
    "p6": ("MKV**", True),         # two stops at the end
    "p7": ("MKJ", True),           # J is not in upstream's letter list
    "p8": ("**", True),
    "p9": ("", True),
    "p10": ("MKO", True),          # O is not in upstream's letter list
    "p11": ("M\u212aV", True),     # Kelvin sign: Java's CASE_INSENSITIVE is ASCII only
}


def test_fasta_dump_warns_as_upstream(tmp_path, caplog):
    proteins = {pid: ProteinRecord(pid, None if pid == "p5" else f"g:{pid}", seq)
                for pid, (seq, _warn) in SEQUENCES.items()}
    with caplog.at_level(logging.INFO):
        scoring._dump_fasta(proteins, str(tmp_path / "out.fasta"), 60, "none")
    assert {r.levelname for r in caplog.records} == {"WARNING"}
    messages = [r.getMessage() for r in caplog.records]
    expected = []
    for pid in sorted((p for p, (_s, warn) in SEQUENCES.items() if warn), key=lambda p: int(p[1:])):
        extra = "null" if pid == "p5" else f"g:{pid}"
        expected += ["Potentially invalid protein sequence", f">{pid} {extra}", SEQUENCES[pid][0]]
    assert messages == expected
    written = (tmp_path / "out.fasta").read_text()
    assert ">p4 g:p4\nMK*V\n" in written and ">p9" not in written


def test_fixture_proteins_with_inner_stops_are_logged(tmp_path):
    """15 proteins of the fixture have a stop inside; upstream logs three lines for each."""
    messages = _messages(_run(tmp_path, OK + ["-op", "proteins.fasta"]))
    first = messages.index("Potentially invalid protein sequence")
    assert messages.count("Potentially invalid protein sequence") == 15
    assert messages[first + 1] == ">mRNA_16 gene_16:mRNA_16"
    assert messages[first + 2].startswith("MYRQSHTSVARRVGRV") and "*" in messages[first + 2][:-1]


# ---------------------------------------------------------------------------
# The comparison helper
# ---------------------------------------------------------------------------

def _isoform_log(removal_order):
    """A log with 20 groups; mRNA_43 and mRNA_65 share bucket 26 of the
    result map, mRNA_41 lies in bucket 28."""
    longest = ["mRNA_43", "mRNA_65", "mRNA_41"] + [f"x{i}" for i in range(17)]
    others = {"mRNA_43": ["mRNA_44"], "mRNA_65": ["mRNA_64", "mRNA_66"], "mRNA_41": ["mRNA_42"]}
    lines = ["INFO|***** First pass (before filtering) *****"]
    for name in longest:
        tail = ":".join(f"[{o}]" for o in others.get(name, []))
        lines.append(f"INFO|Isoform: [{name}]:{tail} scaffold_1/(1-9/3 aa): (plus)")
    lines += [f"INFO|mRNA id:'{name}' is isoform, will be removed" for name in removal_order]
    return lines + ["INFO|***** Second pass (after filtering) *****"]


def test_comparable_log_ignores_the_order_of_groups_in_one_bucket():
    one = pe.comparable_log(_isoform_log(["mRNA_44", "mRNA_64", "mRNA_66", "mRNA_42"]))
    two = pe.comparable_log(_isoform_log(["mRNA_64", "mRNA_66", "mRNA_44", "mRNA_42"]))
    assert one == two


def test_comparable_log_keeps_the_order_inside_a_group():
    one = pe.comparable_log(_isoform_log(["mRNA_44", "mRNA_64", "mRNA_66", "mRNA_42"]))
    two = pe.comparable_log(_isoform_log(["mRNA_44", "mRNA_66", "mRNA_64", "mRNA_42"]))
    assert one != two


def test_comparable_log_rejects_a_wrong_bucket_order():
    with pytest.raises(AssertionError, match="bucket order"):
        pe.comparable_log(_isoform_log(["mRNA_42", "mRNA_44", "mRNA_64", "mRNA_66"]))


def test_comparable_log_sorts_types_with_equal_counts():
    one = ["INFO|All records counts by type", "INFO|exon:\t9", "INFO|tRNA:\t1", "INFO|start_codon:\t1"]
    two = ["INFO|All records counts by type", "INFO|exon:\t9", "INFO|start_codon:\t1", "INFO|tRNA:\t1"]
    assert pe.comparable_log(one) == pe.comparable_log(two)
    assert pe.comparable_log(one) != pe.comparable_log([two[0], two[2], two[1], two[3]])


def test_log_messages_leaves_out_what_changes_between_runs():
    text = "\n".join([
        "INFO|2026-12-09|05:16:24.495|ABAQS|1|Java Runtime: OpenJDK Runtime Environment 21.0.13.1",
        "INFO|2026-12-09|05:16:24.495|ABAQS|1|Python Memory: UNLIMITED",
        "INFO|2026-12-09|05:16:24.495|ABAQS|1|Processed 82(103.80%) features, mapped: 40",
        "INFO|2026-12-09|05:16:24.495|ABAQS|1|Writing proteins fasta to '/tmp/x/proteins.fasta'",
        "SEVERE|2026-12-09|05:16:24.495|ABAQS|1|All done, time:PT1M0.118859658S",
        "not a log line"])
    assert pe.log_messages(text, {"/tmp/x": "{tmp}"}) == [
        "INFO|<runtime> Runtime", "INFO|<runtime> Memory",
        "INFO|Processed <count> features, mapped: 40",
        "INFO|Writing proteins fasta to '{tmp}/proteins.fasta'",
        "SEVERE|All done, time:<time>", "RAW|not a log line"]
