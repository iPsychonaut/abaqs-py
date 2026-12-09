"""Parsing helpers shared by the golden runner, the comparison scripts and pytest.

"Events" are the per-model decisions that a matching factor could hide:
which mRNAs were called TE, which were called incomplete, and how mRNAs were
grouped into isoform sets. Upstream prints them with ``-v``; abaqs-py prints
lines with the same text after the logging prefix.
"""
from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import Dict, List, Tuple

PASS_RE = re.compile(r"\*\*\*\*\* (First|Second) pass")
TE_RE = re.compile(r"Found TE: \[(.+?)\]:(.*)$")
INCOMPLETE_RE = re.compile(r"Incomplete gene: \[(.+?)\]:'(.*)'$")
ISOFORM_RE = re.compile(r"Isoform: \[(.+?)\]:((?:\[.+?\])?(?::\[.+?\])*) ")

Event = Tuple[int, str, str, str]   # (pass, kind, id, detail)

# One log line of either tool: level, date, time, logger name, thread id, message.
LOG_LINE_RE = re.compile(r"^([A-Z]+)\|\d{4}-\d\d-\d\d\|\d\d:\d\d:\d\d\.\d{3}\|ABAQS\|\d+\|(.*)$")
RUNTIME_RE = re.compile(r"^(?:Java|Python) (Runtime|VM|Vendor|Memory): .*$")
PROCESSED_RE = re.compile(r"^Processed [\d,]+\((?:[\d.]+|NaN)%\) features, ")
DONE_RE = re.compile(r"^All done, time:PT[0-9HM.]+S?$")
TYPE_COUNT_RE = re.compile(r"^INFO\|[^\t|]+:\t([\d,]+)$")
REMOVED_RE = re.compile(r"^INFO\|mRNA id:'(.*)' is isoform, will be removed$")
ISOFORM_GROUP_RE = re.compile(r"^INFO\|Isoform: \[(.+?)\]:((?:\[.+?\])?(?::\[.+?\])*) ")


def read_bytes_maybe_gz(path: Path) -> bytes:
    """Content of ``path``, or of ``path`` + ``.gz`` when only that exists."""
    path = Path(path)
    if path.exists():
        return path.read_bytes()
    with gzip.open(str(path) + ".gz", "rb") as fh:
        return fh.read()


def parse_java_log(text: str) -> List[Event]:
    """Extract events from a verbose log. Works for both tools."""
    events: List[Event] = []
    current = 0
    for line in text.splitlines():
        m = PASS_RE.search(line)
        if m:
            current = 1 if m.group(1) == "First" else 2
            continue
        m = TE_RE.search(line)
        if m:
            domains = ",".join(sorted(m.group(2).split(","))) if m.group(2) != "no domains" else "no domains"
            events.append((current, "te", m.group(1), domains))
            continue
        m = INCOMPLETE_RE.search(line)
        if m:
            events.append((current, "incomplete", m.group(1), m.group(2)))
            continue
        m = ISOFORM_RE.search(line)
        if m:
            rest = sorted(x for x in re.findall(r"\[(.+?)\]", m.group(2)))
            events.append((current, "isoform", m.group(1), ",".join(rest)))
    return sorted(set(events))


def log_messages(text: str, replacements: Dict[str, str]) -> List[str]:
    """The log of a run as ``LEVEL|message`` lines, without what changes
    from run to run. Works for both tools.

    Left out or replaced: date and time; the texts in ``replacements``
    (folders of the run); the four lines on the JVM or the interpreter,
    which keep their place and kind only; the run time in the last line;
    the count and the share in "Processed ... features", which upstream
    takes from an order of identity hashes. A line that is not a log line
    is kept with the level ``RAW``, so it shows in a comparison.
    """
    out: List[str] = []
    for line in text.splitlines():
        m = LOG_LINE_RE.match(line)
        level, message = (m.group(1), m.group(2)) if m else ("RAW", line)
        for old, new in replacements.items():
            message = message.replace(old, new)
        message = RUNTIME_RE.sub(r"<runtime> \1", message)
        message = PROCESSED_RE.sub("Processed <count> features, ", message)
        message = DONE_RE.sub("All done, time:<time>", message)
        out.append(f"{level}|{message}")
    return out


def _java_string_hash(text: str) -> int:
    h = 0
    data = text.encode("utf-16-be")
    for i in range(0, len(data), 2):
        h = (31 * h + ((data[i] << 8) | data[i + 1])) & 0xFFFFFFFF
    return h


def _result_map_bucket(mrna_id: str, entries: int) -> int:
    """Bucket of a GeneRecord in a default java.util.HashMap with ``entries`` entries."""
    h = (31 + ((31 + _java_string_hash(mrna_id)) & 0xFFFFFFFF)) & 0xFFFFFFFF
    capacity = 16
    while entries > 0.75 * capacity:
        capacity *= 2
    return (h ^ (h >> 16)) & (capacity - 1)


def comparable_log(lines: List[str]) -> List[str]:
    """``log_messages`` output in an order that can be compared between
    two runs, of one tool or of both.

    Upstream leaves two orders open, and they change from one JVM run to
    the next:
      - record types with equal counts in the two lists of counts by type;
        such lines are sorted here;
      - isoform groups whose longest records share a bucket of the result
        map, in the lines "is isoform, will be removed". Here the groups
        of one bucket are sorted by the id of the longest record. The
        order of the buckets and the order inside a group stay as logged,
        and a bucket order that does not rise raises an AssertionError.
    """
    longest_of: Dict[str, str] = {}
    groups = 0
    for line in lines:
        if PASS_RE.search(line) and "Second" in line:
            break
        m = ISOFORM_GROUP_RE.match(line)
        if m:
            groups += 1
            for other in re.findall(r"\[(.+?)\]", m.group(2)):
                longest_of[other] = m.group(1)

    out: List[str] = []
    i = 0
    while i < len(lines):
        m = TYPE_COUNT_RE.match(lines[i])
        if m:
            j = i
            while j < len(lines) and (n := TYPE_COUNT_RE.match(lines[j])) and n.group(1) == m.group(1):
                j += 1
            out.extend(sorted(lines[i:j]))
            i = j
            continue
        if REMOVED_RE.match(lines[i]):
            runs: List[Tuple[int, str, List[str]]] = []      # bucket, longest id, lines
            while i < len(lines) and (n := REMOVED_RE.match(lines[i])):
                longest = longest_of[n.group(1)]
                if not runs or runs[-1][1] != longest:
                    runs.append((_result_map_bucket(longest, groups), longest, []))
                runs[-1][2].append(lines[i])
                i += 1
            buckets = [bucket for bucket, _longest, _lines in runs]
            assert buckets == sorted(buckets), f"isoform groups are not in bucket order: {runs}"
            for _bucket, _longest, group_lines in sorted(runs, key=lambda run: run[:2]):
                out.extend(group_lines)
            continue
        out.append(lines[i])
        i += 1
    return out


def write_log(lines: List[str], path: Path) -> None:
    """Store ``log_messages`` output, gzipped without a time stamp."""
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
            gz.write(("\n".join(lines) + "\n").encode("utf-8"))


def read_log(path: Path) -> List[str]:
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return fh.read().splitlines()


def write_events(events: List[Event], path: Path) -> None:
    lines = ["pass\tkind\tid\tdetail"]
    lines += ["\t".join([str(p), k, i, d]) for p, k, i, d in events]
    Path(path).write_text("\n".join(lines) + "\n")


def read_events(path: Path) -> List[Event]:
    events: List[Event] = []
    for line in Path(path).read_text().splitlines()[1:]:
        p, k, i, d = line.split("\t")
        events.append((int(p), k, i, d))
    return events


def retained_mrna_ids(path: Path) -> List[str]:
    """Sorted ids of mRNA (GFF3) or transcript (GTF) records in an annotation file."""
    opener = gzip.open if str(path).endswith(".gz") else open
    ids = set()
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            if parts[2] == "mRNA":
                m = re.search(r"(?:^|;)ID=([^;]+)", parts[8])
            elif parts[2] == "transcript":
                m = re.search(r'transcript_id "([^"]+)"', parts[8])
            else:
                continue
            if m:
                ids.add(m.group(1))
    return sorted(ids)


def parse_result_blocks(text: str) -> Dict[str, Dict[str, str]]:
    """Split a two-block result table into {'before': {...}, 'after': {...}}."""
    blocks: Dict[str, Dict[str, str]] = {"before": {}, "after": {}}
    current = "before"
    for line in text.splitlines():
        if line.startswith("ABAQS after filtering"):
            current = "after"
            continue
        if "\t" not in line or line.startswith("ABAQS from input"):
            continue
        key, val = line.split("\t", 1)
        blocks[current][key.rstrip(":").strip()] = val.strip()
    return blocks


# ---------------------------------------------------------------------------
# Comparison of two outputs (used by pytest and by the comparison scripts)
# ---------------------------------------------------------------------------

INTEGER_ROWS = (
    "Total records", "Total genes", "Total scaffolds", "Total proteins",
    "Total proteins with domains", "Total unique domains", "Isoforms count",
)
FACTOR_ROWS = (
    "Protein lengths distribution factor", "Incomplete genes factor",
    "Transposable elements factor", "Isoforms factor",
    "BUSCO duplicated factor", "BUSCO complete factor", "ABAQS score",
)
ALL_ROWS = INTEGER_ROWS[:6] + FACTOR_ROWS[:3] + ("Isoforms count",) + FACTOR_ROWS[3:]


def compare_result_text(expected: str, actual: str) -> List[str]:
    """Differences between two result tables. Rows are compared as printed:
    integer rows and 4-decimal rows must be the same strings."""
    diffs: List[str] = []
    exp, act = parse_result_blocks(expected), parse_result_blocks(actual)
    for block in ("before", "after"):
        for row in ALL_ROWS:
            e, a = exp[block].get(row), act[block].get(row)
            if e != a:
                diffs.append(f"{block} / {row}: expected {e!r}, got {a!r}")
        extra = set(act[block]) - set(ALL_ROWS)
        if extra:
            diffs.append(f"{block}: unexpected rows {sorted(extra)}")
    return diffs


def _close(a: str, b: str, tol: float) -> bool:
    if a == b:
        return True
    try:
        return abs(float(a) - float(b)) <= tol
    except ValueError:
        return False


def compare_bins_text(expected: str, actual: str, tol: float = 1e-9) -> List[str]:
    """Differences between two bins.tsv files. Numbers within ``tol``; the
    protein list of a bin is compared as a set."""
    diffs: List[str] = []
    exp_lines, act_lines = expected.splitlines(), actual.splitlines()
    if len(exp_lines) != len(act_lines):
        return [f"bins.tsv: {len(exp_lines)} lines expected, got {len(act_lines)}"]
    if exp_lines[:1] != act_lines[:1]:
        diffs.append("bins.tsv: header differs")
    for e, a in zip(exp_lines[1:], act_lines[1:]):
        ef, af = e.split("\t"), a.split("\t")
        ef += [""] * (6 - len(ef))
        af += [""] * (6 - len(af))
        ok = (ef[0] == af[0] and ef[3] == af[3]
              and all(_close(ef[i], af[i], tol) for i in (1, 2, 4))
              and sorted(ef[5].split(",")) == sorted(af[5].split(",")))
        if not ok:
            diffs.append(f"bins.tsv bin {ef[0]}: expected {e!r}, got {a!r}")
    return diffs


def _parse_computations(text: str) -> Tuple[Dict[str, List[str]], Dict[str, str]]:
    rows: Dict[str, List[str]] = {}
    totals: Dict[str, str] = {}
    for line in text.splitlines()[1:]:
        if not line.strip():
            continue
        parts = line.split("\t")
        if parts[0].endswith(":"):
            totals[parts[0]] = parts[1]
        else:
            rows[parts[0]] = parts[1:]
    return rows, totals


def compare_computations_text(expected: str, actual: str, tol: float = 1e-9) -> List[str]:
    """Differences between two computations.tsv files, row by length key."""
    diffs: List[str] = []
    exp_rows, exp_totals = _parse_computations(expected)
    act_rows, act_totals = _parse_computations(actual)
    if set(exp_rows) != set(act_rows):
        diffs.append(f"computations.tsv: key sets differ "
                     f"(only expected: {sorted(set(exp_rows) - set(act_rows))[:5]}, "
                     f"only actual: {sorted(set(act_rows) - set(exp_rows))[:5]})")
    for key in exp_rows:
        if key in act_rows and not all(_close(e, a, tol) for e, a in zip(exp_rows[key], act_rows[key])):
            diffs.append(f"computations.tsv length {key}: expected {exp_rows[key]}, got {act_rows[key]}")
    for key in ("Total diff:", "Total base:", "Raw PLD factor:"):
        if not _close(exp_totals.get(key, "missing"), act_totals.get(key, "absent"), tol):
            diffs.append(f"computations.tsv {key} expected {exp_totals.get(key)}, got {act_totals.get(key)}")
    return diffs
