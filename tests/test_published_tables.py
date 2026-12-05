"""Target A: the composite reproduces the published ABAQS tables.

Recomputes the ABAQS score of every row of supplementary tables S1A, S1B and
S5 of the paper (doi:10.1093/bioinformatics/btag832) from the published
component columns with abaqs.scoring.composite_score, and the no-TE variant
of table S4. All within 1e-6.

The CSV files are produced from the publisher's xlsx files by
tests/published/export_tables.py. The module is skipped while they are
absent. Needs no Java and no genome data.
"""
from __future__ import annotations

import csv
from pathlib import Path

import pytest

from abaqs.scoring import composite_score

PUBLISHED = Path(__file__).resolve().parent / "published"
TABLE_NAMES = ("S1A", "S1B", "S4", "S5")
TOLERANCE = 1e-6

# Row counts stated in the parity handoff (section 2.1).
EXPECTED_ROWS = {"S1A": 1573, "S1B": 171, "S5": 88}
EXPECTED_S4_ROWS = 88

_missing = [name for name in TABLE_NAMES if not (PUBLISHED / f"{name}.csv").exists()]
if _missing:
    pytest.skip("published tables not exported (missing: %s); run "
                "tests/published/export_tables.py" % ", ".join(_missing),
                allow_module_level=True)


def _key(name: str) -> str:
    return " ".join(name.split()).lower()


def _load(name: str):
    """Rows of a CSV as dicts keyed by normalised header; the identifier
    (first column) is stored under 'id'."""
    with open(PUBLISHED / f"{name}.csv", newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        header = [_key(cell) for cell in next(reader)]
        rows = []
        for record in reader:
            row = dict(zip(header, record))
            row["id"] = record[0].strip()
            rows.append(row)
    return rows


def _components(row):
    """(pld, complete genes factor, te, isoforms, raw D, completeness)."""
    return (float(row["pld"]),
            1.0 - float(row["fraction of incomplete genes"]),
            float(row["fraction of te genes"]),
            float(row["fraction of isoforms"]),
            float(row["fraction of allelic genes"]),
            float(row["completeness"]))


@pytest.fixture(scope="module")
def tables():
    return {name: _load(name) for name in TABLE_NAMES}


@pytest.mark.parametrize("name", sorted(EXPECTED_ROWS))
def test_row_count(tables, name):
    assert len(tables[name]) == EXPECTED_ROWS[name]


@pytest.mark.parametrize("name", sorted(EXPECTED_ROWS))
def test_composite_reproduces_published_abaqs(tables, name):
    worst = 0.0
    failures = []
    for row in tables[name]:
        difference = abs(composite_score(*_components(row)) - float(row["abaqs"]))
        worst = max(worst, difference)
        if not difference <= TOLERANCE:
            failures.append((row["id"], difference))
    assert not failures, "%s: %d rows beyond %g (worst %.3g): %s" % (
        name, len(failures), TOLERANCE, worst, failures[:10])


def test_raw_duplication_term_does_not_reproduce_the_tables(tables):
    """Guard for drift row 1: with raw D in place of D/(1+D) the published
    score is missed at 4 decimals in many rows (775 per the handoff)."""
    changed = 0
    for name in EXPECTED_ROWS:
        for row in tables[name]:
            pld, complete, te, isoforms, dup, busco_complete = _components(row)
            raw = (pld * complete) ** 0.5 / (1.0 + 0.5 * (te + isoforms + dup + 1.0 - busco_complete))
            if round(raw, 4) != round(float(row["abaqs"]), 4):
                changed += 1
    assert changed > 100


def _s4_source_rows(tables):
    """For each S4 row, the row of S1A, S1B or S5 with the same identifier
    that supplies the other components. Identifiers present in more than one
    table (S1B and S5 hold the filtered and the published annotation of the
    same portal) are resolved by the with-TE ABAQS value that S4 repeats."""
    by_id = {}
    for name in ("S1A", "S1B", "S5"):
        for row in tables[name]:
            by_id.setdefault(row["id"], []).append(row)
    pairs, ambiguous = [], []
    for row in tables["S4"]:
        candidates = by_id.get(row["id"], [])
        if len(candidates) > 1:
            target = float(row["abaqs"])
            close = [c for c in candidates if abs(float(c["abaqs"]) - target) <= 1e-4]
            if len(close) != 1:
                ambiguous.append(row["id"])
                continue
            candidates = close
        if candidates:
            pairs.append((row, candidates[0]))
    return pairs, ambiguous


def test_s4_no_te_variant(tables):
    pairs, ambiguous = _s4_source_rows(tables)
    assert not ambiguous, "S4 rows with no unique source row: %s" % ambiguous[:10]
    assert len(pairs) == EXPECTED_S4_ROWS
    failures = []
    for s4, source in pairs:
        _pld, complete, _te, isoforms, dup, busco_complete = _components(source)
        score = composite_score(float(s4["pld_notedata"]), complete, 0.0, isoforms, dup, busco_complete)
        difference = abs(score - float(s4["abaqs_notedata"]))
        if not difference <= TOLERANCE:
            failures.append((s4["id"], difference))
    assert not failures, "S4: %d rows beyond %g: %s" % (len(failures), TOLERANCE, failures[:10])
