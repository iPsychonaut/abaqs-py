"""Target A: the composite reproduces the published ABAQS tables.

Recomputes the ABAQS score of every row of supplementary tables S1A, S1B and
S5 of the paper (doi:10.1093/bioinformatics/btag832) from the published
component columns with abaqs.scoring.composite_score, and the no-TE variant
of table S4 for the 88 S4 rows that have a row in S5. All within 1e-6.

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

# Row counts stated in the parity handoff (section 2.1). S4 has 93 rows; 88
# of them have a row in S5.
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


# S4 rows whose portal has no row in S5 (nor in S1A or S1B), so the components
# other than PLD and TE are not published and the row cannot be recomputed.
S4_ROWS_WITHOUT_COMPONENTS = {"Chabra1", "Cyapar1", "Dunsal1_1", "Pico_ML_1", "Tetstr1"}


def _s4_source_rows(tables):
    """Pair each S4 row with the S5 row of the same portal.

    S4 covers the published (unfiltered) PhycoCosm annotations, which are the
    rows of S5; S1B holds the filtered annotation of the same portals under
    the same identifiers and is not the source. Returns the pairs and the
    identifiers of the S4 rows with no S5 row."""
    by_id = {}
    for row in tables["S5"]:
        assert row["id"] not in by_id, "duplicate S5 identifier %s" % row["id"]
        by_id[row["id"]] = row
    pairs, unmatched = [], []
    for row in tables["S4"]:
        source = by_id.get(row["id"])
        if source is None:
            unmatched.append(row["id"])
        else:
            pairs.append((row, source))
    return pairs, unmatched


def test_s4_rows_join_to_s5(tables):
    pairs, unmatched = _s4_source_rows(tables)
    assert set(unmatched) == S4_ROWS_WITHOUT_COMPONENTS
    assert len(pairs) == EXPECTED_S4_ROWS
    # S4 repeats the with-TE PLD and ABAQS of the source row.
    failures = []
    for s4, source in pairs:
        differences = (abs(float(s4["pld score"]) - float(source["pld"])),
                       abs(float(s4["abaqs"]) - float(source["abaqs"])))
        if not max(differences) <= TOLERANCE:
            failures.append((s4["id"],) + differences)
    assert not failures, "S4: %d rows differ from S5 in PLD or ABAQS: %s" % (
        len(failures), failures[:10])


def test_s4_no_te_variant(tables):
    """ABAQS_noTEData: PLD_noTEData, TE factor 0, other components from S5."""
    pairs, _unmatched = _s4_source_rows(tables)
    worst = 0.0
    failures = []
    for s4, source in pairs:
        _pld, complete, _te, isoforms, dup, busco_complete = _components(source)
        score = composite_score(float(s4["pld_notedata"]), complete, 0.0, isoforms, dup, busco_complete)
        difference = abs(score - float(s4["abaqs_notedata"]))
        worst = max(worst, difference)
        if not difference <= TOLERANCE:
            failures.append((s4["id"], difference))
    assert not failures, "S4: %d of %d rows beyond %g (worst %.3g): %s" % (
        len(failures), len(pairs), TOLERANCE, worst, failures[:10])
