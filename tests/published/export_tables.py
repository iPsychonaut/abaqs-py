#!/usr/bin/env python3
"""Export the published ABAQS component tables to CSV.

Source: supplementary tables of Liu R, Shabalov I, Salamov A, Grigoriev IV,
Haridas S. ABAQS: a comprehensive scoring method for assessing genome
annotation quality. Bioinformatics 2026, 42(12), btag832.
doi:10.1093/bioinformatics/btag832

Reads the xlsx files in place (default: btag832_supplementary_data/ in the
repository root) and writes one CSV per table next to this script:

  S1A.csv   SupplementaryTableS1.xlsx, sheet "A (MycoCosm Data)"
  S1B.csv   SupplementaryTableS1.xlsx, sheet "B (PhycoCosm Data)"
  S4.csv    SupplementaryTableS4.xlsx, sheet "supTable4"
  S5.csv    SupplementaryTableS5.xlsx, sheet "subTable5"

Each CSV holds the identifier column (first column of the sheet) and the
columns that tests/test_published_tables.py needs. Header cells are stripped
of surrounding whitespace. Numbers are written with repr() so that no digit
of the published value is lost. Rows without an identifier are dropped.

The xlsx files are not part of the repository and must not be committed.

Usage:
  python3 tests/published/export_tables.py
  python3 tests/published/export_tables.py --source /path/to/btag832_supplementary_data
  python3 tests/published/export_tables.py --all-columns      # every column of each sheet

Requires openpyxl.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent

COMPONENT_COLUMNS = (
    "Completeness",
    "Fraction of TE genes",
    "Fraction of Isoforms",
    "PLD",
    "Fraction of Incomplete Genes",
    "Fraction of allelic genes",
    "ABAQS",
)
S4_COLUMNS = ("PLD score", "ABAQS", "PLD_noTEData", "ABAQS_noTEData")

# (output name, xlsx file, sheet name, wanted columns)
TABLES = (
    ("S1A", "SupplementaryTableS1.xlsx", "A (MycoCosm Data)", COMPONENT_COLUMNS),
    ("S1B", "SupplementaryTableS1.xlsx", "B (PhycoCosm Data)", COMPONENT_COLUMNS),
    ("S4", "SupplementaryTableS4.xlsx", "supTable4", S4_COLUMNS),
    ("S5", "SupplementaryTableS5.xlsx", "subTable5", COMPONENT_COLUMNS),
)


def normalise(name) -> str:
    """Header key used for matching: stripped, single spaces, lower case."""
    return " ".join(str(name).split()).lower() if name is not None else ""


def _find_sheet(workbook, wanted: str):
    by_key = {normalise(name): name for name in workbook.sheetnames}
    if normalise(wanted) in by_key:
        return workbook[by_key[normalise(wanted)]]
    raise SystemExit(f"sheet {wanted!r} not found; sheets present: {workbook.sheetnames}")


def _cell_text(value) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return str(value)
    if isinstance(value, float):
        return repr(value)
    return str(value).strip()


def read_sheet(xlsx: Path, sheet_name: str):
    """Return (header, rows) of a sheet. Header cells are stripped; empty
    trailing columns and rows without a value in the first column are dropped."""
    import openpyxl

    workbook = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)
    try:
        sheet = _find_sheet(workbook, sheet_name)
        rows = [list(row) for row in sheet.iter_rows(values_only=True)]
    finally:
        workbook.close()
    while rows and all(cell is None or str(cell).strip() == "" for cell in rows[0]):
        rows.pop(0)
    if not rows:
        raise SystemExit(f"{xlsx.name} / {sheet_name}: sheet is empty")
    header = [" ".join(str(cell).split()) if cell is not None else "" for cell in rows[0]]
    while header and header[-1] == "":
        header.pop()
    body = []
    for row in rows[1:]:
        row = (row + [None] * len(header))[:len(header)]
        if row[0] is None or str(row[0]).strip() == "":
            continue
        body.append([_cell_text(cell) for cell in row])
    return header, body


def select_columns(header, body, wanted, label):
    """Keep the identifier column and the wanted columns, in that order."""
    keys = [normalise(name) for name in header]
    indexes = [0]
    missing = []
    for name in wanted:
        if normalise(name) in keys:
            indexes.append(keys.index(normalise(name)))
        else:
            missing.append(name)
    if missing:
        raise SystemExit(f"{label}: columns not found: {missing}; header is {header}")
    return [header[i] for i in indexes], [[row[i] for i in indexes] for row in body]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--source", type=Path, default=REPO_ROOT / "btag832_supplementary_data",
                        help="folder with the supplementary xlsx files")
    parser.add_argument("--out", type=Path, default=HERE, help="folder for the CSV files")
    parser.add_argument("--all-columns", action="store_true",
                        help="write every column of each sheet (for inspection; "
                             "the committed CSVs use the default selection)")
    args = parser.parse_args()

    if not args.source.is_dir():
        print(f"source folder not found: {args.source}", file=sys.stderr)
        return 2
    args.out.mkdir(parents=True, exist_ok=True)
    for name, file_name, sheet_name, wanted in TABLES:
        header, body = read_sheet(args.source / file_name, sheet_name)
        if not args.all_columns:
            header, body = select_columns(header, body, wanted, f"{file_name} / {sheet_name}")
        target = args.out / f"{name}.csv"
        with open(target, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(body)
        print(f"{target}: {len(body)} rows, {len(header)} columns")
    return 0


if __name__ == "__main__":
    sys.exit(main())
