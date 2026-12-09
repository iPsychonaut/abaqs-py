#!/usr/bin/env python3
"""Target C table: Java, Python and the published row, per component.

Reads the result tables that run_target_c.sh wrote for one genome, one pair
per configuration (reference distribution x suspected-TE cutoff), and puts
them next to the row of the genome in the published tables.

Result rows are turned into the columns of the published tables:

    Completeness                  BUSCO complete factor
    Fraction of TE genes          Transposable elements factor
    Fraction of Isoforms          Isoforms factor
    PLD                           Protein lengths distribution factor
    Fraction of Incomplete Genes  1 - Incomplete genes factor
    Fraction of allelic genes     f / (1 - f), f = BUSCO duplicated factor
    ABAQS                         ABAQS score

The programs print four decimals, so every derived value carries a rounding
error of up to 0.00005 (about 0.0001 for the allelic fraction).

This is a report. It exits 0 when the tables could be read, whatever the
differences are, and 2 when an input is missing.

Usage:
    python3 tests/parity/target_c_table.py --genome Neucr2 --root DIR
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import parity_events as pe  # noqa: E402

PUBLISHED_DIR = HERE.parent / "published"
PUBLISHED_TABLES = ("S1A", "S1B", "S5")
BLOCKS = ("before", "after")

# (short name, published column, function of the result block)
COMPONENTS = (
    ("Completeness", "completeness", lambda b: float(b["BUSCO complete factor"])),
    ("TE", "fraction of te genes", lambda b: float(b["Transposable elements factor"])),
    ("Isoforms", "fraction of isoforms", lambda b: float(b["Isoforms factor"])),
    ("PLD", "pld", lambda b: float(b["Protein lengths distribution factor"])),
    ("Incomplete", "fraction of incomplete genes", lambda b: 1.0 - float(b["Incomplete genes factor"])),
    ("Allelic D", "fraction of allelic genes", lambda b: _raw_duplication(float(b["BUSCO duplicated factor"]))),
    ("ABAQS", "abaqs", lambda b: float(b["ABAQS score"])),
)
# Components that ABAQS computes from the annotation. The two BUSCO terms are
# inputs and ABAQS is the result, so they do not enter the distance.
COMPUTED = ("TE", "Isoforms", "PLD", "Incomplete")


def _raw_duplication(factor: float) -> float:
    return factor / (1.0 - factor) if factor < 1.0 else float("nan")


def _key(name: str) -> str:
    return " ".join(name.split()).lower()


def published_rows(genome: str, directory: Path = PUBLISHED_DIR) -> dict:
    """{table name: {published column: value}} for every table with the genome."""
    found = {}
    for table in PUBLISHED_TABLES:
        path = directory / f"{table}.csv"
        if not path.exists():
            continue
        with open(path, newline="", encoding="utf-8") as handle:
            reader = csv.reader(handle)
            header = [_key(cell) for cell in next(reader)]
            for record in reader:
                if record and record[0].strip() == genome:
                    found[table] = {key: float(value) for key, value in zip(header[1:], record[1:])}
                    break
    return found


def components(block: dict) -> dict:
    return {name: function(block) for name, _column, function in COMPONENTS}


def read_configurations(root: Path, genome: str) -> dict:
    """{configuration: {'java'|'python': {'before'|'after': components}}}."""
    result = {}
    for folder in sorted(path for path in root.iterdir() if path.is_dir()):
        tools = {}
        for tool in ("java", "python"):
            path = folder / f"{genome}_{tool}.tsv"
            if not path.exists():
                continue
            blocks = pe.parse_result_blocks(path.read_text(encoding="utf-8"))
            try:
                tools[tool] = {name: components(blocks[name]) for name in BLOCKS}
            except (KeyError, ValueError):
                continue
        if tools:
            result[folder.name] = tools
    return result


def distance(values: dict, published: dict) -> float:
    """Sum of absolute differences over the components ABAQS computes."""
    columns = {name: column for name, column, _function in COMPONENTS}
    return sum(abs(values[name] - published[columns[name]]) for name in COMPUTED)


def tsv_rows(genome: str, configurations: dict, published: dict):
    yield ("genome", "configuration", "block", "component", "java", "python",
           *(f"{table}" for table in published),
           *(f"python_minus_{table}" for table in published))
    for configuration, tools in configurations.items():
        for block in BLOCKS:
            for name, column, _function in COMPONENTS:
                java = tools.get("java", {}).get(block, {}).get(name)
                python = tools.get("python", {}).get(block, {}).get(name)
                reference = [published[table][column] for table in published]
                base = python if python is not None else java
                yield (genome, configuration, block, name,
                       "" if java is None else f"{java:.4f}",
                       "" if python is None else f"{python:.4f}",
                       *(f"{value:.6f}" for value in reference),
                       *("" if base is None else f"{base - value:+.6f}" for value in reference))


def tool_differences(configurations: dict) -> list:
    """Cells in which Java and Python print different values."""
    cells = []
    for configuration, tools in configurations.items():
        if "java" not in tools or "python" not in tools:
            cells.append(f"{configuration}: only {', '.join(sorted(tools))} present")
            continue
        for block in BLOCKS:
            for name, _column, _function in COMPONENTS:
                java, python = tools["java"][block][name], tools["python"][block][name]
                if f"{java:.4f}" != f"{python:.4f}" and not (java != java and python != python):
                    cells.append(f"{configuration} {block} {name}: Java {java:.4f}, Python {python:.4f}")
    return cells


def markdown(genome: str, configurations: dict, published: dict) -> str:
    names = [name for name, _column, _function in COMPONENTS]
    columns = {name: column for name, column, _function in COMPONENTS}
    lines = []
    for block in BLOCKS:
        lines.append(f"### {genome}, {block} filtering")
        lines.append("")
        header = ["Source"] + names + [f"Distance to {table}" for table in published]
        lines.append("| " + " | ".join(header) + " |")
        lines.append("|" + "---|" * len(header))
        for table, row in published.items():
            cells = [f"Table {table}"] + [f"{row[columns[name]]:.4f}" for name in names] + [""] * len(published)
            lines.append("| " + " | ".join(cells) + " |")
        for configuration, tools in configurations.items():
            values = tools.get("python", tools.get("java"))[block]
            cells = [configuration] + [f"{values[name]:.4f}" for name in names]
            cells += [f"{distance(values, row):.4f}" for row in published.values()]
            lines.append("| " + " | ".join(cells) + " |")
        lines.append("")
    return "\n".join(lines)


def closest(configurations: dict, published: dict) -> list:
    lines = []
    for table, row in published.items():
        ranked = sorted(
            (distance(tools.get("python", tools.get("java"))[block], row),
             abs(tools.get("python", tools.get("java"))[block]["ABAQS"] - row["abaqs"]),
             configuration, block)
            for configuration, tools in configurations.items() for block in BLOCKS)
        best = ranked[0]
        lines.append(f"Closest to Table {table} on TE, isoforms, PLD and incomplete: "
                     f"{best[2]}, {best[3]} filtering (distance {best[0]:.4f}, ABAQS difference {best[1]:.4f})")
    return lines


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--genome", required=True)
    parser.add_argument("--root", required=True, type=Path,
                        help="folder with one subfolder per configuration")
    parser.add_argument("--published", type=Path, default=PUBLISHED_DIR,
                        help="folder with S1A.csv, S1B.csv and S5.csv")
    parser.add_argument("--out", type=Path, help="TSV to write (default: <root>/<genome>_target_c.tsv)")
    args = parser.parse_args(argv)

    if not args.root.is_dir():
        print(f"ERROR: no such folder: {args.root}", file=sys.stderr)
        return 2
    configurations = read_configurations(args.root, args.genome)
    if not configurations:
        print(f"ERROR: no result tables for {args.genome} under {args.root}", file=sys.stderr)
        return 2
    published = published_rows(args.genome, args.published)

    out = args.out or args.root / f"{args.genome}_target_c.tsv"
    with open(out, "w", encoding="utf-8", newline="\n") as handle:
        for row in tsv_rows(args.genome, configurations, published):
            handle.write("\t".join(row) + "\n")

    print(markdown(args.genome, configurations, published))
    differences = tool_differences(configurations)
    cells = len(configurations) * len(BLOCKS) * len(COMPONENTS)
    if differences:
        print("Java and Python differ:")
        for line in differences:
            print(f"  {line}")
    else:
        print(f"Java and Python print the same value in all {cells} cells.")
    if published:
        for line in closest(configurations, published):
            print(line)
    else:
        print(f"{args.genome} is not in the published tables under {args.published}.")
    print(f"Table written to {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
