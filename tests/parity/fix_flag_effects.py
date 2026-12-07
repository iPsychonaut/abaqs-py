#!/usr/bin/env python3
"""Phase 6: what each correction flag changes on one genome.

Runs abaqs-py without corrections (the upstream result) and once per
correction flag, then reports

  * how many gene models change classification: incomplete or complete in
    the first pass, and removed or kept by the filtering step;
  * the components and the score before and after filtering;
  * the mean absolute difference from the genome's row in the published
    tables, over completeness, TE, isoforms, PLD, incomplete and allelic.

--fix-busco-counts only changes how a BUSCO string without '%' is read. It
cannot change the classification of a model, so it is not run on the genome:
its effect on the score is computed from the uncorrected components and the
counts of the BUSCO summary.

Usage:
    python3 tests/parity/fix_flag_effects.py --genome Neucr2 --gff3 FILE \\
        --scaffolds FILE --domains FILE --busco-summary FILE
"""
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent.parent))
import target_c_table as tc  # noqa: E402

from abaqs.scoring import BuscoData, composite_score, compute_abaqs  # noqa: E402

JGI_MAPPER = "attributes:proteinId:.*->{0}"
CONFIGURATIONS = (
    ("strict", {}),
    ("--fix-internal-stops", {"fix_internal_stops": True}),
    ("--fix-zero-cds", {"fix_zero_cds": True}),
    ("--fix-isoform-ties", {"fix_isoform_ties": True}),
    ("all three", {"fix_internal_stops": True, "fix_zero_cds": True, "fix_isoform_ties": True}),
)
PUBLISHED_COMPONENTS = ("Completeness", "TE", "Isoforms", "PLD", "Incomplete", "Allelic D")
COLUMN = {name: column for name, column, _function in tc.COMPONENTS}


def pass_components(block) -> dict:
    factor = block.busco_duplicated_factor
    return {
        "Completeness": block.busco_complete_factor,
        "TE": block.te_factor,
        "Isoforms": block.isoforms_factor,
        "PLD": block.protein_length_dist_factor,
        "Incomplete": 1.0 - block.incomplete_genes_factor,
        "Allelic D": factor / (1.0 - factor) if factor < 1.0 else float("nan"),
        "ABAQS": block.abaqs_score,
    }


def mean_absolute_difference(values: dict, published: dict) -> float:
    return sum(abs(values[name] - published[COLUMN[name]]) for name in PUBLISHED_COMPONENTS) / len(PUBLISHED_COMPONENTS)


def effects(strict, result) -> dict:
    """Counts of models whose classification differs from the strict run."""
    removed_strict, removed = set(strict.removed_mrna_ids), set(result.removed_mrna_ids)
    return {
        "incomplete": len(result.before.incomplete_mrna_ids),
        "incomplete changed": len(set(strict.before.incomplete_mrna_ids) ^ set(result.before.incomplete_mrna_ids)),
        "TE": len(result.before.te_mrna_ids),
        "TE changed": len(set(strict.before.te_mrna_ids) ^ set(result.before.te_mrna_ids)),
        "isoform groups": len(result.before.isoform_groups),
        "removed": len(removed),
        "removed changed": len(removed_strict ^ removed),
    }


def busco_count_string(path: str) -> str:
    """The counts of a BUSCO summary file as a string without '%'."""
    wanted = {"(C)": "C", "(S)": "S", "(D)": "D", "(F)": "F", "(M)": "M", "searched": "n"}
    counts = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            parts = line.split()
            if len(parts) > 1 and parts[0].isdigit():
                for mark, key in wanted.items():
                    if mark in line:
                        counts[key] = parts[0]
    return "C:{C}[S:{S},D:{D}],F:{F},M:{M},n:{n}".format(**counts)


def busco_count_effect(strict, summary: str) -> dict:
    """Score of the first pass when the BUSCO summary is given as counts."""
    text = busco_count_string(summary)
    block = strict.before
    scores = {}
    for label, fix in (("upstream", False), ("--fix-busco-counts", True)):
        busco = BuscoData.of(text, fix_counts=fix)
        scores[label] = composite_score(block.protein_length_dist_factor, block.incomplete_genes_factor,
                                        block.te_factor, block.isoforms_factor,
                                        busco.duplicated, busco.complete)
    scores["string"] = text
    scores["from the summary file"] = block.abaqs_score
    return scores


def run(args) -> dict:
    results = {}
    for label, flags in CONFIGURATIONS:
        print(f"==> {args.genome}: {label}", file=sys.stderr)
        results[label] = compute_abaqs(
            args.gff3, input_scaffolds_fasta=args.scaffolds, input_domains=args.domains,
            gff3_protein_id_mapper=args.mg or None, busco_file=args.busco_summary,
            busco_string=None if args.busco_summary else args.busco_string, **flags)
    return results


def report(genome: str, results: dict, published: dict, busco_effect) -> str:
    strict = results["strict"]
    lines = [f"### {genome}: models that change classification", ""]
    header = ["Configuration", "Incomplete", "changed", "TE", "changed", "Isoform groups", "Removed", "changed"]
    lines += ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for label, result in results.items():
        e = effects(strict, result)
        cells = [label, e["incomplete"], e["incomplete changed"], e["TE"], e["TE changed"],
                 e["isoform groups"], e["removed"], e["removed changed"]]
        lines.append("| " + " | ".join(f"{c:,}" if isinstance(c, int) else c for c in cells) + " |")
    lines += ["", f"Gene models: {strict.before.total_proteins:,}. \"changed\" counts models whose "
              "classification differs from the strict run.", ""]

    names = [name for name, _column, _function in tc.COMPONENTS]
    for block_name in ("before", "after"):
        lines += [f"### {genome}: components {block_name} filtering", ""]
        header = ["Configuration"] + names + [f"Mean abs. diff. to {table}" for table in published]
        lines += ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
        for table, row in published.items():
            lines.append("| " + " | ".join([f"Table {table}"] + [f"{row[COLUMN[name]]:.4f}" for name in names]
                                           + [""] * len(published)) + " |")
        for label, result in results.items():
            values = pass_components(getattr(result, block_name))
            cells = [label] + [f"{values[name]:.4f}" for name in names]
            cells += [f"{mean_absolute_difference(values, row):.5f}" for row in published.values()]
            lines.append("| " + " | ".join(cells) + " |")
        lines.append("")
    if busco_effect:
        lines += [f"### {genome}: BUSCO string without '%'", "",
                  f"String built from the summary file: `{busco_effect['string']}`", "",
                  "| Reading | ABAQS before filtering |", "|---|---|",
                  f"| summary file | {busco_effect['from the summary file']:.4f} |",
                  f"| string, upstream (values divided by 100) | {busco_effect['upstream']:.4f} |",
                  f"| string, `--fix-busco-counts` | {busco_effect['--fix-busco-counts']:.4f} |", ""]
    return "\n".join(lines)


def tsv(genome: str, results: dict, published: dict) -> str:
    strict = results["strict"]
    names = [name for name, _column, _function in tc.COMPONENTS]
    header = ["genome", "configuration", "block"] + names + [f"mad_{table}" for table in published] + \
             ["incomplete", "incomplete_changed", "te", "te_changed", "isoform_groups", "removed", "removed_changed"]
    rows = ["\t".join(header)]
    for label, result in results.items():
        e = effects(strict, result)
        for block_name in ("before", "after"):
            values = pass_components(getattr(result, block_name))
            row = [genome, label, block_name] + [f"{values[name]:.9f}" for name in names]
            row += [f"{mean_absolute_difference(values, published[table]):.9f}" for table in published]
            row += [str(e[key]) for key in ("incomplete", "incomplete changed", "TE", "TE changed",
                                            "isoform groups", "removed", "removed changed")]
            rows.append("\t".join(row))
    return "\n".join(rows) + "\n"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--genome", required=True)
    parser.add_argument("--gff3", required=True)
    parser.add_argument("--scaffolds", required=True)
    parser.add_argument("--domains", required=True)
    parser.add_argument("--busco-summary", help="BUSCO short_summary file")
    parser.add_argument("--busco-string", help="BUSCO string, used when no summary file is given")
    parser.add_argument("--mg", default=JGI_MAPPER, help="-mg value (default: the JGI proteinId attribute)")
    parser.add_argument("--published", type=Path, default=tc.PUBLISHED_DIR)
    parser.add_argument("--out", type=Path, help="TSV to write")
    parser.add_argument("--log", action="store_true", help="show the abaqs-py log")
    args = parser.parse_args(argv)
    if not args.busco_summary and not args.busco_string:
        parser.error("give --busco-summary or --busco-string")
    logging.basicConfig(level=logging.INFO if args.log else logging.ERROR, stream=sys.stderr)

    results = run(args)
    published = tc.published_rows(args.genome, args.published)
    busco_effect = busco_count_effect(results["strict"], args.busco_summary) if args.busco_summary else None
    print(report(args.genome, results, published, busco_effect))
    if not published:
        print(f"{args.genome} is not in the published tables under {args.published}.")
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(tsv(args.genome, results, published), encoding="utf-8")
        print(f"Table written to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
